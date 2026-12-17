use anyhow::{Context, Result};
use hashbrown::{HashMap, HashSet};
use polars::prelude::*;
use std::fs::File;
use std::hash::Hasher;
use std::io::{BufRead, BufReader, BufWriter, Cursor, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use twox_hash::XxHash64;
use walkdir::WalkDir;

fn open_parquet_mmap(path: &Path) -> Result<memmap2::Mmap> {
    let f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let mmap = unsafe { memmap2::Mmap::map(&f) }
        .with_context(|| format!("cannot mmap {}", path.display()))?;
    drop(f);
    Ok(mmap)
}

#[inline]
fn hash_is_held(read_id: &str) -> bool {
    let mut h = XxHash64::with_seed(0x9e37_79b9_7f4a_7c15);
    h.write(read_id.as_bytes());
    (h.finish() & 1) == 1
}

#[inline]
fn hash_is_held_u64(rid: u64) -> bool {
    let mut h = XxHash64::with_seed(0x9e37_79b9_7f4a_7c15);
    h.write(&rid.to_le_bytes());
    (h.finish() & 1) == 1
}

#[inline]
fn pack_pair(u: u32, v: u32) -> u64 {
    if u <= v {
        ((u as u64) << 32) | (v as u64)
    } else {
        ((v as u64) << 32) | (u as u64)
    }
}

fn collect_shards(dir: &Path) -> Result<Vec<PathBuf>> {
    let mut files: Vec<PathBuf> = WalkDir::new(dir)
        .max_depth(1)
        .into_iter()
        .filter_map(|e| e.ok())
        .map(|e| e.into_path())
        .filter(|p| p.extension().and_then(|s| s.to_str()) == Some("parquet"))
        .collect();
    files.sort();
    Ok(files)
}

fn load_segments(path: &Path) -> Result<HashMap<String, u64>> {
    let mut segs = HashMap::new();
    let reader = BufReader::new(File::open(path)?);
    for line in reader.lines() {
        let line = line?;
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        let mut it = t.split('\t');
        if let (Some(name), Some(len_s)) = (it.next(), it.next()) {
            if let Ok(ln) = len_s.parse::<u64>() {
                segs.insert(name.to_string(), ln);
            }
        }
    }
    Ok(segs)
}

struct GapQuery {
    seg_names: Vec<String>,
    seg_lens: Vec<u64>,
    name_to_id: HashMap<String, u32>,
    needed_pairs: HashSet<u64>,
}

fn load_gap_query(pairs_path: &Path, segs_path: &Path) -> Result<GapQuery> {
    let seg_len_map = load_segments(segs_path)?;
    let mut seg_names: Vec<String> = Vec::new();
    let mut seg_lens: Vec<u64> = Vec::new();
    let mut name_to_id: HashMap<String, u32> = HashMap::new();
    let mut needed_pairs: HashSet<u64> = HashSet::new();

    let mut get_id = |name: &str| -> u32 {
        if let Some(&id) = name_to_id.get(name) {
            return id;
        }
        let id = seg_names.len() as u32;
        seg_names.push(name.to_string());
        seg_lens.push(seg_len_map.get(name).copied().unwrap_or(0));
        name_to_id.insert(name.to_string(), id);
        id
    };

    let reader = BufReader::new(File::open(pairs_path)?);
    for line in reader.lines() {
        let line = line?;
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        let mut it = t.split('\t');
        if let (Some(u), Some(v)) = (it.next(), it.next()) {
            if u != v {
                let uid = get_id(u);
                let vid = get_id(v);
                needed_pairs.insert(pack_pair(uid, vid));
            }
        }
    }
    Ok(GapQuery {
        seg_names,
        seg_lens,
        name_to_id,
        needed_pairs,
    })
}

enum ChromLookup<'a> {
    CatSlice {
        slice: &'a [u32],
        lut: Vec<u32>,
    },
    Cat {
        phys: &'a UInt32Chunked,
        lut: Vec<u32>,
    },
    Str {
        ca: &'a StringChunked,
        map: &'a HashMap<String, u32>,
    },
}

impl<'a> ChromLookup<'a> {
    fn from_column(col: &'a Column, map: &'a HashMap<String, u32>) -> Result<(Self, bool)> {
        match col.dtype() {
            DataType::Categorical(_, _) => {
                let ca = col.categorical()?;
                let rev = ca.get_rev_map();
                let entries: Vec<(u32, &str)> = match &**rev {
                    RevMapping::Local(a, _) => (0..a.len())
                        .filter_map(|i| a.get(i).map(|s| (i as u32, s)))
                        .collect(),
                    RevMapping::Global(gmap, a, _) => gmap
                        .iter()
                        .filter_map(|(&k, &v)| a.get(v as usize).map(|s| (k, s)))
                        .collect(),
                };
                let max_code = entries.iter().map(|&(c, _)| c as usize).max().unwrap_or(0);
                let mut lut = vec![u32::MAX; max_code + 1];
                let mut any_match = false;
                for (code, s) in entries {
                    if let Some(&id) = map.get(s) {
                        lut[code as usize] = id;
                        any_match = true;
                    }
                }
                let phys = ca.physical();
                if phys.null_count() == 0 {
                    if let Ok(slice) = phys.cont_slice() {
                        return Ok((Self::CatSlice { slice, lut }, any_match));
                    }
                }
                Ok((Self::Cat { phys, lut }, any_match))
            }
            _ => Ok((
                Self::Str {
                    ca: col.str()?,
                    map,
                },
                true,
            )),
        }
    }

    #[inline]
    fn get_id(&self, i: usize) -> u32 {
        match self {
            Self::CatSlice { slice, lut } => {
                let code = slice[i] as usize;
                lut.get(code).copied().unwrap_or(u32::MAX)
            }
            Self::Cat { phys, lut } => phys
                .get(i)
                .and_then(|c| lut.get(c as usize).copied())
                .unwrap_or(u32::MAX),
            Self::Str { ca, map } => ca
                .get(i)
                .and_then(|s| map.get(s).copied())
                .unwrap_or(u32::MAX),
        }
    }
}

enum PosSlice<'a> {
    U32Slice(&'a [u32]),
    U64Slice(&'a [u64]),
    U32Ca(&'a UInt32Chunked),
    U64Ca(&'a UInt64Chunked),
}

impl<'a> PosSlice<'a> {
    fn from_column(col: &'a Column) -> Result<Self> {
        match col.dtype() {
            DataType::UInt32 => {
                let ca = col.u32()?;
                if ca.null_count() == 0 {
                    if let Ok(sl) = ca.cont_slice() {
                        return Ok(Self::U32Slice(sl));
                    }
                }
                Ok(Self::U32Ca(ca))
            }
            _ => {
                let ca = col.u64()?;
                if ca.null_count() == 0 {
                    if let Ok(sl) = ca.cont_slice() {
                        return Ok(Self::U64Slice(sl));
                    }
                }
                Ok(Self::U64Ca(ca))
            }
        }
    }

    #[inline]
    fn get(&self, i: usize) -> Option<u64> {
        match self {
            Self::U32Slice(sl) => Some(sl[i] as u64),
            Self::U64Slice(sl) => Some(sl[i]),
            Self::U32Ca(ca) => ca.get(i).map(|v| v as u64),
            Self::U64Ca(ca) => ca.get(i),
        }
    }
}

enum U8Slice<'a> {
    Slice(&'a [u8]),
    Ca(&'a UInt8Chunked),
}

impl<'a> U8Slice<'a> {
    fn from_column(col: &'a Column) -> Result<Self> {
        let ca = col.u8()?;
        if ca.null_count() == 0 {
            if let Ok(sl) = ca.cont_slice() {
                return Ok(Self::Slice(sl));
            }
        }
        Ok(Self::Ca(ca))
    }

    #[inline]
    fn get(&self, i: usize) -> u8 {
        match self {
            Self::Slice(sl) => sl[i],
            Self::Ca(ca) => ca.get(i).unwrap_or(0),
        }
    }
}

fn scan_shard_into(
    shard: &Path,
    query: &GapQuery,
    end_window: u64,
    inv_decay: f64,
    acc: &mut HashMap<u64, [f64; 12]>,
) -> Result<()> {
    // Phase 1: read only compact dictionary-encoded chrom1 & chrom2 columns (plus mapq if present)
    // to locate matching row indices. Avoids reading/decompressing variable-length `read_idx`
    // and positions entirely on zero-hit shards.
    let mmap = open_parquet_mmap(shard)?;
    let mut reader1 = ParquetReader::new(Cursor::new(&mmap[..]));
    let schema = reader1.schema()?.clone();
    if !schema.contains("chrom1")
        || !schema.contains("pos1")
        || !schema.contains("chrom2")
        || !schema.contains("pos2")
    {
        return Ok(());
    }
    let has_rid = schema.contains("read_idx");
    let has_mq = schema.contains("mapq");

    let mut cols1 = vec!["chrom1".to_string(), "chrom2".to_string()];
    if has_mq {
        cols1.push("mapq".to_string());
    }
    let df1 = reader1
        .with_columns(Some(cols1))
        .read_parallel(ParallelStrategy::None)
        .set_rechunk(true)
        .finish()?;
    let nrows = df1.height();
    if nrows == 0 {
        return Ok(());
    }

    let (c1, any1) = ChromLookup::from_column(df1.column("chrom1")?, &query.name_to_id)?;
    if !any1 {
        return Ok(());
    }
    let (c2, any2) = ChromLookup::from_column(df1.column("chrom2")?, &query.name_to_id)?;
    if !any2 {
        return Ok(());
    }
    let mq_cast = if has_mq && !matches!(df1.column("mapq")?.dtype(), DataType::UInt8) {
        Some(df1.column("mapq")?.cast(&DataType::UInt8)?)
    } else {
        None
    };
    let mq = if has_mq {
        Some(U8Slice::from_column(
            mq_cast
                .as_ref()
                .unwrap_or_else(|| df1.column("mapq").unwrap()),
        )?)
    } else {
        None
    };

    let mut hits: Vec<(usize, u32, u32, u64)> = Vec::new();
    for i in 0..nrows {
        if let Some(ref mcol) = mq {
            if mcol.get(i) < 1 {
                continue;
            }
        }
        let id1 = c1.get_id(i);
        if id1 == u32::MAX {
            continue;
        }
        let id2 = c2.get_id(i);
        if id2 == u32::MAX || id1 == id2 {
            continue;
        }
        let key = pack_pair(id1, id2);
        if query.needed_pairs.contains(&key) {
            hits.push((i, id1, id2, key));
        }
    }
    drop(mq);
    drop(c1);
    drop(c2);
    drop(mq_cast);
    drop(df1);

    if hits.is_empty() {
        return Ok(());
    }

    // Phase 2: read pos1, pos2, and read_idx only for shards with >=1 hit (reusing mmap)
    let mut cols2 = vec!["pos1".to_string(), "pos2".to_string()];
    if has_rid {
        cols2.push("read_idx".to_string());
    }
    let df2 = ParquetReader::new(Cursor::new(&mmap[..]))
        .with_columns(Some(cols2))
        .read_parallel(ParallelStrategy::None)
        .set_rechunk(true)
        .finish()?;

    let p1_raw = df2.column("pos1")?;
    let p1_cast = if !matches!(p1_raw.dtype(), DataType::UInt32 | DataType::UInt64) {
        Some(p1_raw.cast(&DataType::UInt64)?)
    } else {
        None
    };
    let p2_raw = df2.column("pos2")?;
    let p2_cast = if !matches!(p2_raw.dtype(), DataType::UInt32 | DataType::UInt64) {
        Some(p2_raw.cast(&DataType::UInt64)?)
    } else {
        None
    };
    let ridx_cast = if has_rid && !matches!(df2.column("read_idx")?.dtype(), DataType::String) {
        Some(df2.column("read_idx")?.cast(&DataType::String)?)
    } else {
        None
    };

    let p1 = PosSlice::from_column(p1_cast.as_ref().unwrap_or(p1_raw))?;
    let p2 = PosSlice::from_column(p2_cast.as_ref().unwrap_or(p2_raw))?;
    let ridx = if has_rid {
        Some(
            ridx_cast
                .as_ref()
                .unwrap_or_else(|| df2.column("read_idx").unwrap())
                .str()?,
        )
    } else {
        None
    };

    for &(i, id1, id2, key) in &hits {
        let (Some(pos1), Some(pos2)) = (p1.get(i), p2.get(i)) else {
            continue;
        };
        let (u, pu, v, pv) = if id1 <= id2 {
            (id1, pos1, id2, pos2)
        } else {
            (id2, pos2, id1, pos1)
        };
        let lu = query.seg_lens[u as usize];
        let lv = query.seg_lens[v as usize];
        if lu == 0 || lv == 0 {
            continue;
        }
        let su = if pu <= lu / 2 { 0usize } else { 1usize };
        let sv = if pv <= lv / 2 { 0usize } else { 1usize };
        let du = if su == 0 { pu } else { lu.saturating_sub(pu) };
        let dv = if sv == 0 { pv } else { lv.saturating_sub(pv) };
        let flank = if du <= end_window && dv <= end_window {
            1.5
        } else {
            1.0
        };
        let gw = (1.0 / (1.0 + 0.25 * (du + dv) as f64 * inv_decay)) * flank;
        let is_held = if let Some(rcol) = ridx {
            if let Some(rs) = rcol.get(i) {
                hash_is_held(rs)
            } else {
                ((pu ^ (pv << 1)) & 1) == 1
            }
        } else {
            ((pu ^ (pv << 1)) & 1) == 1
        };
        let eidx = su * 2 + sv;
        let slot = acc.entry(key).or_insert([0.0; 12]);
        if is_held {
            slot[1] += 1.0;
            slot[3] += gw;
            slot[8 + eidx] += gw;
        } else {
            slot[0] += 1.0;
            slot[2] += gw;
            slot[4 + eidx] += gw;
        }
    }
    Ok(())
}

#[inline]
fn flush_gap_concat_hits(
    query: &GapQuery,
    is_held: bool,
    hits: &mut Vec<(u32, u64)>,
    end_window: u64,
    inv_decay: f64,
    acc: &mut HashMap<u64, [f64; 12]>,
) {
    let m = hits.len();
    if m < 2 || m > 50 {
        hits.clear();
        return;
    }
    for i in 0..m {
        let (id1, pos1) = hits[i];
        for j in (i + 1)..m {
            let (id2, pos2) = hits[j];
            if id1 == id2 {
                continue;
            }
            let key = pack_pair(id1, id2);
            if !query.needed_pairs.contains(&key) {
                continue;
            }
            let (u, pu, v, pv) = if id1 <= id2 {
                (id1, pos1, id2, pos2)
            } else {
                (id2, pos2, id1, pos1)
            };
            let lu = query.seg_lens[u as usize];
            let lv = query.seg_lens[v as usize];
            if lu == 0 || lv == 0 {
                continue;
            }
            let su = if pu <= lu / 2 { 0usize } else { 1usize };
            let sv = if pv <= lv / 2 { 0usize } else { 1usize };
            let du = if su == 0 { pu } else { lu.saturating_sub(pu) };
            let dv = if sv == 0 { pv } else { lv.saturating_sub(pv) };
            let flank = if du <= end_window && dv <= end_window {
                1.5
            } else {
                1.0
            };
            let gw = (1.0 / (1.0 + 0.25 * (du + dv) as f64 * inv_decay)) * flank;
            let eidx = su * 2 + sv;
            let slot = acc.entry(key).or_insert([0.0; 12]);
            if is_held {
                slot[1] += 1.0;
                slot[3] += gw;
                slot[8 + eidx] += gw;
            } else {
                slot[0] += 1.0;
                slot[2] += gw;
                slot[4 + eidx] += gw;
            }
        }
    }
    hits.clear();
}

fn scan_concat_shard_into(
    shard: &Path,
    query: &GapQuery,
    end_window: u64,
    inv_decay: f64,
    acc: &mut HashMap<u64, [f64; 12]>,
) -> Result<()> {
    let mmap = open_parquet_mmap(shard)?;
    let mut reader = ParquetReader::new(Cursor::new(&mmap[..]));
    let schema = reader.schema()?.clone();
    if !schema.contains("read_idx")
        || !schema.contains("chrom")
        || !schema.contains("start")
        || !schema.contains("end")
    {
        return Ok(());
    }
    let mq_col = if schema.contains("mapping_quality") {
        Some("mapping_quality")
    } else if schema.contains("mapq") {
        Some("mapq")
    } else {
        None
    };
    let mut cols = vec![
        "read_idx".to_string(),
        "chrom".to_string(),
        "start".to_string(),
        "end".to_string(),
    ];
    if let Some(m) = mq_col {
        cols.push(m.to_string());
    }
    let df = reader
        .with_columns(Some(cols))
        .read_parallel(ParallelStrategy::None)
        .set_rechunk(true)
        .finish()?;
    let nrows = df.height();
    if nrows == 0 {
        return Ok(());
    }
    let (chrom, any_c) = ChromLookup::from_column(df.column("chrom")?, &query.name_to_id)?;
    if !any_c {
        return Ok(());
    }
    let st_raw = df.column("start")?;
    let st_cast = if !matches!(st_raw.dtype(), DataType::UInt32 | DataType::UInt64) {
        Some(st_raw.cast(&DataType::UInt64)?)
    } else {
        None
    };
    let en_raw = df.column("end")?;
    let en_cast = if !matches!(en_raw.dtype(), DataType::UInt32 | DataType::UInt64) {
        Some(en_raw.cast(&DataType::UInt64)?)
    } else {
        None
    };
    let st = PosSlice::from_column(st_cast.as_ref().unwrap_or(st_raw))?;
    let en = PosSlice::from_column(en_cast.as_ref().unwrap_or(en_raw))?;
    let mq_cast = if let Some(m) = mq_col {
        let mc = df.column(m)?;
        if !matches!(mc.dtype(), DataType::UInt8) {
            Some(mc.cast(&DataType::UInt8)?)
        } else {
            None
        }
    } else {
        None
    };
    let mq = if let Some(m) = mq_col {
        Some(U8Slice::from_column(
            mq_cast.as_ref().unwrap_or_else(|| df.column(m).unwrap()),
        )?)
    } else {
        None
    };

    let ridx_is_u64 = matches!(
        df.column("read_idx")?.dtype(),
        DataType::UInt64 | DataType::Int64 | DataType::UInt32 | DataType::Int32
    );
    if ridx_is_u64 {
        let r_raw = df.column("read_idx")?;
        let r_cast = if !matches!(r_raw.dtype(), DataType::UInt64) {
            Some(r_raw.cast(&DataType::UInt64)?)
        } else {
            None
        };
        let ridx = r_cast.as_ref().unwrap_or(r_raw).u64()?;
        let ridx_sl = if ridx.null_count() == 0 {
            ridx.cont_slice().ok()
        } else {
            None
        };
        let mut mono = true;
        let mut prev = 0u64;
        if let Some(sl) = ridx_sl {
            for (i, &rv) in sl.iter().enumerate() {
                if i > 0 && rv < prev {
                    mono = false;
                    break;
                }
                prev = rv;
            }
        } else {
            for i in 0..nrows {
                if let Some(rv) = ridx.get(i) {
                    if i > 0 && rv < prev {
                        mono = false;
                        break;
                    }
                    prev = rv;
                }
            }
        }
        if mono {
            let mut cur_rid = u64::MAX;
            let mut hits: Vec<(u32, u64)> = Vec::with_capacity(16);
            for i in 0..nrows {
                if let Some(ref m) = mq {
                    if m.get(i) < 1 {
                        continue;
                    }
                }
                let u = chrom.get_id(i);
                if u == u32::MAX {
                    continue;
                }
                let (Some(rv), Some(s), Some(e)) = (
                    ridx_sl.map(|sl| sl[i]).or_else(|| ridx.get(i)),
                    st.get(i),
                    en.get(i),
                ) else {
                    continue;
                };
                let mid = s + (e.saturating_sub(s)) / 2;
                if rv != cur_rid {
                    if hits.len() >= 2 {
                        flush_gap_concat_hits(
                            query,
                            hash_is_held_u64(cur_rid),
                            &mut hits,
                            end_window,
                            inv_decay,
                            acc,
                        );
                    } else {
                        hits.clear();
                    }
                    cur_rid = rv;
                }
                hits.push((u, mid));
            }
            if hits.len() >= 2 {
                flush_gap_concat_hits(
                    query,
                    hash_is_held_u64(cur_rid),
                    &mut hits,
                    end_window,
                    inv_decay,
                    acc,
                );
            }
        } else {
            let mut by_read: HashMap<u64, Vec<(u32, u64)>> = HashMap::new();
            for i in 0..nrows {
                if let Some(ref m) = mq {
                    if m.get(i) < 1 {
                        continue;
                    }
                }
                let u = chrom.get_id(i);
                if u == u32::MAX {
                    continue;
                }
                let (Some(rv), Some(s), Some(e)) = (ridx.get(i), st.get(i), en.get(i)) else {
                    continue;
                };
                by_read
                    .entry(rv)
                    .or_default()
                    .push((u, s + (e.saturating_sub(s)) / 2));
            }
            for (rv, mut hits) in by_read {
                flush_gap_concat_hits(
                    query,
                    hash_is_held_u64(rv),
                    &mut hits,
                    end_window,
                    inv_decay,
                    acc,
                );
            }
        }
    } else {
        let r_raw = df.column("read_idx")?;
        let r_cast = if !matches!(r_raw.dtype(), DataType::String) {
            Some(r_raw.cast(&DataType::String)?)
        } else {
            None
        };
        let ridx = r_cast.as_ref().unwrap_or(r_raw).str()?;
        let mut by_read: HashMap<String, Vec<(u32, u64)>> = HashMap::new();
        for i in 0..nrows {
            if let Some(ref m) = mq {
                if m.get(i) < 1 {
                    continue;
                }
            }
            let u = chrom.get_id(i);
            if u == u32::MAX {
                continue;
            }
            let (Some(rs), Some(s), Some(e)) = (ridx.get(i), st.get(i), en.get(i)) else {
                continue;
            };
            by_read
                .entry(rs.to_string())
                .or_default()
                .push((u, s + (e.saturating_sub(s)) / 2));
        }
        for (rs, mut hits) in by_read {
            flush_gap_concat_hits(
                query,
                hash_is_held(&rs),
                &mut hits,
                end_window,
                inv_decay,
                acc,
            );
        }
    }
    Ok(())
}

pub fn run_gap_pairs(
    pairs_pqs: Option<&Path>,
    concat_pqs: Option<&Path>,
    pairs_list: &Path,
    segments_path: &Path,
    output: &Path,
    end_window: u64,
    decay_scale: f64,
    threads: usize,
) -> Result<()> {
    let query = load_gap_query(pairs_list, segments_path)?;
    if query.needed_pairs.is_empty() {
        File::create(output)?;
        return Ok(());
    }
    let (src_dir, is_concat) = if let Some(p) = pairs_pqs {
        (p, false)
    } else if let Some(c) = concat_pqs {
        (c, true)
    } else {
        File::create(output)?;
        return Ok(());
    };
    let part = if src_dir.join("q1").is_dir() {
        src_dir.join("q1")
    } else {
        src_dir.join("q0")
    };
    let shards = if part.is_dir() {
        collect_shards(&part)?
    } else {
        collect_shards(src_dir)?
    };
    let inv_decay = 1.0 / decay_scale.max(1.0);

    let merged: HashMap<u64, [f64; 12]> = if shards.is_empty() {
        HashMap::new()
    } else {
        let n_workers = threads.max(1).min(shards.len());
        let next_idx = AtomicUsize::new(0);
        let aborted = AtomicBool::new(false);
        let first_err: Mutex<Option<anyhow::Error>> = Mutex::new(None);
        let locals: Mutex<Vec<HashMap<u64, [f64; 12]>>> = Mutex::new(Vec::with_capacity(n_workers));

        std::thread::scope(|s| {
            for _ in 0..n_workers {
                s.spawn(|| {
                    let mut acc = HashMap::<u64, [f64; 12]>::new();
                    loop {
                        if aborted.load(Ordering::Relaxed) {
                            break;
                        }
                        let i = next_idx.fetch_add(1, Ordering::Relaxed);
                        if i >= shards.len() {
                            break;
                        }
                        let res = if is_concat {
                            scan_concat_shard_into(&shards[i], &query, end_window, inv_decay, &mut acc)
                        } else {
                            scan_shard_into(&shards[i], &query, end_window, inv_decay, &mut acc)
                        };
                        if let Err(e) = res {
                            aborted.store(true, Ordering::Relaxed);
                            let mut guard = first_err.lock().unwrap();
                            if guard.is_none() {
                                *guard = Some(e);
                            }
                            break;
                        }
                    }
                    if !aborted.load(Ordering::Relaxed) {
                        locals.lock().unwrap().push(acc);
                    }
                });
            }
        });
        if let Some(e) = first_err.into_inner().unwrap() {
            return Err(e);
        }
        let mut out = HashMap::<u64, [f64; 12]>::new();
        for part in locals.into_inner().unwrap() {
            if out.len() < part.len() {
                let mut part = part;
                for (k, v) in out {
                    let dst = part.entry(k).or_insert([0.0; 12]);
                    for j in 0..12 {
                        dst[j] += v[j];
                    }
                }
                out = part;
            } else {
                for (k, v) in part {
                    let dst = out.entry(k).or_insert([0.0; 12]);
                    for j in 0..12 {
                        dst[j] += v[j];
                    }
                }
            }
        }
        out
    };

    let mut rows: Vec<(String, String, [f64; 12])> = merged
        .into_iter()
        .map(|(k, v)| {
            let u = (k >> 32) as usize;
            let v_i = (k & 0xffff_ffff) as usize;
            let su = &query.seg_names[u];
            let sv = &query.seg_names[v_i];
            if su <= sv {
                (su.clone(), sv.clone(), v)
            } else {
                let mut flipped = v;
                // swap LR (idx 1) and RL (idx 2)
                flipped[5] = v[6];
                flipped[6] = v[5];
                flipped[9] = v[10];
                flipped[10] = v[9];
                (sv.clone(), su.clone(), flipped)
            }
        })
        .collect();
    rows.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));

    let mut out = BufWriter::new(File::create(output)?);
    for (su, sv, v) in rows {
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t0.0\t0.0",
            su, sv, v[0] as u64, v[1] as u64, v[2], v[3],
            v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11]
        )?;
    }
    out.flush()?;
    Ok(())
}

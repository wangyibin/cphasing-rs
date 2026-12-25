use super::pqs_fast::{
    ConcatU64Grouper, ShardFooter, is_numeric_ridx_arrow_dtype, is_u64_col_non_decreasing,
    range_has_any,
};
use anyhow::Result;
use hashbrown::{HashMap, HashSet};
use polars::prelude::*;
use std::fs::File;
use std::hash::Hasher;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use twox_hash::XxHash64;
use walkdir::WalkDir;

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
    sorted_seg_names: Vec<String>,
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
    let mut sorted_seg_names = seg_names.clone();
    sorted_seg_names.sort_unstable_by(|a, b| a.as_bytes().cmp(b.as_bytes()));
    sorted_seg_names.dedup();
    Ok(GapQuery {
        seg_names,
        seg_lens,
        name_to_id,
        needed_pairs,
        sorted_seg_names,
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
    if query.sorted_seg_names.is_empty() || query.needed_pairs.is_empty() {
        return Ok(());
    }
    let footer = ShardFooter::open(shard)?;
    if !footer.schema.contains("chrom1")
        || !footer.schema.contains("pos1")
        || !footer.schema.contains("chrom2")
        || !footer.schema.contains("pos2")
    {
        return Ok(());
    }
    let has_rid = footer.schema.contains("read_idx");
    let has_mq = footer.schema.contains("mapq");
    let c1_col = footer.find_rg_col_idx("chrom1");
    let c2_col = footer.find_rg_col_idx("chrom2");

    let mut cols2 = vec!["pos1".to_string(), "pos2".to_string()];
    if has_rid {
        cols2.push("read_idx".to_string());
    }
    if has_mq {
        cols2.push("mapq".to_string());
    }

    for rg_idx in 0..footer.num_row_groups() {
        if footer.rg_num_rows(rg_idx) == 0 {
            continue;
        }
        if let Some((lo1, hi1)) = c1_col.and_then(|c| footer.rg_str_bounds(rg_idx, c)) {
            if !range_has_any(&query.sorted_seg_names, lo1, hi1) {
                continue;
            }
        }
        if let Some((lo2, hi2)) = c2_col.and_then(|c| footer.rg_str_bounds(rg_idx, c)) {
            if !range_has_any(&query.sorted_seg_names, lo2, hi2) {
                continue;
            }
        }

        // Phase 1: read only compact (chrom1, chrom2) for this single row group (zero rechunking)
        let df1 = footer.read_single_rg(
            shard,
            rg_idx,
            vec!["chrom1".to_string(), "chrom2".to_string()],
        )?;
        let nrows = df1.height();
        if nrows == 0 {
            continue;
        }
        let (c1, any1) = ChromLookup::from_column(df1.column("chrom1")?, &query.name_to_id)?;
        if !any1 {
            continue;
        }
        let (c2, any2) = ChromLookup::from_column(df1.column("chrom2")?, &query.name_to_id)?;
        if !any2 {
            continue;
        }

        let mut hits: Vec<(usize, u32, u32, u64)> = Vec::new();
        for i in 0..nrows {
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
        drop(c1);
        drop(c2);
        drop(df1);

        if hits.is_empty() {
            continue;
        }

        // Phase 2: decompress pos1, pos2, optional read_idx, and optional mapq only for hitting RGs
        let df2 = footer.read_single_rg(shard, rg_idx, cols2.clone())?;
        if df2.height() != nrows {
            continue;
        }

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
        let mq_cast = if has_mq && !matches!(df2.column("mapq")?.dtype(), DataType::UInt8) {
            Some(df2.column("mapq")?.cast(&DataType::UInt8)?)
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
        let mq = if has_mq {
            Some(U8Slice::from_column(
                mq_cast.as_ref().unwrap_or_else(|| df2.column("mapq").unwrap()),
            )?)
        } else {
            None
        };

        for &(i, id1, id2, key) in &hits {
            if let Some(ref mcol) = mq {
                if mcol.get(i) < 1 {
                    continue;
                }
            }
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
    if query.sorted_seg_names.is_empty() || query.needed_pairs.is_empty() {
        return Ok(());
    }
    let footer = ShardFooter::open(shard)?;
    if !footer.schema.contains("read_idx")
        || !footer.schema.contains("chrom")
        || !footer.schema.contains("start")
        || !footer.schema.contains("end")
    {
        return Ok(());
    }
    let mq_col = if footer.schema.contains("mapping_quality") {
        Some("mapping_quality")
    } else if footer.schema.contains("mapq") {
        Some("mapq")
    } else {
        None
    };
    let ridx_is_u64 = footer
        .schema
        .get("read_idx")
        .is_some_and(|f| is_numeric_ridx_arrow_dtype(&f.dtype));
    let chrom_col_idx = footer.find_rg_col_idx("chrom");
    let rg_bounds = if ridx_is_u64 {
        footer
            .find_rg_col_idx("read_idx")
            .and_then(|ci| footer.rgs_non_decreasing_u64(ci))
    } else {
        None
    };

    let mut stage2_cols = vec![
        "read_idx".to_string(),
        "start".to_string(),
        "end".to_string(),
    ];
    if let Some(m) = mq_col {
        stage2_cols.push(m.to_string());
    }

    let mut u64_grouper = ConcatU64Grouper::<(u32, u64)>::new(rg_bounds);
    let mut str_by_read: HashMap<String, Vec<(u32, u64)>> = HashMap::new();

    for rg_idx in 0..footer.num_row_groups() {
        if footer.rg_num_rows(rg_idx) == 0 {
            continue;
        }
        if let Some((lo, hi)) = chrom_col_idx.and_then(|c| footer.rg_str_bounds(rg_idx, c)) {
            if !range_has_any(&query.sorted_seg_names, lo, hi) {
                continue;
            }
        }

        let df_c = footer.read_single_rg(shard, rg_idx, vec!["chrom".to_string()])?;
        let nrows = df_c.height();
        if nrows == 0 {
            continue;
        }
        let (chrom, any_c) = ChromLookup::from_column(df_c.column("chrom")?, &query.name_to_id)?;
        if !any_c {
            continue;
        }

        let df = footer.read_single_rg(shard, rg_idx, stage2_cols.clone())?;
        if df.height() != nrows {
            continue;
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
            let rg_mono = is_u64_col_non_decreasing(ridx, ridx_sl);
            if u64_grouper.can_stream_rg(rg_mono) {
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
                    u64_grouper.push_stream(rv, (u, mid), |crid, hits| {
                        if hits.len() >= 2 {
                            flush_gap_concat_hits(
                                query,
                                hash_is_held_u64(crid),
                                hits,
                                end_window,
                                inv_decay,
                                acc,
                            );
                        }
                    });
                }
            } else {
                u64_grouper.prepare_non_streaming_rg(rg_idx, |crid, hits| {
                    if hits.len() >= 2 {
                        flush_gap_concat_hits(
                            query,
                            hash_is_held_u64(crid),
                            hits,
                            end_window,
                            inv_decay,
                            acc,
                        );
                    }
                });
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
                    u64_grouper.push_non_streaming(rv, (u, s + (e.saturating_sub(s)) / 2));
                }
                u64_grouper.finish_non_streaming_rg(rg_idx, |crid, hits| {
                    if hits.len() >= 2 {
                        flush_gap_concat_hits(
                            query,
                            hash_is_held_u64(crid),
                            hits,
                            end_window,
                            inv_decay,
                            acc,
                        );
                    }
                });
            }
        } else {
            let r_raw = df.column("read_idx")?;
            let r_cast = if !matches!(r_raw.dtype(), DataType::String) {
                Some(r_raw.cast(&DataType::String)?)
            } else {
                None
            };
            let ridx = r_cast.as_ref().unwrap_or(r_raw).str()?;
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
                str_by_read
                    .entry(rs.to_string())
                    .or_default()
                    .push((u, s + (e.saturating_sub(s)) / 2));
            }
        }
    }

    if ridx_is_u64 {
        u64_grouper.finish(|crid, hits| {
            if hits.len() >= 2 {
                flush_gap_concat_hits(
                    query,
                    hash_is_held_u64(crid),
                    hits,
                    end_window,
                    inv_decay,
                    acc,
                );
            }
        });
    } else {
        for (rs, mut hits) in str_by_read {
            flush_gap_concat_hits(query, hash_is_held(&rs), &mut hits, end_window, inv_decay, acc);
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

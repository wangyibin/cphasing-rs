use crate::topo_engine::pqs_fast::{
    ConcatU64Grouper, ShardFooter, is_numeric_ridx_arrow_dtype, is_u64_col_non_decreasing,
    range_has_any,
};
use anyhow::{Context, Result};
use hashbrown::HashMap;
use polars::prelude::*;
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use walkdir::WalkDir;

/// Fold PQS shards across plain OS worker threads (never an outer rayon pool) so
/// Polars Categorical deserialization cannot recursively work-steal new shards
/// onto the same thread stack.
fn run_shards_scoped_fold<T, I, F, M>(
    shards: &[PathBuf],
    threads: usize,
    init: I,
    process: F,
    merge: M,
) -> Result<T>
where
    T: Send,
    I: Fn() -> T + Sync,
    F: Fn(&mut T, &Path) -> Result<()> + Sync,
    M: Fn(T, T) -> T + Sync,
{
    if shards.is_empty() {
        return Ok(init());
    }
    let n_workers = threads.max(1).min(shards.len());
    let next_idx = AtomicUsize::new(0);
    let aborted = AtomicBool::new(false);
    let first_err: Mutex<Option<anyhow::Error>> = Mutex::new(None);
    let locals: Mutex<Vec<T>> = Mutex::new(Vec::with_capacity(n_workers));

    std::thread::scope(|s| {
        for _ in 0..n_workers {
            s.spawn(|| {
                let mut acc = init();
                loop {
                    if aborted.load(Ordering::Relaxed) {
                        break;
                    }
                    let i = next_idx.fetch_add(1, Ordering::Relaxed);
                    if i >= shards.len() {
                        break;
                    }
                    if let Err(e) = process(&mut acc, &shards[i]) {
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
    let mut iter = locals.into_inner().unwrap().into_iter();
    let Some(mut out) = iter.next() else {
        return Ok(init());
    };
    for part in iter {
        out = merge(out, part);
    }
    Ok(out)
}

#[inline]
fn pack_u32(a: u32, b: u32) -> u64 {
    if a <= b {
        ((a as u64) << 32) | (b as u64)
    } else {
        ((b as u64) << 32) | (a as u64)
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

enum ChromLut<'a> {
    CatSlice {
        slice: &'a [u32],
        lut: Vec<u32>,
        all_same_id: Option<u32>,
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

impl<'a> ChromLut<'a> {
    fn from_column(col: &'a Column, map: &'a HashMap<String, u32>) -> Result<(Self, bool)> {
        match col.dtype() {
            DataType::Categorical(_, _) => {
                let ca = col.categorical()?;
                let rev = ca.get_rev_map();
                let is_local_singleton = matches!(&**rev, RevMapping::Local(a, _) if a.len() == 1);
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
                        let all_same_id = if is_local_singleton && !lut.is_empty() && lut[0] != u32::MAX {
                            Some(lut[0])
                        } else {
                            None
                        };
                        return Ok((
                            Self::CatSlice {
                                slice,
                                lut,
                                all_same_id,
                            },
                            any_match,
                        ));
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

    fn active_codes(&self) -> Option<Vec<(u32, u32)>> {
        match self {
            Self::CatSlice { lut, .. } | Self::Cat { lut, .. } => Some(
                lut.iter()
                    .enumerate()
                    .filter_map(|(c, &id)| if id != u32::MAX { Some((c as u32, id)) } else { None })
                    .collect(),
            ),
            Self::Str { .. } => None,
        }
    }

    #[inline]
    fn get_id(&self, i: usize) -> u32 {
        match self {
            Self::CatSlice { slice, lut, .. } => {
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

enum PosI64Slice<'a> {
    U32Slice(&'a [u32]),
    U64Slice(&'a [u64]),
    I64Slice(&'a [i64]),
    U32Ca(&'a UInt32Chunked),
    I64Ca(&'a Int64Chunked),
}

impl<'a> PosI64Slice<'a> {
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
            DataType::UInt64 => {
                let ca = col.u64()?;
                if ca.null_count() == 0 {
                    if let Ok(sl) = ca.cont_slice() {
                        return Ok(Self::U64Slice(sl));
                    }
                }
                Ok(Self::I64Ca(col.cast(&DataType::Int64)?.i64()?.clone().leak_never()))
            }
            _ => {
                let ca = col.i64()?;
                if ca.null_count() == 0 {
                    if let Ok(sl) = ca.cont_slice() {
                        return Ok(Self::I64Slice(sl));
                    }
                }
                Ok(Self::I64Ca(ca))
            }
        }
    }

    #[inline]
    fn get(&self, i: usize) -> Option<i64> {
        match self {
            Self::U32Slice(sl) => Some(sl[i] as i64),
            Self::U64Slice(sl) => Some(sl[i] as i64),
            Self::I64Slice(sl) => Some(sl[i]),
            Self::U32Ca(ca) => ca.get(i).map(|v| v as i64),
            Self::I64Ca(ca) => ca.get(i),
        }
    }
}

trait NeverLeak {
    fn leak_never(self) -> &'static Int64Chunked;
}

impl NeverLeak for Int64Chunked {
    fn leak_never(self) -> &'static Int64Chunked {
        unreachable!("cast U64 with nulls handled before PosI64Slice::from_column")
    }
}

fn prepare_pos_col(raw: &Column) -> Result<Option<Column>> {
    match raw.dtype() {
        DataType::UInt32 | DataType::Int64 => Ok(None),
        DataType::UInt64 => {
            let ca = raw.u64()?;
            if ca.null_count() == 0 && ca.cont_slice().is_ok() {
                Ok(None)
            } else {
                Ok(Some(raw.cast(&DataType::Int64)?))
            }
        }
        _ => Ok(Some(raw.cast(&DataType::Int64)?)),
    }
}

enum U8Col<'a> {
    Slice(&'a [u8]),
    Ca(&'a UInt8Chunked),
}

impl<'a> U8Col<'a> {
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

#[inline]
fn hash_is_fit_u64(rid: u64) -> bool {
    let mut x = rid ^ 0x9e37_79b9_7f4a_7c15;
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    ((x ^ (x >> 31)) & 1) == 0
}

#[inline]
fn hash_is_fit_str(s: &str) -> bool {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in s.as_bytes() {
        h ^= b as u64;
        h = h.wrapping_mul(0x1000_0000_01b3);
    }
    hash_is_fit_u64(h)
}

// ============================================================================
// 1. profile-3c: native PQS binned 3C matrices + parallel Profile-Poisson 3C
// ============================================================================

#[derive(Clone, Copy)]
struct SegPlace {
    cid: u32,
    b0: i32,
    nb: i32,
    clen: i64,
    off: i64,
    sb: i64,
    se: i64,
    osign: i8,
    pc: u16,
}

struct ProfileLayout {
    n_chrs: usize,
    chr_n_bins: Vec<usize>,
    chr_tri_off: Vec<usize>,
    total_tri: usize,
    ctg_ranges: Vec<Vec<(usize, usize, i64)>>,
    seg_name_to_id: HashMap<String, u32>,
    seg_places: Vec<Vec<SegPlace>>,
    sorted_all_segs: Vec<String>,
    chr_sorted_segs: Vec<Vec<String>>,
    seg_cid_mask: Vec<u128>,
    seg_cids: Vec<Vec<u32>>,
}

impl ProfileLayout {
    #[inline]
    fn rg_may_match(&self, b1: Option<(&[u8], &[u8])>, b2: Option<(&[u8], &[u8])>) -> bool {
        if self.sorted_all_segs.is_empty() {
            return false;
        }
        if let Some((lo1, hi1)) = b1 {
            if lo1 == hi1 {
                let Ok(s1) = std::str::from_utf8(lo1) else {
                    return true;
                };
                let Some(&sid1) = self.seg_name_to_id.get(s1) else {
                    return false;
                };
                if let Some((lo2, hi2)) = b2 {
                    if !self.seg_cids[sid1 as usize]
                        .iter()
                        .any(|&cid| range_has_any(&self.chr_sorted_segs[cid as usize], lo2, hi2))
                    {
                        return false;
                    }
                }
                return true;
            }
            if !range_has_any(&self.sorted_all_segs, lo1, hi1) {
                return false;
            }
            if let Some((lo2, hi2)) = b2 {
                if !range_has_any(&self.sorted_all_segs, lo2, hi2) {
                    return false;
                }
            }
        } else if let Some((lo2, hi2)) = b2 {
            if !range_has_any(&self.sorted_all_segs, lo2, hi2) {
                return false;
            }
        }
        true
    }

    #[inline]
    fn dict_shares_chr(&self, a1: &[(u32, u32)], a2: &[(u32, u32)]) -> bool {
        if a1.is_empty() || a2.is_empty() {
            return false;
        }
        if self.n_chrs <= 128 {
            let mut m1 = 0u128;
            for &(_, sid) in a1 {
                m1 |= self.seg_cid_mask[sid as usize];
            }
            if m1 == 0 {
                return false;
            }
            let mut m2 = 0u128;
            for &(_, sid) in a2 {
                m2 |= self.seg_cid_mask[sid as usize];
            }
            (m1 & m2) != 0
        } else {
            let mut c1s: hashbrown::HashSet<u32> = hashbrown::HashSet::with_capacity(a1.len() * 2);
            for &(_, sid) in a1 {
                for &cid in &self.seg_cids[sid as usize] {
                    c1s.insert(cid);
                }
            }
            for &(_, sid) in a2 {
                for &cid in &self.seg_cids[sid as usize] {
                    if c1s.contains(&cid) {
                        return true;
                    }
                }
            }
            false
        }
    }
}

fn load_profile_layout(segments_tsv: &Path, contigs_tsv: &Path) -> Result<ProfileLayout> {
    let mut ctg_ranges: Vec<Vec<(usize, usize, i64)>> = Vec::new();
    let mut chr_n_bins: Vec<usize> = Vec::new();
    {
        let reader = BufReader::new(File::open(contigs_tsv)?);
        for line in reader.lines() {
            let line = line?;
            let t = line.trim();
            if t.is_empty() || t.starts_with('#') {
                continue;
            }
            let p: Vec<&str> = t.split('\t').collect();
            if p.len() < 4 {
                continue;
            }
            let cid: usize = p[0].parse()?;
            let b0: usize = p[1].parse()?;
            let b1: usize = p[2].parse()?;
            let clen: i64 = p[3].parse()?;
            if cid >= ctg_ranges.len() {
                ctg_ranges.resize(cid + 1, Vec::new());
                chr_n_bins.resize(cid + 1, 0);
            }
            ctg_ranges[cid].push((b0, b1, clen));
            if b1 > chr_n_bins[cid] {
                chr_n_bins[cid] = b1;
            }
        }
    }
    let n_chrs = ctg_ranges.len();
    let mut chr_tri_off = Vec::with_capacity(n_chrs);
    let mut total_tri = 0usize;
    for &nb in &chr_n_bins {
        chr_tri_off.push(total_tri);
        total_tri += nb * (nb + 1) / 2;
    }

    let mut seg_name_to_id: HashMap<String, u32> = HashMap::new();
    let mut seg_places: Vec<Vec<SegPlace>> = Vec::new();
    {
        let reader = BufReader::new(File::open(segments_tsv)?);
        for line in reader.lines() {
            let line = line?;
            let t = line.trim();
            if t.is_empty() || t.starts_with('#') {
                continue;
            }
            let p: Vec<&str> = t.split('\t').collect();
            if p.len() < 10 {
                continue;
            }
            let cid: u32 = p[1].parse()?;
            if (cid as usize) >= n_chrs {
                continue;
            }
            let seg = p[0];
            let sid = if let Some(&id) = seg_name_to_id.get(seg) {
                id
            } else {
                let id = seg_places.len() as u32;
                seg_name_to_id.insert(seg.to_string(), id);
                seg_places.push(Vec::new());
                id
            };
            let sp = SegPlace {
                cid,
                b0: p[2].parse()?,
                nb: p[3].parse()?,
                clen: p[4].parse()?,
                off: p[5].parse()?,
                sb: p[6].parse()?,
                se: p[7].parse()?,
                osign: p[8].parse()?,
                pc: p[9].parse()?,
            };
            seg_places[sid as usize].push(sp);
        }
    }

    let n_segs = seg_places.len();
    let mut sorted_all_segs: Vec<String> = seg_name_to_id.keys().cloned().collect();
    sorted_all_segs.sort();
    let mut chr_sorted_segs: Vec<Vec<String>> = vec![Vec::new(); n_chrs];
    let mut seg_cid_mask: Vec<u128> = if n_chrs <= 128 {
        vec![0u128; n_segs]
    } else {
        Vec::new()
    };
    let mut seg_cids: Vec<Vec<u32>> = vec![Vec::new(); n_segs];
    for (name, &sid) in &seg_name_to_id {
        let su = sid as usize;
        for sp in &seg_places[su] {
            let cid_u = sp.cid as usize;
            if cid_u >= n_chrs {
                continue;
            }
            seg_cids[su].push(sp.cid);
            if n_chrs <= 128 {
                seg_cid_mask[su] |= 1u128 << sp.cid;
            }
            chr_sorted_segs[cid_u].push(name.clone());
        }
    }
    for cs in &mut chr_sorted_segs {
        cs.sort();
        cs.dedup();
    }
    for sc in &mut seg_cids {
        sc.sort_unstable();
        sc.dedup();
    }

    Ok(ProfileLayout {
        n_chrs,
        chr_n_bins,
        chr_tri_off,
        total_tri,
        ctg_ranges,
        seg_name_to_id,
        seg_places,
        sorted_all_segs,
        chr_sorted_segs,
        seg_cid_mask,
        seg_cids,
    })
}

#[inline]
fn tri_index(n: usize, r: usize, c: usize) -> usize {
    // upper triangle with r <= c
    r * n - (r * (r.saturating_sub(1))) / 2 + (c - r)
}

fn scan_profile_shard(
    shard: &Path,
    layout: &ProfileLayout,
    fit_tri: &mut [f64],
    held_tri: &mut [f64],
) -> Result<()> {
    let footer = ShardFooter::open(shard)?;
    if !footer.schema.contains("chrom1")
        || !footer.schema.contains("pos1")
        || !footer.schema.contains("chrom2")
        || !footer.schema.contains("pos2")
    {
        return Ok(());
    }
    let c1_idx = footer.find_rg_col_idx("chrom1");
    let c2_idx = footer.find_rg_col_idx("chrom2");

    for rg_idx in 0..footer.num_row_groups() {
        if footer.rg_num_rows(rg_idx) == 0 {
            continue;
        }
        let b1 = c1_idx.and_then(|ci| footer.rg_str_bounds(rg_idx, ci));
        let b2 = c2_idx.and_then(|ci| footer.rg_str_bounds(rg_idx, ci));
        if !layout.rg_may_match(b1, b2) {
            continue;
        }
        // Stage 1: read ONLY (chrom1, chrom2) for this single row group (zero rechunking)
        let df1 = footer.read_single_rg(
            shard,
            rg_idx,
            vec!["chrom1".to_string(), "chrom2".to_string()],
        )?;
        let nrows = df1.height();
        if nrows == 0 {
            continue;
        }
        let (c1, any1) = ChromLut::from_column(df1.column("chrom1")?, &layout.seg_name_to_id)?;
        if !any1 {
            continue;
        }
        let (c2, any2) = ChromLut::from_column(df1.column("chrom2")?, &layout.seg_name_to_id)?;
        if !any2 {
            continue;
        }
        let dict_pair = match (c1.active_codes(), c2.active_codes()) {
            (Some(a1), Some(a2)) => {
                if !layout.dict_shares_chr(&a1, &a2) {
                    continue;
                }
                Some((a1, a2))
            }
            _ => None,
        };

        // Stage 2: decompress (pos1, pos2) ONLY for row groups with >=1 shared-chromosome pair
        let df2 = footer.read_single_rg(
            shard,
            rg_idx,
            vec!["pos1".to_string(), "pos2".to_string()],
        )?;
        if df2.height() != nrows {
            continue;
        }
        let p1_raw = df2.column("pos1")?;
        let p1_cast = prepare_pos_col(p1_raw)?;
        let p2_raw = df2.column("pos2")?;
        let p2_cast = prepare_pos_col(p2_raw)?;
        let p1 = PosI64Slice::from_column(p1_cast.as_ref().unwrap_or(p1_raw))?;
        let p2 = PosI64Slice::from_column(p2_cast.as_ref().unwrap_or(p2_raw))?;

        // L1-cache fast path when `chrom1` has a single active single-placement segment
        if let (
            Some((a1, _)),
            ChromLut::CatSlice {
                slice: s1,
                all_same_id,
                ..
            },
            ChromLut::CatSlice {
                slice: s2,
                lut: l2,
                ..
            },
        ) = (&dict_pair, &c1, &c2)
        {
            if a1.len() == 1 {
                let (code1_only, id1) = a1[0];
                let hits1 = &layout.seg_places[id1 as usize];
                if hits1.len() == 1 {
                    let h1 = &hits1[0];
                    let cid1 = h1.cid;
                    let nb = layout.chr_n_bins[cid1 as usize];
                    let tri_off = layout.chr_tri_off[cid1 as usize];
                    let span1 = h1.se - h1.sb;
                    let all_c1_same = *all_same_id == Some(id1);
                    let k2 = l2.len();
                    let mut c2_match = vec![u32::MAX; k2];
                    for code2 in 0..k2 {
                        let id2 = l2[code2];
                        if id2 != u32::MAX
                            && layout.seg_places[id2 as usize]
                                .iter()
                                .any(|h2| h2.cid == cid1)
                        {
                            c2_match[code2] = id2;
                        }
                    }
                    for i in 0..nrows {
                        if !all_c1_same && s1[i] != code1_only {
                            continue;
                        }
                        let code2 = s2[i] as usize;
                        let id2 = if code2 < k2 {
                            c2_match[code2]
                        } else {
                            u32::MAX
                        };
                        if id2 == u32::MAX {
                            continue;
                        }
                        let (Some(pos1), Some(pos2)) = (p1.get(i), p2.get(i)) else {
                            continue;
                        };
                        let rx1 = h1.off
                            + if h1.osign == 1 {
                                (pos1 - h1.sb).clamp(0, span1 - 1)
                            } else {
                                (h1.se - pos1).clamp(0, span1 - 1)
                            };
                        let b1 = (h1.b0
                            + ((rx1 * h1.nb as i64) / h1.clen).clamp(0, h1.nb as i64 - 1) as i32)
                            as usize;
                        let is_fit = ((pos1 + pos2 * 3) & 1) == 0;
                        let hits2 = &layout.seg_places[id2 as usize];
                        for h2 in hits2 {
                            if h2.cid != cid1 {
                                continue;
                            }
                            let span2 = h2.se - h2.sb;
                            let rx2 = h2.off
                                + if h2.osign == 1 {
                                    (pos2 - h2.sb).clamp(0, span2 - 1)
                                } else {
                                    (h2.se - pos2).clamp(0, span2 - 1)
                                };
                            let b2 = (h2.b0
                                + ((rx2 * h2.nb as i64) / h2.clen).clamp(0, h2.nb as i64 - 1) as i32)
                                as usize;
                            let (ba, bb) = if b1 <= b2 { (b1, b2) } else { (b2, b1) };
                            let idx = tri_off + tri_index(nb, ba, bb);
                            let w = 1.0 / (h1.pc.min(h2.pc) as f64);
                            if is_fit {
                                fit_tri[idx] += w;
                            } else {
                                held_tri[idx] += w;
                            }
                        }
                    }
                    continue;
                }
            }
        }

        for i in 0..nrows {
            let id1 = c1.get_id(i);
            if id1 == u32::MAX {
                continue;
            }
            let id2 = c2.get_id(i);
            if id2 == u32::MAX {
                continue;
            }
            let hits1 = &layout.seg_places[id1 as usize];
            let hits2 = &layout.seg_places[id2 as usize];
            if hits1.len() == 1 && hits2.len() == 1 {
                let h1 = &hits1[0];
                let h2 = &hits2[0];
                if h1.cid != h2.cid {
                    continue;
                }
                let (Some(pos1), Some(pos2)) = (p1.get(i), p2.get(i)) else {
                    continue;
                };
                let span1 = h1.se - h1.sb;
                let span2 = h2.se - h2.sb;
                let rx1 = h1.off
                    + if h1.osign == 1 {
                        (pos1 - h1.sb).clamp(0, span1 - 1)
                    } else {
                        (h1.se - pos1).clamp(0, span1 - 1)
                    };
                let rx2 = h2.off
                    + if h2.osign == 1 {
                        (pos2 - h2.sb).clamp(0, span2 - 1)
                    } else {
                        (h2.se - pos2).clamp(0, span2 - 1)
                    };
                let b1 = (h1.b0 + ((rx1 * h1.nb as i64) / h1.clen).clamp(0, h1.nb as i64 - 1) as i32)
                    as usize;
                let b2 = (h2.b0 + ((rx2 * h2.nb as i64) / h2.clen).clamp(0, h2.nb as i64 - 1) as i32)
                    as usize;
                let (ba, bb) = if b1 <= b2 { (b1, b2) } else { (b2, b1) };
                let cid = h1.cid as usize;
                let nb = layout.chr_n_bins[cid];
                let idx = layout.chr_tri_off[cid] + tri_index(nb, ba, bb);
                let w = 1.0 / (h1.pc.min(h2.pc) as f64);
                if ((pos1 + pos2 * 3) & 1) == 0 {
                    fit_tri[idx] += w;
                } else {
                    held_tri[idx] += w;
                }
                continue;
            }
            let (Some(pos1), Some(pos2)) = (p1.get(i), p2.get(i)) else {
                continue;
            };
            let is_fit = ((pos1 + pos2 * 3) & 1) == 0;
            for h1 in hits1 {
                for h2 in hits2 {
                    if h1.cid != h2.cid {
                        continue;
                    }
                    let span1 = h1.se - h1.sb;
                    let span2 = h2.se - h2.sb;
                    let rx1 = h1.off
                        + if h1.osign == 1 {
                            (pos1 - h1.sb).clamp(0, span1 - 1)
                        } else {
                            (h1.se - pos1).clamp(0, span1 - 1)
                        };
                    let rx2 = h2.off
                        + if h2.osign == 1 {
                            (pos2 - h2.sb).clamp(0, span2 - 1)
                        } else {
                            (h2.se - pos2).clamp(0, span2 - 1)
                        };
                    let b1 = (h1.b0
                        + ((rx1 * h1.nb as i64) / h1.clen).clamp(0, h1.nb as i64 - 1) as i32)
                        as usize;
                    let b2 = (h2.b0
                        + ((rx2 * h2.nb as i64) / h2.clen).clamp(0, h2.nb as i64 - 1) as i32)
                        as usize;
                    let (ba, bb) = if b1 <= b2 { (b1, b2) } else { (b2, b1) };
                    let cid = h1.cid as usize;
                    let nb = layout.chr_n_bins[cid];
                    let idx = layout.chr_tri_off[cid] + tri_index(nb, ba, bb);
                    let w = 1.0 / (h1.pc.min(h2.pc) as f64);
                    if is_fit {
                        fit_tri[idx] += w;
                    } else {
                        held_tri[idx] += w;
                    }
                }
            }
        }
    }
    Ok(())
}

/// Single-pass `q0` shard scan partitioning contacts by `mapq >= min_mapq` into `(fit_q1, held_q1)`
/// and `mapq < min_mapq` into `(fit_q0, held_q0)`. Returns `Ok(false)` if the shard lacks a `mapq` column.
fn scan_profile_shard_dual(
    shard: &Path,
    layout: &ProfileLayout,
    min_mapq: u8,
    fit_q1: &mut [f64],
    held_q1: &mut [f64],
    fit_q0: &mut [f64],
    held_q0: &mut [f64],
) -> Result<bool> {
    let footer = ShardFooter::open(shard)?;
    if !footer.schema.contains("chrom1")
        || !footer.schema.contains("pos1")
        || !footer.schema.contains("chrom2")
        || !footer.schema.contains("pos2")
    {
        return Ok(true);
    }
    if !footer.schema.contains("mapq") {
        return Ok(false);
    }
    let c1_idx = footer.find_rg_col_idx("chrom1");
    let c2_idx = footer.find_rg_col_idx("chrom2");

    for rg_idx in 0..footer.num_row_groups() {
        if footer.rg_num_rows(rg_idx) == 0 {
            continue;
        }
        let b1 = c1_idx.and_then(|ci| footer.rg_str_bounds(rg_idx, ci));
        let b2 = c2_idx.and_then(|ci| footer.rg_str_bounds(rg_idx, ci));
        if !layout.rg_may_match(b1, b2) {
            continue;
        }
        // Stage 1: read ONLY (chrom1, chrom2) for this single row group (zero rechunking)
        let df1 = footer.read_single_rg(
            shard,
            rg_idx,
            vec!["chrom1".to_string(), "chrom2".to_string()],
        )?;
        let nrows = df1.height();
        if nrows == 0 {
            continue;
        }
        let (c1, any1) = ChromLut::from_column(df1.column("chrom1")?, &layout.seg_name_to_id)?;
        if !any1 {
            continue;
        }
        let (c2, any2) = ChromLut::from_column(df1.column("chrom2")?, &layout.seg_name_to_id)?;
        if !any2 {
            continue;
        }
        let dict_pair = match (c1.active_codes(), c2.active_codes()) {
            (Some(a1), Some(a2)) => {
                if !layout.dict_shares_chr(&a1, &a2) {
                    continue;
                }
                Some((a1, a2))
            }
            _ => None,
        };

        // Stage 2: decompress (pos1, pos2, mapq) ONLY for surviving row groups
        let df2 = footer.read_single_rg(
            shard,
            rg_idx,
            vec!["pos1".to_string(), "pos2".to_string(), "mapq".to_string()],
        )?;
        if df2.height() != nrows {
            continue;
        }
        let p1_raw = df2.column("pos1")?;
        let p1_cast = prepare_pos_col(p1_raw)?;
        let p2_raw = df2.column("pos2")?;
        let p2_cast = prepare_pos_col(p2_raw)?;
        let p1 = PosI64Slice::from_column(p1_cast.as_ref().unwrap_or(p1_raw))?;
        let p2 = PosI64Slice::from_column(p2_cast.as_ref().unwrap_or(p2_raw))?;
        let mq_raw = df2.column("mapq")?;
        let mq_cast = if !matches!(mq_raw.dtype(), DataType::UInt8) {
            Some(mq_raw.cast(&DataType::UInt8)?)
        } else {
            None
        };
        let mq_col = U8Col::from_column(mq_cast.as_ref().unwrap_or(mq_raw))?;

        if let (
            Some((a1, _)),
            ChromLut::CatSlice {
                slice: s1,
                all_same_id,
                ..
            },
            ChromLut::CatSlice {
                slice: s2,
                lut: l2,
                ..
            },
        ) = (&dict_pair, &c1, &c2)
        {
            if a1.len() == 1 {
                let (code1_only, id1) = a1[0];
                let hits1 = &layout.seg_places[id1 as usize];
                if hits1.len() == 1 {
                    let h1 = &hits1[0];
                    let cid1 = h1.cid;
                    let nb = layout.chr_n_bins[cid1 as usize];
                    let tri_off = layout.chr_tri_off[cid1 as usize];
                    let span1 = h1.se - h1.sb;
                    let all_c1_same = *all_same_id == Some(id1);
                    let k2 = l2.len();
                    let mut c2_match = vec![u32::MAX; k2];
                    for code2 in 0..k2 {
                        let id2 = l2[code2];
                        if id2 != u32::MAX
                            && layout.seg_places[id2 as usize]
                                .iter()
                                .any(|h2| h2.cid == cid1)
                        {
                            c2_match[code2] = id2;
                        }
                    }
                    for i in 0..nrows {
                        if !all_c1_same && s1[i] != code1_only {
                            continue;
                        }
                        let code2 = s2[i] as usize;
                        let id2 = if code2 < k2 {
                            c2_match[code2]
                        } else {
                            u32::MAX
                        };
                        if id2 == u32::MAX {
                            continue;
                        }
                        let (Some(pos1), Some(pos2)) = (p1.get(i), p2.get(i)) else {
                            continue;
                        };
                        let is_q1 = mq_col.get(i) >= min_mapq;
                        let rx1 = h1.off
                            + if h1.osign == 1 {
                                (pos1 - h1.sb).clamp(0, span1 - 1)
                            } else {
                                (h1.se - pos1).clamp(0, span1 - 1)
                            };
                        let b1 = (h1.b0
                            + ((rx1 * h1.nb as i64) / h1.clen).clamp(0, h1.nb as i64 - 1) as i32)
                            as usize;
                        let is_fit = ((pos1 + pos2 * 3) & 1) == 0;
                        let hits2 = &layout.seg_places[id2 as usize];
                        for h2 in hits2 {
                            if h2.cid != cid1 {
                                continue;
                            }
                            let span2 = h2.se - h2.sb;
                            let rx2 = h2.off
                                + if h2.osign == 1 {
                                    (pos2 - h2.sb).clamp(0, span2 - 1)
                                } else {
                                    (h2.se - pos2).clamp(0, span2 - 1)
                                };
                            let b2 = (h2.b0
                                + ((rx2 * h2.nb as i64) / h2.clen).clamp(0, h2.nb as i64 - 1) as i32)
                                as usize;
                            let (ba, bb) = if b1 <= b2 { (b1, b2) } else { (b2, b1) };
                            let idx = tri_off + tri_index(nb, ba, bb);
                            let w = 1.0 / (h1.pc.min(h2.pc) as f64);
                            if is_q1 {
                                if is_fit {
                                    fit_q1[idx] += w;
                                } else {
                                    held_q1[idx] += w;
                                }
                            } else if is_fit {
                                fit_q0[idx] += w;
                            } else {
                                held_q0[idx] += w;
                            }
                        }
                    }
                    continue;
                }
            }
        }

        for i in 0..nrows {
            let id1 = c1.get_id(i);
            if id1 == u32::MAX {
                continue;
            }
            let id2 = c2.get_id(i);
            if id2 == u32::MAX {
                continue;
            }
            let is_q1 = mq_col.get(i) >= min_mapq;
            let hits1 = &layout.seg_places[id1 as usize];
            let hits2 = &layout.seg_places[id2 as usize];
            if hits1.len() == 1 && hits2.len() == 1 {
                let h1 = &hits1[0];
                let h2 = &hits2[0];
                if h1.cid != h2.cid {
                    continue;
                }
                let (Some(pos1), Some(pos2)) = (p1.get(i), p2.get(i)) else {
                    continue;
                };
                let span1 = h1.se - h1.sb;
                let span2 = h2.se - h2.sb;
                let rx1 = h1.off
                    + if h1.osign == 1 {
                        (pos1 - h1.sb).clamp(0, span1 - 1)
                    } else {
                        (h1.se - pos1).clamp(0, span1 - 1)
                    };
                let rx2 = h2.off
                    + if h2.osign == 1 {
                        (pos2 - h2.sb).clamp(0, span2 - 1)
                    } else {
                        (h2.se - pos2).clamp(0, span2 - 1)
                    };
                let b1 = (h1.b0 + ((rx1 * h1.nb as i64) / h1.clen).clamp(0, h1.nb as i64 - 1) as i32)
                    as usize;
                let b2 = (h2.b0 + ((rx2 * h2.nb as i64) / h2.clen).clamp(0, h2.nb as i64 - 1) as i32)
                    as usize;
                let (ba, bb) = if b1 <= b2 { (b1, b2) } else { (b2, b1) };
                let cid = h1.cid as usize;
                let nb = layout.chr_n_bins[cid];
                let idx = layout.chr_tri_off[cid] + tri_index(nb, ba, bb);
                let w = 1.0 / (h1.pc.min(h2.pc) as f64);
                let is_fit = ((pos1 + pos2 * 3) & 1) == 0;
                if is_q1 {
                    if is_fit {
                        fit_q1[idx] += w;
                    } else {
                        held_q1[idx] += w;
                    }
                } else if is_fit {
                    fit_q0[idx] += w;
                } else {
                    held_q0[idx] += w;
                }
                continue;
            }
            let (Some(pos1), Some(pos2)) = (p1.get(i), p2.get(i)) else {
                continue;
            };
            let is_fit = ((pos1 + pos2 * 3) & 1) == 0;
            for h1 in hits1 {
                for h2 in hits2 {
                    if h1.cid != h2.cid {
                        continue;
                    }
                    let span1 = h1.se - h1.sb;
                    let span2 = h2.se - h2.sb;
                    let rx1 = h1.off
                        + if h1.osign == 1 {
                            (pos1 - h1.sb).clamp(0, span1 - 1)
                        } else {
                            (h1.se - pos1).clamp(0, span1 - 1)
                        };
                    let rx2 = h2.off
                        + if h2.osign == 1 {
                            (pos2 - h2.sb).clamp(0, span2 - 1)
                        } else {
                            (h2.se - pos2).clamp(0, span2 - 1)
                        };
                    let b1 = (h1.b0
                        + ((rx1 * h1.nb as i64) / h1.clen).clamp(0, h1.nb as i64 - 1) as i32)
                        as usize;
                    let b2 = (h2.b0
                        + ((rx2 * h2.nb as i64) / h2.clen).clamp(0, h2.nb as i64 - 1) as i32)
                        as usize;
                    let (ba, bb) = if b1 <= b2 { (b1, b2) } else { (b2, b1) };
                    let cid = h1.cid as usize;
                    let nb = layout.chr_n_bins[cid];
                    let idx = layout.chr_tri_off[cid] + tri_index(nb, ba, bb);
                    let w = 1.0 / (h1.pc.min(h2.pc) as f64);
                    if is_q1 {
                        if is_fit {
                            fit_q1[idx] += w;
                        } else {
                            held_q1[idx] += w;
                        }
                    } else if is_fit {
                        fit_q0[idx] += w;
                    } else {
                        held_q0[idx] += w;
                    }
                }
            }
        }
    }
    Ok(true)
}

#[inline]
fn record_profile_pair(
    layout: &ProfileLayout,
    id1: u32,
    pos1: i64,
    id2: u32,
    pos2: i64,
    is_fit: bool,
    fit_tri: &mut [f64],
    held_tri: &mut [f64],
) {
    let hits1 = &layout.seg_places[id1 as usize];
    let hits2 = &layout.seg_places[id2 as usize];
    if hits1.len() == 1 && hits2.len() == 1 {
        let h1 = &hits1[0];
        let h2 = &hits2[0];
        if h1.cid != h2.cid {
            return;
        }
        let span1 = h1.se - h1.sb;
        let span2 = h2.se - h2.sb;
        let rx1 = h1.off
            + if h1.osign == 1 {
                (pos1 - h1.sb).clamp(0, span1 - 1)
            } else {
                (h1.se - pos1).clamp(0, span1 - 1)
            };
        let rx2 = h2.off
            + if h2.osign == 1 {
                (pos2 - h2.sb).clamp(0, span2 - 1)
            } else {
                (h2.se - pos2).clamp(0, span2 - 1)
            };
        let b1 =
            (h1.b0 + ((rx1 * h1.nb as i64) / h1.clen).clamp(0, h1.nb as i64 - 1) as i32) as usize;
        let b2 =
            (h2.b0 + ((rx2 * h2.nb as i64) / h2.clen).clamp(0, h2.nb as i64 - 1) as i32) as usize;
        let (ba, bb) = if b1 <= b2 { (b1, b2) } else { (b2, b1) };
        let cid = h1.cid as usize;
        let nb = layout.chr_n_bins[cid];
        let idx = layout.chr_tri_off[cid] + tri_index(nb, ba, bb);
        let w = 1.0 / (h1.pc.min(h2.pc) as f64);
        if is_fit {
            fit_tri[idx] += w;
        } else {
            held_tri[idx] += w;
        }
        return;
    }
    for h1 in hits1 {
        for h2 in hits2 {
            if h1.cid != h2.cid {
                continue;
            }
            let span1 = h1.se - h1.sb;
            let span2 = h2.se - h2.sb;
            let rx1 = h1.off
                + if h1.osign == 1 {
                    (pos1 - h1.sb).clamp(0, span1 - 1)
                } else {
                    (h1.se - pos1).clamp(0, span1 - 1)
                };
            let rx2 = h2.off
                + if h2.osign == 1 {
                    (pos2 - h2.sb).clamp(0, span2 - 1)
                } else {
                    (h2.se - pos2).clamp(0, span2 - 1)
                };
            let b1 = (h1.b0
                + ((rx1 * h1.nb as i64) / h1.clen).clamp(0, h1.nb as i64 - 1) as i32)
                as usize;
            let b2 = (h2.b0
                + ((rx2 * h2.nb as i64) / h2.clen).clamp(0, h2.nb as i64 - 1) as i32)
                as usize;
            let (ba, bb) = if b1 <= b2 { (b1, b2) } else { (b2, b1) };
            let cid = h1.cid as usize;
            let nb = layout.chr_n_bins[cid];
            let idx = layout.chr_tri_off[cid] + tri_index(nb, ba, bb);
            let w = 1.0 / (h1.pc.min(h2.pc) as f64);
            if is_fit {
                fit_tri[idx] += w;
            } else {
                held_tri[idx] += w;
            }
        }
    }
}

#[inline]
fn flush_profile_concat_hits(
    layout: &ProfileLayout,
    is_fit: bool,
    hits: &mut Vec<(u32, i64)>,
    fit_tri: &mut [f64],
    held_tri: &mut [f64],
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
            record_profile_pair(layout, id1, pos1, id2, pos2, is_fit, fit_tri, held_tri);
        }
    }
    hits.clear();
}

fn scan_profile_concat_shard(
    shard: &Path,
    layout: &ProfileLayout,
    min_mapq: u8,
    fit_tri: &mut [f64],
    held_tri: &mut [f64],
) -> Result<()> {
    if layout.sorted_all_segs.is_empty() {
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

    let mut u64_grouper = ConcatU64Grouper::<(u32, i64)>::new(rg_bounds);
    let mut str_by_read: HashMap<String, Vec<(u32, i64)>> = HashMap::new();

    for rg_idx in 0..footer.num_row_groups() {
        if footer.rg_num_rows(rg_idx) == 0 {
            continue;
        }
        if let Some((lo, hi)) = chrom_col_idx.and_then(|c| footer.rg_str_bounds(rg_idx, c)) {
            if !range_has_any(&layout.sorted_all_segs, lo, hi) {
                continue;
            }
        }

        let df_c = footer.read_single_rg(shard, rg_idx, vec!["chrom".to_string()])?;
        let nrows = df_c.height();
        if nrows == 0 {
            continue;
        }
        let (chrom, any_c) = ChromLut::from_column(df_c.column("chrom")?, &layout.seg_name_to_id)?;
        if !any_c {
            continue;
        }

        let df = footer.read_single_rg(shard, rg_idx, stage2_cols.clone())?;
        if df.height() != nrows {
            continue;
        }
        let st_raw = df.column("start")?;
        let st_cast = prepare_pos_col(st_raw)?;
        let en_raw = df.column("end")?;
        let en_cast = prepare_pos_col(en_raw)?;
        let st = PosI64Slice::from_column(st_cast.as_ref().unwrap_or(st_raw))?;
        let en = PosI64Slice::from_column(en_cast.as_ref().unwrap_or(en_raw))?;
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
            Some(U8Col::from_column(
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
                        if m.get(i) < min_mapq {
                            continue;
                        }
                    }
                    let id = chrom.get_id(i);
                    if id == u32::MAX {
                        continue;
                    }
                    let (Some(rv), Some(s), Some(e)) = (
                        ridx_sl.map(|sl| sl[i]).or_else(|| ridx.get(i)),
                        st.get(i),
                        en.get(i),
                    ) else {
                        continue;
                    };
                    let mid = s + (e - s).max(0) / 2;
                    u64_grouper.push_stream(rv, (id, mid), |crid, hits| {
                        if hits.len() >= 2 {
                            flush_profile_concat_hits(
                                layout,
                                hash_is_fit_u64(crid),
                                hits,
                                fit_tri,
                                held_tri,
                            );
                        }
                    });
                }
            } else {
                u64_grouper.prepare_non_streaming_rg(rg_idx, |crid, hits| {
                    if hits.len() >= 2 {
                        flush_profile_concat_hits(
                            layout,
                            hash_is_fit_u64(crid),
                            hits,
                            fit_tri,
                            held_tri,
                        );
                    }
                });
                for i in 0..nrows {
                    if let Some(ref m) = mq {
                        if m.get(i) < min_mapq {
                            continue;
                        }
                    }
                    let id = chrom.get_id(i);
                    if id == u32::MAX {
                        continue;
                    }
                    let (Some(rv), Some(s), Some(e)) = (
                        ridx_sl.map(|sl| sl[i]).or_else(|| ridx.get(i)),
                        st.get(i),
                        en.get(i),
                    ) else {
                        continue;
                    };
                    u64_grouper.push_non_streaming(rv, (id, s + (e - s).max(0) / 2));
                }
                u64_grouper.finish_non_streaming_rg(rg_idx, |crid, hits| {
                    if hits.len() >= 2 {
                        flush_profile_concat_hits(
                            layout,
                            hash_is_fit_u64(crid),
                            hits,
                            fit_tri,
                            held_tri,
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
                    if m.get(i) < min_mapq {
                        continue;
                    }
                }
                let id = chrom.get_id(i);
                if id == u32::MAX {
                    continue;
                }
                let (Some(rs), Some(s), Some(e)) = (ridx.get(i), st.get(i), en.get(i)) else {
                    continue;
                };
                str_by_read
                    .entry(rs.to_string())
                    .or_default()
                    .push((id, s + (e - s).max(0) / 2));
            }
        }
    }

    if ridx_is_u64 {
        u64_grouper.finish(|crid, hits| {
            if hits.len() >= 2 {
                flush_profile_concat_hits(layout, hash_is_fit_u64(crid), hits, fit_tri, held_tri);
            }
        });
    } else {
        for (rs, mut hits) in str_by_read {
            flush_profile_concat_hits(layout, hash_is_fit_str(&rs), &mut hits, fit_tri, held_tri);
        }
    }
    Ok(())
}

#[inline]
fn flush_profile_concat_hits_dual(
    layout: &ProfileLayout,
    is_fit: bool,
    hits: &mut Vec<(u32, i64, bool)>,
    fit_q1: &mut [f64],
    held_q1: &mut [f64],
    fit_q0_only: &mut [f64],
    held_q0_only: &mut [f64],
) {
    let m = hits.len();
    if m < 2 {
        hits.clear();
        return;
    }
    if m <= 50 {
        for i in 0..m {
            let (id1, pos1, q1_1) = hits[i];
            for j in (i + 1)..m {
                let (id2, pos2, q1_2) = hits[j];
                if q1_1 && q1_2 {
                    record_profile_pair(layout, id1, pos1, id2, pos2, is_fit, fit_q1, held_q1);
                } else {
                    record_profile_pair(
                        layout,
                        id1,
                        pos1,
                        id2,
                        pos2,
                        is_fit,
                        fit_q0_only,
                        held_q0_only,
                    );
                }
            }
        }
    } else {
        // Guard against O(m^2) q0 repeat explosion while preserving 100% parity with q1-only scans.
        let mut q1_only: Vec<(u32, i64)> = Vec::new();
        for &(id, pos, is_q1) in hits.iter() {
            if is_q1 {
                q1_only.push((id, pos));
                if q1_only.len() > 50 {
                    break;
                }
            }
        }
        if q1_only.len() >= 2 && q1_only.len() <= 50 {
            flush_profile_concat_hits(layout, is_fit, &mut q1_only, fit_q1, held_q1);
        }
    }
    hits.clear();
}

/// Dual-channel single-pass scan of a `concat.pqs/q0` shard: partitions concatemer pairs into
/// `(fit_q1, held_q1)` (both hits `mapq >= min_mapq`) and `(fit_q0_only, held_q0_only)`
/// (at least one hit `< min_mapq`). Returns `Ok(false)` if no MAPQ column exists.
#[allow(clippy::too_many_arguments)]
fn scan_profile_concat_shard_dual(
    shard: &Path,
    layout: &ProfileLayout,
    min_mapq: u8,
    fit_q1: &mut [f64],
    held_q1: &mut [f64],
    fit_q0_only: &mut [f64],
    held_q0_only: &mut [f64],
) -> Result<bool> {
    let footer = ShardFooter::open(shard)?;
    if !footer.schema.contains("read_idx")
        || !footer.schema.contains("chrom")
        || !footer.schema.contains("start")
        || !footer.schema.contains("end")
    {
        return Ok(true);
    }
    let mq_col = if footer.schema.contains("mapping_quality") {
        Some("mapping_quality")
    } else if footer.schema.contains("mapq") {
        Some("mapq")
    } else {
        None
    };
    let Some(mq_name) = mq_col else {
        return Ok(false);
    };
    if layout.sorted_all_segs.is_empty() {
        return Ok(true);
    }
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

    let stage2_cols = vec![
        "read_idx".to_string(),
        "start".to_string(),
        "end".to_string(),
        mq_name.to_string(),
    ];

    let mut u64_grouper = ConcatU64Grouper::<(u32, i64, bool)>::new(rg_bounds);
    let mut str_by_read: HashMap<String, Vec<(u32, i64, bool)>> = HashMap::new();

    for rg_idx in 0..footer.num_row_groups() {
        if footer.rg_num_rows(rg_idx) == 0 {
            continue;
        }
        if let Some((lo, hi)) = chrom_col_idx.and_then(|c| footer.rg_str_bounds(rg_idx, c)) {
            if !range_has_any(&layout.sorted_all_segs, lo, hi) {
                continue;
            }
        }

        let df_c = footer.read_single_rg(shard, rg_idx, vec!["chrom".to_string()])?;
        let nrows = df_c.height();
        if nrows == 0 {
            continue;
        }
        let (chrom, any_c) = ChromLut::from_column(df_c.column("chrom")?, &layout.seg_name_to_id)?;
        if !any_c {
            continue;
        }

        let df = footer.read_single_rg(shard, rg_idx, stage2_cols.clone())?;
        if df.height() != nrows {
            continue;
        }
        let st_raw = df.column("start")?;
        let st_cast = prepare_pos_col(st_raw)?;
        let en_raw = df.column("end")?;
        let en_cast = prepare_pos_col(en_raw)?;
        let st = PosI64Slice::from_column(st_cast.as_ref().unwrap_or(st_raw))?;
        let en = PosI64Slice::from_column(en_cast.as_ref().unwrap_or(en_raw))?;
        let mc = df.column(mq_name)?;
        let mq_cast = if !matches!(mc.dtype(), DataType::UInt8) {
            Some(mc.cast(&DataType::UInt8)?)
        } else {
            None
        };
        let mq = U8Col::from_column(mq_cast.as_ref().unwrap_or(mc))?;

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
                    let id = chrom.get_id(i);
                    if id == u32::MAX {
                        continue;
                    }
                    let (Some(rv), Some(s), Some(e)) = (
                        ridx_sl.map(|sl| sl[i]).or_else(|| ridx.get(i)),
                        st.get(i),
                        en.get(i),
                    ) else {
                        continue;
                    };
                    let mid = s + (e - s).max(0) / 2;
                    let is_q1 = mq.get(i) >= min_mapq;
                    u64_grouper.push_stream(rv, (id, mid, is_q1), |crid, hits| {
                        if hits.len() >= 2 {
                            flush_profile_concat_hits_dual(
                                layout,
                                hash_is_fit_u64(crid),
                                hits,
                                fit_q1,
                                held_q1,
                                fit_q0_only,
                                held_q0_only,
                            );
                        }
                    });
                }
            } else {
                u64_grouper.prepare_non_streaming_rg(rg_idx, |crid, hits| {
                    if hits.len() >= 2 {
                        flush_profile_concat_hits_dual(
                            layout,
                            hash_is_fit_u64(crid),
                            hits,
                            fit_q1,
                            held_q1,
                            fit_q0_only,
                            held_q0_only,
                        );
                    }
                });
                for i in 0..nrows {
                    let id = chrom.get_id(i);
                    if id == u32::MAX {
                        continue;
                    }
                    let (Some(rv), Some(s), Some(e)) = (
                        ridx_sl.map(|sl| sl[i]).or_else(|| ridx.get(i)),
                        st.get(i),
                        en.get(i),
                    ) else {
                        continue;
                    };
                    u64_grouper.push_non_streaming(
                        rv,
                        (id, s + (e - s).max(0) / 2, mq.get(i) >= min_mapq),
                    );
                }
                u64_grouper.finish_non_streaming_rg(rg_idx, |crid, hits| {
                    if hits.len() >= 2 {
                        flush_profile_concat_hits_dual(
                            layout,
                            hash_is_fit_u64(crid),
                            hits,
                            fit_q1,
                            held_q1,
                            fit_q0_only,
                            held_q0_only,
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
                let id = chrom.get_id(i);
                if id == u32::MAX {
                    continue;
                }
                let (Some(rs), Some(s), Some(e)) = (ridx.get(i), st.get(i), en.get(i)) else {
                    continue;
                };
                str_by_read.entry(rs.to_string()).or_default().push((
                    id,
                    s + (e - s).max(0) / 2,
                    mq.get(i) >= min_mapq,
                ));
            }
        }
    }

    if ridx_is_u64 {
        u64_grouper.finish(|crid, hits| {
            if hits.len() >= 2 {
                flush_profile_concat_hits_dual(
                    layout,
                    hash_is_fit_u64(crid),
                    hits,
                    fit_q1,
                    held_q1,
                    fit_q0_only,
                    held_q0_only,
                );
            }
        });
    } else {
        for (rs, mut hits) in str_by_read {
            flush_profile_concat_hits_dual(
                layout,
                hash_is_fit_str(&rs),
                &mut hits,
                fit_q1,
                held_q1,
                fit_q0_only,
                held_q0_only,
            );
        }
    }
    Ok(true)
}

struct ProfileParams {
    alpha: f64,
    d0: f64,
    rot_min_gain: f64,
    rot_min_ll_per_read: f64,
    rot_min_pairs: f64,
    min_rot_chr_bp: f64,
    min_rot_arm_bp: f64,
    opt_min_gain: f64,
    opt_min_ll_per_read: f64,
    opt_min_cons: f64,
    opt_min_pairs: f64,
    max_span_contigs: usize,
    max_span_frac: f64,
    max_2opt_iters: usize,
}

impl Default for ProfileParams {
    fn default() -> Self {
        Self {
            alpha: 1.0,
            d0: 100_000.0,
            rot_min_gain: 200.0,
            rot_min_ll_per_read: 0.02,
            rot_min_pairs: 100.0,
            min_rot_chr_bp: 5_000_000.0,
            min_rot_arm_bp: 2_000_000.0,
            opt_min_gain: 15.0,
            opt_min_ll_per_read: 0.004,
            opt_min_cons: 0.035,
            opt_min_pairs: 20.0,
            max_span_contigs: 40,
            max_span_frac: 0.55,
            max_2opt_iters: 60,
        }
    }
}

#[inline(always)]
fn fast_ln_f64(x: f64) -> f64 {
    // Range-reduce x * SQRT_2 = 2^e * my (my in [1, 2)) => x = 2^e * m with m in [1/sqrt(2), sqrt(2)).
    // t = (m - 1) / (m + 1) satisfies |t| <= 0.171573, so 2*t*(1 + t^2/3 + t^4/5 + t^6/7)
    // has max |err| < 3e-8 across (0, +inf) with zero branches and no libm call.
    let y = x * std::f64::consts::SQRT_2;
    let bits = y.to_bits();
    let e = ((bits >> 52) as i64) - 1023;
    let my = f64::from_bits((bits & 0x000f_ffff_ffff_ffff) | 0x3ff0_0000_0000_0000);
    let m = my * std::f64::consts::FRAC_1_SQRT_2;
    let t = (m - 1.0) / (m + 1.0);
    let t2 = t * t;
    let poly = t * (2.0
        + t2 * (0.666_666_666_666_666_6 + t2 * (0.4 + t2 * 0.285_714_285_714_285_7)));
    (e as f64) * std::f64::consts::LN_2 + poly
}

#[inline(always)]
fn fast_ln_f32(x: f32) -> f32 {
    // Same branchless range reduction in f32 (max |err| < 1.4e-6, ~10,000x finer than 512-entry LUT).
    let y = x * std::f32::consts::SQRT_2;
    let bits = y.to_bits();
    let e = ((bits >> 23) as i32) - 127;
    let my = f32::from_bits((bits & 0x007f_ffff) | 0x3f80_0000);
    let m = my * std::f32::consts::FRAC_1_SQRT_2;
    let t = (m - 1.0) / (m + 1.0);
    let t2 = t * t;
    let poly = t * (2.0 + t2 * (0.666_666_7 + t2 * 0.4));
    (e as f32) * std::f32::consts::LN_2 + poly
}

/// Chromosome-specific empirical monotone non-increasing contact decay curve f(d) fitted via
/// weighted Pool Adjacent Violators Algorithm (PAVA) on log-spaced distance shells, baked into
/// a cache-resident 512-entry lookup table over u = ln(d + d0).
struct EmpiricalDecay {
    use_lut: bool,
    alpha: f64,
    u_lo: f64,
    inv_step: f64,
    lut_logf: [f64; 512],
    lut_logf_diff: [f64; 512],
    lut_f: [f64; 512],
    lut_f_diff: [f64; 512],
}

impl EmpiricalDecay {
    fn power_law(alpha: f64) -> Self {
        Self {
            use_lut: false,
            alpha,
            u_lo: 0.0,
            inv_step: 0.0,
            lut_logf: [0.0; 512],
            lut_logf_diff: [0.0; 512],
            lut_f: [1.0; 512],
            lut_f_diff: [0.0; 512],
        }
    }

    fn fit(
        m_mat: &[f64],
        v: &[f64],
        x: &[f64],
        n_b: usize,
        tot_len: f64,
        d0: f64,
        alpha_fb: f64,
    ) -> Self {
        let mut u_min = f64::INFINITY;
        let mut u_max = f64::NEG_INFINITY;
        let mut n_valid = 0usize;
        let mut sum_obs = 0.0f64;

        for i in 0..n_b {
            let vi = v[i];
            if vi <= 0.0 {
                continue;
            }
            let xi = x[i];
            let row = i * n_b;
            for j in (i + 1)..n_b {
                if v[j] <= 0.0 {
                    continue;
                }
                let u = ((x[j] - xi).abs() + d0).ln();
                if u < u_min {
                    u_min = u;
                }
                if u > u_max {
                    u_max = u;
                }
                sum_obs += m_mat[row + j];
                n_valid += 1;
            }
        }

        if n_b < 20 || n_valid < 4 || sum_obs < 10.0 || (u_max - u_min) < 1e-6 {
            return Self::power_law(alpha_fb);
        }

        let k_shells = (n_valid / 4).clamp(8, 48);
        let mut obs = vec![0.0f64; k_shells];
        let mut exp = vec![0.0f64; k_shells];
        let mut u_sum = vec![0.0f64; k_shells];
        let inv_span = (k_shells - 1) as f64 / (u_max - u_min);

        for i in 0..n_b {
            let vi = v[i];
            if vi <= 0.0 {
                continue;
            }
            let xi = x[i];
            let row = i * n_b;
            for j in (i + 1)..n_b {
                let vj = v[j];
                if vj <= 0.0 {
                    continue;
                }
                let ev = vi * vj;
                let u = ((x[j] - xi).abs() + d0).ln();
                let k = (((u - u_min) * inv_span).round() as isize).clamp(0, (k_shells - 1) as isize)
                    as usize;
                obs[k] += m_mat[row + j];
                exp[k] += ev;
                u_sum[k] += ev * u;
            }
        }

        // Weighted PAVA enforcing monotone non-increasing rate = obs / exp
        let mut blocks: Vec<(f64, f64, f64)> = Vec::with_capacity(k_shells);
        for k in 0..k_shells {
            if exp[k] <= 0.0 {
                continue;
            }
            blocks.push((obs[k], exp[k], u_sum[k]));
            while blocks.len() >= 2 {
                let n = blocks.len();
                let r_top = blocks[n - 1].0 / blocks[n - 1].1;
                let r_prev = blocks[n - 2].0 / blocks[n - 2].1;
                if r_top > r_prev {
                    let top = blocks.pop().unwrap();
                    let prev = blocks.last_mut().unwrap();
                    prev.0 += top.0;
                    prev.1 += top.1;
                    prev.2 += top.2;
                } else {
                    break;
                }
            }
        }

        if blocks.is_empty() || blocks[0].0 <= 0.0 {
            return Self::power_law(alpha_fb);
        }
        let n_blk = blocks.len();
        if n_blk == 1 {
            // Flat contact profile: constant f(d) = 1.0 yields dl = 0 so noise never triggers moves.
            return Self {
                use_lut: true,
                alpha: alpha_fb,
                u_lo: d0.ln(),
                inv_step: 1.0,
                lut_logf: [0.0; 512],
                lut_logf_diff: [0.0; 512],
                lut_f: [1.0; 512],
                lut_f_diff: [0.0; 512],
            };
        }

        let ku: Vec<f64> = blocks.iter().map(|b| b.2 / b.1).collect();
        let kr: Vec<f64> = blocks.iter().map(|b| b.0 / b.1).collect();
        let min_pos = kr
            .iter()
            .copied()
            .filter(|&r| r > 0.0)
            .fold(f64::INFINITY, f64::min);
        let floor = (min_pos * 0.5).max(kr[0] * 1e-6);
        let ky: Vec<f64> = kr.iter().map(|&r| r.max(floor).ln()).collect();

        let s_lo = ((ky[1] - ky[0]) / (ku[1] - ku[0]).max(1e-9)).clamp(-1.5, -0.1);
        let s_hi = ((ky[n_blk - 1] - ky[n_blk - 2]) / (ku[n_blk - 1] - ku[n_blk - 2]).max(1e-9))
            .clamp(-1.5, 0.0);

        let eval_knot = |u: f64| -> f64 {
            if u <= ku[0] {
                ky[0] + s_lo * (u - ku[0])
            } else if u >= ku[n_blk - 1] {
                ky[n_blk - 1] + s_hi * (u - ku[n_blk - 1])
            } else {
                let mut lo = 0usize;
                let mut hi = n_blk - 1;
                while lo + 1 < hi {
                    let mid = (lo + hi) / 2;
                    if ku[mid] <= u {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                let span = (ku[hi] - ku[lo]).max(1e-12);
                let frac = (u - ku[lo]) / span;
                ky[lo] + frac * (ky[hi] - ky[lo])
            }
        };

        let u_lo = d0.ln();
        let u_hi = (tot_len.max(1.0) + d0).ln() + 0.5;
        let step = (u_hi - u_lo) / 511.0;
        let inv_step = 1.0 / step;
        let mut lut_logf = [0.0f64; 512];
        let mut lut_logf_diff = [0.0f64; 512];
        let mut lut_f = [1.0f64; 512];
        let mut lut_f_diff = [0.0f64; 512];
        for t in 0..512 {
            let u = u_lo + (t as f64) * step;
            let lf = eval_knot(u);
            lut_logf[t] = lf;
            lut_f[t] = lf.exp();
        }
        for t in 0..511 {
            lut_logf_diff[t] = lut_logf[t + 1] - lut_logf[t];
            lut_f_diff[t] = lut_f[t + 1] - lut_f[t];
        }

        Self {
            use_lut: true,
            alpha: alpha_fb,
            u_lo,
            inv_step,
            lut_logf,
            lut_logf_diff,
            lut_f,
            lut_f_diff,
        }
    }

    #[inline(always)]
    fn eval(&self, dn: f64) -> (f64, f64) {
        self.eval_from_log(dn, dn.ln())
    }

    #[inline(always)]
    fn eval_from_log(&self, dn: f64, u: f64) -> (f64, f64) {
        if !self.use_lut {
            let lf = -self.alpha * u;
            let fv = if (self.alpha - 1.0).abs() < 1e-12 {
                1.0 / dn
            } else {
                dn.powf(-self.alpha)
            };
            return (lf, fv);
        }
        let pos = ((u - self.u_lo) * self.inv_step).clamp(0.0, 510.999_999);
        let idx = pos as usize;
        let frac = pos - (idx as f64);
        let lf = self.lut_logf[idx] + frac * self.lut_logf_diff[idx];
        let fv = self.lut_f[idx] + frac * self.lut_f_diff[idx];
        (lf, fv)
    }

    #[inline(always)]
    fn eval_log_from_u(&self, u: f64) -> f64 {
        if !self.use_lut {
            return -self.alpha * u;
        }
        let pos = ((u - self.u_lo) * self.inv_step).clamp(0.0, 510.999_999);
        let idx = pos as usize;
        let frac = pos - (idx as f64);
        self.lut_logf[idx] + frac * self.lut_logf_diff[idx]
    }
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn accum_dense_lut_side(
    is_left: bool,
    xr_plus_d0: f32,
    d0_minus_xr: f32,
    u_lo_f32: f32,
    inv_step_f32: f32,
    vif: f64,
    vih: f64,
    ax_f32: &[f32],
    avf: &[f64],
    avh: &[f64],
    lut_f: &[f64; 512],
    lut_f_diff: &[f64; 512],
    lut_h: &[f64; 512],
    lut_h_diff: &[f64; 512],
    ef_n2: &mut [f64],
    eh_n2: &mut [f64],
) -> (f64, f64) {
    let n = ax_f32.len();
    let mut s_efn = 0.0f64;
    let mut s_ehn = 0.0f64;
    let mut idxs = [0u16; 64];
    let mut fracs = [0.0f32; 64];
    let mut base = 0usize;
    while base < n {
        let len = (n - base).min(64);
        let ax_c = &ax_f32[base..base + len];
        if is_left {
            for k in 0..len {
                let dn = xr_plus_d0 - ax_c[k];
                let pos = ((fast_ln_f32(dn) - u_lo_f32) * inv_step_f32).clamp(0.0, 510.999_94);
                let idx = pos as u16;
                idxs[k] = idx;
                fracs[k] = pos - (idx as f32);
            }
        } else {
            for k in 0..len {
                let dn = ax_c[k] + d0_minus_xr;
                let pos = ((fast_ln_f32(dn) - u_lo_f32) * inv_step_f32).clamp(0.0, 510.999_94);
                let idx = pos as u16;
                idxs[k] = idx;
                fracs[k] = pos - (idx as f32);
            }
        }
        let avf_c = &avf[base..base + len];
        let avh_c = &avh[base..base + len];
        let ef2_c = &mut ef_n2[base..base + len];
        let eh2_c = &mut eh_n2[base..base + len];
        for k in 0..len {
            let idx = (idxs[k] as usize) & 511;
            let frac = fracs[k] as f64;
            let fnv_f = lut_f[idx] + frac * lut_f_diff[idx];
            let fnv_h = lut_h[idx] + frac * lut_h_diff[idx];
            s_efn += fnv_f * avf_c[k];
            s_ehn += fnv_h * avh_c[k];
            ef2_c[k] += vif * fnv_f;
            eh2_c[k] += vih * fnv_h;
        }
        base += len;
    }
    (s_efn, s_ehn)
}

/// Single-pass branchless fused dense-expectation + observed-log-likelihood kernel for Stage B
/// when the active contact matrix is moderately dense (e.g. hybrid `q1 + q0`). Reuses the same
/// vectorized `fast_ln_f32` LUT index/fraction and a single L1-resident interleaved 32-byte LUT
/// row (`[f, df, h, dh, lf, dlf, lh, dlh]`) to avoid recomputing `ln(d)` in separate CSR loops.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn accum_dense_lut_side_fused(
    is_left: bool,
    xr_plus_d0: f32,
    d0_minus_xr: f32,
    u_lo_f32: f32,
    inv_step_f32: f32,
    vif: f64,
    vih: f64,
    ax_f32: &[f32],
    avf: &[f64],
    avh: &[f64],
    amf_row: &[f32],
    amh_row: &[f32],
    alfo_row: &[f32],
    alho_row: &[f32],
    lut_pair: &[[f32; 8]; 512],
    ef_n2: &mut [f64],
    eh_n2: &mut [f64],
) -> (f64, f64, f64, f64, f64, f64) {
    let n = ax_f32.len();
    let mut s_efn = 0.0f64;
    let mut s_ehn = 0.0f64;
    let mut s_mf_dl = 0.0f64;
    let mut s_mh_dl = 0.0f64;
    let mut s_eff_f = 0.0f64;
    let mut s_eff_h = 0.0f64;
    let mut idxs = [0u16; 64];
    let mut fracs = [0.0f32; 64];
    let mut base = 0usize;
    while base < n {
        let len = (n - base).min(64);
        let ax_c = &ax_f32[base..base + len];
        if is_left {
            for k in 0..len {
                let dn = xr_plus_d0 - ax_c[k];
                let pos = ((fast_ln_f32(dn) - u_lo_f32) * inv_step_f32).clamp(0.0, 510.999_94);
                let idx = pos as u16;
                idxs[k] = idx;
                fracs[k] = pos - (idx as f32);
            }
        } else {
            for k in 0..len {
                let dn = ax_c[k] + d0_minus_xr;
                let pos = ((fast_ln_f32(dn) - u_lo_f32) * inv_step_f32).clamp(0.0, 510.999_94);
                let idx = pos as u16;
                idxs[k] = idx;
                fracs[k] = pos - (idx as f32);
            }
        }
        let avf_c = &avf[base..base + len];
        let avh_c = &avh[base..base + len];
        let mf_c = &amf_row[base..base + len];
        let mh_c = &amh_row[base..base + len];
        let lfo_c = &alfo_row[base..base + len];
        let lho_c = &alho_row[base..base + len];
        let ef2_c = &mut ef_n2[base..base + len];
        let eh2_c = &mut eh_n2[base..base + len];
        for k in 0..len {
            let lp = lut_pair[(idxs[k] as usize) & 511];
            let fr = fracs[k];
            let fnv_f = (lp[0] + fr * lp[1]) as f64;
            let fnv_h = (lp[2] + fr * lp[3]) as f64;
            s_efn += fnv_f * avf_c[k];
            s_ehn += fnv_h * avh_c[k];
            ef2_c[k] += vif * fnv_f;
            eh2_c[k] += vih * fnv_h;
            let mfv = mf_c[k] as f64;
            let dl_f = ((lp[4] + fr * lp[5]) - lfo_c[k]) as f64;
            s_mf_dl += mfv * dl_f;
            s_eff_f += mfv * dl_f.abs();
            let mhv = mh_c[k] as f64;
            let dl_h = ((lp[6] + fr * lp[7]) - lho_c[k]) as f64;
            s_mh_dl += mhv * dl_h;
            s_eff_h += mhv * dl_h.abs();
        }
        base += len;
    }
    (s_efn, s_ehn, s_mf_dl, s_mh_dl, s_eff_f, s_eff_h)
}

/// Return `true` when a macro terminal-arm Stage-B reversal (`>= 10 Mb` on both sides of the cut,
/// with one end within 2 Mb of a chromosome tip) is opposed by the local 6 Mb near-seam 3C contact
/// density. This protects Rabl-folded chromosomes whose strong long-range anti-diagonal contacts
/// would otherwise overwhelm a genuine short-range centromeric seam, while still permitting genuine
/// broken arms (where the flipped seam has higher density or the current seam is a `q1` desert).
#[allow(clippy::too_many_arguments)]
fn macro_terminal_seam_opposes_reversal(
    ba: usize,
    bb: usize,
    sa: f64,
    eb: f64,
    tot_len: f64,
    x: &[f64],
    bin_order: &[usize],
    mf0: &[f64],
    mh0: &[f64],
    vf0: &[f64],
    vh0: &[f64],
    n_b: usize,
) -> bool {
    let span_bp = eb - sa;
    let rest_bp = tot_len - span_bp;
    let left_term = sa <= 2_000_000.0;
    let right_term = (tot_len - eb) <= 2_000_000.0;
    if !(left_term ^ right_term) || span_bp < 10_000_000.0 || rest_bp < 10_000_000.0 {
        return false;
    }
    let w_seam = 6_000_000.0f64;
    let (cur_lo, cur_hi, new_lo, new_hi, adj_lo, adj_hi) = if left_term {
        if bb >= n_b || ba >= bb {
            return false;
        }
        let mut c_lo = bb;
        while c_lo > ba && (eb - x[c_lo - 1]) <= w_seam {
            c_lo -= 1;
        }
        if c_lo >= bb {
            c_lo = bb - 1;
        }
        let mut n_hi = ba;
        while n_hi < bb && (x[n_hi] - sa) <= w_seam {
            n_hi += 1;
        }
        if n_hi <= ba {
            n_hi = ba + 1;
        }
        let mut a_hi = bb;
        while a_hi < n_b && (x[a_hi] - eb) <= w_seam {
            a_hi += 1;
        }
        if a_hi <= bb {
            a_hi = bb + 1;
        }
        (c_lo, bb, ba, n_hi, bb, a_hi)
    } else {
        if ba == 0 || ba >= bb {
            return false;
        }
        let mut c_hi = ba;
        while c_hi < bb && (x[c_hi] - sa) <= w_seam {
            c_hi += 1;
        }
        if c_hi <= ba {
            c_hi = ba + 1;
        }
        let mut n_lo = bb;
        while n_lo > ba && (eb - x[n_lo - 1]) <= w_seam {
            n_lo -= 1;
        }
        if n_lo >= bb {
            n_lo = bb - 1;
        }
        let mut a_lo = ba;
        while a_lo > 0 && (sa - x[a_lo - 1]) <= w_seam {
            a_lo -= 1;
        }
        if a_lo >= ba {
            a_lo = ba - 1;
        }
        (ba, c_hi, n_lo, bb, a_lo, ba)
    };

    let win_dens = |i0: usize, i1: usize, j0: usize, j1: usize| -> (f64, f64, f64, f64) {
        let mut sf = 0.0f64;
        let mut sh = 0.0f64;
        let mut vfa = 0.0f64;
        let mut vha = 0.0f64;
        let mut vfb = 0.0f64;
        let mut vhb = 0.0f64;
        for i in i0..i1 {
            let bi = bin_order[i];
            vfa += vf0[bi];
            vha += vh0[bi];
            let row = bi * n_b;
            for j in j0..j1 {
                let bj = bin_order[j];
                sf += mf0[row + bj];
                sh += mh0[row + bj];
            }
        }
        for j in j0..j1 {
            let bj = bin_order[j];
            vfb += vf0[bj];
            vhb += vh0[bj];
        }
        let df = if vfa > 0.0 && vfb > 0.0 {
            sf / (vfa * vfb)
        } else {
            0.0
        };
        let dh = if vha > 0.0 && vhb > 0.0 {
            sh / (vha * vhb)
        } else {
            0.0
        };
        (sf, sh, df, dh)
    };

    let (sf_cur, sh_cur, df_cur, dh_cur) = win_dens(cur_lo, cur_hi, adj_lo, adj_hi);
    if sf_cur < 25.0 || sh_cur < 25.0 {
        return false;
    }
    let (_, _, df_new, dh_new) = win_dens(new_lo, new_hi, adj_lo, adj_hi);
    df_cur >= 1.25 * df_new || dh_cur >= 1.25 * dh_new
}

/// Exact live re-verification of a candidate Stage-B reversal `[ba..bb)` on the current `x` and
/// `bin_order` (used before committing additional disjoint local moves in the same scan).
#[allow(clippy::too_many_arguments)]
fn verify_reversal_live(
    ba: usize,
    bb: usize,
    sa: f64,
    eb: f64,
    tot_len: f64,
    x: &[f64],
    bin_order: &[usize],
    mf0: &[f64],
    mh0: &[f64],
    vf0: &[f64],
    vh0: &[f64],
    n_b: usize,
    p: &ProfileParams,
    decay_f: &EmpiricalDecay,
    decay_h: &EmpiricalDecay,
    q1_guard: Option<(&[f64], &[f64])>,
    vf_q1_0: &[f64],
    vh_q1_0: &[f64],
) -> bool {
    let span = bb - ba;
    if span == 0 || (ba == 0 && bb == n_b) {
        return false;
    }
    let sum_se = sa + eb;
    let mut tot_of = 0.0f64;
    let mut tot_oh = 0.0f64;
    let mut sum_mf_dl = 0.0f64;
    let mut sum_mh_dl = 0.0f64;
    let mut eff_f = 0.0f64;
    let mut eff_h = 0.0f64;
    let mut of1 = vec![0.0f64; span];
    let mut oh1 = vec![0.0f64; span];
    let mut efo1 = vec![0.0f64; span];
    let mut efn1 = vec![0.0f64; span];
    let mut eho1 = vec![0.0f64; span];
    let mut ehn1 = vec![0.0f64; span];
    let mut of2 = vec![0.0f64; n_b];
    let mut oh2 = vec![0.0f64; n_b];
    let mut efo2 = vec![0.0f64; n_b];
    let mut efn2 = vec![0.0f64; n_b];
    let mut eho2 = vec![0.0f64; n_b];
    let mut ehn2 = vec![0.0f64; n_b];

    for i in ba..bb {
        let bi = bin_order[i];
        let vif = vf0[bi];
        let vih = vh0[bi];
        if vif <= 0.0 && vih <= 0.0 {
            continue;
        }
        let ii = i - ba;
        let xi_o = x[i];
        let xi_n = sum_se - xi_o;
        let row = bi * n_b;
        for j in (0..ba).chain(bb..n_b) {
            let bj = bin_order[j];
            let vjf = vf0[bj];
            let vjh = vh0[bj];
            if vjf <= 0.0 && vjh <= 0.0 {
                continue;
            }
            let xj = x[j];
            let d_o = (xi_o - xj).abs() + p.d0;
            let d_n = (xi_n - xj).abs() + p.d0;
            let (lfo_f, fo_f) = decay_f.eval(d_o);
            let (lfn_f, fn_f) = decay_f.eval(d_n);
            let (lfo_h, fo_h) = decay_h.eval(d_o);
            let (lfn_h, fn_h) = decay_h.eval(d_n);
            efo1[ii] += fo_f * vjf;
            efn1[ii] += fn_f * vjf;
            eho1[ii] += fo_h * vjh;
            ehn1[ii] += fn_h * vjh;
            efo2[j] += vif * fo_f;
            efn2[j] += vif * fn_f;
            eho2[j] += vih * fo_h;
            ehn2[j] += vih * fn_h;
            let mfv = mf0[row + bj];
            if mfv > 0.0 {
                let dl = lfn_f - lfo_f;
                of1[ii] += mfv;
                of2[j] += mfv;
                tot_of += mfv;
                sum_mf_dl += mfv * dl;
                eff_f += mfv * dl.abs();
            }
            let mhv = mh0[row + bj];
            if mhv > 0.0 {
                let dl = lfn_h - lfo_h;
                oh1[ii] += mhv;
                oh2[j] += mhv;
                tot_oh += mhv;
                sum_mh_dl += mhv * dl;
                eff_h += mhv * dl.abs();
            }
        }
    }
    if tot_of < p.opt_min_pairs || tot_oh < p.opt_min_pairs {
        return false;
    }
    let mut pen_f1 = 0.0f64;
    let mut pen_h1 = 0.0f64;
    for ii in 0..span {
        if of1[ii] > 0.0 && efo1[ii] > 0.0 && efn1[ii] > 0.0 {
            pen_f1 += of1[ii] * (efn1[ii] / efo1[ii]).ln();
        }
        if oh1[ii] > 0.0 && eho1[ii] > 0.0 && ehn1[ii] > 0.0 {
            pen_h1 += oh1[ii] * (ehn1[ii] / eho1[ii]).ln();
        }
    }
    let mut pen_f2 = 0.0f64;
    let mut pen_h2 = 0.0f64;
    for j in (0..ba).chain(bb..n_b) {
        if of2[j] > 0.0 && efo2[j] > 0.0 && efn2[j] > 0.0 {
            pen_f2 += of2[j] * (efn2[j] / efo2[j]).ln();
        }
        if oh2[j] > 0.0 && eho2[j] > 0.0 && ehn2[j] > 0.0 {
            pen_h2 += oh2[j] * (ehn2[j] / eho2[j]).ln();
        }
    }
    let ll_f = (sum_mf_dl - pen_f1).min(sum_mf_dl - pen_f2);
    let ll_h = (sum_mh_dl - pen_h1).min(sum_mh_dl - pen_h2);
    if ll_f <= 0.0 || ll_h <= 0.0 {
        return false;
    }
    let sc = ll_f.min(ll_h);
    let lpr = (ll_f / tot_of).min(ll_h / tot_oh);
    let cons = (ll_f / (eff_f + 1e-9)).min(ll_h / (eff_h + 1e-9));
    if sc < p.opt_min_gain || lpr < p.opt_min_ll_per_read || cons < p.opt_min_cons {
        return false;
    }
    if macro_terminal_seam_opposes_reversal(
        ba, bb, sa, eb, tot_len, x, bin_order, mf0, mh0, vf0, vh0, n_b,
    ) {
        return false;
    }
    if let Some((mf_q1, mh_q1)) = q1_guard {
        if q1_contradicts_reversal(
            ba,
            bb,
            sa,
            eb,
            x,
            bin_order,
            mf_q1,
            mh_q1,
            vf_q1_0,
            vh_q1_0,
            n_b,
            p.d0,
            decay_f,
            decay_h,
            tot_of,
            tot_oh,
        ) {
            return false;
        }
    }
    true
}

/// Return `true` if high-MAPQ `q1` contacts strongly OPPOSE a candidate Stage-B reversal/flip `[ba..bb)`.
#[allow(clippy::too_many_arguments)]
fn q1_contradicts_reversal(
    ba: usize,
    bb: usize,
    sa: f64,
    eb: f64,
    x: &[f64],
    bin_order: &[usize],
    mf_q1: &[f64],
    mh_q1: &[f64],
    vf_q1: &[f64],
    vh_q1: &[f64],
    n_b: usize,
    d0: f64,
    decay_f: &EmpiricalDecay,
    decay_h: &EmpiricalDecay,
    hyb_tot_f: f64,
    hyb_tot_h: f64,
) -> bool {
    let sum_se = sa + eb;
    let span = bb - ba;
    let mut tot_f = 0.0f64;
    let mut tot_h = 0.0f64;
    let mut sum_mf_dl = 0.0f64;
    let mut sum_mh_dl = 0.0f64;
    let mut eff_f = 0.0f64;
    let mut eff_h = 0.0f64;
    let mut of_in = vec![0.0f64; span];
    let mut oh_in = vec![0.0f64; span];
    let mut efo1 = vec![0.0f64; span];
    let mut efn1 = vec![0.0f64; span];
    let mut eho1 = vec![0.0f64; span];
    let mut ehn1 = vec![0.0f64; span];
    let mut of_ex = vec![0.0f64; n_b];
    let mut oh_ex = vec![0.0f64; n_b];
    let mut efo2 = vec![0.0f64; n_b];
    let mut efn2 = vec![0.0f64; n_b];
    let mut eho2 = vec![0.0f64; n_b];
    let mut ehn2 = vec![0.0f64; n_b];

    for i in ba..bb {
        let bi = bin_order[i];
        let vif = vf_q1[bi];
        let vih = vh_q1[bi];
        if vif <= 0.0 && vih <= 0.0 {
            continue;
        }
        let ii = i - ba;
        let xi_o = x[i];
        let xi_n = sum_se - xi_o;
        let row = bi * n_b;
        for j in (0..ba).chain(bb..n_b) {
            let bj = bin_order[j];
            let vjf = vf_q1[bj];
            let vjh = vh_q1[bj];
            if vjf <= 0.0 && vjh <= 0.0 {
                continue;
            }
            let xj = x[j];
            let d_o = (xi_o - xj).abs() + d0;
            let d_n = (xi_n - xj).abs() + d0;
            let (lfo_f, fo_f) = decay_f.eval(d_o);
            let (lfn_f, fn_f) = decay_f.eval(d_n);
            let (lfo_h, fo_h) = decay_h.eval(d_o);
            let (lfn_h, fn_h) = decay_h.eval(d_n);
            efo1[ii] += fo_f * vjf;
            efn1[ii] += fn_f * vjf;
            eho1[ii] += fo_h * vjh;
            ehn1[ii] += fn_h * vjh;
            efo2[j] += vif * fo_f;
            efn2[j] += vif * fn_f;
            eho2[j] += vih * fo_h;
            ehn2[j] += vih * fn_h;
            let mfv = mf_q1[row + bj];
            let mhv = mh_q1[row + bj];
            if mfv > 0.0 {
                let dl = lfn_f - lfo_f;
                of_in[ii] += mfv;
                of_ex[j] += mfv;
                tot_f += mfv;
                sum_mf_dl += mfv * dl;
                eff_f += mfv * dl.abs();
            }
            if mhv > 0.0 {
                let dl = lfn_h - lfo_h;
                oh_in[ii] += mhv;
                oh_ex[j] += mhv;
                tot_h += mhv;
                sum_mh_dl += mhv * dl;
                eff_h += mhv * dl.abs();
            }
        }
    }
    // In local pericentromeric/homolog q1 blind spots (<16% of hybrid cross-contacts, i.e.
    // raw q1/(q1+q0_only) < 4.5% at q0_weight=0.25), residual q1 from far non-repetitive ends
    // can falsely oppose a true q0-supported fix; genuine local q1 (>=16%) still vetoes cleanly.
    if tot_f < 40.0
        || tot_h < 40.0
        || tot_f < 0.16 * hyb_tot_f
        || tot_h < 0.16 * hyb_tot_h
    {
        return false;
    }
    let mut pf1 = 0.0f64;
    let mut ph1 = 0.0f64;
    for ii in 0..span {
        if of_in[ii] > 0.0 && efo1[ii] > 0.0 && efn1[ii] > 0.0 {
            pf1 += of_in[ii] * (efn1[ii] / efo1[ii]).ln();
        }
        if oh_in[ii] > 0.0 && eho1[ii] > 0.0 && ehn1[ii] > 0.0 {
            ph1 += oh_in[ii] * (ehn1[ii] / eho1[ii]).ln();
        }
    }
    let mut pf2 = 0.0f64;
    let mut ph2 = 0.0f64;
    for j in (0..ba).chain(bb..n_b) {
        if of_ex[j] > 0.0 && efo2[j] > 0.0 && efn2[j] > 0.0 {
            pf2 += of_ex[j] * (efn2[j] / efo2[j]).ln();
        }
        if oh_ex[j] > 0.0 && eho2[j] > 0.0 && ehn2[j] > 0.0 {
            ph2 += oh_ex[j] * (ehn2[j] / eho2[j]).ln();
        }
    }
    // Use the MORE optimistic of the two directions for the candidate move: only veto if BOTH
    // directions of BOTH q1 splits strongly oppose the hybrid move.
    let ll_f = (sum_mf_dl - pf1).max(sum_mf_dl - pf2);
    let ll_h = (sum_mh_dl - ph1).max(sum_mh_dl - ph2);
    let cons_f = ll_f / (eff_f + 1e-9);
    let cons_h = ll_h / (eff_h + 1e-9);
    ll_f < -15.0 && ll_h < -15.0 && cons_f < -0.04 && cons_h < -0.04
}

fn solve_chr_profile_poisson(
    mf0: &[f64],
    mh0: &[f64],
    n_b: usize,
    ctg_ranges: &[(usize, usize, i64)],
    p: &ProfileParams,
) -> (Vec<(usize, bool)>, usize, usize, usize) {
    solve_chr_profile_poisson_with_guard(mf0, mh0, n_b, ctg_ranges, p, None, true, true)
}

#[allow(clippy::too_many_arguments)]
fn solve_chr_profile_poisson_with_guard(
    mf0: &[f64],
    mh0: &[f64],
    n_b: usize,
    ctg_ranges: &[(usize, usize, i64)],
    p: &ProfileParams,
    q1_guard: Option<(&[f64], &[f64])>,
    allow_stage_a: bool,
    allow_stage_c: bool,
) -> (Vec<(usize, bool)>, usize, usize, usize) {
    let n_c = ctg_ranges.len();
    let mut perm: Vec<(usize, bool)> = (0..n_c).map(|i| (i, false)).collect();
    if n_c < 2 || n_b < 3 {
        return (perm, 0, 0, 0);
    }

    let mut vf0 = vec![0.0f64; n_b];
    let mut vh0 = vec![0.0f64; n_b];
    let mut sum_vf0 = 0.0f64;
    let mut sum_vh0 = 0.0f64;
    for i in 0..n_b {
        let mut rf = 0.0f64;
        let mut rh = 0.0f64;
        let row_off = i * n_b;
        for j in 0..n_b {
            rf += mf0[row_off + j];
            rh += mh0[row_off + j];
        }
        vf0[i] = rf;
        vh0[i] = rh;
        sum_vf0 += rf;
        sum_vh0 += rh;
    }
    if sum_vf0 < p.opt_min_pairs || sum_vh0 < p.opt_min_pairs {
        return (perm, 0, 0, 0);
    }

    let (vf_q1_0, vh_q1_0) = if let Some((mf_q1, mh_q1)) = q1_guard {
        let mut vfq = vec![0.0f64; n_b];
        let mut vhq = vec![0.0f64; n_b];
        for i in 0..n_b {
            let row = i * n_b;
            let mut rf = 0.0f64;
            let mut rh = 0.0f64;
            for j in 0..n_b {
                rf += mf_q1[row + j];
                rh += mh_q1[row + j];
            }
            vfq[i] = rf;
            vhq[i] = rh;
        }
        (vfq, vhq)
    } else {
        (Vec::new(), Vec::new())
    };
    let eff_max_span_contigs = if p.max_span_contigs == 0 {
        n_c
    } else {
        p.max_span_contigs.max((n_c * 3) / 5).min(n_c)
    };
    let eff_max_2opt_iters = if q1_guard.is_some() {
        p.max_2opt_iters
    } else {
        p.max_2opt_iters.max(n_c.min(96))
    };

    let alpha_is_one = (p.alpha - 1.0).abs() < 1e-12;
    let mut bin_order: Vec<usize> = (0..n_b).collect();
    let mut n_rots = 0usize;
    let mut n_flips = 0usize;
    let mut n_revs = 0usize;

    let mut ctg_b = vec![(0usize, 0usize); n_c];
    let mut ctg_x = vec![(0.0f64, 0.0f64); n_c];
    let mut x = vec![0.0f64; n_b];
    let mut mf = vec![0.0f64; n_b * n_b];
    let mut mh = vec![0.0f64; n_b * n_b];
    let mut vf = vec![0.0f64; n_b];
    let mut vh = vec![0.0f64; n_b];
    let mut log_ff = vec![0.0f64; n_b * n_b];
    let mut ff_mat = vec![0.0f64; n_b * n_b];
    let mut log_fh = vec![0.0f64; n_b * n_b];
    let mut fh_mat = vec![0.0f64; n_b * n_b];

    let build_state = |perm: &[(usize, bool)],
                       bin_order: &[usize],
                       use_empirical: bool,
                       ctg_b: &mut [(usize, usize)],
                       ctg_x: &mut [(f64, f64)],
                       x: &mut [f64],
                       mf: &mut [f64],
                       mh: &mut [f64],
                       vf: &mut [f64],
                       vh: &mut [f64],
                       log_ff: &mut [f64],
                       ff_mat: &mut [f64],
                       log_fh: &mut [f64],
                       fh_mat: &mut [f64]|
     -> (f64, EmpiricalDecay, EmpiricalDecay) {
        let mut cur_b = 0usize;
        let mut cur_x = 0.0f64;
        for (idx, &(orig_ci, _)) in perm.iter().enumerate() {
            let (b0, b1, clen_i) = ctg_ranges[orig_ci];
            let nb = b1 - b0;
            let clen = clen_i as f64;
            let bsize = clen / (nb.max(1) as f64);
            ctg_b[idx] = (cur_b, cur_b + nb);
            ctg_x[idx] = (cur_x, cur_x + clen);
            for t in 0..nb {
                x[cur_b + t] = cur_x + (t as f64 + 0.5) * bsize;
            }
            cur_b += nb;
            cur_x += clen + 100.0;
        }
        let tot_len = ctg_x[n_c - 1].1;
        for i in 0..n_b {
            let bi = bin_order[i];
            vf[i] = vf0[bi];
            vh[i] = vh0[bi];
            let src_row = bi * n_b;
            let dst_row = i * n_b;
            for j in 0..n_b {
                let bj = bin_order[j];
                mf[dst_row + j] = mf0[src_row + bj];
                mh[dst_row + j] = mh0[src_row + bj];
            }
        }
        let (decay_f, decay_h) = if use_empirical {
            (
                EmpiricalDecay::fit(mf, vf, x, n_b, tot_len, p.d0, p.alpha),
                EmpiricalDecay::fit(mh, vh, x, n_b, tot_len, p.d0, p.alpha),
            )
        } else {
            (
                EmpiricalDecay::power_law(p.alpha),
                EmpiricalDecay::power_law(p.alpha),
            )
        };
        for i in 0..n_b {
            let dst_row = i * n_b;
            let xi = x[i];
            for j in 0..n_b {
                let d = (xi - x[j]).abs() + p.d0;
                let (lff, ffv) = decay_f.eval(d);
                let (lfh, fhv) = decay_h.eval(d);
                log_ff[dst_row + j] = lff;
                ff_mat[dst_row + j] = ffv;
                log_fh[dst_row + j] = lfh;
                fh_mat[dst_row + j] = fhv;
            }
        }
        (tot_len, decay_f, decay_h)
    };

    // Scratch buffers reused across Stage A & Stage B
    let mut of_a = vec![0.0f64; n_b];
    let mut oh_a = vec![0.0f64; n_b];
    let mut of_b = vec![0.0f64; n_b];
    let mut oh_b = vec![0.0f64; n_b];
    let mut ef_o1 = vec![0.0f64; n_b];
    let mut ef_n1 = vec![0.0f64; n_b];
    let mut eh_o1 = vec![0.0f64; n_b];
    let mut eh_n1 = vec![0.0f64; n_b];
    let mut ef_o2 = vec![0.0f64; n_b];
    let mut ef_n2 = vec![0.0f64; n_b];
    let mut eh_o2 = vec![0.0f64; n_b];
    let mut eh_n2 = vec![0.0f64; n_b];

    // Stage A: Cyclic rotation (symmetric move -> power-law avoids rotated-layout PAVA distortion).
    // Supports `n_c >= 2` so 2-contig split-arm chromosomes (`[A, B]` -> `[B, A]`) rotate cleanly.
    // When `q1_guard` is active (low-q1 hybrid primary mode), candidate rotations are also checked
    // against `q1` non-contradiction so MAPQ=0 repeats cannot rotate q1-anchored chromosomes.
    if n_c >= 2 && allow_stage_a {
        let (tot_len, _, _) = build_state(
            &perm,
            &bin_order,
            false,
            &mut ctg_b,
            &mut ctg_x,
            &mut x,
            &mut mf,
            &mut mh,
            &mut vf,
            &mut vh,
            &mut log_ff,
            &mut ff_mat,
            &mut log_fh,
            &mut fh_mat,
        );
        if tot_len >= p.min_rot_chr_bp {
            let mut best_rot: Option<(usize, usize)> = None;
            let mut best_rot_sc = 0.0f64;
            for k in 1..n_c {
                let bk = ctg_b[k].0;
                let sk = ctg_x[k].0;
                if bk == 0 || bk >= n_b {
                    continue;
                }
                if sk < p.min_rot_arm_bp || (tot_len - sk) < p.min_rot_arm_bp {
                    continue;
                }
                let mut tot_f = 0.0f64;
                let mut tot_h = 0.0f64;
                for j in bk..n_b {
                    of_b[j] = 0.0;
                    oh_b[j] = 0.0;
                }
                for i in 0..bk {
                    let row = i * n_b;
                    let mut sf = 0.0f64;
                    let mut sh = 0.0f64;
                    for j in bk..n_b {
                        let mfv = mf[row + j];
                        let mhv = mh[row + j];
                        sf += mfv;
                        sh += mhv;
                        of_b[j] += mfv;
                        oh_b[j] += mhv;
                    }
                    of_a[i] = sf;
                    oh_a[i] = sh;
                    tot_f += sf;
                    tot_h += sh;
                }
                if tot_f < p.rot_min_pairs || tot_h < p.rot_min_pairs {
                    continue;
                }
                let shift_a = tot_len - sk + 100.0;
                for j in bk..n_b {
                    ef_o2[j] = 0.0;
                    ef_n2[j] = 0.0;
                    eh_o2[j] = 0.0;
                    eh_n2[j] = 0.0;
                }
                let mut sum_mf_dl = 0.0f64;
                let mut sum_mh_dl = 0.0f64;
                for i in 0..bk {
                    let row = i * n_b;
                    let xa = x[i] + shift_a;
                    let vaf = vf[i];
                    let vah = vh[i];
                    let mut s_efo = 0.0f64;
                    let mut s_efn = 0.0f64;
                    let mut s_eho = 0.0f64;
                    let mut s_ehn = 0.0f64;
                    for j in bk..n_b {
                        let xb = x[j] - sk;
                        let dn = (xa - xb).abs() + p.d0;
                        let lfn = -p.alpha * dn.ln();
                        let fnv = if alpha_is_one {
                            1.0 / dn
                        } else {
                            dn.powf(-p.alpha)
                        };
                        let fov = ff_mat[row + j];
                        let dl = lfn - log_ff[row + j];
                        sum_mf_dl += mf[row + j] * dl;
                        sum_mh_dl += mh[row + j] * dl;
                        let vbf = vf[j];
                        let vbh = vh[j];
                        s_efo += fov * vbf;
                        s_efn += fnv * vbf;
                        s_eho += fov * vbh;
                        s_ehn += fnv * vbh;
                        ef_o2[j] += vaf * fov;
                        ef_n2[j] += vaf * fnv;
                        eh_o2[j] += vah * fov;
                        eh_n2[j] += vah * fnv;
                    }
                    ef_o1[i] = s_efo;
                    ef_n1[i] = s_efn;
                    eh_o1[i] = s_eho;
                    eh_n1[i] = s_ehn;
                }
                let mut pen_f1 = 0.0f64;
                let mut pen_h1 = 0.0f64;
                for i in 0..bk {
                    if of_a[i] > 0.0 && ef_o1[i] > 0.0 && ef_n1[i] > 0.0 {
                        pen_f1 += of_a[i] * (ef_n1[i] / ef_o1[i]).ln();
                    }
                    if oh_a[i] > 0.0 && eh_o1[i] > 0.0 && eh_n1[i] > 0.0 {
                        pen_h1 += oh_a[i] * (eh_n1[i] / eh_o1[i]).ln();
                    }
                }
                let mut pen_f2 = 0.0f64;
                let mut pen_h2 = 0.0f64;
                for j in bk..n_b {
                    if of_b[j] > 0.0 && ef_o2[j] > 0.0 && ef_n2[j] > 0.0 {
                        pen_f2 += of_b[j] * (ef_n2[j] / ef_o2[j]).ln();
                    }
                    if oh_b[j] > 0.0 && eh_o2[j] > 0.0 && eh_n2[j] > 0.0 {
                        pen_h2 += oh_b[j] * (eh_n2[j] / eh_o2[j]).ln();
                    }
                }
                let ll_f = (sum_mf_dl - pen_f1).min(sum_mf_dl - pen_f2);
                let ll_h = (sum_mh_dl - pen_h1).min(sum_mh_dl - pen_h2);
                let sc = ll_f.min(ll_h);
                if sc >= p.rot_min_gain
                    && (ll_f / tot_f).min(ll_h / tot_h) >= p.rot_min_ll_per_read
                    && sc > best_rot_sc
                {
                    // 3-way 2-arm competition at cut `k`: a cyclic rotation `[B | A]` must clearly
                    // outperform both single-arm reversals `[rev(A) | B]` and `[A | rev(B)]` under
                    // the exact same contact matrix and power-law decay; otherwise a reversed
                    // terminal arm with Rabl telomere contacts could be falsely rotated into a
                    // >55%-locked local minimum instead of being cleanly flipped by Stage B.
                    let mut best_arm_rev = 0.0f64;
                    for rev_left in [true, false] {
                        for j in bk..n_b {
                            ef_n2[j] = 0.0;
                            eh_n2[j] = 0.0;
                        }
                        let mut r_mf_dl = 0.0f64;
                        let mut r_mh_dl = 0.0f64;
                        let left_end = (sk - 100.0).max(0.0);
                        let right_sum = sk + tot_len;
                        for i in 0..bk {
                            let row = i * n_b;
                            let xa = if rev_left { left_end - x[i] } else { x[i] };
                            let vaf = vf[i];
                            let vah = vh[i];
                            let mut s_efn = 0.0f64;
                            let mut s_ehn = 0.0f64;
                            for j in bk..n_b {
                                let xb = if rev_left { x[j] } else { right_sum - x[j] };
                                let dn = (xa - xb).abs() + p.d0;
                                let lfn = -p.alpha * dn.ln();
                                let fnv = if alpha_is_one {
                                    1.0 / dn
                                } else {
                                    dn.powf(-p.alpha)
                                };
                                let dl = lfn - log_ff[row + j];
                                r_mf_dl += mf[row + j] * dl;
                                r_mh_dl += mh[row + j] * dl;
                                s_efn += fnv * vf[j];
                                s_ehn += fnv * vh[j];
                                ef_n2[j] += vaf * fnv;
                                eh_n2[j] += vah * fnv;
                            }
                            ef_n1[i] = s_efn;
                            eh_n1[i] = s_ehn;
                        }
                        let mut r_pf1 = 0.0f64;
                        let mut r_ph1 = 0.0f64;
                        for i in 0..bk {
                            if of_a[i] > 0.0 && ef_o1[i] > 0.0 && ef_n1[i] > 0.0 {
                                r_pf1 += of_a[i] * (ef_n1[i] / ef_o1[i]).ln();
                            }
                            if oh_a[i] > 0.0 && eh_o1[i] > 0.0 && eh_n1[i] > 0.0 {
                                r_ph1 += oh_a[i] * (eh_n1[i] / eh_o1[i]).ln();
                            }
                        }
                        let mut r_pf2 = 0.0f64;
                        let mut r_ph2 = 0.0f64;
                        for j in bk..n_b {
                            if of_b[j] > 0.0 && ef_o2[j] > 0.0 && ef_n2[j] > 0.0 {
                                r_pf2 += of_b[j] * (ef_n2[j] / ef_o2[j]).ln();
                            }
                            if oh_b[j] > 0.0 && eh_o2[j] > 0.0 && eh_n2[j] > 0.0 {
                                r_ph2 += oh_b[j] * (eh_n2[j] / eh_o2[j]).ln();
                            }
                        }
                        let r_llf = (r_mf_dl - r_pf1).min(r_mf_dl - r_pf2);
                        let r_llh = (r_mh_dl - r_ph1).min(r_mh_dl - r_ph2);
                        let r_sc = r_llf.min(r_llh);
                        if r_sc > best_arm_rev {
                            best_arm_rev = r_sc;
                        }
                    }
                    if sc <= 1.15 * best_arm_rev {
                        continue;
                    }
                    // 4-corner seam dominance guard: in any true cyclic rotation `[A | B] -> [B | A]`,
                    // the newly juxtaposed physical seam `(A_left, B_right)` must carry a strictly
                    // dominant exposure-normalized contact density over all 3 competing arm-end pairs
                    // `(A_left, B_left)`, `(A_right, B_right)`, and `(A_right, B_left)`. This prevents
                    // Rabl telomere contacts across a pericentromeric q1-desert from falsely rotating
                    // a chromosome whose true seam lies inside the q1-desert.
                    let w_end = (0.40 * sk.min(tot_len - sk)).min(6_000_000.0);
                    let mut al_hi = 0usize;
                    while al_hi < bk && x[al_hi] <= w_end {
                        al_hi += 1;
                    }
                    al_hi = al_hi.max(1);
                    let mut ar_lo = bk;
                    while ar_lo > 0 && (sk - x[ar_lo - 1]) <= w_end {
                        ar_lo -= 1;
                    }
                    if ar_lo >= bk {
                        ar_lo = bk - 1;
                    }
                    let mut bl_hi = bk;
                    while bl_hi < n_b && (x[bl_hi] - sk) <= w_end {
                        bl_hi += 1;
                    }
                    bl_hi = bl_hi.max(bk + 1);
                    let mut br_lo = n_b;
                    while br_lo > bk && (tot_len - x[br_lo - 1]) <= w_end {
                        br_lo -= 1;
                    }
                    if br_lo >= n_b {
                        br_lo = n_b - 1;
                    }
                    let corner_stats = |i0: usize, i1: usize, j0: usize, j1: usize| -> (f64, f64, f64, f64) {
                        let mut sf = 0.0f64;
                        let mut sh = 0.0f64;
                        let mut vaf_s = 0.0f64;
                        let mut vah_s = 0.0f64;
                        let mut vbf_s = 0.0f64;
                        let mut vbh_s = 0.0f64;
                        for ii in i0..i1 {
                            vaf_s += vf[ii];
                            vah_s += vh[ii];
                            let row = ii * n_b;
                            for jj in j0..j1 {
                                sf += mf[row + jj];
                                sh += mh[row + jj];
                            }
                        }
                        for jj in j0..j1 {
                            vbf_s += vf[jj];
                            vbh_s += vh[jj];
                        }
                        let df = if vaf_s > 0.0 && vbf_s > 0.0 {
                            sf / (vaf_s * vbf_s)
                        } else {
                            0.0
                        };
                        let dh = if vah_s > 0.0 && vbh_s > 0.0 {
                            sh / (vah_s * vbh_s)
                        } else {
                            0.0
                        };
                        (sf, sh, df, dh)
                    };
                    let (sf_al_br, sh_al_br, df_al_br, dh_al_br) = corner_stats(0, al_hi, br_lo, n_b);
                    let (_, _, df_al_bl, dh_al_bl) = corner_stats(0, al_hi, bk, bl_hi);
                    let (_, _, df_ar_br, dh_ar_br) = corner_stats(ar_lo, bk, br_lo, n_b);
                    let (_, _, df_ar_bl, dh_ar_bl) = corner_stats(ar_lo, bk, bk, bl_hi);
                    let max_other_f = df_al_bl.max(df_ar_br).max(df_ar_bl);
                    let max_other_h = dh_al_bl.max(dh_ar_br).max(dh_ar_bl);
                    if sf_al_br < 15.0
                        || sh_al_br < 15.0
                        || df_al_br <= 1.25 * max_other_f
                        || dh_al_br <= 1.25 * max_other_h
                    {
                        continue;
                    }
                    if let Some((mf_q1, mh_q1)) = q1_guard {
                        let mut qf_tot = 0.0f64;
                        let mut qh_tot = 0.0f64;
                        let mut qf_dl = 0.0f64;
                        let mut qh_dl = 0.0f64;
                        let mut q_of_a = vec![0.0f64; bk];
                        let mut q_oh_a = vec![0.0f64; bk];
                        let mut q_of_b = vec![0.0f64; n_b - bk];
                        let mut q_oh_b = vec![0.0f64; n_b - bk];
                        let mut q_efo1 = vec![0.0f64; bk];
                        let mut q_efn1 = vec![0.0f64; bk];
                        let mut q_eho1 = vec![0.0f64; bk];
                        let mut q_ehn1 = vec![0.0f64; bk];
                        let mut q_efo2 = vec![0.0f64; n_b - bk];
                        let mut q_efn2 = vec![0.0f64; n_b - bk];
                        let mut q_eho2 = vec![0.0f64; n_b - bk];
                        let mut q_ehn2 = vec![0.0f64; n_b - bk];
                        for i in 0..bk {
                            let bi = bin_order[i];
                            let vaf = vf_q1_0[bi];
                            let vah = vh_q1_0[bi];
                            if vaf <= 0.0 && vah <= 0.0 {
                                continue;
                            }
                            let xa = x[i] + shift_a;
                            let row = bi * n_b;
                            for j in bk..n_b {
                                let bj = bin_order[j];
                                let vbf = vf_q1_0[bj];
                                let vbh = vh_q1_0[bj];
                                if vbf <= 0.0 && vbh <= 0.0 {
                                    continue;
                                }
                                let xb = x[j] - sk;
                                let dn = (xa - xb).abs() + p.d0;
                                let lfn = -p.alpha * dn.ln();
                                let fnv = if alpha_is_one {
                                    1.0 / dn
                                } else {
                                    dn.powf(-p.alpha)
                                };
                                let fov = ff_mat[i * n_b + j];
                                let dl = lfn - log_ff[i * n_b + j];
                                let jj = j - bk;
                                q_efo1[i] += fov * vbf;
                                q_efn1[i] += fnv * vbf;
                                q_eho1[i] += fov * vbh;
                                q_ehn1[i] += fnv * vbh;
                                q_efo2[jj] += vaf * fov;
                                q_efn2[jj] += vaf * fnv;
                                q_eho2[jj] += vah * fov;
                                q_ehn2[jj] += vah * fnv;
                                let mfv = mf_q1[row + bj];
                                let mhv = mh_q1[row + bj];
                                if mfv > 0.0 {
                                    qf_tot += mfv;
                                    qf_dl += mfv * dl;
                                    q_of_a[i] += mfv;
                                    q_of_b[jj] += mfv;
                                }
                                if mhv > 0.0 {
                                    qh_tot += mhv;
                                    qh_dl += mhv * dl;
                                    q_oh_a[i] += mhv;
                                    q_oh_b[jj] += mhv;
                                }
                            }
                        }
                        if qf_tot >= 40.0
                            && qh_tot >= 40.0
                            && qf_tot >= 0.16 * tot_f
                            && qh_tot >= 0.16 * tot_h
                        {
                            let mut qpf1 = 0.0f64;
                            let mut qph1 = 0.0f64;
                            for i in 0..bk {
                                if q_of_a[i] > 0.0 && q_efo1[i] > 0.0 && q_efn1[i] > 0.0 {
                                    qpf1 += q_of_a[i] * (q_efn1[i] / q_efo1[i]).ln();
                                }
                                if q_oh_a[i] > 0.0 && q_eho1[i] > 0.0 && q_ehn1[i] > 0.0 {
                                    qph1 += q_oh_a[i] * (q_ehn1[i] / q_eho1[i]).ln();
                                }
                            }
                            let mut qpf2 = 0.0f64;
                            let mut qph2 = 0.0f64;
                            for jj in 0..(n_b - bk) {
                                if q_of_b[jj] > 0.0 && q_efo2[jj] > 0.0 && q_efn2[jj] > 0.0 {
                                    qpf2 += q_of_b[jj] * (q_efn2[jj] / q_efo2[jj]).ln();
                                }
                                if q_oh_b[jj] > 0.0 && q_eho2[jj] > 0.0 && q_ehn2[jj] > 0.0 {
                                    qph2 += q_oh_b[jj] * (q_ehn2[jj] / q_eho2[jj]).ln();
                                }
                            }
                            let q_ll_f = (qf_dl - qpf1).max(qf_dl - qpf2);
                            let q_ll_h = (qh_dl - qph1).max(qh_dl - qph2);
                            if q_ll_f < -15.0 && q_ll_h < -15.0 {
                                continue;
                            }
                        }
                    }
                    // Short-range cis baseline guard: a true physical rotation seam `(A_left, B_right)`
                    // sits at 0 bp physical separation, so its tight-window exposure-normalized density
                    // must be comparable to same-arm cis pairs at matched genomic scale `[0.5*w_s, 1.5*w_s]`.
                    // This blocks false rotations where misplaced interior contigs at `B_right` are 15-25 Mb
                    // from `A_left` (closer than a q1-desert `A_right`, yet far weaker than true adjacent cis DNA).
                    let w_seam = (0.30 * sk.min(tot_len - sk)).min(3_000_000.0);
                    let mut al_s_hi = 0usize;
                    while al_s_hi < bk && x[al_s_hi] <= w_seam {
                        al_s_hi += 1;
                    }
                    al_s_hi = al_s_hi.max(1);
                    let mut br_s_lo = n_b;
                    while br_s_lo > bk && (tot_len - x[br_s_lo - 1]) <= w_seam {
                        br_s_lo -= 1;
                    }
                    if br_s_lo >= n_b {
                        br_s_lo = n_b - 1;
                    }
                    let (_, _, df_seam, dh_seam) = corner_stats(0, al_s_hi, br_s_lo, n_b);
                    let d_lo = 0.5 * w_seam;
                    let d_hi = 1.5 * w_seam;
                    let mut cis_sf = 0.0f64;
                    let mut cis_sh = 0.0f64;
                    let mut cis_df_den = 0.0f64;
                    let mut cis_dh_den = 0.0f64;
                    for &(arm_lo, arm_hi) in &[(0usize, bk), (bk, n_b)] {
                        for ii in arm_lo..arm_hi {
                            let xi_c = x[ii];
                            let vfi = vf[ii];
                            let vhi = vh[ii];
                            let row = ii * n_b;
                            for jj in (ii + 1)..arm_hi {
                                let dx = x[jj] - xi_c;
                                if dx < d_lo {
                                    continue;
                                }
                                if dx > d_hi {
                                    break;
                                }
                                cis_sf += mf[row + jj];
                                cis_sh += mh[row + jj];
                                cis_df_den += vfi * vf[jj];
                                cis_dh_den += vhi * vh[jj];
                            }
                        }
                    }
                    if (cis_sf >= 15.0 && cis_df_den > 0.0 && df_seam < 0.35 * (cis_sf / cis_df_den))
                        || (cis_sh >= 15.0 && cis_dh_den > 0.0 && dh_seam < 0.35 * (cis_sh / cis_dh_den))
                    {
                        continue;
                    }
                    // Sub-terminal 4-corner dominance guard: exclude up to 2.5 Mb of outer tip debris
                    // and require that the sub-terminal band `[w_in, w_out]` on the proposed new seam
                    // `(A_left, B_right)` STILL strictly dominates all 3 competing sub-terminal corners
                    // `(A_left, B_left)`, `(A_right, B_right)`, `(A_right, B_left)`. Scale-free and
                    // immune to finite-arm skew; blocks false rotations driven by pericentromeric tip debris
                    // touching across Rabl-folded chromosome arms (ratio ~0.45 vs >1.20 for true rotations).
                    let min_arm_bp = sk.min(tot_len - sk);
                    let w_in = (0.15 * min_arm_bp).min(2_500_000.0);
                    let w_out = (0.45 * min_arm_bp).min(8_500_000.0);
                    if w_out > w_in + 500_000.0 {
                        let mut al_s0 = 0usize;
                        while al_s0 < bk && x[al_s0] < w_in {
                            al_s0 += 1;
                        }
                        let mut al_s1 = al_s0;
                        while al_s1 < bk && x[al_s1] <= w_out {
                            al_s1 += 1;
                        }
                        let mut ar_s0 = 0usize;
                        while ar_s0 < bk && (sk - x[ar_s0]) > w_out {
                            ar_s0 += 1;
                        }
                        let mut ar_s1 = ar_s0;
                        while ar_s1 < bk && (sk - x[ar_s1]) >= w_in {
                            ar_s1 += 1;
                        }
                        let mut bl_s0 = bk;
                        while bl_s0 < n_b && (x[bl_s0] - sk) < w_in {
                            bl_s0 += 1;
                        }
                        let mut bl_s1 = bl_s0;
                        while bl_s1 < n_b && (x[bl_s1] - sk) <= w_out {
                            bl_s1 += 1;
                        }
                        let mut br_s0 = bk;
                        while br_s0 < n_b && (tot_len - x[br_s0]) > w_out {
                            br_s0 += 1;
                        }
                        let mut br_s1 = br_s0;
                        while br_s1 < n_b && (tot_len - x[br_s1]) >= w_in {
                            br_s1 += 1;
                        }
                        if al_s1 > al_s0 && ar_s1 > ar_s0 && bl_s1 > bl_s0 && br_s1 > br_s0 {
                            let (_, _, df_sub_nb, dh_sub_nb) = corner_stats(al_s0, al_s1, br_s0, br_s1);
                            let (_, _, df_sub_ll, dh_sub_ll) = corner_stats(al_s0, al_s1, bl_s0, bl_s1);
                            let (_, _, df_sub_rr, dh_sub_rr) = corner_stats(ar_s0, ar_s1, br_s0, br_s1);
                            let (_, _, df_sub_rl, dh_sub_rl) = corner_stats(ar_s0, ar_s1, bl_s0, bl_s1);
                            let max_sub_f = df_sub_ll.max(df_sub_rr).max(df_sub_rl);
                            let max_sub_h = dh_sub_ll.max(dh_sub_rr).max(dh_sub_rl);
                            if df_sub_nb <= 1.05 * max_sub_f || dh_sub_nb <= 1.05 * max_sub_h {
                                continue;
                            }
                        }
                    }
                    best_rot_sc = sc;
                    best_rot = Some((k, bk));
                }
            }
            if let Some((k_best, bk_best)) = best_rot {
                perm.rotate_left(k_best);
                bin_order.rotate_left(bk_best);
                n_rots = 1;
            }
        }
    }

    // Stage B: Iterative best-improvement 2-opt reversals & single-contig flips
    // Uses independent chromosome-specific empirical PAVA decay curves for `fit` and `held` splits
    // (eliminating one-sided telomere penalty-inversion bias) and exempts single-contig flips
    // (`a == b`) from `max_span_frac` so >55% chromosome backbones can flip cleanly.
    // Compacts active bins (`vf > 0 || vh > 0`) and uses exact 2D prefix sums for O(1) old-layout
    // expectations and contact counts.
    let mut act_bins: Vec<usize> = Vec::with_capacity(n_b);
    let mut bin_to_act = vec![0usize; n_b + 1];
    let mut ax = Vec::with_capacity(n_b);
    let mut ax_f32 = Vec::with_capacity(n_b);
    let mut avf = Vec::with_capacity(n_b);
    let mut avh = Vec::with_capacity(n_b);
    let mut pf_mf: Vec<f64> = Vec::new();
    let mut pf_mh: Vec<f64> = Vec::new();
    let mut pf_efo: Vec<f64> = Vec::new();
    let mut pf_eho: Vec<f64> = Vec::new();
    let mut pf2_mf: Vec<f64> = Vec::new();
    let mut pf2_mh: Vec<f64> = Vec::new();
    let mut nz_f_off: Vec<usize> = Vec::with_capacity(n_b + 1);
    let mut nz_f_v: Vec<u16> = Vec::new();
    let mut nz_f_m: Vec<f64> = Vec::new();
    let mut nz_f_lfo: Vec<f64> = Vec::new();
    let mut nz_h_off: Vec<usize> = Vec::with_capacity(n_b + 1);
    let mut nz_h_v: Vec<u16> = Vec::new();
    let mut nz_h_m: Vec<f64> = Vec::new();
    let mut nz_h_lho: Vec<f64> = Vec::new();
    let mut amf_f32: Vec<f32> = Vec::new();
    let mut amh_f32: Vec<f32> = Vec::new();
    let mut alfo_f32: Vec<f32> = Vec::new();
    let mut alho_f32: Vec<f32> = Vec::new();
    let mut lut_pair: [[f32; 8]; 512] = [[0.0f32; 8]; 512];

    let mut moves_used = 0usize;
    let mut x_new_or: Vec<f64> = Vec::new();
    for outer_pass in 0..2usize {
        let stage_b_cap = if outer_pass == 0 {
            eff_max_2opt_iters
        } else {
            eff_max_2opt_iters.min(moves_used + 8)
        };
    while moves_used < stage_b_cap {
        let (tot_len, decay_f, decay_h) = build_state(
            &perm,
            &bin_order,
            true,
            &mut ctg_b,
            &mut ctg_x,
            &mut x,
            &mut mf,
            &mut mh,
            &mut vf,
            &mut vh,
            &mut log_ff,
            &mut ff_mat,
            &mut log_fh,
            &mut fh_mat,
        );

        act_bins.clear();
        bin_to_act[0] = 0;
        for b in 0..n_b {
            if vf[b] > 0.0 || vh[b] > 0.0 {
                act_bins.push(b);
            }
            bin_to_act[b + 1] = act_bins.len();
        }
        let na = act_bins.len();
        if na < 2 {
            break;
        }
        let s1 = na + 1;
        ax.clear();
        ax_f32.clear();
        avf.clear();
        avh.clear();
        for &bi in &act_bins {
            ax.push(x[bi]);
            ax_f32.push(x[bi] as f32);
            avf.push(vf[bi]);
            avh.push(vh[bi]);
        }
        pf_mf.resize(na * s1, 0.0);
        pf_mh.resize(na * s1, 0.0);
        pf_efo.resize(na * s1, 0.0);
        pf_eho.resize(na * s1, 0.0);
        pf2_mf.resize(s1 * s1, 0.0);
        pf2_mh.resize(s1 * s1, 0.0);

        nz_f_off.clear();
        nz_f_v.clear();
        nz_f_m.clear();
        nz_f_lfo.clear();
        nz_h_off.clear();
        nz_h_v.clear();
        nz_h_m.clear();
        nz_h_lho.clear();
        nz_f_off.push(0);
        nz_h_off.push(0);

        for u in 0..na {
            let bi = act_bins[u];
            let src_row = bi * n_b;
            let pf_row = u * s1;
            pf_mf[pf_row] = 0.0;
            pf_mh[pf_row] = 0.0;
            pf_efo[pf_row] = 0.0;
            pf_eho[pf_row] = 0.0;
            let mut acc_mf = 0.0f64;
            let mut acc_mh = 0.0f64;
            let mut acc_efo = 0.0f64;
            let mut acc_eho = 0.0f64;
            for v in 0..na {
                let bj = act_bins[v];
                let mfv = mf[src_row + bj];
                let mhv = mh[src_row + bj];
                let ffv = ff_mat[src_row + bj];
                let fhv = fh_mat[src_row + bj];
                if mfv > 0.0 {
                    nz_f_v.push(v as u16);
                    nz_f_m.push(mfv);
                    nz_f_lfo.push(log_ff[src_row + bj]);
                }
                if mhv > 0.0 {
                    nz_h_v.push(v as u16);
                    nz_h_m.push(mhv);
                    nz_h_lho.push(log_fh[src_row + bj]);
                }
                acc_mf += mfv;
                acc_mh += mhv;
                acc_efo += ffv * avf[v];
                acc_eho += fhv * avh[v];
                pf_mf[pf_row + v + 1] = acc_mf;
                pf_mh[pf_row + v + 1] = acc_mh;
                pf_efo[pf_row + v + 1] = acc_efo;
                pf_eho[pf_row + v + 1] = acc_eho;
            }
            nz_f_off.push(nz_f_v.len());
            nz_h_off.push(nz_h_v.len());
        }
        for c in 0..s1 {
            pf2_mf[c] = 0.0;
            pf2_mh[c] = 0.0;
        }
        for u in 0..na {
            let prev_r = u * s1;
            let cur_r = (u + 1) * s1;
            let pf_r = u * s1;
            for c in 0..s1 {
                pf2_mf[cur_r + c] = pf2_mf[prev_r + c] + pf_mf[pf_r + c];
                pf2_mh[cur_r + c] = pf2_mh[prev_r + c] + pf_mh[pf_r + c];
            }
        }

        let same_lut = decay_f.use_lut
            && decay_h.use_lut
            && decay_f.u_lo == decay_h.u_lo
            && decay_f.inv_step == decay_h.inv_step;
        let u_lo_f32 = decay_f.u_lo as f32;
        let inv_step_f32 = decay_f.inv_step as f32;

        let f32_lut_ok = same_lut
            && decay_f.lut_f.iter().all(|&v| v == 0.0 || (v >= 1e-30 && v <= 1e30))
            && decay_h.lut_f.iter().all(|&v| v == 0.0 || (v >= 1e-30 && v <= 1e30))
            && decay_f.lut_logf.iter().all(|&v| v.is_finite())
            && decay_h.lut_logf.iter().all(|&v| v.is_finite());
        let use_fused_dense = f32_lut_ok && (nz_f_v.len() + nz_h_v.len()) * 8 >= na * na;
        if use_fused_dense {
            for t in 0..512 {
                lut_pair[t] = [
                    decay_f.lut_f[t] as f32,
                    decay_f.lut_f_diff[t] as f32,
                    decay_h.lut_f[t] as f32,
                    decay_h.lut_f_diff[t] as f32,
                    decay_f.lut_logf[t] as f32,
                    decay_f.lut_logf_diff[t] as f32,
                    decay_h.lut_logf[t] as f32,
                    decay_h.lut_logf_diff[t] as f32,
                ];
            }
            let nn = na * na;
            amf_f32.resize(nn, 0.0);
            amh_f32.resize(nn, 0.0);
            alfo_f32.resize(nn, 0.0);
            alho_f32.resize(nn, 0.0);
            for u in 0..na {
                let bi = act_bins[u];
                let src_row = bi * n_b;
                let dst_row = u * na;
                for v in 0..na {
                    let bj = act_bins[v];
                    let sidx = src_row + bj;
                    let didx = dst_row + v;
                    amf_f32[didx] = mf[sidx] as f32;
                    amh_f32[didx] = mh[sidx] as f32;
                    alfo_f32[didx] = log_ff[sidx] as f32;
                    alho_f32[didx] = log_fh[sidx] as f32;
                }
            }
        }

        let eval_a = |a: usize,
                      ef1: &mut [f64],
                      eh1: &mut [f64],
                      ef2: &mut [f64],
                      eh2: &mut [f64]|
         -> Option<(f64, usize, usize, usize, usize)> {
            let (ba, sa) = (ctg_b[a].0, ctg_x[a].0);
            let a_act_lo = bin_to_act[ba];
            let a_act_hi = bin_to_act[ctg_b[a].1];
            if a_act_lo == a_act_hi {
                return None;
            }
            let b_lim = if eff_max_span_contigs == 0 || sa <= 2_000_000.0 {
                n_c
            } else {
                n_c.min(a + eff_max_span_contigs)
            };
            let mut local_best: Option<(f64, usize, usize, usize, usize)> = None;
            // For terminal arms (starting or ending within 2 Mb of a chromosome tip), allow spans
            // up to 0.85 * tot_len because flipping a >55% terminal arm (`[rev(A) | B]`) is NOT
            // topologically equivalent to flipping the shorter complementary arm (`[A | rev(B)]`).
            // Also ensure the right-terminal arm (`b = n_c - 1`) is evaluated even when `b_lim < n_c`.
            let max_term_frac = p.max_span_frac.max(0.85);
            let mut b_idx = a;
            while b_idx < n_c {
                let b = b_idx;
                if b + 1 < b_lim {
                    b_idx += 1;
                } else if b_idx + 1 < n_c {
                    // Jump directly to right-terminal suffix contigs (within 2 Mb of chromosome end)
                    let mut next_b = b_idx + 1;
                    while next_b + 1 < n_c && (tot_len - ctg_x[next_b].1) > 2_000_000.0 {
                        next_b += 1;
                    }
                    b_idx = next_b;
                } else {
                    b_idx = n_c;
                }
                let (bb, eb) = (ctg_b[b].1, ctg_x[b].1);
                if bb - ba < 2 || (ba == 0 && bb == n_b) {
                    continue;
                }
                let span_bp = eb - sa;
                let is_term_arm = sa <= 2_000_000.0 || (tot_len - eb) <= 2_000_000.0;
                if a < b {
                    if span_bp > max_term_frac * tot_len {
                        break;
                    }
                    if !is_term_arm && span_bp > p.max_span_frac * tot_len {
                        continue;
                    }
                }
                if p.max_span_contigs > 0 && b > a + p.max_span_contigs {
                    let is_term = is_term_arm || a < 8 || (b + 8) >= n_c;
                    let is_macro = (ctg_x[a].1 - ctg_x[a].0) >= 300_000.0
                        && (ctg_x[b].1 - ctg_x[b].0) >= 300_000.0;
                    if !is_term && !is_macro {
                        continue;
                    }
                }
                if bin_to_act[ctg_b[b].0] == bin_to_act[bb] {
                    continue;
                }
                let aba = a_act_lo;
                let abb = bin_to_act[bb];
                if aba >= abb || (aba == 0 && abb == na) {
                    continue;
                }

                // O(1) exact total cross-boundary contacts via 2D prefix sums
                let tot_in_f = pf2_mf[abb * s1 + na] - pf2_mf[aba * s1 + na];
                let tot_box_f = pf2_mf[abb * s1 + abb]
                    - pf2_mf[aba * s1 + abb]
                    - pf2_mf[abb * s1 + aba]
                    + pf2_mf[aba * s1 + aba];
                let tot_of = tot_in_f - tot_box_f;
                if tot_of < p.opt_min_pairs {
                    continue;
                }
                let tot_in_h = pf2_mh[abb * s1 + na] - pf2_mh[aba * s1 + na];
                let tot_box_h = pf2_mh[abb * s1 + abb]
                    - pf2_mh[aba * s1 + abb]
                    - pf2_mh[abb * s1 + aba]
                    + pf2_mh[aba * s1 + aba];
                let tot_oh = tot_in_h - tot_box_h;
                if tot_oh < p.opt_min_pairs {
                    continue;
                }

                ef2[..aba].fill(0.0);
                eh2[..aba].fill(0.0);
                ef2[abb..na].fill(0.0);
                eh2[abb..na].fill(0.0);

                let sum_se = sa + eb;
                let mut sum_mf_dl = 0.0f64;
                let mut sum_mh_dl = 0.0f64;
                let mut eff_f = 0.0f64;
                let mut eff_h = 0.0f64;

                if use_fused_dense {
                    for u in aba..abb {
                        let xr = sum_se - ax[u];
                        let xr_f32 = xr as f32;
                        let xr_plus_d0 = xr_f32 + (p.d0 as f32);
                        let d0_minus_xr = (p.d0 as f32) - xr_f32;
                        let vif = avf[u];
                        let vih = avh[u];
                        let u_row = u * na;

                        let (l_efn, l_ehn, l_mf, l_mh, l_ef, l_eh) = if aba > 0 {
                            accum_dense_lut_side_fused(
                                true,
                                xr_plus_d0,
                                d0_minus_xr,
                                u_lo_f32,
                                inv_step_f32,
                                vif,
                                vih,
                                &ax_f32[..aba],
                                &avf[..aba],
                                &avh[..aba],
                                &amf_f32[u_row..u_row + aba],
                                &amh_f32[u_row..u_row + aba],
                                &alfo_f32[u_row..u_row + aba],
                                &alho_f32[u_row..u_row + aba],
                                &lut_pair,
                                &mut ef2[..aba],
                                &mut eh2[..aba],
                            )
                        } else {
                            (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
                        };
                        let (r_efn, r_ehn, r_mf, r_mh, r_ef, r_eh) = if abb < na {
                            accum_dense_lut_side_fused(
                                false,
                                xr_plus_d0,
                                d0_minus_xr,
                                u_lo_f32,
                                inv_step_f32,
                                vif,
                                vih,
                                &ax_f32[abb..na],
                                &avf[abb..na],
                                &avh[abb..na],
                                &amf_f32[u_row + abb..u_row + na],
                                &amh_f32[u_row + abb..u_row + na],
                                &alfo_f32[u_row + abb..u_row + na],
                                &alho_f32[u_row + abb..u_row + na],
                                &lut_pair,
                                &mut ef2[abb..na],
                                &mut eh2[abb..na],
                            )
                        } else {
                            (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
                        };
                        ef1[u] = l_efn + r_efn;
                        eh1[u] = l_ehn + r_ehn;
                        sum_mf_dl += l_mf + r_mf;
                        sum_mh_dl += l_mh + r_mh;
                        eff_f += l_ef + r_ef;
                        eff_h += l_eh + r_eh;
                    }
                } else if same_lut {
                    for u in aba..abb {
                        let xr = sum_se - ax[u];
                        let xr_f32 = xr as f32;
                        let xr_plus_d0 = xr_f32 + (p.d0 as f32);
                        let d0_minus_xr = (p.d0 as f32) - xr_f32;
                        let vif = avf[u];
                        let vih = avh[u];

                        let (l_efn, l_ehn) = if aba > 0 {
                            accum_dense_lut_side(
                                true,
                                xr_plus_d0,
                                d0_minus_xr,
                                u_lo_f32,
                                inv_step_f32,
                                vif,
                                vih,
                                &ax_f32[..aba],
                                &avf[..aba],
                                &avh[..aba],
                                &decay_f.lut_f,
                                &decay_f.lut_f_diff,
                                &decay_h.lut_f,
                                &decay_h.lut_f_diff,
                                &mut ef2[..aba],
                                &mut eh2[..aba],
                            )
                        } else {
                            (0.0, 0.0)
                        };
                        let (r_efn, r_ehn) = if abb < na {
                            accum_dense_lut_side(
                                false,
                                xr_plus_d0,
                                d0_minus_xr,
                                u_lo_f32,
                                inv_step_f32,
                                vif,
                                vih,
                                &ax_f32[abb..na],
                                &avf[abb..na],
                                &avh[abb..na],
                                &decay_f.lut_f,
                                &decay_f.lut_f_diff,
                                &decay_h.lut_f,
                                &decay_h.lut_f_diff,
                                &mut ef2[abb..na],
                                &mut eh2[abb..na],
                            )
                        } else {
                            (0.0, 0.0)
                        };
                        ef1[u] = l_efn + r_efn;
                        eh1[u] = l_ehn + r_ehn;

                        // Sparse CSR non-zero loop for observed fit contacts
                        for k in nz_f_off[u]..nz_f_off[u + 1] {
                            let v = nz_f_v[k] as usize;
                            if v >= aba && v < abb {
                                continue;
                            }
                            let dn = (xr - ax[v]).abs() + p.d0;
                            let lfn_f = decay_f.eval_log_from_u(fast_ln_f64(dn));
                            let dl_f = lfn_f - nz_f_lfo[k];
                            let mfv = nz_f_m[k];
                            sum_mf_dl += mfv * dl_f;
                            eff_f += mfv * dl_f.abs();
                        }
                        // Sparse CSR non-zero loop for observed held contacts
                        for k in nz_h_off[u]..nz_h_off[u + 1] {
                            let v = nz_h_v[k] as usize;
                            if v >= aba && v < abb {
                                continue;
                            }
                            let dn = (xr - ax[v]).abs() + p.d0;
                            let lfn_h = decay_h.eval_log_from_u(fast_ln_f64(dn));
                            let dl_h = lfn_h - nz_h_lho[k];
                            let mhv = nz_h_m[k];
                            sum_mh_dl += mhv * dl_h;
                            eff_h += mhv * dl_h.abs();
                        }
                    }
                } else {
                    for u in aba..abb {
                        let xr = sum_se - ax[u];
                        let vif = avf[u];
                        let vih = avh[u];
                        let mut s_efn = 0.0f64;
                        let mut s_ehn = 0.0f64;
                        for v in 0..aba {
                            let dn = (xr - ax[v]) + p.d0;
                            let ld = fast_ln_f64(dn);
                            let (_, fnv_f) = decay_f.eval_from_log(dn, ld);
                            let (_, fnv_h) = decay_h.eval_from_log(dn, ld);
                            s_efn += fnv_f * avf[v];
                            s_ehn += fnv_h * avh[v];
                            ef2[v] += vif * fnv_f;
                            eh2[v] += vih * fnv_h;
                        }
                        for v in abb..na {
                            let dn = (ax[v] - xr) + p.d0;
                            let ld = fast_ln_f64(dn);
                            let (_, fnv_f) = decay_f.eval_from_log(dn, ld);
                            let (_, fnv_h) = decay_h.eval_from_log(dn, ld);
                            s_efn += fnv_f * avf[v];
                            s_ehn += fnv_h * avh[v];
                            ef2[v] += vif * fnv_f;
                            eh2[v] += vih * fnv_h;
                        }
                        ef1[u] = s_efn;
                        eh1[u] = s_ehn;
                        for k in nz_f_off[u]..nz_f_off[u + 1] {
                            let v = nz_f_v[k] as usize;
                            if v >= aba && v < abb {
                                continue;
                            }
                            let dn = (xr - ax[v]).abs() + p.d0;
                            let lfn_f = decay_f.eval_log_from_u(fast_ln_f64(dn));
                            let dl_f = lfn_f - nz_f_lfo[k];
                            let mfv = nz_f_m[k];
                            sum_mf_dl += mfv * dl_f;
                            eff_f += mfv * dl_f.abs();
                        }
                        for k in nz_h_off[u]..nz_h_off[u + 1] {
                            let v = nz_h_v[k] as usize;
                            if v >= aba && v < abb {
                                continue;
                            }
                            let dn = (xr - ax[v]).abs() + p.d0;
                            let lfn_h = decay_h.eval_log_from_u(fast_ln_f64(dn));
                            let dl_h = lfn_h - nz_h_lho[k];
                            let mhv = nz_h_m[k];
                            sum_mh_dl += mhv * dl_h;
                            eff_h += mhv * dl_h.abs();
                        }
                    }
                }

                let mut pen_f1 = 0.0f64;
                let mut pen_h1 = 0.0f64;
                for u in aba..abb {
                    let pf_r = u * s1;
                    let of_u = pf_mf[pf_r + na] - (pf_mf[pf_r + abb] - pf_mf[pf_r + aba]);
                    if of_u > 0.0 && ef1[u] > 0.0 {
                        let efo_u = pf_efo[pf_r + na] - (pf_efo[pf_r + abb] - pf_efo[pf_r + aba]);
                        if efo_u > 0.0 {
                            pen_f1 += of_u * (ef1[u] / efo_u).ln();
                        }
                    }
                    let oh_u = pf_mh[pf_r + na] - (pf_mh[pf_r + abb] - pf_mh[pf_r + aba]);
                    if oh_u > 0.0 && eh1[u] > 0.0 {
                        let eho_u = pf_eho[pf_r + na] - (pf_eho[pf_r + abb] - pf_eho[pf_r + aba]);
                        if eho_u > 0.0 {
                            pen_h1 += oh_u * (eh1[u] / eho_u).ln();
                        }
                    }
                }
                let mut pen_f2 = 0.0f64;
                let mut pen_h2 = 0.0f64;
                for v in 0..aba {
                    let pf_r = v * s1;
                    let of_v = pf_mf[pf_r + abb] - pf_mf[pf_r + aba];
                    if of_v > 0.0 && ef2[v] > 0.0 {
                        let efo_v = pf_efo[pf_r + abb] - pf_efo[pf_r + aba];
                        if efo_v > 0.0 {
                            pen_f2 += of_v * (ef2[v] / efo_v).ln();
                        }
                    }
                    let oh_v = pf_mh[pf_r + abb] - pf_mh[pf_r + aba];
                    if oh_v > 0.0 && eh2[v] > 0.0 {
                        let eho_v = pf_eho[pf_r + abb] - pf_eho[pf_r + aba];
                        if eho_v > 0.0 {
                            pen_h2 += oh_v * (eh2[v] / eho_v).ln();
                        }
                    }
                }
                for v in abb..na {
                    let pf_r = v * s1;
                    let of_v = pf_mf[pf_r + abb] - pf_mf[pf_r + aba];
                    if of_v > 0.0 && ef2[v] > 0.0 {
                        let efo_v = pf_efo[pf_r + abb] - pf_efo[pf_r + aba];
                        if efo_v > 0.0 {
                            pen_f2 += of_v * (ef2[v] / efo_v).ln();
                        }
                    }
                    let oh_v = pf_mh[pf_r + abb] - pf_mh[pf_r + aba];
                    if oh_v > 0.0 && eh2[v] > 0.0 {
                        let eho_v = pf_eho[pf_r + abb] - pf_eho[pf_r + aba];
                        if eho_v > 0.0 {
                            pen_h2 += oh_v * (eh2[v] / eho_v).ln();
                        }
                    }
                }

                let ll_f = (sum_mf_dl - pen_f1).min(sum_mf_dl - pen_f2);
                let ll_h = (sum_mh_dl - pen_h1).min(sum_mh_dl - pen_h2);
                if ll_f <= 0.0 || ll_h <= 0.0 {
                    continue;
                }
                let sc = ll_f.min(ll_h);
                let lpr = (ll_f / tot_of).min(ll_h / tot_oh);
                let cons = (ll_f / (eff_f + 1e-9)).min(ll_h / (eff_h + 1e-9));
                if sc < p.opt_min_gain
                    || lpr < p.opt_min_ll_per_read
                    || cons < p.opt_min_cons
                {
                    continue;
                }
                let better = match local_best {
                    None => true,
                    Some((bsc, _, _, _, _)) => sc > bsc,
                };
                if better {
                    if macro_terminal_seam_opposes_reversal(
                        ba,
                        bb,
                        sa,
                        eb,
                        tot_len,
                        &x,
                        &bin_order,
                        mf0,
                        mh0,
                        &vf0,
                        &vh0,
                        n_b,
                    ) {
                        continue;
                    }
                    if let Some((mf_q1, mh_q1)) = q1_guard {
                        if q1_contradicts_reversal(
                            ba,
                            bb,
                            sa,
                            eb,
                            &x,
                            &bin_order,
                            mf_q1,
                            mh_q1,
                            &vf_q1_0,
                            &vh_q1_0,
                            n_b,
                            p.d0,
                            &decay_f,
                            &decay_h,
                            tot_of,
                            tot_oh,
                        ) {
                            continue;
                        }
                    }
                    local_best = Some((sc, a, b, ba, bb));
                }
            }
            local_best
        };

        let mut cands_b: Vec<(f64, usize, usize, usize, usize)> = if n_c >= 24 && na >= 48 {
            // Schedule heavy terminal / wide-span `a` rows first with 1-item work-stealing granularity
            // so Rayon threads never straggle on terminal chunks.
            let mut a_order: Vec<usize> = (0..n_c).collect();
            a_order.sort_by_key(|&a| {
                let is_t = ctg_x[a].0 <= 2_000_000.0 || a < 8 || (a + 8) >= n_c;
                let est_b = if eff_max_span_contigs == 0 || ctg_x[a].0 <= 2_000_000.0 {
                    n_c - a
                } else {
                    (n_c - a).min(eff_max_span_contigs)
                };
                std::cmp::Reverse((is_t as usize, est_b))
            });
            a_order
                .into_par_iter()
                .with_max_len(1)
                .fold(
                    || {
                        (
                            Vec::new(),
                            vec![0.0f64; na],
                            vec![0.0f64; na],
                            vec![0.0f64; na],
                            vec![0.0f64; na],
                        )
                    },
                    |(mut acc, mut ef1, mut eh1, mut ef2, mut eh2), a| {
                        if let Some(cand) = eval_a(a, &mut ef1, &mut eh1, &mut ef2, &mut eh2) {
                            acc.push(cand);
                        }
                        (acc, ef1, eh1, ef2, eh2)
                    },
                )
                .map(|(acc, _, _, _, _)| acc)
                .reduce(Vec::new, |mut a_v, mut b_v| {
                    a_v.append(&mut b_v);
                    a_v
                })
        } else {
            let mut acc = Vec::new();
            for a in 0..n_c {
                if let Some(cand) = eval_a(a, &mut ef_n1, &mut eh_n1, &mut ef_n2, &mut eh_n2) {
                    acc.push(cand);
                }
            }
            acc
        };

        if cands_b.is_empty() {
            break;
        }
        cands_b.sort_by(|x, y| {
            y.0.partial_cmp(&x.0)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| (x.1, x.2).cmp(&(y.1, y.2)))
        });

        let (_, a0, b0, ba0, bb0) = cands_b[0];
        let sa0 = ctg_x[a0].0;
        let eb0 = ctg_x[b0].1;
        perm[a0..=b0].reverse();
        for item in &mut perm[a0..=b0] {
            item.1 = !item.1;
        }
        bin_order[ba0..bb0].reverse();
        let sum_se0 = sa0 + eb0;
        for xi in &mut x[ba0..bb0] {
            *xi = sum_se0 - *xi;
        }
        x[ba0..bb0].reverse();
        if a0 == b0 {
            n_flips += 1;
        } else {
            n_revs += 1;
        }
        moves_used += 1;

        // Batch additional well-separated local moves (<= 2 Mb, <= 12 contigs, >= 3 Mb apart)
        // discovered in the same scan, with exact live re-verification against mutated `x` and
        // `bin_order` (+ q1 guard) before committing each move.
        if n_c >= 32
            && moves_used < eff_max_2opt_iters
            && (eb0 - sa0) <= 2_000_000.0
            && (b0 - a0) <= 12
        {
            let mut applied: Vec<(usize, usize, f64, f64)> = vec![(a0, b0, sa0, eb0)];
            let mut batch_extra = 0usize;
            for &(_, a, b, ba, bb) in &cands_b[1..] {
                if moves_used >= eff_max_2opt_iters || batch_extra >= 7 {
                    break;
                }
                let sa = ctg_x[a].0;
                let eb = ctg_x[b].1;
                if (eb - sa) > 2_000_000.0 || (b - a) > 12 {
                    continue;
                }
                let separated = applied.iter().all(|&(pa, pb, psa, peb)| {
                    (b + 2 < pa || a > pb + 2)
                        && (eb + 3_000_000.0 < psa || sa > peb + 3_000_000.0)
                });
                if !separated {
                    continue;
                }
                if !verify_reversal_live(
                    ba,
                    bb,
                    sa,
                    eb,
                    tot_len,
                    &x,
                    &bin_order,
                    mf0,
                    mh0,
                    &vf0,
                    &vh0,
                    n_b,
                    p,
                    &decay_f,
                    &decay_h,
                    q1_guard,
                    &vf_q1_0,
                    &vh_q1_0,
                ) {
                    continue;
                }
                perm[a..=b].reverse();
                for item in &mut perm[a..=b] {
                    item.1 = !item.1;
                }
                bin_order[ba..bb].reverse();
                let sum_se_k = sa + eb;
                for xi in &mut x[ba..bb] {
                    *xi = sum_se_k - *xi;
                }
                x[ba..bb].reverse();
                if a == b {
                    n_flips += 1;
                } else {
                    n_revs += 1;
                }
                moves_used += 1;
                batch_extra += 1;
                applied.push((a, b, sa, eb));
            }
        }
    }

    // Stage C: General Contig-level Or-opt (`k = 1..=3` contiguous contigs, +/- orientation)
    // relocation under sub-contig binned Profile-Poisson with exact branch-and-bound full-chromosome
    // symmetric verification.
    //   - Pure-q1 (`q1_guard.is_none()`) & low-q1 primary hybrid (`q1_guard.is_some() && allow_stage_a`):
    //     evaluates segments up to `0.45 * tot_len` (no 1.5 Mb cap), with exact `q1` veto in hybrid mode.
    //   - High-q1 Stage-2 hybrid follow-up (`q1_guard.is_some() && !allow_stage_a`):
    //     only targets locally q1-sparse segments (`q1_inter < 40` or `< 20%` of hybrid contacts) + `q1` veto
    //     so Stage 2 repairs q1 blind spots without overriding Stage-1 high-q1 placements.
    let mut or_moves_pass = 0usize;
    if allow_stage_c && outer_pass == 0 && n_c >= 3 {
        let low_q1_only = q1_guard.is_some() && !allow_stage_a;
        let min_or_a_base: f64 = if q1_guard.is_some() { 80.0 } else { 60.0 };
        let min_or_cons = p.opt_min_cons.max(0.055);
        x_new_or.resize(n_b, 0.0);
        let mut or_iter_done = 0usize;
        let max_or_iters = 16usize;
        while or_iter_done < max_or_iters {
            or_iter_done += 1;
            let (tot_len, decay_f, decay_h) = build_state(
                &perm,
                &bin_order,
                true,
                &mut ctg_b,
                &mut ctg_x,
                &mut x,
                &mut mf,
                &mut mh,
                &mut vf,
                &mut vh,
                &mut log_ff,
                &mut ff_mat,
                &mut log_fh,
                &mut fh_mat,
            );

            let mut ctg_v = vec![0.0f64; n_c];
            let mut bin_ctg = vec![0usize; n_b];
            for ci in 0..n_c {
                let (b0, b1) = ctg_b[ci];
                let mut vs = 0.0f64;
                for b in b0..b1 {
                    vs += vf[b] + vh[b];
                    bin_ctg[b] = ci;
                }
                ctg_v[ci] = vs;
            }
            let mut eo_f0 = vec![0.0f64; n_b];
            let mut eo_h0 = vec![0.0f64; n_b];
            let mut oi_f0 = vec![0.0f64; n_b];
            let mut oi_h0 = vec![0.0f64; n_b];
            for i in 0..n_b {
                if vf[i] <= 0.0 && vh[i] <= 0.0 {
                    continue;
                }
                let ci = bin_ctg[i];
                let row = i * n_b;
                let mut ef = 0.0f64;
                let mut eh = 0.0f64;
                let mut of = 0.0f64;
                let mut oh = 0.0f64;
                for j in 0..n_b {
                    if bin_ctg[j] == ci {
                        continue;
                    }
                    let vjf = vf[j];
                    let vjh = vh[j];
                    if vjf <= 0.0 && vjh <= 0.0 {
                        continue;
                    }
                    ef += ff_mat[row + j] * vjf;
                    eh += fh_mat[row + j] * vjh;
                    of += mf[row + j];
                    oh += mh[row + j];
                }
                eo_f0[i] = ef;
                eo_h0[i] = eh;
                oi_f0[i] = of;
                oi_h0[i] = oh;
            }

            let eval_or_seg = |(a, seg_k): (usize, usize)| -> Vec<(f64, usize, usize, usize, bool)> {
                let mut out_cands = Vec::new();
                if a + seg_k > n_c || seg_k == 0 || seg_k >= n_c {
                    return out_cands;
                }
                let ba = ctg_b[a].0;
                let bb = ctg_b[a + seg_k - 1].1;
                if ba >= bb || (bb - ba) >= n_b {
                    return out_cands;
                }
                let sa = ctg_x[a].0;
                let ea = ctg_x[a + seg_k - 1].1;
                let seg_bp = ea - sa;
                if seg_bp > 0.45 * tot_len {
                    return out_cands;
                }

                // Exact segment-external baseline for `u in ba..bb` (subtracts internal cross-contig
                // pairs when `seg_k >= 2`, whose distances remain invariant under segment relocation).
                let span_a = bb - ba;
                let mut oi_f_seg = vec![0.0f64; span_a];
                let mut oi_h_seg = vec![0.0f64; span_a];
                let mut eo_f_seg = vec![0.0f64; span_a];
                let mut eo_h_seg = vec![0.0f64; span_a];
                let mut tot_of_a = 0.0f64;
                let mut tot_oh_a = 0.0f64;
                if seg_k == 1 {
                    for ii in 0..span_a {
                        let u = ba + ii;
                        oi_f_seg[ii] = oi_f0[u];
                        oi_h_seg[ii] = oi_h0[u];
                        eo_f_seg[ii] = eo_f0[u];
                        eo_h_seg[ii] = eo_h0[u];
                        tot_of_a += oi_f0[u];
                        tot_oh_a += oi_h0[u];
                    }
                } else {
                    for ii in 0..span_a {
                        let u = ba + ii;
                        let cu = bin_ctg[u];
                        let row = u * n_b;
                        let mut of_sub = 0.0f64;
                        let mut oh_sub = 0.0f64;
                        let mut ef_sub = 0.0f64;
                        let mut eh_sub = 0.0f64;
                        for j in ba..bb {
                            if bin_ctg[j] == cu {
                                continue;
                            }
                            of_sub += mf[row + j];
                            oh_sub += mh[row + j];
                            ef_sub += ff_mat[row + j] * vf[j];
                            eh_sub += fh_mat[row + j] * vh[j];
                        }
                        oi_f_seg[ii] = (oi_f0[u] - of_sub).max(0.0);
                        oi_h_seg[ii] = (oi_h0[u] - oh_sub).max(0.0);
                        eo_f_seg[ii] = (eo_f0[u] - ef_sub).max(0.0);
                        eo_h_seg[ii] = (eo_h0[u] - eh_sub).max(0.0);
                        tot_of_a += oi_f_seg[ii];
                        tot_oh_a += oi_h_seg[ii];
                    }
                }
                if tot_of_a < p.opt_min_pairs || tot_oh_a < p.opt_min_pairs {
                    return out_cands;
                }

                let mut q1_inter = 0.0f64;
                if let Some((mf_q1, mh_q1)) = q1_guard {
                    for i in ba..bb {
                        let bi = bin_order[i];
                        let q1_row = bi * n_b;
                        for j in (0..ba).chain(bb..n_b) {
                            let bj = bin_order[j];
                            q1_inter += mf_q1[q1_row + bj] + mh_q1[q1_row + bj];
                        }
                    }
                    if low_q1_only && q1_inter >= 40.0 && q1_inter >= 0.20 * (tot_of_a + tot_oh_a) {
                        return out_cands;
                    }
                }

                // Rank external target contigs by normalized contact affinity with segment `a..a+seg_k`
                let mut scored_c: Vec<(f64, usize)> = Vec::with_capacity(n_c);
                for c in 0..n_c {
                    if (c >= a && c < a + seg_k) || ctg_v[c] <= 0.0 {
                        continue;
                    }
                    let (cb0, cb1) = ctg_b[c];
                    let mut w_ac = 0.0f64;
                    for i in ba..bb {
                        let h_row = i * n_b;
                        for j in cb0..cb1 {
                            w_ac += mf[h_row + j] + mh[h_row + j];
                        }
                    }
                    if w_ac > 0.0 {
                        scored_c.push((w_ac / ctg_v[c].max(1.0).sqrt(), c));
                    }
                }
                if scored_c.is_empty() {
                    return out_cands;
                }
                scored_c.sort_by(|x, y| {
                    y.0.partial_cmp(&x.0)
                        .unwrap_or(std::cmp::Ordering::Equal)
                        .then_with(|| x.1.cmp(&y.1))
                });
                let peak_c = scored_c[0].1;
                let a_is_tip = a == 0 || (a + seg_k) == n_c;
                let allow_left_tip = a_is_tip || ctg_x[peak_c].0 <= 3_000_000.0;
                let allow_right_tip = a_is_tip || (tot_len - ctg_x[peak_c].1) <= 3_000_000.0;

                let mut cand_slots: Vec<usize> = Vec::with_capacity(if n_c <= 20 { n_c + 1 } else { 12 });
                if n_c <= 20 {
                    for q in 0..=n_c {
                        if q >= a && q <= a + seg_k {
                            continue;
                        }
                        if q == 0 && !allow_left_tip {
                            continue;
                        }
                        if q == n_c && !allow_right_tip {
                            continue;
                        }
                        cand_slots.push(q);
                    }
                } else {
                    scored_c.truncate(6);
                    for &(_, c) in &scored_c {
                        for q in [c, c + 1] {
                            if q >= a && q <= a + seg_k {
                                continue;
                            }
                            if q == 0 && !allow_left_tip {
                                continue;
                            }
                            if q == n_c && !allow_right_tip {
                                continue;
                            }
                            if !cand_slots.contains(&q) {
                                cand_slots.push(q);
                            }
                        }
                    }
                }
                if cand_slots.is_empty() {
                    return out_cands;
                }

                let min_sc_a = if seg_bp > 3_000_000.0 {
                    min_or_a_base.max(100.0)
                } else {
                    min_or_a_base
                };
                let shift = seg_bp + 100.0;
                let mut efn1_a = vec![0.0f64; span_a];
                let mut ehn1_a = vec![0.0f64; span_a];
                let mut q1_efo1 = vec![0.0f64; span_a];
                let mut q1_efn1 = vec![0.0f64; span_a];
                let mut q1_eho1 = vec![0.0f64; span_a];
                let mut q1_ehn1 = vec![0.0f64; span_a];
                let mut q1_of1 = vec![0.0f64; span_a];
                let mut q1_oh1 = vec![0.0f64; span_a];

                for &q in &cand_slots {
                    let bq = if q == n_c { n_b } else { ctg_b[q].0 };
                    let sq = if q == n_c { tot_len + 100.0 } else { ctg_x[q].0 };
                    let shift_lo = if q < a { bq } else { bb };
                    let shift_hi = if q < a { ba } else { bq };
                    let shift_delta = if q < a { shift } else { -shift };
                    let dest_x0 = if q < a { sq } else { sq - shift };

                    for flip_a in [false, true] {
                        // Do not duplicate Stage A cyclic rotations (`[A | rest] <-> [rest | A]`)
                        // or Stage B macro terminal-arm reversals (`[rest | rev(A)] = RC([A | rev(rest)])`):
                        // Stage A enforces 3-way, 4-corner, cis-seam, and sub-terminal anti-Rabl checks
                        // (and is intentionally disabled when `!allow_stage_a`), while Stage B enforces
                        // the 6 Mb near-seam anti-Rabl guard on macro `>= 10 Mb` terminal-arm reversals.
                        let left_to_right_tip = q > a + seg_k
                            && sa <= 2_000_000.0
                            && (if q == n_c {
                                0.0
                            } else {
                                tot_len - ctg_x[q - 1].1
                            }) <= 2_000_000.0;
                        let right_to_left_tip =
                            q < a && (tot_len - ea) <= 2_000_000.0 && sq <= 2_000_000.0;
                        if left_to_right_tip || right_to_left_tip {
                            if !flip_a && (seg_bp >= p.min_rot_arm_bp || !allow_stage_a) {
                                continue;
                            }
                            if flip_a && seg_bp >= 10_000_000.0 {
                                let (rest_b0, rest_b1, rest_x0, rest_x1) = if left_to_right_tip {
                                    (bb, bq, ea, if q == n_c { tot_len } else { ctg_x[q - 1].1 })
                                } else {
                                    (bq, ba, sq, ctg_x[a - 1].1)
                                };
                                let rest_bp = rest_x1 - rest_x0;
                                if rest_bp >= 10_000_000.0 {
                                    let max_term_frac = p.max_span_frac.max(0.85);
                                    if rest_bp <= max_term_frac * tot_len
                                        || macro_terminal_seam_opposes_reversal(
                                            rest_b0,
                                            rest_b1,
                                            rest_x0,
                                            rest_x1,
                                            tot_len,
                                            &x,
                                            &bin_order,
                                            mf0,
                                            mh0,
                                            &vf0,
                                            &vh0,
                                            n_b,
                                        )
                                    {
                                        continue;
                                    }
                                }
                            }
                        }
                        efn1_a.fill(0.0);
                        ehn1_a.fill(0.0);
                        let mut sum_mf_dl = 0.0f64;
                        let mut sum_mh_dl = 0.0f64;
                        let mut eff_f = 0.0f64;
                        let mut eff_h = 0.0f64;

                        for ii in 0..span_a {
                            let u = ba + ii;
                            let row = u * n_b;
                            let xu_n = if flip_a {
                                dest_x0 + (ea - x[u])
                            } else {
                                dest_x0 + (x[u] - sa)
                            };
                            for v in (0..ba).chain(bb..n_b) {
                                let vvf = vf[v];
                                let vvh = vh[v];
                                if vvf <= 0.0 && vvh <= 0.0 {
                                    continue;
                                }
                                let xv_n = if v >= shift_lo && v < shift_hi {
                                    x[v] + shift_delta
                                } else {
                                    x[v]
                                };
                                let dn = (xu_n - xv_n).abs() + p.d0;
                                let ld = fast_ln_f64(dn);
                                let (lfn_f, fn_f) = decay_f.eval_from_log(dn, ld);
                                let (lfn_h, fn_h) = decay_h.eval_from_log(dn, ld);
                                efn1_a[ii] += fn_f * vvf;
                                ehn1_a[ii] += fn_h * vvh;
                                let mfv = mf[row + v];
                                if mfv > 0.0 {
                                    let dl = lfn_f - log_ff[row + v];
                                    sum_mf_dl += mfv * dl;
                                    eff_f += mfv * dl.abs();
                                }
                                let mhv = mh[row + v];
                                if mhv > 0.0 {
                                    let dl = lfn_h - log_fh[row + v];
                                    sum_mh_dl += mhv * dl;
                                    eff_h += mhv * dl.abs();
                                }
                            }
                        }
                        let mut pf1 = 0.0f64;
                        let mut ph1 = 0.0f64;
                        for ii in 0..span_a {
                            if oi_f_seg[ii] > 0.0 && eo_f_seg[ii] > 0.0 && efn1_a[ii] > 0.0 {
                                pf1 += oi_f_seg[ii] * (efn1_a[ii] / eo_f_seg[ii]).ln();
                            }
                            if oi_h_seg[ii] > 0.0 && eo_h_seg[ii] > 0.0 && ehn1_a[ii] > 0.0 {
                                ph1 += oi_h_seg[ii] * (ehn1_a[ii] / eo_h_seg[ii]).ln();
                            }
                        }
                        let ll_f = sum_mf_dl - pf1;
                        let ll_h = sum_mh_dl - ph1;
                        let sc_a = ll_f.min(ll_h);
                        if sc_a < min_sc_a
                            || (ll_f / tot_of_a).min(ll_h / tot_oh_a) < 0.015
                            || (ll_f / (eff_f + 1e-9)).min(ll_h / (eff_h + 1e-9)) < min_or_cons
                        {
                            continue;
                        }

                        // q1 non-contradiction veto in hybrid mode
                        if let Some((mf_q1, mh_q1)) = q1_guard {
                            if q1_inter >= 10.0 {
                                q1_efo1.fill(0.0);
                                q1_efn1.fill(0.0);
                                q1_eho1.fill(0.0);
                                q1_ehn1.fill(0.0);
                                q1_of1.fill(0.0);
                                q1_oh1.fill(0.0);
                                let mut q1_smf = 0.0f64;
                                let mut q1_smh = 0.0f64;
                                let mut q1_tf = 0.0f64;
                                let mut q1_th = 0.0f64;
                                for ii in 0..span_a {
                                    let u = ba + ii;
                                    let bu = bin_order[u];
                                    let qrow = bu * n_b;
                                    let xu_o = x[u];
                                    let xu_n = if flip_a {
                                        dest_x0 + (ea - x[u])
                                    } else {
                                        dest_x0 + (x[u] - sa)
                                    };
                                    for v in (0..ba).chain(bb..n_b) {
                                        let bv = bin_order[v];
                                        let vvf = vf_q1_0[bv];
                                        let vvh = vh_q1_0[bv];
                                        if vvf <= 0.0 && vvh <= 0.0 {
                                            continue;
                                        }
                                        let xv_n = if v >= shift_lo && v < shift_hi {
                                            x[v] + shift_delta
                                        } else {
                                            x[v]
                                        };
                                        let d_o = (xu_o - x[v]).abs() + p.d0;
                                        let d_n = (xu_n - xv_n).abs() + p.d0;
                                        let lo_d = fast_ln_f64(d_o);
                                        let ln_d = fast_ln_f64(d_n);
                                        let (lfo_f, fo_f) = decay_f.eval_from_log(d_o, lo_d);
                                        let (lfn_f, fn_f) = decay_f.eval_from_log(d_n, ln_d);
                                        let (lfo_h, fo_h) = decay_h.eval_from_log(d_o, lo_d);
                                        let (lfn_h, fn_h) = decay_h.eval_from_log(d_n, ln_d);
                                        q1_efo1[ii] += fo_f * vvf;
                                        q1_efn1[ii] += fn_f * vvf;
                                        q1_eho1[ii] += fo_h * vvh;
                                        q1_ehn1[ii] += fn_h * vvh;
                                        let mfv = mf_q1[qrow + bv];
                                        if mfv > 0.0 {
                                            q1_of1[ii] += mfv;
                                            q1_tf += mfv;
                                            q1_smf += mfv * (lfn_f - lfo_f);
                                        }
                                        let mhv = mh_q1[qrow + bv];
                                        if mhv > 0.0 {
                                            q1_oh1[ii] += mhv;
                                            q1_th += mhv;
                                            q1_smh += mhv * (lfn_h - lfo_h);
                                        }
                                    }
                                }
                                let mut qp_f1 = 0.0f64;
                                let mut qp_h1 = 0.0f64;
                                for ii in 0..span_a {
                                    if q1_of1[ii] > 0.0 && q1_efo1[ii] > 0.0 && q1_efn1[ii] > 0.0 {
                                        qp_f1 += q1_of1[ii] * (q1_efn1[ii] / q1_efo1[ii]).ln();
                                    }
                                    if q1_oh1[ii] > 0.0 && q1_eho1[ii] > 0.0 && q1_ehn1[ii] > 0.0 {
                                        qp_h1 += q1_oh1[ii] * (q1_ehn1[ii] / q1_eho1[ii]).ln();
                                    }
                                }
                                let q1_ll_f = q1_smf - qp_f1;
                                let q1_ll_h = q1_smh - qp_h1;
                                if (q1_tf >= 10.0 && q1_ll_f < -15.0)
                                    || (q1_th >= 10.0 && q1_ll_h < -15.0)
                                    || (q1_tf + q1_th >= 10.0 && (q1_ll_f + q1_ll_h) < -20.0)
                                {
                                    continue;
                                }
                            }
                        }

                        out_cands.push((sc_a, a, seg_k, q, flip_a));
                    }
                }
                out_cands
            };

            let run_or_tasks = |tasks: Vec<(usize, usize)>| -> Vec<(f64, usize, usize, usize, bool)> {
                if tasks.len() >= 16 {
                    tasks.into_par_iter().flat_map_iter(eval_or_seg).collect()
                } else {
                    tasks.into_iter().flat_map(eval_or_seg).collect()
                }
            };

            // Search k=1..=3 together for small/medium chromosomes (<= 48 contigs); on larger
            // fragmented chromosomes, search & verify k=1 first and fall back to k=2..=3 whenever
            // no k=1 move passes exact full-chromosome verification.
            let mut en_f = vec![0.0f64; n_b];
            let mut en_h = vec![0.0f64; n_b];
            let mut verify_cands = |cands: &mut Vec<(f64, usize, usize, usize, bool)>|
                -> Option<(f64, usize, usize, usize, bool)> {
                if cands.is_empty() {
                    return None;
                }
                cands.sort_by(|x, y| {
                    y.0.partial_cmp(&x.0)
                        .unwrap_or(std::cmp::Ordering::Equal)
                        .then_with(|| (x.1, x.2, x.3, x.4).cmp(&(y.1, y.2, y.3, y.4)))
                });
                let mut best_move: Option<(f64, usize, usize, usize, bool)> = None;
                for &(sc_a, a, seg_k, q, flip_a) in cands.iter() {
                    if let Some((bsc, _, _, _, _)) = best_move {
                        if sc_a <= bsc {
                            break;
                        }
                    }
                    let ba = ctg_b[a].0;
                    let bb = ctg_b[a + seg_k - 1].1;
                    let sa = ctg_x[a].0;
                    let ea = ctg_x[a + seg_k - 1].1;
                    let seg_bp = ea - sa;
                    let shift = seg_bp + 100.0;
                    let bq = if q == n_c { n_b } else { ctg_b[q].0 };
                    let sq = if q == n_c { tot_len + 100.0 } else { ctg_x[q].0 };
                    x_new_or.copy_from_slice(&x);
                    let (l_rng, m_rng, r_rng) = if q < a {
                        for i in bq..ba {
                            x_new_or[i] = x[i] + shift;
                        }
                        for i in ba..bb {
                            x_new_or[i] = if flip_a {
                                sq + (ea - x[i])
                            } else {
                                sq + (x[i] - sa)
                            };
                        }
                        (0..bq, bq..ba, bb..n_b)
                    } else {
                        for i in bb..bq {
                            x_new_or[i] = x[i] - shift;
                        }
                        let dest_x0 = sq - shift;
                        for i in ba..bb {
                            x_new_or[i] = if flip_a {
                                dest_x0 + (ea - x[i])
                            } else {
                                dest_x0 + (x[i] - sa)
                            };
                        }
                        (0..ba, bb..bq, bq..n_b)
                    };

                    en_f.copy_from_slice(&eo_f0);
                    en_h.copy_from_slice(&eo_h0);
                    let mut full_smf = 0.0f64;
                    let mut full_smh = 0.0f64;
                    let mut full_eff_f = 0.0f64;
                    let mut full_eff_h = 0.0f64;

                    let mut accum_changed = |i: usize, j: usize| {
                        let vif = vf[i];
                        let vih = vh[i];
                        let vjf = vf[j];
                        let vjh = vh[j];
                        if (vif <= 0.0 && vih <= 0.0) || (vjf <= 0.0 && vjh <= 0.0) {
                            return;
                        }
                        let idx = i * n_b + j;
                        let dn = (x_new_or[i] - x_new_or[j]).abs() + p.d0;
                        let ld = fast_ln_f64(dn);
                        let (lfn_f, fn_f) = decay_f.eval_from_log(dn, ld);
                        let (lfn_h, fn_h) = decay_h.eval_from_log(dn, ld);
                        let df_f = fn_f - ff_mat[idx];
                        let df_h = fn_h - fh_mat[idx];
                        en_f[i] += df_f * vjf;
                        en_f[j] += df_f * vif;
                        en_h[i] += df_h * vjh;
                        en_h[j] += df_h * vih;
                        let mfv = mf[idx];
                        if mfv > 0.0 {
                            let dl = lfn_f - log_ff[idx];
                            full_smf += mfv * dl;
                            full_eff_f += mfv * dl.abs();
                        }
                        let mhv = mh[idx];
                        if mhv > 0.0 {
                            let dl = lfn_h - log_fh[idx];
                            full_smh += mhv * dl;
                            full_eff_h += mhv * dl.abs();
                        }
                    };

                    for i in ba..bb {
                        for j in (0..ba).chain(bb..n_b) {
                            accum_changed(i, j);
                        }
                    }
                    for i in l_rng.clone() {
                        for j in m_rng.clone() {
                            accum_changed(i, j);
                        }
                    }
                    for i in m_rng.clone() {
                        for j in r_rng.clone() {
                            accum_changed(i, j);
                        }
                    }

                    let mut full_pf = 0.0f64;
                    let mut full_ph = 0.0f64;
                    for i in 0..n_b {
                        if oi_f0[i] > 0.0 && eo_f0[i] > 0.0 && en_f[i] > 0.0 {
                            full_pf += oi_f0[i] * (en_f[i] / eo_f0[i]).ln();
                        }
                        if oi_h0[i] > 0.0 && eo_h0[i] > 0.0 && en_h[i] > 0.0 {
                            full_ph += oi_h0[i] * (en_h[i] / eo_h0[i]).ln();
                        }
                    }
                    let full_ll_f = full_smf - 0.5 * full_pf;
                    let full_ll_h = full_smh - 0.5 * full_ph;
                    let sc_full = full_ll_f.min(full_ll_h);
                    let min_full_gain = if seg_bp > 3_000_000.0 { 80.0 } else { 40.0 };
                    if sc_full < min_full_gain {
                        continue;
                    }
                    if seg_bp > 3_000_000.0 {
                        let full_cons = (full_ll_f / (full_eff_f + 1e-9)).min(full_ll_h / (full_eff_h + 1e-9));
                        if full_cons < 0.04 {
                            continue;
                        }
                    }
                    let sc = sc_a.min(sc_full);
                    if let Some((bsc, _, _, _, _)) = best_move {
                        if sc <= bsc {
                            continue;
                        }
                    }
                    best_move = Some((sc, a, seg_k, q, flip_a));
                }
                best_move
            };

            let mut seg_tasks: Vec<(usize, usize)> = Vec::new();
            let max_k_now = if n_c <= 48 { 3usize.min(n_c - 1) } else { 1usize };
            for seg_k in 1..=max_k_now {
                for a in 0..=(n_c - seg_k) {
                    seg_tasks.push((a, seg_k));
                }
            }
            let mut cands = run_or_tasks(seg_tasks);
            let mut best_move = verify_cands(&mut cands);
            if best_move.is_none() && n_c > 48 {
                let mut multi_tasks: Vec<(usize, usize)> = Vec::new();
                for seg_k in 2..=3usize.min(n_c - 1) {
                    for a in 0..=(n_c - seg_k) {
                        multi_tasks.push((a, seg_k));
                    }
                }
                let mut multi_cands = run_or_tasks(multi_tasks);
                best_move = verify_cands(&mut multi_cands);
            }

            let Some((_, a_b, k_b, q_b, flip_b)) = best_move else {
                break;
            };
            let ba_b = ctg_b[a_b].0;
            let bb_b = ctg_b[a_b + k_b - 1].1;
            let bq_b = if q_b == n_c { n_b } else { ctg_b[q_b].0 };
            let mut seg_perm: Vec<(usize, bool)> = perm.drain(a_b..(a_b + k_b)).collect();
            if flip_b {
                seg_perm.reverse();
                for item in &mut seg_perm {
                    item.1 = !item.1;
                }
            }
            let dst_p = if q_b > a_b { q_b - k_b } else { q_b };
            perm.splice(dst_p..dst_p, seg_perm);

            let mut seg_bins: Vec<usize> = bin_order.drain(ba_b..bb_b).collect();
            if flip_b {
                seg_bins.reverse();
            }
            let dst_b = if q_b > a_b {
                bq_b - (bb_b - ba_b)
            } else {
                bq_b
            };
            bin_order.splice(dst_b..dst_b, seg_bins);
            n_revs += 1;
            or_moves_pass += 1;
        }
    }
    if or_moves_pass == 0 {
        break;
    }
    }

    (perm, n_rots, n_flips, n_revs)
}

/// Adaptive guarded Profile-Poisson solver:
///   - High-q1 regime (`q1_frac >= 0.25`, e.g. Pore-C / unique diploid Hi-C):
///       Stage 1: Pure `q1` solve (preserves 100% of high-MAPQ unique-region decisions).
///       Stage 2: Guarded hybrid `q1 + q0_weight * q0_only` pass with per-move `q1` veto
///                (exempting local `<16%` q1 blind spots) + guarded small-contig Or-opt.
///   - Low-q1 polyploid Hi-C regime (`q1_frac < 0.25`, e.g. >75% MAPQ=0 short-read Hi-C):
///       Single-pass guarded hybrid `q1 + q0_weight * q0_only` solve with Stage A rotation,
///       Stage B flips/2-opt, and Stage C Or-opt all protected by `q1_guard` (`Some((mf_q1, mh_q1))`),
///       so local `<16%` q1 blind spots repair cleanly while local `>=16%` q1 anchors remain veto-protected.
#[allow(clippy::too_many_arguments)]
fn solve_chr_profile_poisson_hybrid(
    mf_q1: &[f64],
    mh_q1: &[f64],
    mf_q0_only: &[f64],
    mh_q0_only: &[f64],
    n_b: usize,
    ctg_ranges: &[(usize, usize, i64)],
    p_q1: &ProfileParams,
    q0_weight: f64,
) -> (Vec<(usize, bool)>, usize, usize, usize) {
    let has_q0 = q0_weight > 0.0
        && ctg_ranges.len() >= 2
        && n_b >= 3
        && mf_q0_only.iter().any(|&v| v > 0.0)
        && mh_q0_only.iter().any(|&v| v > 0.0);

    if !has_q0 {
        return solve_chr_profile_poisson(mf_q1, mh_q1, n_b, ctg_ranges, p_q1);
    }

    let tot_q1: f64 = mf_q1.iter().sum::<f64>() + mh_q1.iter().sum::<f64>();
    let tot_q0_only: f64 = mf_q0_only.iter().sum::<f64>() + mh_q0_only.iter().sum::<f64>();
    let q1_frac = if tot_q1 + tot_q0_only > 0.0 {
        tot_q1 / (tot_q1 + tot_q0_only)
    } else {
        1.0
    };

    let p_hyb = ProfileParams {
        rot_min_gain: p_q1.rot_min_gain.max(300.0),
        rot_min_ll_per_read: p_q1.rot_min_ll_per_read.max(0.025),
        opt_min_gain: p_q1.opt_min_gain.max(100.0),
        opt_min_ll_per_read: p_q1.opt_min_ll_per_read.max(0.010),
        opt_min_cons: p_q1.opt_min_cons.max(0.055),
        max_2opt_iters: 24,
        ..*p_q1
    };

    if q1_frac < 0.25 {
        let mf_hyb0: Vec<f64> = mf_q1
            .iter()
            .zip(mf_q0_only.iter())
            .map(|(&q1v, &q0v)| q1v + q0_weight * q0v)
            .collect();
        let mh_hyb0: Vec<f64> = mh_q1
            .iter()
            .zip(mh_q0_only.iter())
            .map(|(&q1v, &q0v)| q1v + q0_weight * q0v)
            .collect();
        let p_hyb_primary = ProfileParams {
            max_2opt_iters: p_hyb.max_2opt_iters.max(ctg_ranges.len().min(64)),
            ..p_hyb
        };
        return solve_chr_profile_poisson_with_guard(
            &mf_hyb0,
            &mh_hyb0,
            n_b,
            ctg_ranges,
            &p_hyb_primary,
            Some((mf_q1, mh_q1)),
            true,
            true,
        );
    }

    let (perm1, nr1, nf1, nrev1) =
        solve_chr_profile_poisson(mf_q1, mh_q1, n_b, ctg_ranges, p_q1);

    // Build bin permutation and contig ranges corresponding to Stage-1 output `perm1`
    let mut bin_perm1: Vec<usize> = Vec::with_capacity(n_b);
    let mut ranges_p: Vec<(usize, usize, i64)> = Vec::with_capacity(ctg_ranges.len());
    let mut cur_b = 0usize;
    for &(orig_ci, flp) in &perm1 {
        let (b0, b1, clen) = ctg_ranges[orig_ci];
        let nb_c = b1 - b0;
        if flp {
            for b in (b0..b1).rev() {
                bin_perm1.push(b);
            }
        } else {
            for b in b0..b1 {
                bin_perm1.push(b);
            }
        }
        ranges_p.push((cur_b, cur_b + nb_c, clen));
        cur_b += nb_c;
    }

    let mut mf_q1_p = vec![0.0f64; n_b * n_b];
    let mut mh_q1_p = vec![0.0f64; n_b * n_b];
    let mut mf_hyb_p = vec![0.0f64; n_b * n_b];
    let mut mh_hyb_p = vec![0.0f64; n_b * n_b];
    for i in 0..n_b {
        let bi = bin_perm1[i];
        let src = bi * n_b;
        let dst = i * n_b;
        for j in 0..n_b {
            let bj = bin_perm1[j];
            let q1f = mf_q1[src + bj];
            let q1h = mh_q1[src + bj];
            mf_q1_p[dst + j] = q1f;
            mh_q1_p[dst + j] = q1h;
            mf_hyb_p[dst + j] = q1f + q0_weight * mf_q0_only[src + bj];
            mh_hyb_p[dst + j] = q1h + q0_weight * mh_q0_only[src + bj];
        }
    }

    let (perm2, nr2, nf2, nrev2) = solve_chr_profile_poisson_with_guard(
        &mf_hyb_p,
        &mh_hyb_p,
        n_b,
        &ranges_p,
        &p_hyb,
        Some((&mf_q1_p, &mh_q1_p)),
        false,
        true,
    );
    if nr2 + nf2 + nrev2 == 0 {
        return (perm1, nr1, nf1, nrev1);
    }

    let composed: Vec<(usize, bool)> = perm2
        .into_iter()
        .map(|(ci2, flp2)| {
            let (orig_ci, flp1) = perm1[ci2];
            (orig_ci, flp1 ^ flp2)
        })
        .collect();
    (composed, nr1 + nr2, nf1 + nf2, nrev1 + nrev2)
}

#[allow(clippy::too_many_arguments)]
pub fn run_profile_3c(
    pairs_pqs: Option<&Path>,
    concat_pqs: Option<&Path>,
    segments_tsv: &Path,
    contigs_tsv: &Path,
    output: &Path,
    min_mapq: u8,
    q0_weight: f64,
    threads: usize,
) -> Result<()> {
    let layout = load_profile_layout(segments_tsv, contigs_tsv)?;
    if layout.n_chrs == 0 || layout.total_tri == 0 {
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

    let total_tri = layout.total_tri;
    let q0_shards = if min_mapq >= 1 && q0_weight > 0.0 && src_dir.join("q0").is_dir() {
        collect_shards(&src_dir.join("q0"))?
    } else {
        Vec::new()
    };

    let (fit_tri, held_tri, fit_q0_opt, held_q0_opt) = if !q0_shards.is_empty() {
        let (fq1, hq1, fq0, hq0, all_have_mq) = run_shards_scoped_fold(
            &q0_shards,
            threads,
            || {
                (
                    vec![0.0f64; total_tri],
                    vec![0.0f64; total_tri],
                    vec![0.0f64; total_tri],
                    vec![0.0f64; total_tri],
                    true,
                )
            },
            |(f1, h1, f0, h0, ok_mq), sh| -> Result<()> {
                let has_mq = if is_concat {
                    scan_profile_concat_shard_dual(sh, &layout, min_mapq, f1, h1, f0, h0)?
                } else {
                    scan_profile_shard_dual(sh, &layout, min_mapq, f1, h1, f0, h0)?
                };
                *ok_mq = *ok_mq && has_mq;
                Ok(())
            },
            |(mut a1, mut b1, mut a0, mut b0, ok1), (c1, d1, c0, d0, ok2)| {
                for (x, y) in a1.iter_mut().zip(c1.iter()) {
                    *x += *y;
                }
                for (x, y) in b1.iter_mut().zip(d1.iter()) {
                    *x += *y;
                }
                for (x, y) in a0.iter_mut().zip(c0.iter()) {
                    *x += *y;
                }
                for (x, y) in b0.iter_mut().zip(d0.iter()) {
                    *x += *y;
                }
                (a1, b1, a0, b0, ok1 && ok2)
            },
        )?;
        if all_have_mq {
            (fq1, hq1, Some(fq0), Some(hq0))
        } else {
            // Fallback: q0 shards lacked `mapq` column, scan `q1` cleanly without hybrid
            let part = if src_dir.join("q1").is_dir() {
                src_dir.join("q1")
            } else {
                src_dir.to_path_buf()
            };
            let shards = collect_shards(&part)?;
            if shards.is_empty() {
                File::create(output)?;
                return Ok(());
            }
            let (ft, ht) = run_shards_scoped_fold(
                &shards,
                threads,
                || (vec![0.0f64; total_tri], vec![0.0f64; total_tri]),
                |(ft, ht), sh| {
                    if is_concat {
                        scan_profile_concat_shard(sh, &layout, min_mapq, ft, ht)
                    } else {
                        scan_profile_shard(sh, &layout, ft, ht)
                    }
                },
                |(mut f1, mut h1), (f2, h2)| {
                    for (a, b) in f1.iter_mut().zip(f2.iter()) {
                        *a += *b;
                    }
                    for (a, b) in h1.iter_mut().zip(h2.iter()) {
                        *a += *b;
                    }
                    (f1, h1)
                },
            )?;
            (ft, ht, None, None)
        }
    } else {
        let part = if min_mapq >= 1 && src_dir.join("q1").is_dir() {
            src_dir.join("q1")
        } else if src_dir.join("q0").is_dir() {
            src_dir.join("q0")
        } else {
            src_dir.to_path_buf()
        };
        let shards = if part.is_dir() {
            collect_shards(&part)?
        } else {
            Vec::new()
        };
        if shards.is_empty() {
            File::create(output)?;
            return Ok(());
        }
        let (ft, ht) = run_shards_scoped_fold(
            &shards,
            threads,
            || (vec![0.0f64; total_tri], vec![0.0f64; total_tri]),
            |(ft, ht), sh| {
                if is_concat {
                    scan_profile_concat_shard(sh, &layout, min_mapq, ft, ht)
                } else {
                    scan_profile_shard(sh, &layout, ft, ht)
                }
            },
            |(mut f1, mut h1), (f2, h2)| {
                for (a, b) in f1.iter_mut().zip(f2.iter()) {
                    *a += *b;
                }
                for (a, b) in h1.iter_mut().zip(h2.iter()) {
                    *a += *b;
                }
                (f1, h1)
            },
        )?;
        (ft, ht, None, None)
    };

    let params = ProfileParams::default();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .context("failed to build profile-3c rayon pool")?;
    // Schedule largest chromosomes first so Rayon workers never straggle on tail chromosomes.
    let mut chr_order: Vec<usize> = (0..layout.n_chrs).collect();
    chr_order.sort_by(|&a, &b| {
        let wa = (layout.ctg_ranges[a].len() as u64)
            * (layout.ctg_ranges[a].len().min(params.max_span_contigs.max(1)) as u64)
            * (layout.chr_n_bins[a] as u64)
            * (layout.chr_n_bins[a] as u64);
        let wb = (layout.ctg_ranges[b].len() as u64)
            * (layout.ctg_ranges[b].len().min(params.max_span_contigs.max(1)) as u64)
            * (layout.chr_n_bins[b] as u64)
            * (layout.chr_n_bins[b] as u64);
        wb.cmp(&wa)
    });
    let mut results: Vec<(usize, Vec<(usize, bool)>, usize, usize, usize)> = pool.install(|| {
        chr_order
            .into_par_iter()
            .filter_map(|cid| {
                let nb = layout.chr_n_bins[cid];
                if nb < 3 || layout.ctg_ranges[cid].len() < 2 {
                    return None;
                }
                let off = layout.chr_tri_off[cid];
                let mut mf0 = vec![0.0f64; nb * nb];
                let mut mh0 = vec![0.0f64; nb * nb];
                let mut ti = off;
                for r in 0..nb {
                    for c in r..nb {
                        let fv = fit_tri[ti];
                        let hv = held_tri[ti];
                        ti += 1;
                        mf0[r * nb + c] = fv;
                        mh0[r * nb + c] = hv;
                        if r != c {
                            mf0[c * nb + r] = fv;
                            mh0[c * nb + r] = hv;
                        }
                    }
                }
                let (perm, nr, nf, nrev) = if let (Some(fq0), Some(hq0)) =
                    (fit_q0_opt.as_deref(), held_q0_opt.as_deref())
                {
                    let mut mf_q0 = vec![0.0f64; nb * nb];
                    let mut mh_q0 = vec![0.0f64; nb * nb];
                    let mut ti0 = off;
                    for r in 0..nb {
                        for c in r..nb {
                            let fv0 = fq0[ti0];
                            let hv0 = hq0[ti0];
                            ti0 += 1;
                            mf_q0[r * nb + c] = fv0;
                            mh_q0[r * nb + c] = hv0;
                            if r != c {
                                mf_q0[c * nb + r] = fv0;
                                mh_q0[c * nb + r] = hv0;
                            }
                        }
                    }
                    solve_chr_profile_poisson_hybrid(
                        &mf0,
                        &mh0,
                        &mf_q0,
                        &mh_q0,
                        nb,
                        &layout.ctg_ranges[cid],
                        &params,
                        q0_weight,
                    )
                } else {
                    solve_chr_profile_poisson(&mf0, &mh0, nb, &layout.ctg_ranges[cid], &params)
                };
                if nr + nf + nrev > 0 {
                    Some((cid, perm, nr, nf, nrev))
                } else {
                    None
                }
            })
            .collect()
    });
    results.sort_by_key(|r| r.0);

    let mut out = BufWriter::new(File::create(output)?);
    for (cid, perm, nr, nf, nrev) in results {
        let p_str: Vec<String> = perm
            .iter()
            .map(|&(ci, flp)| format!("{}:{}", ci, if flp { 1 } else { 0 }))
            .collect();
        writeln!(out, "{}\t{}\t{}\t{}\t{}", cid, nr, nf, nrev, p_str.join(","))?;
    }
    out.flush()?;
    Ok(())
}

// ============================================================================
// 2. chimera-audit: single-pass PQS aggregation + lazy cut chimera audit
// ============================================================================

#[derive(Clone, Copy)]
struct UniqSegInfo {
    ch_id: u32,
    #[allow(dead_code)]
    bc_id: u32,
    ci: u32,
    cs: i64,
    ce: i64,
    sb: i64,
    os: i8,
}

struct ContigCutInput {
    ch_id: u32,
    bc_id: u32,
    anchors: Vec<(usize, u32, i64, i64)>, // (orig_item_idx, u_id, cs, ce)
}

struct ChimeraInput {
    n_u: usize,
    seg_name_to_id: HashMap<String, u32>,
    sorted_names: Vec<String>,
    uniq: Vec<UniqSegInfo>,
    ch_to_bc: Vec<u32>,
    contigs: Vec<ContigCutInput>,
}

fn load_chimera_input(uniq_tsv: &Path, contigs_tsv: &Path) -> Result<ChimeraInput> {
    let mut seg_name_to_id: HashMap<String, u32> = HashMap::new();
    let mut uniq: Vec<UniqSegInfo> = Vec::new();
    let mut ch_to_bc: Vec<u32> = Vec::new();
    {
        let reader = BufReader::new(File::open(uniq_tsv)?);
        for line in reader.lines() {
            let line = line?;
            let t = line.trim();
            if t.is_empty() || t.starts_with('#') {
                continue;
            }
            let p: Vec<&str> = t.split('\t').collect();
            if p.len() < 10 {
                continue;
            }
            let uid: usize = p[0].parse()?;
            let name = p[1].to_string();
            let ch_id: u32 = p[2].parse()?;
            let bc_id: u32 = p[3].parse()?;
            let ci: u32 = p[4].parse()?;
            let cs: i64 = p[5].parse()?;
            let ce: i64 = p[6].parse()?;
            let sb: i64 = p[7].parse()?;
            let _se: i64 = p[8].parse()?;
            let os: i8 = p[9].parse()?;
            if uid >= uniq.len() {
                uniq.resize(
                    uid + 1,
                    UniqSegInfo {
                        ch_id: 0,
                        bc_id: 0,
                        ci: 0,
                        cs: 0,
                        ce: 0,
                        sb: 0,
                        os: 1,
                    },
                );
            }
            uniq[uid] = UniqSegInfo {
                ch_id,
                bc_id,
                ci,
                cs,
                ce,
                sb,
                os,
            };
            seg_name_to_id.insert(name, uid as u32);
            if ch_id as usize >= ch_to_bc.len() {
                ch_to_bc.resize(ch_id as usize + 1, 0);
            }
            ch_to_bc[ch_id as usize] = bc_id;
        }
    }
    let mut contigs: Vec<ContigCutInput> = Vec::new();
    {
        let reader = BufReader::new(File::open(contigs_tsv)?);
        for line in reader.lines() {
            let line = line?;
            let t = line.trim();
            if t.is_empty() || t.starts_with('#') {
                continue;
            }
            let p: Vec<&str> = t.split('\t').collect();
            if p.len() < 3 {
                continue;
            }
            let ch_id: u32 = p[0].parse()?;
            let bc_id: u32 = p[1].parse()?;
            let mut anchors = Vec::new();
            for item in p[2].split(';') {
                if item.is_empty() {
                    continue;
                }
                let q: Vec<&str> = item.split(',').collect();
                if q.len() == 4 {
                    anchors.push((
                        q[0].parse::<usize>()?,
                        q[1].parse::<u32>()?,
                        q[2].parse::<i64>()?,
                        q[3].parse::<i64>()?,
                    ));
                }
            }
            if anchors.len() >= 2 {
                contigs.push(ContigCutInput {
                    ch_id,
                    bc_id,
                    anchors,
                });
            }
        }
    }
    let n_u = uniq.len();
    let mut sorted_names: Vec<String> = seg_name_to_id.keys().cloned().collect();
    sorted_names.sort_unstable_by(|a, b| a.as_bytes().cmp(b.as_bytes()));
    Ok(ChimeraInput {
        n_u,
        seg_name_to_id,
        sorted_names,
        uniq,
        ch_to_bc,
        contigs,
    })
}

struct ChimeraAcc {
    intra: HashMap<u64, u64>,
    u_bin: Vec<HashMap<u64, u64>>,
}

impl ChimeraAcc {
    fn new(n_u: usize) -> Self {
        Self {
            intra: HashMap::new(),
            u_bin: vec![HashMap::new(); n_u],
        }
    }

    fn merge(mut self, other: ChimeraAcc) -> Self {
        if self.intra.len() < other.intra.len() {
            return other.merge(self);
        }
        for (k, v) in other.intra {
            *self.intra.entry(k).or_insert(0) += v;
        }
        for (d, s) in self.u_bin.iter_mut().zip(other.u_bin.into_iter()) {
            if s.is_empty() {
                continue;
            }
            if d.is_empty() {
                *d = s;
            } else if d.len() < s.len() {
                let mut s = s;
                for (k, v) in d.drain() {
                    *s.entry(k).or_insert(0) += v;
                }
                *d = s;
            } else {
                for (k, v) in s {
                    *d.entry(k).or_insert(0) += v;
                }
            }
        }
        self
    }
}

fn scan_chimera_shard(
    shard: &Path,
    inp: &ChimeraInput,
    bin_bp: i64,
    acc: &mut ChimeraAcc,
) -> Result<()> {
    if inp.sorted_names.is_empty() {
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
    let c1_col = footer.find_rg_col_idx("chrom1");
    let c2_col = footer.find_rg_col_idx("chrom2");

    for rg_idx in 0..footer.num_row_groups() {
        if footer.rg_num_rows(rg_idx) == 0 {
            continue;
        }
        if let Some((lo1, hi1)) = c1_col.and_then(|c| footer.rg_str_bounds(rg_idx, c)) {
            if !range_has_any(&inp.sorted_names, lo1, hi1) {
                continue;
            }
        }
        if let Some((lo2, hi2)) = c2_col.and_then(|c| footer.rg_str_bounds(rg_idx, c)) {
            if !range_has_any(&inp.sorted_names, lo2, hi2) {
                continue;
            }
        }

        // Stage 1: read only (chrom1, chrom2) for this single row group (zero rechunking)
        let df1 = footer.read_single_rg(
            shard,
            rg_idx,
            vec!["chrom1".to_string(), "chrom2".to_string()],
        )?;
        let nrows = df1.height();
        if nrows == 0 {
            continue;
        }
        let (c1, any1) = ChromLut::from_column(df1.column("chrom1")?, &inp.seg_name_to_id)?;
        if !any1 {
            continue;
        }
        let (c2, any2) = ChromLut::from_column(df1.column("chrom2")?, &inp.seg_name_to_id)?;
        if !any2 {
            continue;
        }

        // Stage 2: decompress (pos1, pos2) only for surviving row groups
        let df2 = footer.read_single_rg(
            shard,
            rg_idx,
            vec!["pos1".to_string(), "pos2".to_string()],
        )?;
        if df2.height() != nrows {
            continue;
        }
        let p1_raw = df2.column("pos1")?;
        let p1_cast = prepare_pos_col(p1_raw)?;
        let p2_raw = df2.column("pos2")?;
        let p2_cast = prepare_pos_col(p2_raw)?;
        let p1 = PosI64Slice::from_column(p1_cast.as_ref().unwrap_or(p1_raw))?;
        let p2 = PosI64Slice::from_column(p2_cast.as_ref().unwrap_or(p2_raw))?;

        for i in 0..nrows {
            let id1 = c1.get_id(i);
            if id1 == u32::MAX {
                continue;
            }
            let id2 = c2.get_id(i);
            if id2 == u32::MAX || id1 == id2 {
                continue;
            }
            let s1 = &inp.uniq[id1 as usize];
            let s2 = &inp.uniq[id2 as usize];
            if s1.ch_id == s2.ch_id && s1.ci == s2.ci {
                *acc.intra.entry(pack_u32(id1, id2)).or_insert(0) += 1;
            } else {
                let (Some(pos1), Some(pos2)) = (p1.get(i), p2.get(i)) else {
                    continue;
                };
                let gp1 = if s1.os == 1 {
                    s1.cs + (pos1 - 1 - s1.sb)
                } else {
                    s1.ce - 1 - (pos1 - 1 - s1.sb)
                }
                .clamp(s1.cs, s1.ce - 1);
                let gp2 = if s2.os == 1 {
                    s2.cs + (pos2 - 1 - s2.sb)
                } else {
                    s2.ce - 1 - (pos2 - 1 - s2.sb)
                }
                .clamp(s2.cs, s2.ce - 1);
                let b1 = (gp1 / bin_bp) as u32;
                let b2 = (gp2 / bin_bp) as u32;
                let k1 = ((s2.ch_id as u64) << 32) | (b2 as u64);
                let k2 = ((s1.ch_id as u64) << 32) | (b1 as u64);
                *acc.u_bin[id1 as usize].entry(k1).or_insert(0) += 1;
                *acc.u_bin[id2 as usize].entry(k2).or_insert(0) += 1;
            }
        }
    }
    Ok(())
}

fn cosine_u64(d1: &HashMap<u64, u64>, d2: &HashMap<u64, u64>) -> f64 {
    if d1.is_empty() || d2.is_empty() {
        return 0.0;
    }
    let n1: f64 = d1.values().map(|&v| (v as f64) * (v as f64)).sum::<f64>().sqrt();
    let n2: f64 = d2.values().map(|&v| (v as f64) * (v as f64)).sum::<f64>().sqrt();
    if n1 == 0.0 || n2 == 0.0 {
        return 0.0;
    }
    let (small, large) = if d1.len() <= d2.len() {
        (d1, d2)
    } else {
        (d2, d1)
    };
    let dot: f64 = small
        .iter()
        .filter_map(|(k, &v)| large.get(k).map(|&w| (v as f64) * (w as f64)))
        .sum();
    dot / (n1 * n2)
}

fn cosine_u32(d1: &HashMap<u32, u64>, d2: &HashMap<u32, u64>) -> f64 {
    if d1.is_empty() || d2.is_empty() {
        return 0.0;
    }
    let n1: f64 = d1.values().map(|&v| (v as f64) * (v as f64)).sum::<f64>().sqrt();
    let n2: f64 = d2.values().map(|&v| (v as f64) * (v as f64)).sum::<f64>().sqrt();
    if n1 == 0.0 || n2 == 0.0 {
        return 0.0;
    }
    let (small, large) = if d1.len() <= d2.len() {
        (d1, d2)
    } else {
        (d2, d1)
    };
    let dot: f64 = small
        .iter()
        .filter_map(|(k, &v)| large.get(k).map(|&w| (v as f64) * (w as f64)))
        .sum();
    dot / (n1 * n2)
}

fn wmedian_bin(d: &HashMap<u32, u64>) -> Option<i64> {
    let tot: u64 = d.values().sum();
    if tot == 0 {
        return None;
    }
    let mut items: Vec<(u32, u64)> = d.iter().map(|(&k, &v)| (k, v)).collect();
    items.sort_unstable_by_key(|&(b, _)| b);
    let mut acc = 0u64;
    for (b, v) in items {
        acc += v;
        if acc * 2 >= tot {
            return Some(b as i64);
        }
    }
    None
}

#[inline]
fn record_chimera_pair(
    inp: &ChimeraInput,
    bin_bp: i64,
    id1: u32,
    pos1: i64,
    id2: u32,
    pos2: i64,
    acc: &mut ChimeraAcc,
) {
    if id1 == id2 {
        return;
    }
    let s1 = &inp.uniq[id1 as usize];
    let s2 = &inp.uniq[id2 as usize];
    if s1.ch_id == s2.ch_id && s1.ci == s2.ci {
        *acc.intra.entry(pack_u32(id1, id2)).or_insert(0) += 1;
    } else {
        let gp1 = if s1.os == 1 {
            s1.cs + (pos1 - 1 - s1.sb)
        } else {
            s1.ce - 1 - (pos1 - 1 - s1.sb)
        }
        .clamp(s1.cs, s1.ce - 1);
        let gp2 = if s2.os == 1 {
            s2.cs + (pos2 - 1 - s2.sb)
        } else {
            s2.ce - 1 - (pos2 - 1 - s2.sb)
        }
        .clamp(s2.cs, s2.ce - 1);
        let b1 = (gp1 / bin_bp) as u32;
        let b2 = (gp2 / bin_bp) as u32;
        let k1 = ((s2.ch_id as u64) << 32) | (b2 as u64);
        let k2 = ((s1.ch_id as u64) << 32) | (b1 as u64);
        *acc.u_bin[id1 as usize].entry(k1).or_insert(0) += 1;
        *acc.u_bin[id2 as usize].entry(k2).or_insert(0) += 1;
    }
}

#[inline]
fn flush_chimera_concat_hits(
    inp: &ChimeraInput,
    bin_bp: i64,
    hits: &mut Vec<(u32, i64)>,
    acc: &mut ChimeraAcc,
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
            record_chimera_pair(inp, bin_bp, id1, pos1, id2, pos2, acc);
        }
    }
    hits.clear();
}

fn scan_chimera_concat_shard(
    shard: &Path,
    inp: &ChimeraInput,
    min_mapq: u8,
    bin_bp: i64,
    acc: &mut ChimeraAcc,
) -> Result<()> {
    if inp.sorted_names.is_empty() {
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

    let mut u64_grouper = ConcatU64Grouper::<(u32, i64)>::new(rg_bounds);
    let mut str_by_read: HashMap<String, Vec<(u32, i64)>> = HashMap::new();

    for rg_idx in 0..footer.num_row_groups() {
        if footer.rg_num_rows(rg_idx) == 0 {
            continue;
        }
        if let Some((lo, hi)) = chrom_col_idx.and_then(|c| footer.rg_str_bounds(rg_idx, c)) {
            if !range_has_any(&inp.sorted_names, lo, hi) {
                continue;
            }
        }

        let df_c = footer.read_single_rg(shard, rg_idx, vec!["chrom".to_string()])?;
        let nrows = df_c.height();
        if nrows == 0 {
            continue;
        }
        let (chrom, any_c) = ChromLut::from_column(df_c.column("chrom")?, &inp.seg_name_to_id)?;
        if !any_c {
            continue;
        }

        let df = footer.read_single_rg(shard, rg_idx, stage2_cols.clone())?;
        if df.height() != nrows {
            continue;
        }
        let st_raw = df.column("start")?;
        let st_cast = prepare_pos_col(st_raw)?;
        let en_raw = df.column("end")?;
        let en_cast = prepare_pos_col(en_raw)?;
        let st = PosI64Slice::from_column(st_cast.as_ref().unwrap_or(st_raw))?;
        let en = PosI64Slice::from_column(en_cast.as_ref().unwrap_or(en_raw))?;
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
            Some(U8Col::from_column(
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
                        if m.get(i) < min_mapq {
                            continue;
                        }
                    }
                    let id = chrom.get_id(i);
                    if id == u32::MAX {
                        continue;
                    }
                    let (Some(rv), Some(s), Some(e)) = (
                        ridx_sl.map(|sl| sl[i]).or_else(|| ridx.get(i)),
                        st.get(i),
                        en.get(i),
                    ) else {
                        continue;
                    };
                    let mid = s + (e - s).max(0) / 2;
                    u64_grouper.push_stream(rv, (id, mid), |_, hits| {
                        if hits.len() >= 2 {
                            flush_chimera_concat_hits(inp, bin_bp, hits, acc);
                        }
                    });
                }
            } else {
                u64_grouper.prepare_non_streaming_rg(rg_idx, |_, hits| {
                    if hits.len() >= 2 {
                        flush_chimera_concat_hits(inp, bin_bp, hits, acc);
                    }
                });
                for i in 0..nrows {
                    if let Some(ref m) = mq {
                        if m.get(i) < min_mapq {
                            continue;
                        }
                    }
                    let id = chrom.get_id(i);
                    if id == u32::MAX {
                        continue;
                    }
                    let (Some(rv), Some(s), Some(e)) = (
                        ridx_sl.map(|sl| sl[i]).or_else(|| ridx.get(i)),
                        st.get(i),
                        en.get(i),
                    ) else {
                        continue;
                    };
                    u64_grouper.push_non_streaming(rv, (id, s + (e - s).max(0) / 2));
                }
                u64_grouper.finish_non_streaming_rg(rg_idx, |_, hits| {
                    if hits.len() >= 2 {
                        flush_chimera_concat_hits(inp, bin_bp, hits, acc);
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
                    if m.get(i) < min_mapq {
                        continue;
                    }
                }
                let id = chrom.get_id(i);
                if id == u32::MAX {
                    continue;
                }
                let (Some(rs), Some(s), Some(e)) = (ridx.get(i), st.get(i), en.get(i)) else {
                    continue;
                };
                str_by_read
                    .entry(rs.to_string())
                    .or_default()
                    .push((id, s + (e - s).max(0) / 2));
            }
        }
    }

    if ridx_is_u64 {
        u64_grouper.finish(|_, hits| {
            if hits.len() >= 2 {
                flush_chimera_concat_hits(inp, bin_bp, hits, acc);
            }
        });
    } else {
        for (_, mut hits) in str_by_read {
            flush_chimera_concat_hits(inp, bin_bp, &mut hits, acc);
        }
    }
    Ok(())
}

pub fn run_chimera_audit(
    pairs_pqs: Option<&Path>,
    concat_pqs: Option<&Path>,
    uniq_tsv: &Path,
    contigs_tsv: &Path,
    output: &Path,
    min_mapq: u8,
    bin_bp: i64,
    threads: usize,
) -> Result<()> {
    let inp = load_chimera_input(uniq_tsv, contigs_tsv)?;
    if inp.n_u == 0 || inp.contigs.is_empty() {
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
    let part = if min_mapq >= 1 && src_dir.join("q1").is_dir() {
        src_dir.join("q1")
    } else if src_dir.join("q0").is_dir() {
        src_dir.join("q0")
    } else {
        src_dir.to_path_buf()
    };
    let mut shards = collect_shards(&part)?;
    if shards.is_empty() && part != src_dir {
        shards = collect_shards(src_dir)?;
    }
    if shards.is_empty() {
        File::create(output)?;
        return Ok(());
    }

    let n_u = inp.n_u;
    let acc = run_shards_scoped_fold(
        &shards,
        threads,
        || ChimeraAcc::new(n_u),
        |a, sh| {
            if is_concat {
                scan_chimera_concat_shard(sh, &inp, min_mapq, bin_bp, a)
            } else {
                scan_chimera_shard(sh, &inp, bin_bp, a)
            }
        },
        |a, b| a.merge(b),
    )?;

    // Derive compact per-u chromosome and base-chromosome counts from u_bin
    let mut u_chr: Vec<Vec<(u32, u64)>> = vec![Vec::new(); n_u];
    let mut u_bchr: Vec<Vec<(u32, u64)>> = vec![Vec::new(); n_u];
    for u in 0..n_u {
        if acc.u_bin[u].is_empty() {
            continue;
        }
        let mut ch_m: HashMap<u32, u64> = HashMap::new();
        let mut bc_m: HashMap<u32, u64> = HashMap::new();
        for (&k, &cnt) in &acc.u_bin[u] {
            let ch = (k >> 32) as u32;
            *ch_m.entry(ch).or_insert(0) += cnt;
            let bc = inp.ch_to_bc[ch as usize];
            *bc_m.entry(bc).or_insert(0) += cnt;
        }
        u_chr[u] = ch_m.into_iter().collect();
        u_bchr[u] = bc_m.into_iter().collect();
    }

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .context("failed to build chimera-audit rayon pool")?;

    let breaks: Vec<(u32, usize, &'static str)> = pool.install(|| {
        inp.contigs
            .par_iter()
            .filter_map(|ctg| {
                let n = ctg.anchors.len();
                if n < 2 {
                    return None;
                }
                let mut best_cut: Option<(u8, u64, f64, usize, &'static str)> = None;
                let mut l_loc: Vec<u32> = Vec::new();
                let mut r_loc: Vec<u32> = Vec::new();

                for t in 0..(n - 1) {
                    let (orig_ia, _ua, _csa, cut_pos) = ctg.anchors[t];
                    l_loc.clear();
                    r_loc.clear();
                    let mut l_ubp = 0i64;
                    let mut r_ubp = 0i64;
                    for i in 0..=t {
                        let (_, u, cs, ce) = ctg.anchors[i];
                        if cut_pos - cs <= 3_000_000 {
                            l_loc.push(u);
                            l_ubp += ce - cs;
                        }
                    }
                    if l_loc.is_empty() {
                        let (_, u, cs, ce) = ctg.anchors[t];
                        l_loc.push(u);
                        l_ubp = ce - cs;
                    }
                    for i in (t + 1)..n {
                        let (_, u, cs, ce) = ctg.anchors[i];
                        if ce - cut_pos <= 3_000_000 {
                            r_loc.push(u);
                            r_ubp += ce - cs;
                        }
                    }
                    if r_loc.is_empty() {
                        let (_, u, cs, ce) = ctg.anchors[t + 1];
                        r_loc.push(u);
                        r_ubp = ce - cs;
                    }

                    // Mathematical invariant: inter_chr needs direct_loc<=2, hap_sw needs direct_all<=1
                    // (which implies direct_loc<=1), jump needs direct_loc<=1. So direct_loc > 2 can NEVER trigger.
                    let mut direct_loc = 0u64;
                    for &u in &l_loc {
                        for &v in &r_loc {
                            if let Some(&c) = acc.intra.get(&pack_u32(u, v)) {
                                direct_loc += c;
                                if direct_loc > 2 {
                                    break;
                                }
                            }
                        }
                        if direct_loc > 2 {
                            break;
                        }
                    }
                    if direct_loc > 2 {
                        continue;
                    }

                    let mut l_bc: HashMap<u32, u64> = HashMap::new();
                    let mut r_bc: HashMap<u32, u64> = HashMap::new();
                    let mut l_h: HashMap<u32, u64> = HashMap::new();
                    let mut r_h: HashMap<u32, u64> = HashMap::new();
                    for &u in &l_loc {
                        for &(k, v) in &u_bchr[u as usize] {
                            *l_bc.entry(k).or_insert(0) += v;
                        }
                        for &(k, v) in &u_chr[u as usize] {
                            if inp.ch_to_bc[k as usize] == ctg.bc_id {
                                *l_h.entry(k).or_insert(0) += v;
                            }
                        }
                    }
                    for &u in &r_loc {
                        for &(k, v) in &u_bchr[u as usize] {
                            *r_bc.entry(k).or_insert(0) += v;
                        }
                        for &(k, v) in &u_chr[u as usize] {
                            if inp.ch_to_bc[k as usize] == ctg.bc_id {
                                *r_h.entry(k).or_insert(0) += v;
                            }
                        }
                    }

                    let l_bc_tot: u64 = l_bc.values().sum();
                    let r_bc_tot: u64 = r_bc.values().sum();
                    let l_bc_top = l_bc
                        .iter()
                        .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
                        .map(|(&k, &v)| (Some(k), v))
                        .unwrap_or((None, 0));
                    let r_bc_top = r_bc
                        .iter()
                        .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
                        .map(|(&k, &v)| (Some(k), v))
                        .unwrap_or((None, 0));

                    let l_h_tot: u64 = l_h.values().sum();
                    let r_h_tot: u64 = r_h.values().sum();
                    let l_h_top = l_h
                        .iter()
                        .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
                        .map(|(&k, &v)| (Some(k), v))
                        .unwrap_or((None, 0));
                    let r_h_top = r_h
                        .iter()
                        .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
                        .map(|(&k, &v)| (Some(k), v))
                        .unwrap_or((None, 0));

                    let build_bins = || -> (HashMap<u64, u64>, HashMap<u64, u64>) {
                        let mut lb: HashMap<u64, u64> = HashMap::new();
                        let mut rb: HashMap<u64, u64> = HashMap::new();
                        for &u in &l_loc {
                            for (&k, &v) in &acc.u_bin[u as usize] {
                                *lb.entry(k).or_insert(0) += v;
                            }
                        }
                        for &u in &r_loc {
                            for (&k, &v) in &acc.u_bin[u as usize] {
                                *rb.entry(k).or_insert(0) += v;
                            }
                        }
                        (lb, rb)
                    };

                    let mut trig: Option<(u8, &'static str)> = None;
                    let mut cos_wg_opt: Option<f64> = None;

                    if l_bc_tot >= 15
                        && r_bc_tot >= 15
                        && l_bc_top.0 != r_bc_top.0
                        && (l_bc_top.1 as f64) / (l_bc_tot as f64) >= 0.75
                        && (r_bc_top.1 as f64) / (r_bc_tot as f64) >= 0.75
                        && direct_loc <= 2
                    {
                        trig = Some((0, "inter_chr"));
                    } else if l_ubp >= 150_000 && r_ubp >= 150_000 && direct_loc <= 1 {
                        let mut hap_sw_pre = l_h_tot >= 25
                            && r_h_tot >= 25
                            && l_h_top.0 != r_h_top.0
                            && (l_h_top.1 as f64) / (l_h_tot as f64) >= 0.75
                            && (r_h_top.1 as f64) / (r_h_tot as f64) >= 0.75;
                        if hap_sw_pre {
                            let mut direct_all = 0u64;
                            for i in 0..=t {
                                let u = ctg.anchors[i].1;
                                for j in (t + 1)..n {
                                    let v = ctg.anchors[j].1;
                                    if let Some(&c) = acc.intra.get(&pack_u32(u, v)) {
                                        direct_all += c;
                                        if direct_all > 1 {
                                            break;
                                        }
                                    }
                                }
                                if direct_all > 1 {
                                    break;
                                }
                            }
                            if direct_all > 1 {
                                hap_sw_pre = false;
                            }
                        }
                        let (l_bin, r_bin) = build_bins();
                        let cos_wg = cosine_u64(&l_bin, &r_bin);
                        cos_wg_opt = Some(cos_wg);
                        if hap_sw_pre && cos_wg < 0.20 {
                            trig = Some((1, "hap_sw"));
                        } else {
                            let shared_h = match (l_h_top.0, r_h_top.0) {
                                (Some(a), Some(b)) if a == b => a,
                                _ => ctg.ch_id,
                            };
                            let mut l_hb: HashMap<u32, u64> = HashMap::new();
                            let mut r_hb: HashMap<u32, u64> = HashMap::new();
                            for (&k, &v) in &l_bin {
                                if (k >> 32) as u32 == shared_h {
                                    l_hb.insert((k & 0xffff_ffff) as u32, v);
                                }
                            }
                            for (&k, &v) in &r_bin {
                                if (k >> 32) as u32 == shared_h {
                                    r_hb.insert((k & 0xffff_ffff) as u32, v);
                                }
                            }
                            let l_hb_tot: u64 = l_hb.values().sum();
                            let r_hb_tot: u64 = r_hb.values().sum();
                            if l_hb_tot >= 50 && r_hb_tot >= 50 {
                                let (l_pk, l_pk_cnt) = l_hb
                                    .iter()
                                    .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
                                    .map(|(&k, &v)| (k as i64, v))
                                    .unwrap();
                                let (r_pk, r_pk_cnt) = r_hb
                                    .iter()
                                    .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
                                    .map(|(&k, &v)| (k as i64, v))
                                    .unwrap();
                                if l_pk_cnt >= 20 && r_pk_cnt >= 20 {
                                    if let (Some(l_wm), Some(r_wm)) =
                                        (wmedian_bin(&l_hb), wmedian_bin(&r_hb))
                                    {
                                        let pk_sep_mb =
                                            ((l_pk - r_pk).abs() as f64) * (bin_bp as f64) / 1e6;
                                        let wm_sep_mb =
                                            ((l_wm - r_wm).abs() as f64) * (bin_bp as f64) / 1e6;
                                        let l_near_rpk = (l_hb
                                            .iter()
                                            .filter(|&(&b, _)| ((b as i64) - r_pk).abs() <= 4)
                                            .map(|(_, &v)| v)
                                            .sum::<u64>()
                                            as f64)
                                            / (l_hb_tot as f64);
                                        let r_near_lpk = (r_hb
                                            .iter()
                                            .filter(|&(&b, _)| ((b as i64) - l_pk).abs() <= 4)
                                            .map(|(_, &v)| v)
                                            .sum::<u64>()
                                            as f64)
                                            / (r_hb_tot as f64);
                                        let cos_h = cosine_u32(&l_hb, &r_hb);
                                        if pk_sep_mb >= 5.0
                                            && wm_sep_mb >= 4.0
                                            && l_near_rpk < 0.10
                                            && r_near_lpk < 0.10
                                            && cos_h < 0.15
                                        {
                                            trig = Some((2, "jump"));
                                        }
                                    }
                                }
                            }
                        }
                    }

                    if let Some((prio, btype)) = trig {
                        let cos_wg = cos_wg_opt.unwrap_or_else(|| {
                            let (lb, rb) = build_bins();
                            cosine_u64(&lb, &rb)
                        });
                        let better = match best_cut {
                            None => true,
                            Some((bp, bd, bc, _, _)) => {
                                (prio < bp)
                                    || (prio == bp && direct_loc < bd)
                                    || (prio == bp && direct_loc == bd && cos_wg < bc)
                            }
                        };
                        if better {
                            best_cut = Some((prio, direct_loc, cos_wg, orig_ia, btype));
                        }
                    }
                }

                best_cut.map(|(_, _, _, orig_ia, btype)| (ctg.ch_id, orig_ia, btype))
            })
            .collect()
    });

    let mut out = BufWriter::new(File::create(output)?);
    for (ch_id, orig_ia, btype) in breaks {
        writeln!(out, "{}\t{}\t{}", ch_id, orig_ia, btype)?;
    }
    out.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn synth_contact_mat(
        x_true: &[f64],
        alpha_true: f64,
        d0: f64,
        scale: f64,
    ) -> (Vec<f64>, Vec<f64>) {
        let n = x_true.len();
        let mut mf = vec![0.0f64; n * n];
        let mut mh = vec![0.0f64; n * n];
        for i in 0..n {
            for j in 0..n {
                let d = (x_true[i] - x_true[j]).abs() + d0;
                let w = scale * d.powf(-alpha_true);
                mf[i * n + j] = w;
                mh[i * n + j] = w;
            }
        }
        (mf, mh)
    }

    #[test]
    fn profile_3c_flips_over_55pct_single_contig_backbone() {
        let ctg_ranges = vec![(0usize, 24usize, 60_000_000i64), (24usize, 30usize, 12_000_000i64)];
        let n_b = 30usize;
        let mut x_true = vec![0.0f64; n_b];
        for b in 0..24 {
            x_true[b] = (23 - b) as f64 * 2_500_000.0 + 1_250_000.0;
        }
        for b in 24..30 {
            x_true[b] = 60_000_000.0 + (b - 24) as f64 * 2_000_000.0 + 1_000_000.0;
        }
        let (mf, mh) = synth_contact_mat(&x_true, 0.75, 100_000.0, 5e7);
        let params = ProfileParams::default();
        let (perm, nr, nf, nrev) = solve_chr_profile_poisson(&mf, &mh, n_b, &ctg_ranges, &params);
        assert_eq!(nr, 0);
        assert_eq!(nrev, 0);
        assert_eq!(nf, 1, "expected >55% single-contig backbone flip, got perm={perm:?}");
        assert_eq!(perm, vec![(0, true), (1, false)]);
    }

    #[test]
    fn profile_3c_pava_fixes_flat_decay_telomere_without_false_flip() {
        let ctg_ranges = vec![
            (0usize, 12usize, 6_000_000i64),
            (12usize, 44usize, 32_000_000i64),
            (44usize, 66usize, 22_000_000i64),
        ];
        let n_b = 66usize;
        let mut x_good = vec![0.0f64; n_b];
        for b in 0..12 {
            x_good[b] = (b as f64 + 0.5) * 500_000.0;
        }
        for b in 12..44 {
            x_good[b] = 6_000_100.0 + ((b - 12) as f64 + 0.5) * 1_000_000.0;
        }
        for b in 44..66 {
            x_good[b] = 38_000_200.0 + ((b - 44) as f64 + 0.5) * 1_000_000.0;
        }
        let params = ProfileParams::default();

        let (mf_ok, mh_ok) = synth_contact_mat(&x_good, 0.45, 100_000.0, 2e6);
        let (perm_ok, nr1, nf1, nrev1) =
            solve_chr_profile_poisson(&mf_ok, &mh_ok, n_b, &ctg_ranges, &params);
        assert_eq!(
            (nr1, nf1, nrev1),
            (0, 0, 0),
            "false telomere flip on correct flat-decay layout: {perm_ok:?}"
        );

        let mut x_inv = x_good.clone();
        x_inv[0..12].reverse();
        let (mf_inv, mh_inv) = synth_contact_mat(&x_inv, 0.45, 100_000.0, 2e6);
        let (perm_inv, nr2, nf2, nrev2) =
            solve_chr_profile_poisson(&mf_inv, &mh_inv, n_b, &ctg_ranges, &params);
        assert_eq!((nr2, nf2, nrev2), (0, 1, 0), "failed to rescue inverted flat-decay telomere: {perm_inv:?}");
        assert_eq!(perm_inv, vec![(0, true), (1, false), (2, false)]);
    }

    #[test]
    fn profile_3c_hybrid_q0_rescues_q1_desert_without_overriding_q1_contradiction() {
        // 3 contigs: [0..24) = 24 Mb body, [24..36) = 12 Mb arm (split into 2 contigs: 6+6 Mb)
        let ctg_ranges = vec![
            (0usize, 24usize, 24_000_000i64),
            (24usize, 30usize, 6_000_000i64),
            (30usize, 36usize, 6_000_000i64),
        ];
        let n_b = 36usize;
        let x_good: Vec<f64> = (0..n_b).map(|b| (b as f64 + 0.5) * 1_000_000.0).collect();
        let mut x_inv = x_good.clone();
        x_inv[24..36].reverse();

        // Case 1: IBD q1-desert on [24..36) (zero q1 contacts crossing cut, strong q0 contacts supporting reversal)
        let (mut mf_q1, mut mh_q1) = synth_contact_mat(&x_good, 0.9, 100_000.0, 1e7);
        for i in 24..36 {
            for j in 0..24 {
                mf_q1[i * n_b + j] = 0.0;
                mf_q1[j * n_b + i] = 0.0;
                mh_q1[i * n_b + j] = 0.0;
                mh_q1[j * n_b + i] = 0.0;
            }
        }
        let (mf_q0_inv, mh_q0_inv) = synth_contact_mat(&x_inv, 0.9, 100_000.0, 8e7);
        let params = ProfileParams::default();
        let (perm_res, _, _, nrev_res) = solve_chr_profile_poisson_hybrid(
            &mf_q1,
            &mh_q1,
            &mf_q0_inv,
            &mh_q0_inv,
            n_b,
            &ctg_ranges,
            &params,
            0.25,
        );
        assert!(nrev_res >= 1, "hybrid q0 should rescue reversed 2-contig arm in q1 desert: {perm_res:?}");
        assert_eq!(perm_res, vec![(0, false), (2, true), (1, true)]);

        // Case 2: Strong q1 supports current orientation `x_good`, while adversarial q0 pushes `x_inv` -> q1 guard MUST veto!
        let (mf_q1_good, mh_q1_good) = synth_contact_mat(&x_good, 0.9, 100_000.0, 2e7);
        let (mf_q0_bad, mh_q0_bad) = synth_contact_mat(&x_inv, 0.9, 100_000.0, 2e8);
        let (perm_veto, nr_v, nf_v, nrev_v) = solve_chr_profile_poisson_hybrid(
            &mf_q1_good,
            &mh_q1_good,
            &mf_q0_bad,
            &mh_q0_bad,
            n_b,
            &ctg_ranges,
            &params,
            0.25,
        );
        assert_eq!(
            (nr_v, nf_v, nrev_v),
            (0, 0, 0),
            "q1 guard failed to veto adversarial q0 flip: {perm_veto:?}"
        );
    }

    #[test]
    fn profile_3c_does_not_rotate_reversed_terminal_arm_with_rabl_contacts() {
        // Reproduces Otava Chr06g1: 52 Mb body (26 bins) + 18 Mb reversed short arm (9 bins, 2 contigs)
        // with strong Rabl telomere-telomere contacts between opposite chromosome ends.
        // Stage A must NOT cyclically rotate `[body | rev(arm)]` into `[rev(arm) | body]` (which would
        // lock the 74% body past `max_span_frac`); Stage B must instead flip the 26% short arm cleanly.
        let ctg_ranges = vec![
            (0usize, 26usize, 52_000_000i64),
            (26usize, 31usize, 10_000_000i64),
            (31usize, 35usize, 8_000_000i64),
        ];
        let n_b = 35usize;
        let x_true: Vec<f64> = (0..n_b).map(|b| (b as f64 + 0.5) * 2_000_000.0).collect();
        // Current layout has short arm [26..35) reversed
        let mut x_cur = x_true.clone();
        x_cur[26..35].reverse();
        let (mut mf, mut mh) = synth_contact_mat(&x_cur, 0.95, 100_000.0, 2e8);
        // Add realistic ~3.5x Rabl opposite-telomere enrichment between true ends (bin 0..4 and bin 26..30
        // in cur layout, which are true 0..8 Mb and true 62..70 Mb).
        for i in 0..4 {
            for j in 26..30 {
                let rabl = 25.0;
                mf[i * n_b + j] += rabl;
                mf[j * n_b + i] += rabl;
                mh[i * n_b + j] += rabl;
                mh[j * n_b + i] += rabl;
            }
        }
        let params = ProfileParams::default();
        let (perm, nr, _nf, nrev) = solve_chr_profile_poisson(&mf, &mh, n_b, &ctg_ranges, &params);
        assert_eq!(nr, 0, "Stage A falsely rotated a reversed terminal arm: {perm:?}");
        assert!(nrev >= 1, "Stage B should flip the reversed 2-contig terminal arm: {perm:?}");
        assert_eq!(perm, vec![(0, false), (2, true), (1, true)]);
    }

    #[test]
    fn profile_3c_blocks_non_adjacent_seam_rotation_but_allows_true_circle() {
        let params = ProfileParams::default();
        // Case 1: True cyclic rotation `[A | B]` (true chromosome rotated at 24 Mb out of 56 Mb) -> MUST rotate!
        let ctg_rot = vec![
            (0usize, 12usize, 24_000_000i64),
            (12usize, 20usize, 16_000_000i64),
            (20usize, 28usize, 16_000_000i64),
        ];
        let n_b = 28usize;
        // True positions: current [0..12) came from true [32..56 Mb), current [12..28) came from true [0..32 Mb)
        let mut x_true_rot = vec![0.0f64; n_b];
        for i in 0..12 {
            x_true_rot[i] = 32_000_000.0 + (i as f64 + 0.5) * 2_000_000.0;
        }
        for i in 12..28 {
            x_true_rot[i] = ((i - 12) as f64 + 0.5) * 2_000_000.0;
        }
        let (mf_rot, mh_rot) = synth_contact_mat(&x_true_rot, 0.95, 100_000.0, 2e8);
        let (perm_rot, nr_rot, _, _) = solve_chr_profile_poisson(&mf_rot, &mh_rot, n_b, &ctg_rot, &params);
        assert_eq!(nr_rot, 1, "Stage A should still rotate a genuine cyclic shift: {perm_rot:?}");
        assert_eq!(perm_rot, vec![(1, false), (2, false), (0, false)]);

        // Case 2: Reproduces Otava Chr06g1 — A=[70..26 Mb], B=[0..24 Mb, then misplaced 44..52 Mb at B_right]
        // with a q1-desert near A_right. Here `(A_left=70M, B_right=50M)` is 20 Mb apart (still closer than
        // other corners across the desert), so 4-corner alone would pass, yet short-range cis baseline MUST block!
        let ctg_bad = vec![
            (0usize, 14usize, 28_000_000i64),
            (14usize, 24usize, 20_000_000i64),
            (24usize, 28usize, 8_000_000i64),
        ];
        let mut x_phys = vec![0.0f64; n_b];
        for i in 0..14 {
            x_phys[i] = 72_000_000.0 - (i as f64 + 0.5) * 2_000_000.0; // 71M .. 45M
        }
        for i in 14..24 {
            x_phys[i] = ((i - 14) as f64 + 0.5) * 2_000_000.0; // 1M .. 19M
        }
        for i in 24..28 {
            x_phys[i] = 44_000_000.0 + ((i - 24) as f64 + 0.5) * 2_000_000.0; // 45M .. 51M (20 Mb from 71M!)
        }
        let (mut mf_bad, mut mh_bad) = synth_contact_mat(&x_phys, 1.0, 100_000.0, 2e8);
        // Attenuate A_right (bins 8..14) to mimic pericentromeric q1-desert
        for i in 8..14 {
            for j in 14..28 {
                mf_bad[i * n_b + j] *= 0.05;
                mf_bad[j * n_b + i] *= 0.05;
                mh_bad[i * n_b + j] *= 0.05;
                mh_bad[j * n_b + i] *= 0.05;
            }
        }
        let (_perm_bad, nr_bad, _, _) = solve_chr_profile_poisson(&mf_bad, &mh_bad, n_b, &ctg_bad, &params);
        assert_eq!(nr_bad, 0, "Stage A must block false rotation when seam is 20 Mb apart (far below cis baseline)");
    }

    #[test]
    fn profile_3c_hybrid_or_opt_relocates_low_q1_scatter_contig_and_respects_q1_veto() {
        // 7 contigs: 6 backbone contigs (6 Mb each = 6 bins each) + 1 misplaced 1 Mb low-q1 scatter contig
        // True layout: c0(6M), c1(6M), c2(6M), scatter(1M, 2 bins), c3(6M), c4(6M), c5(6M) -> total 38 bins
        // Initial layout has `scatter` misplaced at the left tip (slot 0) and flipped!
        let ctg_ranges = vec![
            (0usize, 2usize, 1_000_000i64),   // 0: misplaced scatter (true slot between c2 & c3)
            (2usize, 8usize, 6_000_000i64),   // 1: c0
            (8usize, 14usize, 6_000_000i64),  // 2: c1
            (14usize, 20usize, 6_000_000i64), // 3: c2
            (20usize, 26usize, 6_000_000i64), // 4: c3
            (26usize, 32usize, 6_000_000i64), // 5: c4
            (32usize, 38usize, 6_000_000i64), // 6: c5
        ];
        let n_b = 38usize;
        // True coordinates for bins in initial layout order
        let mut x_true = vec![0.0f64; n_b];
        // scatter (bins 0..2) truly lives at 18..19 Mb, inverted in initial layout
        x_true[0] = 18_750_000.0;
        x_true[1] = 18_250_000.0;
        // c0, c1, c2 (bins 2..20) live at 0..18 Mb
        for b in 2..20 {
            x_true[b] = ((b - 2) as f64 + 0.5) * 1_000_000.0;
        }
        // c3, c4, c5 (bins 20..38) live at 19..37 Mb
        for b in 20..38 {
            x_true[b] = 19_000_000.0 + ((b - 20) as f64 + 0.5) * 1_000_000.0;
        }

        // Case 1: scatter has zero inter-contig q1, strong q0 anchoring it between c2 and c3
        let (mut mf_q1, mut mh_q1) = synth_contact_mat(&x_true, 0.95, 100_000.0, 2e7);
        for i in 0..2 {
            for j in 2..n_b {
                mf_q1[i * n_b + j] = 0.0;
                mf_q1[j * n_b + i] = 0.0;
                mh_q1[i * n_b + j] = 0.0;
                mh_q1[j * n_b + i] = 0.0;
            }
        }
        let (mf_q0, mh_q0) = synth_contact_mat(&x_true, 0.95, 100_000.0, 8e7);
        let params = ProfileParams::default();
        let (perm, _, _, nrev) = solve_chr_profile_poisson_hybrid(
            &mf_q1,
            &mh_q1,
            &mf_q0,
            &mh_q0,
            n_b,
            &ctg_ranges,
            &params,
            0.25,
        );
        assert!(nrev >= 1, "Or-opt should relocate low-q1 scatter contig: {perm:?}");
        let pos0 = perm.iter().position(|&(ci, _)| ci == 0).unwrap();
        assert_eq!(pos0, 3, "scatter contig 0 should land between c2(idx 3) and c3(idx 4), got {perm:?}");
        assert_eq!(perm[pos0].1, true, "scatter contig 0 should also flip to true strand: {perm:?}");

        // Case 2: scatter has strong q1 keeping it at slot 0 (x_cur), while q0 tries to pull it to middle -> VETO!
        let mut x_cur = vec![0.0f64; n_b];
        x_cur[0] = 250_000.0;
        x_cur[1] = 750_000.0;
        for b in 2..n_b {
            x_cur[b] = 1_000_000.0 + ((b - 2) as f64 + 0.5) * 1_000_000.0;
        }
        let (mf_q1_cur, mh_q1_cur) = synth_contact_mat(&x_cur, 0.95, 100_000.0, 2e7);
        let (perm_v, _, _, _) = solve_chr_profile_poisson_hybrid(
            &mf_q1_cur,
            &mh_q1_cur,
            &mf_q0,
            &mh_q0,
            n_b,
            &ctg_ranges,
            &params,
            0.25,
        );
        assert_eq!(perm_v[0], (0, false), "q1 guard must veto moving q1-anchored contig 0: {perm_v:?}");
    }

    #[test]
    fn stage_b_fused_dense_kernel_and_batched_local_reversals_recover_all_inversions() {
        // 36 contigs x 2 bins each (n_b = 72, 1 Mb per contig, 36 Mb total) with dense contact
        // matrix (all off-diagonal entries > 0, triggering `use_fused_dense == true`) and 3
        // well-separated 2-contig local inversions at (3..=4), (16..=17), and (29..=30).
        let n_c = 36usize;
        let n_b = n_c * 2;
        let ctg_ranges: Vec<(usize, usize, i64)> =
            (0..n_c).map(|c| (c * 2, c * 2 + 2, 1_000_000i64)).collect();
        let mut x_true = vec![0.0f64; n_b];
        for c in 0..n_c {
            x_true[c * 2] = c as f64 * 1_000_000.0 + 250_000.0;
            x_true[c * 2 + 1] = c as f64 * 1_000_000.0 + 750_000.0;
        }
        // Apply 3 local 2-contig inversions to the true coordinates so initial layout is inverted
        // at [3..=4], [16..=17], and [29..=30] (> 10 Mb apart -> disjoint batching triggers).
        for &(a, b) in &[(3usize, 4usize), (16usize, 17usize), (29usize, 30usize)] {
            let ba = a * 2;
            let bb = (b + 1) * 2;
            x_true[ba..bb].reverse();
        }
        let (mf, mh) = synth_contact_mat(&x_true, 0.95, 100_000.0, 2e7);
        let params = ProfileParams::default();

        // Direct numerical check: `accum_dense_lut_side_fused` vs exact `accum_dense_lut_side` + CSR
        let mut vf = vec![0.0f64; n_b];
        let mut vh = vec![0.0f64; n_b];
        for i in 0..n_b {
            for j in 0..n_b {
                vf[i] += mf[i * n_b + j];
                vh[i] += mh[i * n_b + j];
            }
        }
        let x_cur: Vec<f64> = (0..n_b).map(|b| (b as f64 + 0.5) * 500_000.0).collect();
        let decay_f = EmpiricalDecay::fit(&mf, &vf, &x_cur, n_b, 36_000_000.0, params.d0, params.alpha);
        let decay_h = EmpiricalDecay::fit(&mh, &vh, &x_cur, n_b, 36_000_000.0, params.d0, params.alpha);
        let mut lut_pair = [[0.0f32; 8]; 512];
        for t in 0..512 {
            lut_pair[t] = [
                decay_f.lut_f[t] as f32,
                decay_f.lut_f_diff[t] as f32,
                decay_h.lut_f[t] as f32,
                decay_h.lut_f_diff[t] as f32,
                decay_f.lut_logf[t] as f32,
                decay_f.lut_logf_diff[t] as f32,
                decay_h.lut_logf[t] as f32,
                decay_h.lut_logf_diff[t] as f32,
            ];
        }
        let ax_f32: Vec<f32> = x_cur.iter().map(|&v| v as f32).collect();
        let u = 6usize;
        let xr = (3_000_000.0 + 5_000_000.0) - x_cur[u];
        let mut ef2_a = vec![0.0f64; 6];
        let mut eh2_a = vec![0.0f64; 6];
        let mut ef2_b = vec![0.0f64; 6];
        let mut eh2_b = vec![0.0f64; 6];
        let amf_row: Vec<f32> = (0..6).map(|v| mf[u * n_b + v] as f32).collect();
        let amh_row: Vec<f32> = (0..6).map(|v| mh[u * n_b + v] as f32).collect();
        let alfo_row: Vec<f32> = (0..6)
            .map(|v| decay_f.eval((x_cur[u] - x_cur[v]).abs() + params.d0).0 as f32)
            .collect();
        let alho_row: Vec<f32> = (0..6)
            .map(|v| decay_h.eval((x_cur[u] - x_cur[v]).abs() + params.d0).0 as f32)
            .collect();
        let (ef1_a, eh1_a) = accum_dense_lut_side(
            true,
            xr as f32 + params.d0 as f32,
            params.d0 as f32 - xr as f32,
            decay_f.u_lo as f32,
            decay_f.inv_step as f32,
            vf[u],
            vh[u],
            &ax_f32[..6],
            &vf[..6],
            &vh[..6],
            &decay_f.lut_f,
            &decay_f.lut_f_diff,
            &decay_h.lut_f,
            &decay_h.lut_f_diff,
            &mut ef2_a,
            &mut eh2_a,
        );
        let (ef1_b, eh1_b, mf_dl_b, mh_dl_b, _, _) = accum_dense_lut_side_fused(
            true,
            xr as f32 + params.d0 as f32,
            params.d0 as f32 - xr as f32,
            decay_f.u_lo as f32,
            decay_f.inv_step as f32,
            vf[u],
            vh[u],
            &ax_f32[..6],
            &vf[..6],
            &vh[..6],
            &amf_row,
            &amh_row,
            &alfo_row,
            &alho_row,
            &lut_pair,
            &mut ef2_b,
            &mut eh2_b,
        );
        assert!((ef1_a - ef1_b).abs() / ef1_a.abs().max(1e-12) < 1e-5);
        assert!((eh1_a - eh1_b).abs() / eh1_a.abs().max(1e-12) < 1e-5);
        let mut mf_dl_ref = 0.0f64;
        let mut mh_dl_ref = 0.0f64;
        for v in 0..6 {
            let dn = (xr - x_cur[v]).abs() + params.d0;
            let lfn_f = decay_f.eval_log_from_u(fast_ln_f64(dn));
            let lfn_h = decay_h.eval_log_from_u(fast_ln_f64(dn));
            mf_dl_ref += mf[u * n_b + v] * (lfn_f - alfo_row[v] as f64);
            mh_dl_ref += mh[u * n_b + v] * (lfn_h - alho_row[v] as f64);
        }
        assert!((mf_dl_ref - mf_dl_b).abs() / mf_dl_ref.abs().max(1.0) < 1e-3);
        assert!((mh_dl_ref - mh_dl_b).abs() / mh_dl_ref.abs().max(1.0) < 1e-3);

        let (perm, nr, _nf, nrev) = solve_chr_profile_poisson(&mf, &mh, n_b, &ctg_ranges, &params);
        assert_eq!(nr, 0);
        assert!(nrev >= 3, "Stage B must recover all 3 local inversions, got nrev={nrev}, perm={perm:?}");
        for &(a, b) in &[(3usize, 4usize), (16usize, 17usize), (29usize, 30usize)] {
            assert_eq!(perm[a], (b, true), "inversion at ({a},{b}) not recovered: {:?}", &perm[a..=b]);
            assert_eq!(perm[b], (a, true), "inversion at ({a},{b}) not recovered: {:?}", &perm[a..=b]);
        }
    }

    #[test]
    fn stage_a_rotates_two_contig_split_arm_chromosome() {
        // 2-contig chromosome: 40 Mb (20 bins) + 20 Mb (10 bins) cyclically rotated `[A, B]`
        // where true order is `[B, A]` (mirrors POJ `Chr01g6`).
        let ctg_ranges = vec![(0usize, 20usize, 40_000_000i64), (20usize, 30usize, 20_000_000i64)];
        let n_b = 30usize;
        let mut x_true = vec![0.0f64; n_b];
        // True positions: contig 1 (bins 20..30) at 0..20 Mb, contig 0 (bins 0..20) at 20..60 Mb
        for b in 20..30 {
            x_true[b] = (b - 20) as f64 * 2_000_000.0 + 1_000_000.0;
        }
        for b in 0..20 {
            x_true[b] = 20_000_000.0 + b as f64 * 2_000_000.0 + 1_000_000.0;
        }
        let (mf, mh) = synth_contact_mat(&x_true, 1.0, 100_000.0, 4e8);
        let params = ProfileParams::default();
        let (perm, nr, _nf, _nrev) = solve_chr_profile_poisson(&mf, &mh, n_b, &ctg_ranges, &params);
        assert_eq!(nr, 1, "2-contig split-arm chromosome must rotate cleanly: perm={perm:?}");
        assert_eq!(perm, vec![(1, false), (0, false)], "unexpected 2-contig perm: {perm:?}");
    }

    #[test]
    fn stage_c_relocates_misplaced_and_inverted_large_and_multi_contig_segments() {
        let params = ProfileParams::default();

        // Case 1: 6-contig 75 Mb chromosome where a large 15 Mb interior contig (`ctg 2` in true order)
        // is misplaced AND inverted at the tail (initial order: [0, 1, 3, 4, 5, 2_rev], mirroring Chr06g11).
        let true_lens = [10_000_000i64, 15_000_000, 15_000_000, 15_000_000, 10_000_000, 10_000_000];
        let true_nb = [5usize, 8, 8, 8, 5, 5];
        let init_order = [(0usize, false), (1, false), (3, false), (4, false), (5, false), (2, true)];
        let mut true_starts = [0.0f64; 6];
        let mut cur = 0.0f64;
        for i in 0..6 {
            true_starts[i] = cur;
            cur += true_lens[i] as f64;
        }
        let mut ctg_ranges = Vec::new();
        let mut x_true = Vec::new();
        let mut b_off = 0usize;
        for &(ci, is_rev) in &init_order {
            let nb = true_nb[ci];
            let clen = true_lens[ci];
            let bsize = clen as f64 / nb as f64;
            ctg_ranges.push((b_off, b_off + nb, clen));
            for t in 0..nb {
                let idx_t = if is_rev { nb - 1 - t } else { t };
                x_true.push(true_starts[ci] + (idx_t as f64 + 0.5) * bsize);
            }
            b_off += nb;
        }
        let (mf1, mh1) = synth_contact_mat(&x_true, 1.0, 100_000.0, 4e7);
        let (perm1, _nr1, _nf1, nrev1) = solve_chr_profile_poisson(&mf1, &mh1, b_off, &ctg_ranges, &params);
        let decoded1: Vec<(usize, bool)> = perm1
            .iter()
            .map(|&(p_idx, flp)| {
                let (orig, r0) = init_order[p_idx];
                (orig, r0 ^ flp)
            })
            .collect();
        let expected_fwd: Vec<(usize, bool)> = (0..6).map(|i| (i, false)).collect();
        let expected_rev: Vec<(usize, bool)> = (0..6).rev().map(|i| (i, true)).collect();
        assert!(
            nrev1 >= 1 && (decoded1 == expected_fwd || decoded1 == expected_rev),
            "Case 1 large misplaced+inverted 15 Mb contig failed: decoded={decoded1:?}, nrev={nrev1}"
        );

        // Case 2: 8-contig 80 Mb chromosome where a 2-contig block (true [2, 3], 10 Mb total)
        // is misplaced AND inverted at the tail: init = [0, 1, 4, 5, 6, 7, 3_rev, 2_rev].
        let true_lens2 = [12_000_000i64, 12_000_000, 5_000_000, 5_000_000, 12_000_000, 12_000_000, 11_000_000, 11_000_000];
        let true_nb2 = [6usize, 6, 4, 4, 6, 6, 6, 6];
        let init_order2 = [
            (0usize, false),
            (1, false),
            (4, false),
            (5, false),
            (6, false),
            (7, false),
            (3, true),
            (2, true),
        ];
        let mut true_starts2 = [0.0f64; 8];
        let mut cur2 = 0.0f64;
        for i in 0..8 {
            true_starts2[i] = cur2;
            cur2 += true_lens2[i] as f64;
        }
        let mut ctg_ranges2 = Vec::new();
        let mut x_true2 = Vec::new();
        let mut b_off2 = 0usize;
        for &(ci, is_rev) in &init_order2 {
            let nb = true_nb2[ci];
            let clen = true_lens2[ci];
            let bsize = clen as f64 / nb as f64;
            ctg_ranges2.push((b_off2, b_off2 + nb, clen));
            for t in 0..nb {
                let idx_t = if is_rev { nb - 1 - t } else { t };
                x_true2.push(true_starts2[ci] + (idx_t as f64 + 0.5) * bsize);
            }
            b_off2 += nb;
        }
        let (mf2, mh2) = synth_contact_mat(&x_true2, 1.0, 100_000.0, 4e7);
        let (perm2, _nr2, _nf2, nrev2) = solve_chr_profile_poisson(&mf2, &mh2, b_off2, &ctg_ranges2, &params);
        let decoded2: Vec<(usize, bool)> = perm2
            .iter()
            .map(|&(p_idx, flp)| {
                let (orig, r0) = init_order2[p_idx];
                (orig, r0 ^ flp)
            })
            .collect();
        let exp2_fwd: Vec<(usize, bool)> = (0..8).map(|i| (i, false)).collect();
        let exp2_rev: Vec<(usize, bool)> = (0..8).rev().map(|i| (i, true)).collect();
        assert!(
            nrev2 >= 1 && (decoded2 == exp2_fwd || decoded2 == exp2_rev),
            "Case 2 multi-contig k=2 misplaced+inverted block failed: decoded={decoded2:?}, nrev={nrev2}"
        );

        // Case 3: Stage C must NOT bypass Stage A's anti-Rabl guards via unflipped tip-to-opposite-tip
        // cyclic rotation on a correctly ordered 3-contig `[16 Mb | 24 Mb | 20 Mb]` chromosome with
        // pericentromeric contact depletion + outer-2 Mb Rabl telomere contact enrichment.
        let ctg_r3 = vec![(0usize, 8usize, 16_000_000i64), (8, 20, 24_000_000), (20, 30, 20_000_000)];
        let n_b3 = 30usize;
        let x3: Vec<f64> = (0..n_b3).map(|b| b as f64 * 2_000_000.0 + 1_000_000.0).collect();
        let (mut mf3, mut mh3) = synth_contact_mat(&x3, 1.0, 100_000.0, 4e7);
        // Suppress pericentromeric seam [7..=9] and enrich outer-2 Mb Rabl telomere corner (bin 0 <-> bin 29)
        for i in 0..8 {
            for j in 8..12 {
                mf3[i * n_b3 + j] *= 0.1;
                mf3[j * n_b3 + i] *= 0.1;
                mh3[i * n_b3 + j] *= 0.1;
                mh3[j * n_b3 + i] *= 0.1;
            }
        }
        mf3[0 * n_b3 + 29] += 600.0;
        mf3[29 * n_b3 + 0] += 600.0;
        mh3[0 * n_b3 + 29] += 600.0;
        mh3[29 * n_b3 + 0] += 600.0;
        let (perm3, nr3, nf3, nrev3) = solve_chr_profile_poisson(&mf3, &mh3, n_b3, &ctg_r3, &params);
        assert_eq!(
            (nr3, nf3, nrev3, perm3.as_slice()),
            (0, 0, 0, &[(0, false), (1, false), (2, false)][..]),
            "Stage C must not bypass Stage A anti-Rabl guard on [16|24|20] Mb: perm={perm3:?}"
        );
    }
}

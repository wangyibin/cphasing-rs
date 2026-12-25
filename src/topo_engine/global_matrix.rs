use super::pqs_fast::{
    ConcatU64Grouper, ShardFooter, is_numeric_ridx_arrow_dtype, is_u64_col_non_decreasing,
    range_has_any,
};
use anyhow::{Context, Result, bail};
use flate2::read::MultiGzDecoder;
use hashbrown::HashMap;
use polars::prelude::*;
use std::fs::File;
use std::hash::Hasher;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use twox_hash::XxHash64;
use walkdir::WalkDir;

/// Process PQS shards across plain OS worker threads (never an outer rayon pool)
/// so Polars's internal rayon pool cannot recursively work-steal new shards onto
/// the same thread stack.
fn run_shards_scoped<T, F, I, M>(
    shards: &[PathBuf],
    threads: usize,
    init: I,
    process: F,
    merge: M,
) -> Result<T>
where
    T: Send,
    I: Fn() -> T + Sync,
    F: Fn(&Path) -> Result<T> + Sync,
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
                    match process(&shards[i]) {
                        Ok(part) => {
                            acc = merge(acc, part);
                        }
                        Err(e) => {
                            aborted.store(true, Ordering::Relaxed);
                            let mut guard = first_err.lock().unwrap();
                            if guard.is_none() {
                                *guard = Some(e);
                            }
                            break;
                        }
                    }
                }
                locals.lock().unwrap().push(acc);
            });
        }
    });
    if let Some(e) = first_err.into_inner().unwrap() {
        return Err(e);
    }
    let mut out = init();
    for part in locals.into_inner().unwrap() {
        out = merge(out, part);
    }
    Ok(out)
}

pub struct GlobalMatrixConfig {
    pub contigs_path: PathBuf,
    pub pairs_pqs: Option<PathBuf>,
    pub pairs_file: Option<PathBuf>,
    pub concat_pqs: Option<PathBuf>,
    pub min_mapq: u8,
    pub end_window: u64,
    pub decay_scale: f64,
    pub max_order: usize,
    pub min_count: u64,
    pub out_pairs: PathBuf,
    pub out_nodes: PathBuf,
    pub bipartite_a: Option<PathBuf>,
    pub bipartite_b: Option<PathBuf>,
    pub same_group: Option<PathBuf>,
    pub counts_bin: Option<PathBuf>,
    pub counts_bin_q1: Option<PathBuf>,
    pub q1_min_mapq: u8,
    pub pairs_4end_bin: Option<PathBuf>,
    pub threads: usize,
}

#[derive(Clone, Default)]
struct GlobalPair {
    raw_cnt: u64,
    fit_cnt: u64,
    held_cnt: u64,
    concat_w: f64,
    end_cnt: [u32; 4],
    end_w: [f64; 4],
}

impl GlobalPair {
    #[inline]
    fn merge(&mut self, other: &GlobalPair) {
        self.raw_cnt += other.raw_cnt;
        self.fit_cnt += other.fit_cnt;
        self.held_cnt += other.held_cnt;
        self.concat_w += other.concat_w;
        for k in 0..4 {
            self.end_cnt[k] = self.end_cnt[k].saturating_add(other.end_cnt[k]);
            self.end_w[k] += other.end_w[k];
        }
    }
}

#[derive(Clone, Default)]
struct GlobalNode {
    self_cnt: u64,
    inter_cnt: u64,
    concat_reads: u64,
}

enum GroupIndex {
    None,
    Bitmask(Vec<u128>),
    Lists(Vec<Vec<u32>>),
}

#[inline]
fn sorted_slice_intersects(a: &[u32], b: &[u32]) -> bool {
    let (mut i, mut j) = (0usize, 0usize);
    while i < a.len() && j < b.len() {
        let xa = a[i];
        let xb = b[j];
        if xa == xb {
            return true;
        } else if xa < xb {
            i += 1;
        } else {
            j += 1;
        }
    }
    false
}

struct ContigTable {
    names: Vec<String>,
    lens: Vec<u64>,
    name_to_id: HashMap<String, u32>,
    has_bipartite: bool,
    roles: Vec<u8>,
    groups: GroupIndex,
    sorted_all_names: Vec<String>,
    sorted_active_names: Vec<String>,
    sorted_active_a: Vec<String>,
    sorted_active_b: Vec<String>,
}

impl ContigTable {
    #[inline]
    fn pair_allowed(&self, id1: u32, id2: u32) -> bool {
        if self.has_bipartite {
            let r1 = self.roles[id1 as usize];
            let r2 = self.roles[id2 as usize];
            if !(((r1 & 1) != 0 && (r2 & 2) != 0) || ((r2 & 1) != 0 && (r1 & 2) != 0)) {
                return false;
            }
        }
        match &self.groups {
            GroupIndex::None => true,
            GroupIndex::Bitmask(m) => (m[id1 as usize] & m[id2 as usize]) != 0,
            GroupIndex::Lists(ls) => sorted_slice_intersects(&ls[id1 as usize], &ls[id2 as usize]),
        }
    }

    #[inline]
    fn rg_may_match_any(&self, b1: Option<(&[u8], &[u8])>, b2: Option<(&[u8], &[u8])>) -> bool {
        if self.sorted_all_names.is_empty() {
            return false;
        }
        if let Some((lo1, hi1)) = b1 {
            if !range_has_any(&self.sorted_all_names, lo1, hi1) {
                return false;
            }
        }
        if let Some((lo2, hi2)) = b2 {
            if !range_has_any(&self.sorted_all_names, lo2, hi2) {
                return false;
            }
        }
        true
    }

    #[inline]
    fn rg_may_match_active(
        &self,
        b1: Option<(&[u8], &[u8])>,
        b2: Option<(&[u8], &[u8])>,
    ) -> bool {
        if self.sorted_active_names.is_empty() {
            return false;
        }
        if let (Some((lo1, hi1)), Some((lo2, hi2))) = (b1, b2) {
            if lo1 == hi1 && lo2 == hi2 {
                if lo1 == lo2 {
                    return false;
                }
                if let (Ok(s1), Ok(s2)) = (std::str::from_utf8(lo1), std::str::from_utf8(lo2)) {
                    let (Some(&id1), Some(&id2)) =
                        (self.name_to_id.get(s1), self.name_to_id.get(s2))
                    else {
                        return false;
                    };
                    if id1 == id2
                        || self.lens[id1 as usize] == 0
                        || self.lens[id2 as usize] == 0
                        || !self.pair_allowed(id1, id2)
                    {
                        return false;
                    }
                    return true;
                }
            }
        }
        if self.has_bipartite {
            if self.sorted_active_a.is_empty() || self.sorted_active_b.is_empty() {
                return false;
            }
            let a1 = b1.map_or(true, |(lo, hi)| range_has_any(&self.sorted_active_a, lo, hi));
            let b1_ok = b1.map_or(true, |(lo, hi)| range_has_any(&self.sorted_active_b, lo, hi));
            let a2 = b2.map_or(true, |(lo, hi)| range_has_any(&self.sorted_active_a, lo, hi));
            let b2_ok = b2.map_or(true, |(lo, hi)| range_has_any(&self.sorted_active_b, lo, hi));
            if !((a1 && b2_ok) || (b1_ok && a2)) {
                return false;
            }
            return true;
        }
        if let Some((lo1, hi1)) = b1 {
            if !range_has_any(&self.sorted_active_names, lo1, hi1) {
                return false;
            }
        }
        if let Some((lo2, hi2)) = b2 {
            if !range_has_any(&self.sorted_active_names, lo2, hi2) {
                return false;
            }
        }
        true
    }
}

struct ShardAcc {
    pairs: HashMap<u64, GlobalPair>,
    nodes: Vec<GlobalNode>,
}

impl ShardAcc {
    fn new(n_nodes: usize) -> Self {
        Self {
            pairs: HashMap::new(),
            nodes: vec![GlobalNode::default(); n_nodes],
        }
    }

    fn merge(mut self, other: Self) -> Self {
        for (i, n) in other.nodes.into_iter().enumerate() {
            self.nodes[i].self_cnt += n.self_cnt;
            self.nodes[i].inter_cnt += n.inter_cnt;
            self.nodes[i].concat_reads += n.concat_reads;
        }
        if other.pairs.len() > self.pairs.len() {
            let mut bigger = other.pairs;
            for (k, v) in self.pairs {
                bigger.entry(k).and_modify(|e| e.merge(&v)).or_insert(v);
            }
            self.pairs = bigger;
        } else {
            for (k, v) in other.pairs {
                self.pairs.entry(k).and_modify(|e| e.merge(&v)).or_insert(v);
            }
        }
        self
    }
}

#[inline]
fn pack_pair(u: u32, v: u32) -> u64 {
    ((u as u64) << 32) | (v as u64)
}

#[inline]
fn hash_is_held_str(read_id: &str) -> bool {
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

fn open_text_reader(path: &Path) -> Result<Box<dyn BufRead>> {
    let f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    if path.to_string_lossy().ends_with(".gz") {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(f))))
    } else {
        Ok(Box::new(BufReader::new(f)))
    }
}

fn load_contigs(
    path: &Path,
    bipartite_a: Option<&Path>,
    bipartite_b: Option<&Path>,
    same_group: Option<&Path>,
) -> Result<ContigTable> {
    let reader = open_text_reader(path)?;
    let mut names = Vec::new();
    let mut lens = Vec::new();
    let mut name_to_id = HashMap::new();
    for line in reader.lines() {
        let line = line?;
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        let mut it = t.split_whitespace();
        if let (Some(name), Some(len_s)) = (it.next(), it.next()) {
            if let Ok(ln) = len_s.parse::<u64>() {
                if !name_to_id.contains_key(name) {
                    let id = names.len() as u32;
                    names.push(name.to_string());
                    lens.push(ln);
                    name_to_id.insert(name.to_string(), id);
                }
            }
        }
    }
    let has_bipartite = bipartite_a.is_some() || bipartite_b.is_some();
    let mut roles = if has_bipartite {
        vec![0u8; names.len()]
    } else {
        Vec::new()
    };
    if has_bipartite {
        let mark_set = |p: &Path, bit: u8, roles: &mut [u8]| -> Result<()> {
            let r = open_text_reader(p)?;
            for line in r.lines() {
                let line = line?;
                let t = line.trim();
                if t.is_empty() || t.starts_with('#') {
                    continue;
                }
                if let Some(name) = t.split_whitespace().next() {
                    if let Some(&id) = name_to_id.get(name) {
                        roles[id as usize] |= bit;
                    }
                }
            }
            Ok(())
        };
        if let Some(pa) = bipartite_a {
            mark_set(pa, 1, &mut roles)?;
        } else {
            for r in roles.iter_mut() {
                *r |= 1;
            }
        }
        if let Some(pb) = bipartite_b {
            mark_set(pb, 2, &mut roles)?;
        } else {
            for r in roles.iter_mut() {
                *r |= 2;
            }
        }
    }
    let groups = if let Some(gp) = same_group {
        let r = open_text_reader(gp)?;
        let mut group_to_id: HashMap<String, u32> = HashMap::new();
        let mut memberships: Vec<(u32, u32)> = Vec::new();
        for line in r.lines() {
            let line = line?;
            let t = line.trim();
            if t.is_empty() || t.starts_with('#') {
                continue;
            }
            let mut it = t.split_whitespace();
            if let (Some(cname), Some(gname)) = (it.next(), it.next()) {
                if let Some(&cid) = name_to_id.get(cname) {
                    let next_gid = group_to_id.len() as u32;
                    let gid = if let Some(&existing) = group_to_id.get(gname) {
                        existing
                    } else {
                        group_to_id.insert(gname.to_string(), next_gid);
                        next_gid
                    };
                    memberships.push((cid, gid));
                }
            }
        }
        if group_to_id.len() <= 128 {
            let mut masks = vec![0u128; names.len()];
            for (cid, gid) in memberships {
                masks[cid as usize] |= 1u128 << gid;
            }
            GroupIndex::Bitmask(masks)
        } else {
            let mut lists: Vec<Vec<u32>> = vec![Vec::new(); names.len()];
            for (cid, gid) in memberships {
                lists[cid as usize].push(gid);
            }
            for ls in lists.iter_mut() {
                ls.sort_unstable();
                ls.dedup();
            }
            GroupIndex::Lists(lists)
        }
    } else {
        GroupIndex::None
    };
    let mut sorted_all_names = names.clone();
    sorted_all_names.sort_unstable_by(|a, b| a.as_bytes().cmp(b.as_bytes()));
    let mut sorted_active_names: Vec<String> = Vec::new();
    let mut sorted_active_a: Vec<String> = Vec::new();
    let mut sorted_active_b: Vec<String> = Vec::new();
    for (id, name) in names.iter().enumerate() {
        if lens[id] == 0 {
            continue;
        }
        let in_grp = match &groups {
            GroupIndex::None => true,
            GroupIndex::Bitmask(m) => m[id] != 0,
            GroupIndex::Lists(ls) => !ls[id].is_empty(),
        };
        if !in_grp {
            continue;
        }
        if has_bipartite {
            let r = roles[id];
            if r == 0 {
                continue;
            }
            if (r & 1) != 0 {
                sorted_active_a.push(name.clone());
            }
            if (r & 2) != 0 {
                sorted_active_b.push(name.clone());
            }
        }
        sorted_active_names.push(name.clone());
    }
    sorted_active_names.sort_unstable_by(|a, b| a.as_bytes().cmp(b.as_bytes()));
    sorted_active_a.sort_unstable_by(|a, b| a.as_bytes().cmp(b.as_bytes()));
    sorted_active_b.sort_unstable_by(|a, b| a.as_bytes().cmp(b.as_bytes()));
    Ok(ContigTable {
        names,
        lens,
        name_to_id,
        has_bipartite,
        roles,
        groups,
        sorted_all_names,
        sorted_active_names,
        sorted_active_a,
        sorted_active_b,
    })
}

fn collect_pqs_shards(pqs_dir: &Path, min_mapq: u8) -> Result<Vec<PathBuf>> {
    let primary = pqs_dir.join(if min_mapq >= 1 { "q1" } else { "q0" });
    let dir = if primary.is_dir() {
        primary
    } else if pqs_dir.join("q0").is_dir() {
        pqs_dir.join("q0")
    } else {
        bail!("missing q1/q0 partition directory in {}", pqs_dir.display());
    };
    let mut files: Vec<PathBuf> = WalkDir::new(&dir)
        .max_depth(1)
        .into_iter()
        .filter_map(|e| e.ok())
        .map(|e| e.into_path())
        .filter(|p| p.extension().and_then(|s| s.to_str()) == Some("parquet"))
        .collect();
    files.sort();
    Ok(files)
}

enum ChromLookup<'a> {
    CatSlice {
        slice: &'a [u32],
        lut: Vec<u32>,
        active_ids: Vec<u32>,
    },
    Cat {
        phys: &'a UInt32Chunked,
        lut: Vec<u32>,
        active_ids: Vec<u32>,
    },
    Str {
        ca: &'a StringChunked,
        map: &'a HashMap<String, u32>,
    },
}

impl<'a> ChromLookup<'a> {
    fn from_column(col: &'a Column, map: &'a HashMap<String, u32>) -> Result<(Self, bool)> {
        Self::from_column_filtered(col, map, None, None, None)
    }

    fn from_column_table(col: &'a Column, table: &'a ContigTable) -> Result<(Self, bool)> {
        let roles_opt = if table.has_bipartite {
            Some(table.roles.as_slice())
        } else {
            None
        };
        let groups_opt = match table.groups {
            GroupIndex::None => None,
            _ => Some(&table.groups),
        };
        Self::from_column_filtered(
            col,
            &table.name_to_id,
            roles_opt,
            Some(&table.lens),
            groups_opt,
        )
    }

    fn from_column_filtered(
        col: &'a Column,
        map: &'a HashMap<String, u32>,
        roles: Option<&[u8]>,
        lens: Option<&[u64]>,
        groups: Option<&GroupIndex>,
    ) -> Result<(Self, bool)> {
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
                let mut active_ids: Vec<u32> = Vec::new();
                for (code, s) in entries {
                    if let Some(&id) = map.get(s) {
                        if let Some(rl) = roles {
                            if rl[id as usize] == 0 {
                                continue;
                            }
                        }
                        if let Some(ls) = lens {
                            if ls[id as usize] == 0 {
                                continue;
                            }
                        }
                        if let Some(gidx) = groups {
                            let active = match gidx {
                                GroupIndex::None => true,
                                GroupIndex::Bitmask(m) => m[id as usize] != 0,
                                GroupIndex::Lists(v) => !v[id as usize].is_empty(),
                            };
                            if !active {
                                continue;
                            }
                        }
                        lut[code as usize] = id;
                        active_ids.push(id);
                    }
                }
                active_ids.sort_unstable();
                active_ids.dedup();
                let any_match = !active_ids.is_empty();
                let phys = ca.physical();
                if phys.null_count() == 0 {
                    if let Ok(slice) = phys.cont_slice() {
                        return Ok((
                            Self::CatSlice {
                                slice,
                                lut,
                                active_ids,
                            },
                            any_match,
                        ));
                    }
                }
                Ok((
                    Self::Cat {
                        phys,
                        lut,
                        active_ids,
                    },
                    any_match,
                ))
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
    fn active_ids(&self) -> Option<&[u32]> {
        match self {
            Self::CatSlice { active_ids, .. } | Self::Cat { active_ids, .. } => Some(active_ids),
            Self::Str { .. } => None,
        }
    }

    /// Stage-1 dictionary-level check: returns `false` only when it is guaranteed that NO pair
    /// `(id1, id2)` drawn from the two columns' dictionaries satisfies `id1 != id2 && table.pair_allowed`.
    fn may_pair_with(&self, other: &Self, table: &ContigTable) -> bool {
        let (Some(a1), Some(a2)) = (self.active_ids(), other.active_ids()) else {
            return true;
        };
        if a1.is_empty() || a2.is_empty() {
            return false;
        }
        if a1.len() == 1 && a2.len() == 1 {
            return a1[0] != a2[0] && table.pair_allowed(a1[0], a2[0]);
        }
        if table.has_bipartite {
            let mut r1 = 0u8;
            for &id in a1 {
                r1 |= table.roles[id as usize];
            }
            let mut r2 = 0u8;
            for &id in a2 {
                r2 |= table.roles[id as usize];
            }
            if !(((r1 & 1) != 0 && (r2 & 2) != 0) || ((r2 & 1) != 0 && (r1 & 2) != 0)) {
                return false;
            }
        }
        if let GroupIndex::Bitmask(ref masks) = table.groups {
            let mut m1 = 0u128;
            for &id in a1 {
                m1 |= masks[id as usize];
            }
            let mut m2 = 0u128;
            for &id in a2 {
                m2 |= masks[id as usize];
            }
            if (m1 & m2) == 0 {
                return false;
            }
        }
        if a1.len().saturating_mul(a2.len()) <= 65_536 {
            for &id1 in a1 {
                for &id2 in a2 {
                    if id1 != id2 && table.pair_allowed(id1, id2) {
                        return true;
                    }
                }
            }
            return false;
        }
        true
    }

    #[inline]
    fn get_id(&self, i: usize) -> u32 {
        match self {
            Self::CatSlice { slice, lut, .. } => {
                lut.get(slice[i] as usize).copied().unwrap_or(u32::MAX)
            }
            Self::Cat { phys, lut, .. } => phys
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

#[inline]
fn record_global_pair(
    acc: &mut ShardAcc,
    table: &ContigTable,
    id1: u32,
    pos1: u64,
    id2: u32,
    pos2: u64,
    is_held: bool,
    end_window: u64,
    inv_decay: f64,
) {
    if id1 == id2 {
        acc.nodes[id1 as usize].self_cnt += 1;
        return;
    }
    if !table.pair_allowed(id1, id2) {
        return;
    }
    acc.nodes[id1 as usize].inter_cnt += 1;
    acc.nodes[id2 as usize].inter_cnt += 1;

    let (u, pu, v, pv) = if id1 < id2 {
        (id1, pos1, id2, pos2)
    } else {
        (id2, pos2, id1, pos1)
    };
    let lu = table.lens[u as usize];
    let lv = table.lens[v as usize];
    if lu == 0 || lv == 0 {
        return;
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

    let slot = acc.pairs.entry(pack_pair(u, v)).or_default();
    slot.raw_cnt += 1;
    if is_held {
        slot.held_cnt += 1;
    } else {
        slot.fit_cnt += 1;
    }
    slot.end_cnt[eidx] = slot.end_cnt[eidx].saturating_add(1);
    slot.end_w[eidx] += gw;
}

fn process_pairs_shard(
    shard: &Path,
    table: &ContigTable,
    min_mapq: u8,
    end_window: u64,
    inv_decay: f64,
) -> Result<ShardAcc> {
    let mut acc = ShardAcc::new(table.names.len());
    let footer = ShardFooter::open(shard)?;
    if !footer.schema.contains("chrom1")
        || !footer.schema.contains("pos1")
        || !footer.schema.contains("chrom2")
        || !footer.schema.contains("pos2")
    {
        return Ok(acc);
    }
    let has_rid = footer.schema.contains("read_idx");
    let has_mq = min_mapq > 0 && footer.schema.contains("mapq");
    let c1_col = footer.find_rg_col_idx("chrom1");
    let c2_col = footer.find_rg_col_idx("chrom2");

    for rg_idx in 0..footer.num_row_groups() {
        if footer.rg_num_rows(rg_idx) == 0 {
            continue;
        }
        let b1 = c1_col.and_then(|c| footer.rg_str_bounds(rg_idx, c));
        let b2 = c2_col.and_then(|c| footer.rg_str_bounds(rg_idx, c));
        if !table.rg_may_match_any(b1, b2) {
            continue;
        }

        let df_c = footer.read_single_rg(
            shard,
            rg_idx,
            vec!["chrom1".to_string(), "chrom2".to_string()],
        )?;
        let nrows = df_c.height();
        if nrows == 0 {
            continue;
        }
        let (c1, any1) = ChromLookup::from_column(df_c.column("chrom1")?, &table.name_to_id)?;
        let (c2, any2) = ChromLookup::from_column(df_c.column("chrom2")?, &table.name_to_id)?;
        if !any1 || !any2 {
            continue;
        }

        let mut cols2 = vec!["pos1".to_string(), "pos2".to_string()];
        if has_rid {
            cols2.push("read_idx".to_string());
        }
        if has_mq {
            cols2.push("mapq".to_string());
        }
        let df = footer.read_single_rg(shard, rg_idx, cols2)?;
        if df.height() != nrows {
            continue;
        }

        let p1_raw = df.column("pos1")?;
        let p1_cast = if !matches!(p1_raw.dtype(), DataType::UInt32 | DataType::UInt64) {
            Some(p1_raw.cast(&DataType::UInt64)?)
        } else {
            None
        };
        let p2_raw = df.column("pos2")?;
        let p2_cast = if !matches!(p2_raw.dtype(), DataType::UInt32 | DataType::UInt64) {
            Some(p2_raw.cast(&DataType::UInt64)?)
        } else {
            None
        };
        let p1 = PosSlice::from_column(p1_cast.as_ref().unwrap_or(p1_raw))?;
        let p2 = PosSlice::from_column(p2_cast.as_ref().unwrap_or(p2_raw))?;

        let mq_cast = if has_mq && !matches!(df.column("mapq")?.dtype(), DataType::UInt8) {
            Some(df.column("mapq")?.cast(&DataType::UInt8)?)
        } else {
            None
        };
        let mq = if has_mq {
            Some(U8Slice::from_column(
                mq_cast
                    .as_ref()
                    .unwrap_or_else(|| df.column("mapq").unwrap()),
            )?)
        } else {
            None
        };

        let ridx_is_u64 = has_rid
            && matches!(
                df.column("read_idx")?.dtype(),
                DataType::UInt64 | DataType::Int64 | DataType::UInt32 | DataType::Int32
            );
        let ridx_cast = if has_rid {
            let rc = df.column("read_idx")?;
            if ridx_is_u64 && !matches!(rc.dtype(), DataType::UInt64) {
                Some(rc.cast(&DataType::UInt64)?)
            } else if !ridx_is_u64 && !matches!(rc.dtype(), DataType::String) {
                Some(rc.cast(&DataType::String)?)
            } else {
                None
            }
        } else {
            None
        };
        let ridx_u64 = if has_rid && ridx_is_u64 {
            Some(
                ridx_cast
                    .as_ref()
                    .unwrap_or_else(|| df.column("read_idx").unwrap())
                    .u64()?,
            )
        } else {
            None
        };
        let ridx_u64_sl = ridx_u64.and_then(|ca| {
            if ca.null_count() == 0 {
                ca.cont_slice().ok()
            } else {
                None
            }
        });
        let ridx_str = if has_rid && !ridx_is_u64 {
            Some(
                ridx_cast
                    .as_ref()
                    .unwrap_or_else(|| df.column("read_idx").unwrap())
                    .str()?,
            )
        } else {
            None
        };

        for i in 0..nrows {
            if let Some(ref m) = mq {
                if m.get(i) < min_mapq {
                    continue;
                }
            }
            let id1 = c1.get_id(i);
            if id1 == u32::MAX {
                continue;
            }
            let id2 = c2.get_id(i);
            if id2 == u32::MAX {
                continue;
            }
            let (Some(pos1), Some(pos2)) = (p1.get(i), p2.get(i)) else {
                continue;
            };
            let is_held = if let Some(sl) = ridx_u64_sl {
                hash_is_held_u64(sl[i])
            } else if let Some(ca) = ridx_u64 {
                ca.get(i)
                    .map(hash_is_held_u64)
                    .unwrap_or_else(|| ((pos1 ^ (pos2 << 1)) & 1) == 1)
            } else if let Some(ca) = ridx_str {
                ca.get(i)
                    .map(hash_is_held_str)
                    .unwrap_or_else(|| ((pos1 ^ (pos2 << 1)) & 1) == 1)
            } else {
                ((pos1 ^ (pos2 << 1)) & 1) == 1
            };
            record_global_pair(
                &mut acc, table, id1, pos1, id2, pos2, is_held, end_window, inv_decay,
            );
        }
    }
    Ok(acc)
}

fn process_pairs_file(
    path: &Path,
    table: &ContigTable,
    min_mapq: u8,
    end_window: u64,
    inv_decay: f64,
) -> Result<ShardAcc> {
    let mut acc = ShardAcc::new(table.names.len());
    let reader = open_text_reader(path)?;
    for line in reader.lines() {
        let line = line?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut it = line.split('\t');
        let (Some(rid), Some(c1), Some(p1s), Some(c2), Some(p2s)) =
            (it.next(), it.next(), it.next(), it.next(), it.next())
        else {
            continue;
        };
        let (Some(&id1), Some(&id2)) = (table.name_to_id.get(c1), table.name_to_id.get(c2)) else {
            continue;
        };
        let (Ok(pos1), Ok(pos2)) = (p1s.parse::<u64>(), p2s.parse::<u64>()) else {
            continue;
        };
        // Optional strand1, strand2, mapq1, mapq2
        let _s1 = it.next();
        let _s2 = it.next();
        if min_mapq > 0 {
            if let (Some(mq1s), Some(mq2s)) = (it.next(), it.next()) {
                if let (Ok(mq1), Ok(mq2)) = (mq1s.parse::<u8>(), mq2s.parse::<u8>()) {
                    if mq1.min(mq2) < min_mapq {
                        continue;
                    }
                }
            }
        }
        let is_held = hash_is_held_str(rid);
        record_global_pair(
            &mut acc, table, id1, pos1, id2, pos2, is_held, end_window, inv_decay,
        );
    }
    Ok(acc)
}

#[inline]
fn flush_concat_hits(acc: &mut ShardAcc, table: &ContigTable, hits: &mut Vec<u32>, max_order: usize) {
    if hits.len() < 2 {
        hits.clear();
        return;
    }
    hits.sort_unstable();
    hits.dedup();
    let k = hits.len();
    if k >= 2 && k <= max_order {
        let w = 1.0 / ((k - 1) as f64);
        for &u in hits.iter() {
            acc.nodes[u as usize].concat_reads += 1;
        }
        for i in 0..k {
            let u = hits[i];
            for j in (i + 1)..k {
                let v = hits[j];
                if table.pair_allowed(u, v) {
                    acc.pairs.entry(pack_pair(u, v)).or_default().concat_w += w;
                }
            }
        }
    }
    hits.clear();
}

#[inline]
fn flush_concat_hits_with_pos(
    acc: &mut ShardAcc,
    table: &ContigTable,
    is_held: bool,
    hits: &mut Vec<(u32, u64)>,
    uniq_buf: &mut Vec<u32>,
    max_order: usize,
    emit_pairs: bool,
    end_window: u64,
    inv_decay: f64,
) {
    let m = hits.len();
    if m < 2 {
        hits.clear();
        return;
    }
    let max_pair_order = max_order.max(50);
    if emit_pairs && m <= max_pair_order {
        for i in 0..m {
            let (id1, p1) = hits[i];
            for j in (i + 1)..m {
                let (id2, p2) = hits[j];
                record_global_pair(
                    acc, table, id1, p1, id2, p2, is_held, end_window, inv_decay,
                );
            }
        }
    }
    uniq_buf.clear();
    uniq_buf.extend(hits.iter().map(|&(u, _)| u));
    uniq_buf.sort_unstable();
    uniq_buf.dedup();
    let k = uniq_buf.len();
    if k >= 2 && k <= max_order {
        let w = 1.0 / ((k - 1) as f64);
        for &u in uniq_buf.iter() {
            acc.nodes[u as usize].concat_reads += 1;
        }
        for i in 0..k {
            let u = uniq_buf[i];
            for j in (i + 1)..k {
                let v = uniq_buf[j];
                if table.pair_allowed(u, v) {
                    acc.pairs.entry(pack_pair(u, v)).or_default().concat_w += w;
                }
            }
        }
    }
    hits.clear();
}

fn run_shards_scoped_fold<T, F, I, M>(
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

fn process_concat_shard_into(
    acc: &mut ShardAcc,
    u64_pos_grouper: &mut ConcatU64Grouper<(u32, u64)>,
    u64_id_grouper: &mut ConcatU64Grouper<u32>,
    shard: &Path,
    table: &ContigTable,
    min_mapq: u8,
    max_order: usize,
    emit_pairs: bool,
    end_window: u64,
    inv_decay: f64,
) -> Result<()> {
    if table.sorted_all_names.is_empty() {
        return Ok(());
    }
    let footer = ShardFooter::open(shard)?;
    if !footer.schema.contains("read_idx") || !footer.schema.contains("chrom") {
        return Ok(());
    }
    let use_pos = emit_pairs && footer.schema.contains("start") && footer.schema.contains("end");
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

    let mut stage2_cols = vec!["read_idx".to_string()];
    if use_pos {
        stage2_cols.push("start".to_string());
        stage2_cols.push("end".to_string());
    }
    if let Some(m) = mq_col {
        stage2_cols.push(m.to_string());
    }

    if use_pos {
        let mut uniq_buf: Vec<u32> = Vec::with_capacity(32);
        let u64_grouper = u64_pos_grouper;
        u64_grouper.reset(rg_bounds);
        let mut str_by_read: HashMap<String, Vec<(u32, u64)>> = HashMap::new();

        for rg_idx in 0..footer.num_row_groups() {
            if footer.rg_num_rows(rg_idx) == 0 {
                continue;
            }
            if let Some((lo, hi)) = chrom_col_idx.and_then(|c| footer.rg_str_bounds(rg_idx, c)) {
                if !range_has_any(&table.sorted_all_names, lo, hi) {
                    continue;
                }
            }

            let df_c = footer.read_single_rg(shard, rg_idx, vec!["chrom".to_string()])?;
            let nrows = df_c.height();
            if nrows == 0 {
                continue;
            }
            let (chrom, any_c) =
                ChromLookup::from_column(df_c.column("chrom")?, &table.name_to_id)?;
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
                            if m.get(i) < min_mapq {
                                continue;
                            }
                        }
                        let u = chrom.get_id(i);
                        if u == u32::MAX {
                            continue;
                        }
                        let Some(rv) = ridx_sl.map(|sl| sl[i]).or_else(|| ridx.get(i)) else {
                            continue;
                        };
                        let (Some(s), Some(e)) = (st.get(i), en.get(i)) else {
                            continue;
                        };
                        let mid = s + (e.saturating_sub(s)) / 2;
                        u64_grouper.push_stream(rv, (u, mid), |crid, hits| {
                            if hits.len() >= 2 {
                                flush_concat_hits_with_pos(
                                    acc,
                                    table,
                                    hash_is_held_u64(crid),
                                    hits,
                                    &mut uniq_buf,
                                    max_order,
                                    true,
                                    end_window,
                                    inv_decay,
                                );
                            }
                        });
                    }
                } else {
                    u64_grouper.prepare_non_streaming_rg(rg_idx, |crid, hits| {
                        if hits.len() >= 2 {
                            flush_concat_hits_with_pos(
                                acc,
                                table,
                                hash_is_held_u64(crid),
                                hits,
                                &mut uniq_buf,
                                max_order,
                                true,
                                end_window,
                                inv_decay,
                            );
                        }
                    });
                    for i in 0..nrows {
                        if let Some(ref m) = mq {
                            if m.get(i) < min_mapq {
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
                        u64_grouper.push_non_streaming(rv, (u, mid));
                    }
                    u64_grouper.finish_non_streaming_rg(rg_idx, |crid, hits| {
                        if hits.len() >= 2 {
                            flush_concat_hits_with_pos(
                                acc,
                                table,
                                hash_is_held_u64(crid),
                                hits,
                                &mut uniq_buf,
                                max_order,
                                true,
                                end_window,
                                inv_decay,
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
                    let u = chrom.get_id(i);
                    if u == u32::MAX {
                        continue;
                    }
                    let (Some(rs), Some(s), Some(e)) = (ridx.get(i), st.get(i), en.get(i)) else {
                        continue;
                    };
                    let mid = s + (e.saturating_sub(s)) / 2;
                    str_by_read
                        .entry(rs.to_string())
                        .or_default()
                        .push((u, mid));
                }
            }
        }

        if ridx_is_u64 {
            u64_grouper.finish_reuse_min(2, |crid, hits| {
                flush_concat_hits_with_pos(
                    acc,
                    table,
                    hash_is_held_u64(crid),
                    hits,
                    &mut uniq_buf,
                    max_order,
                    true,
                    end_window,
                    inv_decay,
                );
            });
        } else {
            for (rs, mut hits) in str_by_read {
                flush_concat_hits_with_pos(
                    acc,
                    table,
                    hash_is_held_str(&rs),
                    &mut hits,
                    &mut uniq_buf,
                    max_order,
                    true,
                    end_window,
                    inv_decay,
                );
            }
        }
        return Ok(());
    }

    let u64_grouper = u64_id_grouper;
    u64_grouper.reset(rg_bounds);
    let mut str_by_read: HashMap<String, Vec<u32>> = HashMap::new();

    for rg_idx in 0..footer.num_row_groups() {
        if footer.rg_num_rows(rg_idx) == 0 {
            continue;
        }
        if let Some((lo, hi)) = chrom_col_idx.and_then(|c| footer.rg_str_bounds(rg_idx, c)) {
            if !range_has_any(&table.sorted_all_names, lo, hi) {
                continue;
            }
        }

        let df_c = footer.read_single_rg(shard, rg_idx, vec!["chrom".to_string()])?;
        let nrows = df_c.height();
        if nrows == 0 {
            continue;
        }
        let (chrom, any_c) = ChromLookup::from_column(df_c.column("chrom")?, &table.name_to_id)?;
        if !any_c {
            continue;
        }

        let df = footer.read_single_rg(shard, rg_idx, stage2_cols.clone())?;
        if df.height() != nrows {
            continue;
        }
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
                        if m.get(i) < min_mapq {
                            continue;
                        }
                    }
                    let u = chrom.get_id(i);
                    if u == u32::MAX {
                        continue;
                    }
                    let Some(rv) = ridx_sl.map(|sl| sl[i]).or_else(|| ridx.get(i)) else {
                        continue;
                    };
                    u64_grouper.push_stream(rv, u, |_, hits| {
                        flush_concat_hits(acc, table, hits, max_order);
                    });
                }
            } else {
                u64_grouper.prepare_non_streaming_rg(rg_idx, |_, hits| {
                    flush_concat_hits(acc, table, hits, max_order);
                });
                for i in 0..nrows {
                    if let Some(ref m) = mq {
                        if m.get(i) < min_mapq {
                            continue;
                        }
                    }
                    let u = chrom.get_id(i);
                    if u == u32::MAX {
                        continue;
                    }
                    if let Some(rv) = ridx_sl.map(|sl| sl[i]).or_else(|| ridx.get(i)) {
                        u64_grouper.push_non_streaming(rv, u);
                    }
                }
                u64_grouper.finish_non_streaming_rg(rg_idx, |_, hits| {
                    flush_concat_hits(acc, table, hits, max_order);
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
                let u = chrom.get_id(i);
                if u == u32::MAX {
                    continue;
                }
                if let Some(rs) = ridx.get(i) {
                    str_by_read.entry(rs.to_string()).or_default().push(u);
                }
            }
        }
    }

    if ridx_is_u64 {
        u64_grouper.finish_reuse_min(2, |_, hits| {
            flush_concat_hits(acc, table, hits, max_order);
        });
    } else {
        for (_, mut hits) in str_by_read {
            flush_concat_hits(acc, table, &mut hits, max_order);
        }
    }
    Ok(())
}

fn merge_count_maps(mut a: HashMap<u64, u64>, b: HashMap<u64, u64>) -> HashMap<u64, u64> {
    if b.len() > a.len() {
        let mut bigger = b;
        for (k, v) in a {
            *bigger.entry(k).or_insert(0) += v;
        }
        bigger
    } else {
        for (k, v) in b {
            *a.entry(k).or_insert(0) += v;
        }
        a
    }
}

fn scan_counts_rg_into(
    c1: &ChromLookup<'_>,
    c2: &ChromLookup<'_>,
    mq: Option<&U8Slice<'_>>,
    nrows: usize,
    table: &ContigTable,
    min_mapq: u8,
    q1_min_mapq: Option<u8>,
    counts_q0: &mut HashMap<u64, u64>,
    mut counts_q1: Option<&mut HashMap<u64, u64>>,
    hist_q0: &mut Vec<u64>,
    hist_q1: &mut Vec<u64>,
    allowed_id2: &mut Vec<u32>,
) {
    if let (
        ChromLookup::CatSlice {
            slice: s1,
            lut: lut1,
            ..
        },
        ChromLookup::CatSlice {
            slice: s2,
            lut: lut2,
            ..
        },
    ) = (c1, c2)
    {
        let mq_slice = match mq {
            Some(U8Slice::Slice(sl)) => Some(*sl),
            None => None,
            Some(U8Slice::Ca(_)) => {
                // Rare null-containing mapq column: fall back to scalar loop below.
                for i in 0..nrows {
                    let mv = mq.unwrap().get(i);
                    let pass0 = mv >= min_mapq;
                    let pass1 = q1_min_mapq.map_or(false, |qm| mv >= qm);
                    if !pass0 && !pass1 {
                        continue;
                    }
                    let id1 = lut1.get(s1[i] as usize).copied().unwrap_or(u32::MAX);
                    if id1 == u32::MAX {
                        continue;
                    }
                    let id2 = lut2.get(s2[i] as usize).copied().unwrap_or(u32::MAX);
                    if id2 == u32::MAX || id1 == id2 || !table.pair_allowed(id1, id2) {
                        continue;
                    }
                    let (u, v) = if id1 < id2 { (id1, id2) } else { (id2, id1) };
                    let k = pack_pair(u, v);
                    if pass0 {
                        *counts_q0.entry(k).or_insert(0) += 1;
                    }
                    if pass1 {
                        if let Some(ref mut c_q1) = counts_q1 {
                            *c_q1.entry(k).or_insert(0) += 1;
                        }
                    }
                }
                return;
            }
        };
        let n_lut2 = lut2.len();
        let can_hist = n_lut2 > 0 && n_lut2 <= 65_536;
        let hist_thresh = n_lut2.max(32);
        let q1_mq = q1_min_mapq.unwrap_or(0);
        let want_q1 = q1_min_mapq.is_some();

        let mut i = 0usize;
        while i < nrows {
            let code1 = s1[i];
            let id1 = lut1.get(code1 as usize).copied().unwrap_or(u32::MAX);
            let run_start = i;
            i += 1;
            while i < nrows && s1[i] == code1 {
                i += 1;
            }
            if id1 == u32::MAX {
                continue;
            }
            let run_len = i - run_start;
            if can_hist && run_len >= hist_thresh {
                allowed_id2.clear();
                allowed_id2.reserve(n_lut2);
                let mut any_allowed = false;
                for &id2 in lut2.iter() {
                    if id2 != u32::MAX && id2 != id1 && table.pair_allowed(id1, id2) {
                        allowed_id2.push(id2);
                        any_allowed = true;
                    } else {
                        allowed_id2.push(u32::MAX);
                    }
                }
                if !any_allowed {
                    continue;
                }
                hist_q0.clear();
                hist_q0.resize(n_lut2, 0);
                if want_q1 && mq_slice.is_some() {
                    hist_q1.clear();
                    hist_q1.resize(n_lut2, 0);
                }

                let sub_s2 = &s2[run_start..i];
                match mq_slice {
                    None => {
                        for &c2 in sub_s2 {
                            let idx = c2 as usize;
                            if idx < n_lut2 {
                                hist_q0[idx] += 1;
                            }
                        }
                    }
                    Some(msl) => {
                        let sub_mq = &msl[run_start..i];
                        if want_q1 {
                            if min_mapq == 0 {
                                for (&c2, &mv) in sub_s2.iter().zip(sub_mq.iter()) {
                                    let idx = c2 as usize;
                                    if idx < n_lut2 {
                                        hist_q0[idx] += 1;
                                        hist_q1[idx] += u64::from(mv >= q1_mq);
                                    }
                                }
                            } else {
                                for (&c2, &mv) in sub_s2.iter().zip(sub_mq.iter()) {
                                    let idx = c2 as usize;
                                    if idx < n_lut2 {
                                        hist_q0[idx] += u64::from(mv >= min_mapq);
                                        hist_q1[idx] += u64::from(mv >= q1_mq);
                                    }
                                }
                            }
                        } else {
                            for (&c2, &mv) in sub_s2.iter().zip(sub_mq.iter()) {
                                let idx = c2 as usize;
                                if idx < n_lut2 {
                                    hist_q0[idx] += u64::from(mv >= min_mapq);
                                }
                            }
                        }
                    }
                }

                for code2 in 0..n_lut2 {
                    let id2 = allowed_id2[code2];
                    if id2 == u32::MAX {
                        continue;
                    }
                    let v0 = hist_q0[code2];
                    let v1 = if want_q1 {
                        if mq_slice.is_some() {
                            hist_q1[code2]
                        } else {
                            v0
                        }
                    } else {
                        0
                    };
                    if v0 == 0 && v1 == 0 {
                        continue;
                    }
                    let (u, v) = if id1 < id2 { (id1, id2) } else { (id2, id1) };
                    let k = pack_pair(u, v);
                    if v0 > 0 {
                        *counts_q0.entry(k).or_insert(0) += v0;
                    }
                    if v1 > 0 {
                        if let Some(ref mut c_q1) = counts_q1 {
                            *c_q1.entry(k).or_insert(0) += v1;
                        }
                    }
                }
            } else {
                for j in run_start..i {
                    let (pass0, pass1) = match mq_slice {
                        None => (true, want_q1),
                        Some(msl) => {
                            let mv = msl[j];
                            (mv >= min_mapq, want_q1 && mv >= q1_mq)
                        }
                    };
                    if !pass0 && !pass1 {
                        continue;
                    }
                    let id2 = lut2.get(s2[j] as usize).copied().unwrap_or(u32::MAX);
                    if id2 == u32::MAX || id1 == id2 || !table.pair_allowed(id1, id2) {
                        continue;
                    }
                    let (u, v) = if id1 < id2 { (id1, id2) } else { (id2, id1) };
                    let k = pack_pair(u, v);
                    if pass0 {
                        *counts_q0.entry(k).or_insert(0) += 1;
                    }
                    if pass1 {
                        if let Some(ref mut c_q1) = counts_q1 {
                            *c_q1.entry(k).or_insert(0) += 1;
                        }
                    }
                }
            }
        }
        return;
    }

    let q1_mq = q1_min_mapq.unwrap_or(0);
    let want_q1 = q1_min_mapq.is_some();
    for i in 0..nrows {
        let (pass0, pass1) = match mq {
            None => (true, want_q1),
            Some(m) => {
                let mv = m.get(i);
                (mv >= min_mapq, want_q1 && mv >= q1_mq)
            }
        };
        if !pass0 && !pass1 {
            continue;
        }
        let id1 = c1.get_id(i);
        if id1 == u32::MAX {
            continue;
        }
        let id2 = c2.get_id(i);
        if id2 == u32::MAX || id1 == id2 || !table.pair_allowed(id1, id2) {
            continue;
        }
        if table.lens[id1 as usize] == 0 || table.lens[id2 as usize] == 0 {
            continue;
        }
        let (u, v) = if id1 < id2 { (id1, id2) } else { (id2, id1) };
        let k = pack_pair(u, v);
        if pass0 {
            *counts_q0.entry(k).or_insert(0) += 1;
        }
        if pass1 {
            if let Some(ref mut c_q1) = counts_q1 {
                *c_q1.entry(k).or_insert(0) += 1;
            }
        }
    }
}

fn process_pairs_shard_counts(
    shard: &Path,
    table: &ContigTable,
    min_mapq: u8,
) -> Result<HashMap<u64, u64>> {
    let mut counts: HashMap<u64, u64> = HashMap::new();
    let footer = ShardFooter::open(shard)?;
    if !footer.schema.contains("chrom1") || !footer.schema.contains("chrom2") {
        return Ok(counts);
    }
    let need_mq = min_mapq > 0 && footer.schema.contains("mapq");
    let c1_col = footer.find_rg_col_idx("chrom1");
    let c2_col = footer.find_rg_col_idx("chrom2");
    let mut hist_q0: Vec<u64> = Vec::new();
    let mut hist_q1: Vec<u64> = Vec::new();
    let mut allowed_id2: Vec<u32> = Vec::new();

    for rg_idx in 0..footer.num_row_groups() {
        if footer.rg_num_rows(rg_idx) == 0 {
            continue;
        }
        let b1 = c1_col.and_then(|c| footer.rg_str_bounds(rg_idx, c));
        let b2 = c2_col.and_then(|c| footer.rg_str_bounds(rg_idx, c));
        if !table.rg_may_match_active(b1, b2) {
            continue;
        }

        let df_c = footer.read_single_rg(
            shard,
            rg_idx,
            vec!["chrom1".to_string(), "chrom2".to_string()],
        )?;
        let nrows = df_c.height();
        if nrows == 0 {
            continue;
        }
        let (c1, any1) = ChromLookup::from_column_table(df_c.column("chrom1")?, table)?;
        let (c2, any2) = ChromLookup::from_column_table(df_c.column("chrom2")?, table)?;
        if !any1 || !any2 || !c1.may_pair_with(&c2, table) {
            continue;
        }

        let df_mq = if need_mq {
            let d = footer.read_single_rg(shard, rg_idx, vec!["mapq".to_string()])?;
            if d.height() != nrows {
                continue;
            }
            Some(d)
        } else {
            None
        };
        let mq_cast = if let Some(ref d) = df_mq {
            if !matches!(d.column("mapq")?.dtype(), DataType::UInt8) {
                Some(d.column("mapq")?.cast(&DataType::UInt8)?)
            } else {
                None
            }
        } else {
            None
        };
        let mq = if let Some(ref d) = df_mq {
            Some(U8Slice::from_column(
                mq_cast.as_ref().unwrap_or_else(|| d.column("mapq").unwrap()),
            )?)
        } else {
            None
        };

        scan_counts_rg_into(
            &c1,
            &c2,
            mq.as_ref(),
            nrows,
            table,
            min_mapq,
            None,
            &mut counts,
            None,
            &mut hist_q0,
            &mut hist_q1,
            &mut allowed_id2,
        );
    }
    Ok(counts)
}

fn process_pairs_shard_counts_dual(
    shard: &Path,
    table: &ContigTable,
    min_mapq: u8,
    q1_min_mapq: u8,
) -> Result<(HashMap<u64, u64>, HashMap<u64, u64>, bool)> {
    let mut counts_q0: HashMap<u64, u64> = HashMap::new();
    let mut counts_q1: HashMap<u64, u64> = HashMap::new();
    let footer = ShardFooter::open(shard)?;
    if !footer.schema.contains("chrom1") || !footer.schema.contains("chrom2") {
        return Ok((counts_q0, counts_q1, true));
    }
    let has_mq = footer.schema.contains("mapq");
    let need_mq = (min_mapq > 0 || q1_min_mapq > 0) && has_mq;
    let c1_col = footer.find_rg_col_idx("chrom1");
    let c2_col = footer.find_rg_col_idx("chrom2");
    let mut hist_q0: Vec<u64> = Vec::new();
    let mut hist_q1: Vec<u64> = Vec::new();
    let mut allowed_id2: Vec<u32> = Vec::new();

    for rg_idx in 0..footer.num_row_groups() {
        if footer.rg_num_rows(rg_idx) == 0 {
            continue;
        }
        let b1 = c1_col.and_then(|c| footer.rg_str_bounds(rg_idx, c));
        let b2 = c2_col.and_then(|c| footer.rg_str_bounds(rg_idx, c));
        if !table.rg_may_match_active(b1, b2) {
            continue;
        }

        let df_c = footer.read_single_rg(
            shard,
            rg_idx,
            vec!["chrom1".to_string(), "chrom2".to_string()],
        )?;
        let nrows = df_c.height();
        if nrows == 0 {
            continue;
        }
        let (c1, any1) = ChromLookup::from_column_table(df_c.column("chrom1")?, table)?;
        let (c2, any2) = ChromLookup::from_column_table(df_c.column("chrom2")?, table)?;
        if !any1 || !any2 || !c1.may_pair_with(&c2, table) {
            continue;
        }

        let df_mq = if need_mq {
            let d = footer.read_single_rg(shard, rg_idx, vec!["mapq".to_string()])?;
            if d.height() != nrows {
                continue;
            }
            Some(d)
        } else {
            None
        };
        let mq_cast = if let Some(ref d) = df_mq {
            if !matches!(d.column("mapq")?.dtype(), DataType::UInt8) {
                Some(d.column("mapq")?.cast(&DataType::UInt8)?)
            } else {
                None
            }
        } else {
            None
        };
        let mq = if let Some(ref d) = df_mq {
            Some(U8Slice::from_column(
                mq_cast.as_ref().unwrap_or_else(|| d.column("mapq").unwrap()),
            )?)
        } else {
            None
        };

        scan_counts_rg_into(
            &c1,
            &c2,
            mq.as_ref(),
            nrows,
            table,
            min_mapq,
            Some(q1_min_mapq),
            &mut counts_q0,
            Some(&mut counts_q1),
            &mut hist_q0,
            &mut hist_q1,
            &mut allowed_id2,
        );
    }
    Ok((counts_q0, counts_q1, has_mq))
}

fn process_pairs_file_counts_dual(
    path: &Path,
    table: &ContigTable,
    min_mapq: u8,
    q1_min_mapq: u8,
) -> Result<(HashMap<u64, u64>, HashMap<u64, u64>)> {
    let mut counts_q0: HashMap<u64, u64> = HashMap::new();
    let mut counts_q1: HashMap<u64, u64> = HashMap::new();
    let reader = open_text_reader(path)?;
    for line in reader.lines() {
        let line = line?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut it = line.split('\t');
        let (Some(_rid), Some(c1), Some(_p1), Some(c2), Some(_p2)) =
            (it.next(), it.next(), it.next(), it.next(), it.next())
        else {
            continue;
        };
        let (Some(&id1), Some(&id2)) = (table.name_to_id.get(c1), table.name_to_id.get(c2)) else {
            continue;
        };
        if id1 == id2 || !table.pair_allowed(id1, id2) {
            continue;
        }
        if table.lens[id1 as usize] == 0 || table.lens[id2 as usize] == 0 {
            continue;
        }
        let _s1 = it.next();
        let _s2 = it.next();
        let mq_opt = if min_mapq > 0 || q1_min_mapq > 0 {
            match (it.next(), it.next()) {
                (Some(mq1s), Some(mq2s)) => match (mq1s.parse::<u8>(), mq2s.parse::<u8>()) {
                    (Ok(mq1), Ok(mq2)) => Some(mq1.min(mq2)),
                    _ => None,
                },
                _ => None,
            }
        } else {
            None
        };
        let pass0 = min_mapq == 0 || mq_opt.map_or(true, |m| m >= min_mapq);
        let pass1 = q1_min_mapq == 0 || mq_opt.map_or(true, |m| m >= q1_min_mapq);
        if !pass0 && !pass1 {
            continue;
        }
        let (u, v) = if id1 < id2 { (id1, id2) } else { (id2, id1) };
        let k = pack_pair(u, v);
        if pass0 {
            *counts_q0.entry(k).or_insert(0) += 1;
        }
        if pass1 {
            *counts_q1.entry(k).or_insert(0) += 1;
        }
    }
    Ok((counts_q0, counts_q1))
}

fn process_pairs_file_counts(
    path: &Path,
    table: &ContigTable,
    min_mapq: u8,
) -> Result<HashMap<u64, u64>> {
    let mut counts: HashMap<u64, u64> = HashMap::new();
    let reader = open_text_reader(path)?;
    for line in reader.lines() {
        let line = line?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut it = line.split('\t');
        let (Some(_rid), Some(c1), Some(_p1), Some(c2), Some(_p2)) =
            (it.next(), it.next(), it.next(), it.next(), it.next())
        else {
            continue;
        };
        let (Some(&id1), Some(&id2)) = (table.name_to_id.get(c1), table.name_to_id.get(c2)) else {
            continue;
        };
        if id1 == id2 || !table.pair_allowed(id1, id2) {
            continue;
        }
        if table.lens[id1 as usize] == 0 || table.lens[id2 as usize] == 0 {
            continue;
        }
        let _s1 = it.next();
        let _s2 = it.next();
        if min_mapq > 0 {
            if let (Some(mq1s), Some(mq2s)) = (it.next(), it.next()) {
                if let (Ok(mq1), Ok(mq2)) = (mq1s.parse::<u8>(), mq2s.parse::<u8>()) {
                    if mq1.min(mq2) < min_mapq {
                        continue;
                    }
                }
            }
        }
        let (u, v) = if id1 < id2 { (id1, id2) } else { (id2, id1) };
        *counts.entry(pack_pair(u, v)).or_insert(0) += 1;
    }
    Ok(counts)
}

#[inline]
fn flush_concat_counts(
    counts: &mut HashMap<u64, u64>,
    table: &ContigTable,
    hits: &mut Vec<u32>,
    max_pair_order: usize,
) {
    let m = hits.len();
    if m >= 2 && m <= max_pair_order {
        for i in 0..m {
            let id1 = hits[i];
            let r1 = if table.has_bipartite {
                table.roles[id1 as usize]
            } else {
                3
            };
            if r1 == 0 || table.lens[id1 as usize] == 0 {
                continue;
            }
            for j in (i + 1)..m {
                let id2 = hits[j];
                if id1 == id2 {
                    continue;
                }
                if !table.pair_allowed(id1, id2) || table.lens[id2 as usize] == 0 {
                    continue;
                }
                let (u, v) = if id1 < id2 { (id1, id2) } else { (id2, id1) };
                *counts.entry(pack_pair(u, v)).or_insert(0) += 1;
            }
        }
    }
    hits.clear();
}

fn process_concat_shard_counts(
    shard: &Path,
    table: &ContigTable,
    min_mapq: u8,
    max_order: usize,
) -> Result<HashMap<u64, u64>> {
    let mut counts: HashMap<u64, u64> = HashMap::new();
    if table.sorted_all_names.is_empty() {
        return Ok(counts);
    }
    let footer = ShardFooter::open(shard)?;
    if !footer.schema.contains("read_idx") || !footer.schema.contains("chrom") {
        return Ok(counts);
    }
    let mq_col = if min_mapq > 0 {
        if footer.schema.contains("mapping_quality") {
            Some("mapping_quality")
        } else if footer.schema.contains("mapq") {
            Some("mapq")
        } else {
            None
        }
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

    let mut stage2_cols = vec!["read_idx".to_string()];
    if let Some(m) = mq_col {
        stage2_cols.push(m.to_string());
    }

    let max_pair_order = max_order.max(50);
    let mut u64_grouper = ConcatU64Grouper::<u32>::new(rg_bounds);
    let mut str_by_read: HashMap<String, Vec<u32>> = HashMap::new();

    for rg_idx in 0..footer.num_row_groups() {
        if footer.rg_num_rows(rg_idx) == 0 {
            continue;
        }
        if let Some((lo, hi)) = chrom_col_idx.and_then(|c| footer.rg_str_bounds(rg_idx, c)) {
            if !range_has_any(&table.sorted_all_names, lo, hi) {
                continue;
            }
        }

        let df_c = footer.read_single_rg(shard, rg_idx, vec!["chrom".to_string()])?;
        let nrows = df_c.height();
        if nrows == 0 {
            continue;
        }
        let (chrom, any_c) = ChromLookup::from_column(df_c.column("chrom")?, &table.name_to_id)?;
        if !any_c {
            continue;
        }

        let df = footer.read_single_rg(shard, rg_idx, stage2_cols.clone())?;
        if df.height() != nrows {
            continue;
        }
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
                if let Some(sl) = ridx_sl {
                    for i in 0..nrows {
                        if let Some(ref m) = mq {
                            if m.get(i) < min_mapq {
                                continue;
                            }
                        }
                        let u = chrom.get_id(i);
                        if u == u32::MAX {
                            continue;
                        }
                        u64_grouper.push_stream(sl[i], u, |_, hits| {
                            flush_concat_counts(&mut counts, table, hits, max_pair_order);
                        });
                    }
                } else {
                    for i in 0..nrows {
                        if let Some(ref m) = mq {
                            if m.get(i) < min_mapq {
                                continue;
                            }
                        }
                        let u = chrom.get_id(i);
                        if u == u32::MAX {
                            continue;
                        }
                        let Some(rv) = ridx.get(i) else {
                            continue;
                        };
                        u64_grouper.push_stream(rv, u, |_, hits| {
                            flush_concat_counts(&mut counts, table, hits, max_pair_order);
                        });
                    }
                }
            } else {
                u64_grouper.prepare_non_streaming_rg(rg_idx, |_, hits| {
                    flush_concat_counts(&mut counts, table, hits, max_pair_order);
                });
                for i in 0..nrows {
                    if let Some(ref m) = mq {
                        if m.get(i) < min_mapq {
                            continue;
                        }
                    }
                    let u = chrom.get_id(i);
                    if u == u32::MAX {
                        continue;
                    }
                    if let Some(rv) = ridx_sl.map(|sl| sl[i]).or_else(|| ridx.get(i)) {
                        u64_grouper.push_non_streaming(rv, u);
                    }
                }
                u64_grouper.finish_non_streaming_rg(rg_idx, |_, hits| {
                    flush_concat_counts(&mut counts, table, hits, max_pair_order);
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
                let u = chrom.get_id(i);
                if u == u32::MAX {
                    continue;
                }
                if let Some(rs) = ridx.get(i) {
                    str_by_read.entry(rs.to_string()).or_default().push(u);
                }
            }
        }
    }

    if ridx_is_u64 {
        u64_grouper.finish(|_, hits| {
            flush_concat_counts(&mut counts, table, hits, max_pair_order);
        });
    } else {
        for (_, mut hits) in str_by_read {
            flush_concat_counts(&mut counts, table, &mut hits, max_pair_order);
        }
    }
    Ok(counts)
}

#[derive(Clone, Copy, Default)]
struct Pair4End {
    raw_cnt: u64,
    end_w: [f64; 4],
}

#[inline]
fn merge_pair4end_maps(
    mut a: HashMap<u64, Pair4End>,
    b: HashMap<u64, Pair4End>,
) -> HashMap<u64, Pair4End> {
    if b.len() > a.len() {
        let mut bigger = b;
        for (k, v) in a {
            bigger
                .entry(k)
                .and_modify(|e| {
                    e.raw_cnt += v.raw_cnt;
                    for j in 0..4 {
                        e.end_w[j] += v.end_w[j];
                    }
                })
                .or_insert(v);
        }
        bigger
    } else {
        for (k, v) in b {
            a.entry(k)
                .and_modify(|e| {
                    e.raw_cnt += v.raw_cnt;
                    for j in 0..4 {
                        e.end_w[j] += v.end_w[j];
                    }
                })
                .or_insert(v);
        }
        a
    }
}

#[inline]
fn record_pair_4end(
    map: &mut HashMap<u64, Pair4End>,
    table: &ContigTable,
    id1: u32,
    pos1: u64,
    id2: u32,
    pos2: u64,
    end_window: u64,
    inv_decay: f64,
) {
    if id1 == id2 || !table.pair_allowed(id1, id2) {
        return;
    }
    let (u, pu, v, pv) = if id1 < id2 {
        (id1, pos1, id2, pos2)
    } else {
        (id2, pos2, id1, pos1)
    };
    let lu = table.lens[u as usize];
    let lv = table.lens[v as usize];
    if lu == 0 || lv == 0 {
        return;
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
    let slot = map.entry(pack_pair(u, v)).or_default();
    slot.raw_cnt += 1;
    slot.end_w[eidx] += gw;
}

fn process_pairs_shard_4end(
    shard: &Path,
    table: &ContigTable,
    min_mapq: u8,
    end_window: u64,
    inv_decay: f64,
) -> Result<HashMap<u64, Pair4End>> {
    let mut map: HashMap<u64, Pair4End> = HashMap::new();
    let footer = ShardFooter::open(shard)?;
    if !footer.schema.contains("chrom1")
        || !footer.schema.contains("pos1")
        || !footer.schema.contains("chrom2")
        || !footer.schema.contains("pos2")
    {
        return Ok(map);
    }
    let need_mq = min_mapq > 0 && footer.schema.contains("mapq");
    let c1_col = footer.find_rg_col_idx("chrom1");
    let c2_col = footer.find_rg_col_idx("chrom2");
    let mut allowed_id2: Vec<u32> = Vec::new();
    let mut local_4e: Vec<Pair4End> = Vec::new();

    for rg_idx in 0..footer.num_row_groups() {
        if footer.rg_num_rows(rg_idx) == 0 {
            continue;
        }
        let b1 = c1_col.and_then(|c| footer.rg_str_bounds(rg_idx, c));
        let b2 = c2_col.and_then(|c| footer.rg_str_bounds(rg_idx, c));
        if !table.rg_may_match_active(b1, b2) {
            continue;
        }

        let df_c = footer.read_single_rg(
            shard,
            rg_idx,
            vec!["chrom1".to_string(), "chrom2".to_string()],
        )?;
        let nrows = df_c.height();
        if nrows == 0 {
            continue;
        }
        let (c1, any1) = ChromLookup::from_column_table(df_c.column("chrom1")?, table)?;
        let (c2, any2) = ChromLookup::from_column_table(df_c.column("chrom2")?, table)?;
        if !any1 || !any2 || !c1.may_pair_with(&c2, table) {
            continue;
        }

        let mut cols2 = vec!["pos1".to_string(), "pos2".to_string()];
        if need_mq {
            cols2.push("mapq".to_string());
        }
        let df_p = footer.read_single_rg(shard, rg_idx, cols2)?;
        if df_p.height() != nrows {
            continue;
        }

        let p1_raw = df_p.column("pos1")?;
        let p1_cast = if !matches!(p1_raw.dtype(), DataType::UInt32 | DataType::UInt64) {
            Some(p1_raw.cast(&DataType::UInt64)?)
        } else {
            None
        };
        let p2_raw = df_p.column("pos2")?;
        let p2_cast = if !matches!(p2_raw.dtype(), DataType::UInt32 | DataType::UInt64) {
            Some(p2_raw.cast(&DataType::UInt64)?)
        } else {
            None
        };
        let p1 = PosSlice::from_column(p1_cast.as_ref().unwrap_or(p1_raw))?;
        let p2 = PosSlice::from_column(p2_cast.as_ref().unwrap_or(p2_raw))?;

        let mq_cast = if need_mq && !matches!(df_p.column("mapq")?.dtype(), DataType::UInt8) {
            Some(df_p.column("mapq")?.cast(&DataType::UInt8)?)
        } else {
            None
        };
        let mq = if need_mq {
            Some(U8Slice::from_column(
                mq_cast
                    .as_ref()
                    .unwrap_or_else(|| df_p.column("mapq").unwrap()),
            )?)
        } else {
            None
        };

        if let (
            ChromLookup::CatSlice {
                slice: s1,
                lut: lut1,
                ..
            },
            ChromLookup::CatSlice {
                slice: s2,
                lut: lut2,
                ..
            },
        ) = (&c1, &c2)
        {
            let n_lut2 = lut2.len();
            let can_local = n_lut2 > 0 && n_lut2 <= 32_768;
            let run_thresh = n_lut2.max(32);
            let mut i = 0usize;
            while i < nrows {
                let code1 = s1[i];
                let id1 = lut1.get(code1 as usize).copied().unwrap_or(u32::MAX);
                let run_start = i;
                i += 1;
                while i < nrows && s1[i] == code1 {
                    i += 1;
                }
                if id1 == u32::MAX {
                    continue;
                }
                let l1 = table.lens[id1 as usize];
                if l1 == 0 {
                    continue;
                }
                let run_len = i - run_start;
                if can_local && run_len >= run_thresh {
                    allowed_id2.clear();
                    allowed_id2.reserve(n_lut2);
                    let mut any_allowed = false;
                    for &id2 in lut2.iter() {
                        if id2 != u32::MAX
                            && id2 != id1
                            && table.lens[id2 as usize] > 0
                            && table.pair_allowed(id1, id2)
                        {
                            allowed_id2.push(id2);
                            any_allowed = true;
                        } else {
                            allowed_id2.push(u32::MAX);
                        }
                    }
                    if !any_allowed {
                        continue;
                    }
                    local_4e.clear();
                    local_4e.resize(n_lut2, Pair4End::default());
                    let half_l1 = l1 / 2;

                    for j in run_start..i {
                        if let Some(ref m) = mq {
                            if m.get(j) < min_mapq {
                                continue;
                            }
                        }
                        let c2_idx = s2[j] as usize;
                        if c2_idx >= n_lut2 {
                            continue;
                        }
                        let id2 = allowed_id2[c2_idx];
                        if id2 == u32::MAX {
                            continue;
                        }
                        let (Some(pos1), Some(pos2)) = (p1.get(j), p2.get(j)) else {
                            continue;
                        };
                        let l2 = table.lens[id2 as usize];
                        let s_1 = if pos1 <= half_l1 { 0usize } else { 1usize };
                        let s_2 = if pos2 <= l2 / 2 { 0usize } else { 1usize };
                        let d1 = if s_1 == 0 {
                            pos1
                        } else {
                            l1.saturating_sub(pos1)
                        };
                        let d2 = if s_2 == 0 {
                            pos2
                        } else {
                            l2.saturating_sub(pos2)
                        };
                        let flank = if d1 <= end_window && d2 <= end_window {
                            1.5
                        } else {
                            1.0
                        };
                        let gw = (1.0 / (1.0 + 0.25 * (d1 + d2) as f64 * inv_decay)) * flank;
                        let slot = &mut local_4e[c2_idx];
                        slot.raw_cnt += 1;
                        slot.end_w[s_1 * 2 + s_2] += gw;
                    }

                    for code2 in 0..n_lut2 {
                        let id2 = allowed_id2[code2];
                        if id2 == u32::MAX {
                            continue;
                        }
                        let p = local_4e[code2];
                        if p.raw_cnt == 0 {
                            continue;
                        }
                        if id1 < id2 {
                            let slot = map.entry(pack_pair(id1, id2)).or_default();
                            slot.raw_cnt += p.raw_cnt;
                            for k in 0..4 {
                                slot.end_w[k] += p.end_w[k];
                            }
                        } else {
                            let slot = map.entry(pack_pair(id2, id1)).or_default();
                            slot.raw_cnt += p.raw_cnt;
                            slot.end_w[0] += p.end_w[0];
                            slot.end_w[1] += p.end_w[2];
                            slot.end_w[2] += p.end_w[1];
                            slot.end_w[3] += p.end_w[3];
                        }
                    }
                } else {
                    for j in run_start..i {
                        if let Some(ref m) = mq {
                            if m.get(j) < min_mapq {
                                continue;
                            }
                        }
                        let id2 = lut2.get(s2[j] as usize).copied().unwrap_or(u32::MAX);
                        if id2 == u32::MAX || id1 == id2 || !table.pair_allowed(id1, id2) {
                            continue;
                        }
                        let (Some(pos1), Some(pos2)) = (p1.get(j), p2.get(j)) else {
                            continue;
                        };
                        record_pair_4end(
                            &mut map, table, id1, pos1, id2, pos2, end_window, inv_decay,
                        );
                    }
                }
            }
            continue;
        }

        for i in 0..nrows {
            if let Some(ref m) = mq {
                if m.get(i) < min_mapq {
                    continue;
                }
            }
            let id1 = c1.get_id(i);
            if id1 == u32::MAX {
                continue;
            }
            let id2 = c2.get_id(i);
            if id2 == u32::MAX || id1 == id2 || !table.pair_allowed(id1, id2) {
                continue;
            }
            let (Some(pos1), Some(pos2)) = (p1.get(i), p2.get(i)) else {
                continue;
            };
            record_pair_4end(&mut map, table, id1, pos1, id2, pos2, end_window, inv_decay);
        }
    }
    Ok(map)
}

fn process_pairs_file_4end(
    path: &Path,
    table: &ContigTable,
    min_mapq: u8,
    end_window: u64,
    inv_decay: f64,
) -> Result<HashMap<u64, Pair4End>> {
    let mut map: HashMap<u64, Pair4End> = HashMap::new();
    let reader = open_text_reader(path)?;
    for line in reader.lines() {
        let line = line?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut it = line.split('\t');
        let (Some(_rid), Some(c1), Some(p1s), Some(c2), Some(p2s)) =
            (it.next(), it.next(), it.next(), it.next(), it.next())
        else {
            continue;
        };
        let (Some(&id1), Some(&id2)) = (table.name_to_id.get(c1), table.name_to_id.get(c2)) else {
            continue;
        };
        if id1 == id2 || !table.pair_allowed(id1, id2) {
            continue;
        }
        let (Ok(pos1), Ok(pos2)) = (p1s.parse::<u64>(), p2s.parse::<u64>()) else {
            continue;
        };
        let _s1 = it.next();
        let _s2 = it.next();
        if min_mapq > 0 {
            if let (Some(mq1s), Some(mq2s)) = (it.next(), it.next()) {
                if let (Ok(mq1), Ok(mq2)) = (mq1s.parse::<u8>(), mq2s.parse::<u8>()) {
                    if mq1.min(mq2) < min_mapq {
                        continue;
                    }
                }
            }
        }
        record_pair_4end(&mut map, table, id1, pos1, id2, pos2, end_window, inv_decay);
    }
    Ok(map)
}

fn run_global_matrix_pairs_4end_bin(cfg: &GlobalMatrixConfig, out_bin: &Path) -> Result<()> {
    let table = load_contigs(
        &cfg.contigs_path,
        cfg.bipartite_a.as_deref(),
        cfg.bipartite_b.as_deref(),
        cfg.same_group.as_deref(),
    )?;
    let inv_decay = if cfg.decay_scale > 0.0 {
        1.0 / cfg.decay_scale
    } else {
        0.0
    };
    let mut total: HashMap<u64, Pair4End> = HashMap::new();
    if let Some(ref pqs) = cfg.pairs_pqs {
        let shards = collect_pqs_shards(pqs, cfg.min_mapq)?;
        let merged = run_shards_scoped(
            &shards,
            cfg.threads,
            HashMap::new,
            |sh| process_pairs_shard_4end(sh, &table, cfg.min_mapq, cfg.end_window, inv_decay),
            merge_pair4end_maps,
        )?;
        total = merge_pair4end_maps(total, merged);
    } else if let Some(ref pf) = cfg.pairs_file {
        let merged = process_pairs_file_4end(pf, &table, cfg.min_mapq, cfg.end_window, inv_decay)?;
        total = merge_pair4end_maps(total, merged);
    } else if let Some(ref cpqs) = cfg.concat_pqs {
        if cpqs.is_dir() {
            let n_nodes = table.names.len();
            let shards = collect_pqs_shards(cpqs, cfg.min_mapq)?;
            let (merged, _, _) = run_shards_scoped_fold(
                &shards,
                cfg.threads,
                || {
                    (
                        ShardAcc::new(n_nodes),
                        ConcatU64Grouper::<(u32, u64)>::new(None),
                        ConcatU64Grouper::<u32>::new(None),
                    )
                },
                |(acc, pos_g, id_g), sh| {
                    process_concat_shard_into(
                        acc,
                        pos_g,
                        id_g,
                        sh,
                        &table,
                        cfg.min_mapq,
                        cfg.max_order,
                        true,
                        cfg.end_window,
                        inv_decay,
                    )
                },
                |(a, pg, ig), (b, _, _)| (a.merge(b), pg, ig),
            )?;
            for (k, p) in merged.pairs {
                if p.raw_cnt > 0 {
                    total.insert(
                        k,
                        Pair4End {
                            raw_cnt: p.raw_cnt,
                            end_w: p.end_w,
                        },
                    );
                }
            }
        }
    }

    let mut items: Vec<(u64, Pair4End)> = total
        .into_iter()
        .filter(|&(_, p)| p.raw_cnt >= cfg.min_count)
        .collect();
    items.sort_unstable_by_key(|&(k, _)| k);

    if let Some(parent) = out_bin.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let mut wb = BufWriter::with_capacity(1 << 20, File::create(out_bin)?);
    wb.write_all(b"TC4E0001")?;
    wb.write_all(&(items.len() as u64).to_le_bytes())?;
    for (k, p) in items {
        let u = (k >> 32) as u32;
        let v = (k & 0xffff_ffff) as u32;
        let rc = p.raw_cnt as f64;
        wb.write_all(&u.to_le_bytes())?;
        wb.write_all(&v.to_le_bytes())?;
        wb.write_all(&rc.to_le_bytes())?;
        for j in 0..4 {
            wb.write_all(&p.end_w[j].to_le_bytes())?;
        }
    }
    wb.flush()?;
    Ok(())
}

fn write_counts_bin(out_bin: &Path, total: HashMap<u64, u64>, min_count: u64) -> Result<()> {
    let mut items: Vec<(u64, u64)> = total
        .into_iter()
        .filter(|&(_, cnt)| cnt >= min_count)
        .collect();
    items.sort_unstable_by_key(|&(k, _)| k);

    if let Some(parent) = out_bin.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let mut wb = BufWriter::with_capacity(1 << 20, File::create(out_bin)?);
    wb.write_all(b"TCGM0001")?;
    wb.write_all(&(items.len() as u64).to_le_bytes())?;
    for (k, cnt) in items {
        let u = (k >> 32) as u32;
        let v = (k & 0xffff_ffff) as u32;
        wb.write_all(&u.to_le_bytes())?;
        wb.write_all(&v.to_le_bytes())?;
        wb.write_all(&cnt.to_le_bytes())?;
    }
    wb.flush()?;
    Ok(())
}

fn run_global_matrix_counts_bin(cfg: &GlobalMatrixConfig, out_bin: &Path) -> Result<()> {
    let table = load_contigs(
        &cfg.contigs_path,
        cfg.bipartite_a.as_deref(),
        cfg.bipartite_b.as_deref(),
        cfg.same_group.as_deref(),
    )?;
    let want_q1 = cfg.counts_bin_q1.is_some();
    let q1_mq = cfg.q1_min_mapq;
    let mut total: HashMap<u64, u64> = HashMap::new();
    let mut total_q1: HashMap<u64, u64> = HashMap::new();
    if let Some(ref pqs) = cfg.pairs_pqs {
        if want_q1 {
            let scan_mq = cfg.min_mapq.min(q1_mq);
            let shards = collect_pqs_shards(pqs, scan_mq)?;
            let (m0, m1, all_have_mq) = run_shards_scoped(
                &shards,
                cfg.threads,
                || (HashMap::new(), HashMap::new(), true),
                |sh| process_pairs_shard_counts_dual(sh, &table, cfg.min_mapq, q1_mq),
                |(a0, a1, ok1), (b0, b1, ok2)| {
                    (
                        merge_count_maps(a0, b0),
                        merge_count_maps(a1, b1),
                        ok1 && ok2,
                    )
                },
            )?;
            if scan_mq == 0 && !all_have_mq && pqs.join("q1").is_dir() {
                if cfg.min_mapq >= 1 {
                    let q1_shards = collect_pqs_shards(pqs, cfg.min_mapq)?;
                    let m0_fb = run_shards_scoped(
                        &q1_shards,
                        cfg.threads,
                        HashMap::new,
                        |sh| process_pairs_shard_counts(sh, &table, cfg.min_mapq),
                        merge_count_maps,
                    )?;
                    total = merge_count_maps(total, m0_fb);
                } else {
                    total = merge_count_maps(total, m0);
                }
                if q1_mq >= 1 {
                    let q1_shards = collect_pqs_shards(pqs, q1_mq)?;
                    let m1_fb = run_shards_scoped(
                        &q1_shards,
                        cfg.threads,
                        HashMap::new,
                        |sh| process_pairs_shard_counts(sh, &table, q1_mq),
                        merge_count_maps,
                    )?;
                    total_q1 = merge_count_maps(total_q1, m1_fb);
                } else {
                    total_q1 = merge_count_maps(total_q1, m1);
                }
            } else {
                total = merge_count_maps(total, m0);
                total_q1 = merge_count_maps(total_q1, m1);
            }
        } else {
            let shards = collect_pqs_shards(pqs, cfg.min_mapq)?;
            let merged = run_shards_scoped(
                &shards,
                cfg.threads,
                HashMap::new,
                |sh| process_pairs_shard_counts(sh, &table, cfg.min_mapq),
                merge_count_maps,
            )?;
            total = merge_count_maps(total, merged);
        }
    } else if let Some(ref pf) = cfg.pairs_file {
        if want_q1 {
            let (m0, m1) = process_pairs_file_counts_dual(pf, &table, cfg.min_mapq, q1_mq)?;
            total = merge_count_maps(total, m0);
            total_q1 = merge_count_maps(total_q1, m1);
        } else {
            let merged = process_pairs_file_counts(pf, &table, cfg.min_mapq)?;
            total = merge_count_maps(total, merged);
        }
    } else if let Some(ref cpqs) = cfg.concat_pqs {
        if cpqs.is_dir() {
            let shards = collect_pqs_shards(cpqs, cfg.min_mapq)?;
            let merged = run_shards_scoped(
                &shards,
                cfg.threads,
                HashMap::new,
                |sh| process_concat_shard_counts(sh, &table, cfg.min_mapq, cfg.max_order),
                merge_count_maps,
            )?;
            total = merge_count_maps(total, merged);
            if want_q1 {
                let q1_shards = collect_pqs_shards(cpqs, q1_mq)?;
                let merged_q1 = run_shards_scoped(
                    &q1_shards,
                    cfg.threads,
                    HashMap::new,
                    |sh| process_concat_shard_counts(sh, &table, q1_mq, cfg.max_order),
                    merge_count_maps,
                )?;
                total_q1 = merge_count_maps(total_q1, merged_q1);
            }
        }
    }

    write_counts_bin(out_bin, total, cfg.min_count)?;
    if let Some(ref out_bin_q1) = cfg.counts_bin_q1 {
        write_counts_bin(out_bin_q1, total_q1, cfg.min_count)?;
    }
    Ok(())
}

pub fn run_global_matrix(cfg: GlobalMatrixConfig) -> Result<()> {
    if cfg.counts_bin.is_some() && cfg.pairs_4end_bin.is_some() {
        bail!("--counts-bin and --pairs-4end-bin are mutually exclusive");
    }
    if cfg.counts_bin_q1.is_some() && cfg.counts_bin.is_none() {
        bail!("--counts-bin-q1 requires --counts-bin");
    }
    if let Some(ref out_bin) = cfg.counts_bin {
        return run_global_matrix_counts_bin(&cfg, out_bin);
    }
    if let Some(ref out_4e) = cfg.pairs_4end_bin {
        return run_global_matrix_pairs_4end_bin(&cfg, out_4e);
    }
    let table = load_contigs(
        &cfg.contigs_path,
        cfg.bipartite_a.as_deref(),
        cfg.bipartite_b.as_deref(),
        cfg.same_group.as_deref(),
    )?;
    let n_nodes = table.names.len();
    let inv_decay = if cfg.decay_scale > 0.0 {
        1.0 / cfg.decay_scale
    } else {
        0.0
    };

    let mut total = ShardAcc::new(n_nodes);

    if let Some(ref pqs) = cfg.pairs_pqs {
        let shards = collect_pqs_shards(pqs, cfg.min_mapq)?;
        let merged = run_shards_scoped(
            &shards,
            cfg.threads,
            || ShardAcc::new(n_nodes),
            |sh| process_pairs_shard(sh, &table, cfg.min_mapq, cfg.end_window, inv_decay),
            |a, b| a.merge(b),
        )?;
        total = total.merge(merged);
    } else if let Some(ref pf) = cfg.pairs_file {
        let merged = process_pairs_file(pf, &table, cfg.min_mapq, cfg.end_window, inv_decay)?;
        total = total.merge(merged);
    }

    let emit_pairs_from_concat = cfg.pairs_pqs.is_none() && cfg.pairs_file.is_none();
    if let Some(ref cpqs) = cfg.concat_pqs {
        if cpqs.is_dir() {
            let shards = collect_pqs_shards(cpqs, cfg.min_mapq)?;
            let (merged, _, _) = run_shards_scoped_fold(
                &shards,
                cfg.threads,
                || {
                    (
                        ShardAcc::new(n_nodes),
                        ConcatU64Grouper::<(u32, u64)>::new(None),
                        ConcatU64Grouper::<u32>::new(None),
                    )
                },
                |(acc, pos_g, id_g), sh| {
                    process_concat_shard_into(
                        acc,
                        pos_g,
                        id_g,
                        sh,
                        &table,
                        cfg.min_mapq,
                        cfg.max_order,
                        emit_pairs_from_concat,
                        cfg.end_window,
                        inv_decay,
                    )
                },
                |(a, pg, ig), (b, _, _)| (a.merge(b), pg, ig),
            )?;
            total = total.merge(merged);
        }
    }

    if let Some(parent) = cfg.out_nodes.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let mut wn = BufWriter::new(File::create(&cfg.out_nodes)?);
    writeln!(
        wn,
        "#block_id\tlength\tself_cnt\tinter_cnt\ttotal_cnt\tconcat_reads"
    )?;
    for i in 0..n_nodes {
        let nd = &total.nodes[i];
        writeln!(
            wn,
            "{}\t{}\t{}\t{}\t{}\t{}",
            table.names[i],
            table.lens[i],
            nd.self_cnt,
            nd.inter_cnt,
            nd.self_cnt + nd.inter_cnt,
            nd.concat_reads
        )?;
    }
    wn.flush()?;

    if let Some(parent) = cfg.out_pairs.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let mut keys: Vec<u64> = total
        .pairs
        .iter()
        .filter(|(_, p)| p.raw_cnt >= cfg.min_count || p.concat_w >= 0.5)
        .map(|(&k, _)| k)
        .collect();
    keys.sort_unstable();

    let mut wp = BufWriter::new(File::create(&cfg.out_pairs)?);
    writeln!(
        wp,
        "#u\tv\traw_cnt\tfit_cnt\theld_cnt\tconcat_w\tll\tlr\trl\trr\tw_ll\tw_lr\tw_rl\tw_rr"
    )?;
    for k in keys {
        let u = (k >> 32) as usize;
        let v = (k & 0xffff_ffff) as usize;
        let p = &total.pairs[&k];
        writeln!(
            wp,
            "{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.4}",
            table.names[u],
            table.names[v],
            p.raw_cnt,
            p.fit_cnt,
            p.held_cnt,
            p.concat_w,
            p.end_cnt[0],
            p.end_cnt[1],
            p.end_cnt[2],
            p.end_cnt[3],
            p.end_w[0],
            p.end_w[1],
            p.end_w[2],
            p.end_w[3]
        )?;
    }
    wp.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read;

    fn read_tc4e(path: &Path) -> Vec<(u32, u32, f64, [f64; 4])> {
        let mut buf = Vec::new();
        File::open(path).unwrap().read_to_end(&mut buf).unwrap();
        assert_eq!(&buf[0..8], b"TC4E0001");
        let n = u64::from_le_bytes(buf[8..16].try_into().unwrap()) as usize;
        assert_eq!(buf.len(), 16 + n * 48);
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let off = 16 + i * 48;
            let u = u32::from_le_bytes(buf[off..off + 4].try_into().unwrap());
            let v = u32::from_le_bytes(buf[off + 4..off + 8].try_into().unwrap());
            let rc = f64::from_le_bytes(buf[off + 8..off + 16].try_into().unwrap());
            let mut ew = [0.0f64; 4];
            for j in 0..4 {
                let jo = off + 16 + j * 8;
                ew[j] = f64::from_le_bytes(buf[jo..jo + 8].try_into().unwrap());
            }
            out.push((u, v, rc, ew));
        }
        out
    }

    #[test]
    fn pairs_4end_bin_and_same_group_bitmask_match_tsv_and_allow_shared_contigs() {
        let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("target")
            .join(format!(
                "gm_4end_test_{}_{}",
                std::process::id(),
                std::time::SystemTime::now()
                    .duration_since(std::time::UNIX_EPOCH)
                    .unwrap()
                    .as_nanos()
            ));
        std::fs::create_dir_all(&dir).unwrap();
        let cs = dir.join("c.contigsizes");
        let grp = dir.join("g.tsv");
        let pf = dir.join("in.pairs");
        let out_tsv = dir.join("out.pairs.tsv");
        let out_nodes = dir.join("out.nodes.tsv");
        let out_bin = dir.join("out.4end.bin");

        // u0, u1 in F1; u2 in F2; u3 shared across F1 and F2; u4 ungrouped
        std::fs::write(&cs, "u0\t100000\nu1\t100000\nu2\t100000\nu3\t100000\nu4\t100000\n").unwrap();
        std::fs::write(&grp, "u0\tF1\nu1\tF1\nu2\tF2\nu3\tF1\nu3\tF2\n").unwrap();
        std::fs::write(
            &pf,
            concat!(
                "r1\tu0\t1000\tu1\t90000\t+\t-\t60\t60\n",
                "r2\tu0\t95000\tu1\t2000\t+\t-\t0\t0\n",
                "r3\tu0\t5000\tu2\t5000\t+\t-\t60\t60\n",   // cross-group: dropped
                "r4\tu0\t5000\tu3\t80000\t+\t-\t60\t60\n",  // shared u3 in F1: kept
                "r5\tu2\t10000\tu3\t10000\t+\t-\t60\t60\n", // shared u3 in F2: kept
                "r6\tu0\t10000\tu4\t10000\t+\t-\t60\t60\n", // u4 ungrouped: dropped
            ),
        )
        .unwrap();

        run_global_matrix(GlobalMatrixConfig {
            contigs_path: cs.clone(),
            pairs_pqs: None,
            pairs_file: Some(pf.clone()),
            concat_pqs: None,
            min_mapq: 0,
            end_window: 500_000,
            decay_scale: 250_000.0,
            max_order: 16,
            min_count: 1,
            out_pairs: out_tsv.clone(),
            out_nodes: out_nodes.clone(),
            bipartite_a: None,
            bipartite_b: None,
            same_group: Some(grp.clone()),
            counts_bin: None,
            counts_bin_q1: None,
            q1_min_mapq: 1,
            pairs_4end_bin: None,
            threads: 2,
        })
        .unwrap();

        run_global_matrix(GlobalMatrixConfig {
            contigs_path: cs.clone(),
            pairs_pqs: None,
            pairs_file: Some(pf.clone()),
            concat_pqs: None,
            min_mapq: 0,
            end_window: 500_000,
            decay_scale: 250_000.0,
            max_order: 16,
            min_count: 1,
            out_pairs: out_tsv.clone(),
            out_nodes: out_nodes.clone(),
            bipartite_a: None,
            bipartite_b: None,
            same_group: Some(grp.clone()),
            counts_bin: None,
            counts_bin_q1: None,
            q1_min_mapq: 1,
            pairs_4end_bin: Some(out_bin.clone()),
            threads: 2,
        })
        .unwrap();

        let bin_recs = read_tc4e(&out_bin);
        assert_eq!(bin_recs.len(), 3);
        let pair_ids: Vec<(u32, u32)> = bin_recs.iter().map(|r| (r.0, r.1)).collect();
        assert_eq!(pair_ids, vec![(0, 1), (0, 3), (2, 3)]);

        // Exact parity with TSV output
        let tsv_txt = std::fs::read_to_string(&out_tsv).unwrap();
        let tsv_lines: Vec<&str> = tsv_txt
            .lines()
            .filter(|l| !l.is_empty() && !l.starts_with('#'))
            .collect();
        assert_eq!(tsv_lines.len(), bin_recs.len());
        for (line, &(_, _, rc, ew)) in tsv_lines.iter().zip(bin_recs.iter()) {
            let ps: Vec<&str> = line.split('\t').collect();
            assert!((ps[2].parse::<f64>().unwrap() - rc).abs() < 1e-6);
            for j in 0..4 {
                assert!((ps[10 + j].parse::<f64>().unwrap() - ew[j]).abs() < 1e-3);
            }
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn same_group_overflow_over_128_groups_uses_lists() {
        let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("target")
            .join(format!(
                "gm_4end_over128_{}_{}",
                std::process::id(),
                std::time::SystemTime::now()
                    .duration_since(std::time::UNIX_EPOCH)
                    .unwrap()
                    .as_nanos()
            ));
        std::fs::create_dir_all(&dir).unwrap();
        let cs = dir.join("c.contigsizes");
        let grp = dir.join("g.tsv");
        let mut cs_s = String::new();
        let mut grp_s = String::new();
        for g in 0..135 {
            cs_s.push_str(&format!("a{g}\t50000\nb{g}\t50000\n"));
            grp_s.push_str(&format!("a{g}\tG{g}\nb{g}\tG{g}\n"));
        }
        std::fs::write(&cs, cs_s).unwrap();
        std::fs::write(&grp, grp_s).unwrap();
        let tbl = load_contigs(&cs, None, None, Some(&grp)).unwrap();
        assert!(matches!(tbl.groups, GroupIndex::Lists(_)));
        assert!(tbl.pair_allowed(0, 1)); // a0, b0 in G0
        assert!(!tbl.pair_allowed(0, 2)); // a0 (G0), a1 (G1)
        assert!(tbl.pair_allowed(268, 269)); // a134, b134 in G134
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn pairs_4end_bin_parquet_categorical_string_empty_group_and_mutex_error() {
        let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("target")
            .join(format!(
                "gm_4end_pqs_{}_{}",
                std::process::id(),
                std::time::SystemTime::now()
                    .duration_since(std::time::UNIX_EPOCH)
                    .unwrap()
                    .as_nanos()
            ));
        let q0_dir = dir.join("p.pairs.pqs").join("q0");
        std::fs::create_dir_all(&q0_dir).unwrap();
        let cs = dir.join("c.contigsizes");
        let grp = dir.join("g.tsv");
        let empty_grp = dir.join("empty_g.tsv");
        std::fs::write(&cs, "u0\t100000\nu1\t100000\nu2\t100000\n").unwrap();
        std::fs::write(&grp, "u0\tF1\nu1\tF1\nu2\tF2\n").unwrap();
        std::fs::write(&empty_grp, "# empty\n").unwrap();

        // Shard 0: Categorical chroms; Shard 1: String chroms
        let mut df_cat = df!(
            "chrom1" => Series::new("chrom1".into(), &["u0", "u0", "u1"])
                .cast(&DataType::Categorical(None, CategoricalOrdering::Physical))
                .unwrap(),
            "pos1" => &[1_000u32, 2_000u32, 90_000u32],
            "chrom2" => Series::new("chrom2".into(), &["u1", "u2", "u0"])
                .cast(&DataType::Categorical(None, CategoricalOrdering::Physical))
                .unwrap(),
            "pos2" => &[90_000u32, 5_000u32, 1_000u32],
            "mapq" => &[0u8, 60u8, 0u8],
        )
        .unwrap();
        ParquetWriter::new(File::create(q0_dir.join("0.parquet")).unwrap())
            .finish(&mut df_cat)
            .unwrap();

        let mut df_str = df!(
            "chrom1" => &["u0", "u1"],
            "pos1" => &[95_000u32, 5_000u32],
            "chrom2" => &["u1", "u2"],
            "pos2" => &[2_000u32, 5_000u32],
            "mapq" => &[0u8, 60u8],
        )
        .unwrap();
        ParquetWriter::new(File::create(q0_dir.join("1.parquet")).unwrap())
            .finish(&mut df_str)
            .unwrap();

        let out_bin = dir.join("pqs.4end.bin");
        let out_tsv = dir.join("pqs.tsv");
        let out_nodes = dir.join("pqs.nodes.tsv");
        run_global_matrix(GlobalMatrixConfig {
            contigs_path: cs.clone(),
            pairs_pqs: Some(dir.join("p.pairs.pqs")),
            pairs_file: None,
            concat_pqs: None,
            min_mapq: 0,
            end_window: 500_000,
            decay_scale: 250_000.0,
            max_order: 16,
            min_count: 1,
            out_pairs: out_tsv.clone(),
            out_nodes: out_nodes.clone(),
            bipartite_a: None,
            bipartite_b: None,
            same_group: Some(grp.clone()),
            counts_bin: None,
            counts_bin_q1: None,
            q1_min_mapq: 1,
            pairs_4end_bin: Some(out_bin.clone()),
            threads: 2,
        })
        .unwrap();
        let recs = read_tc4e(&out_bin);
        assert_eq!(recs.len(), 1);
        assert_eq!((recs[0].0, recs[0].1), (0, 1));
        assert!((recs[0].2 - 3.0).abs() < 1e-9);
        assert!(recs[0].3[1] > 0.0 && recs[0].3[2] > 0.0);

        // Empty same-group file -> 0 edges written
        let out_empty = dir.join("empty.4end.bin");
        run_global_matrix(GlobalMatrixConfig {
            contigs_path: cs.clone(),
            pairs_pqs: Some(dir.join("p.pairs.pqs")),
            pairs_file: None,
            concat_pqs: None,
            min_mapq: 0,
            end_window: 500_000,
            decay_scale: 250_000.0,
            max_order: 16,
            min_count: 1,
            out_pairs: out_tsv.clone(),
            out_nodes: out_nodes.clone(),
            bipartite_a: None,
            bipartite_b: None,
            same_group: Some(empty_grp),
            counts_bin: None,
            counts_bin_q1: None,
            q1_min_mapq: 1,
            pairs_4end_bin: Some(out_empty.clone()),
            threads: 2,
        })
        .unwrap();
        assert!(read_tc4e(&out_empty).is_empty());

        // Mutual exclusion check: counts_bin + pairs_4end_bin must error
        let err = run_global_matrix(GlobalMatrixConfig {
            contigs_path: cs,
            pairs_pqs: Some(dir.join("p.pairs.pqs")),
            pairs_file: None,
            concat_pqs: None,
            min_mapq: 0,
            end_window: 500_000,
            decay_scale: 250_000.0,
            max_order: 16,
            min_count: 1,
            out_pairs: out_tsv,
            out_nodes: out_nodes,
            bipartite_a: None,
            bipartite_b: None,
            same_group: Some(grp),
            counts_bin: Some(dir.join("c.bin")),
            counts_bin_q1: None,
            q1_min_mapq: 1,
            pairs_4end_bin: Some(dir.join("p.bin")),
            threads: 2,
        });
        assert!(err.is_err());

        // --counts-bin-q1 without --counts-bin must error
        let err2 = run_global_matrix(GlobalMatrixConfig {
            contigs_path: dir.join("c.contigsizes"),
            pairs_pqs: Some(dir.join("p.pairs.pqs")),
            pairs_file: None,
            concat_pqs: None,
            min_mapq: 0,
            end_window: 500_000,
            decay_scale: 250_000.0,
            max_order: 16,
            min_count: 1,
            out_pairs: dir.join("pqs.tsv"),
            out_nodes: dir.join("pqs.nodes.tsv"),
            bipartite_a: None,
            bipartite_b: None,
            same_group: None,
            counts_bin: None,
            counts_bin_q1: Some(dir.join("q1.bin")),
            q1_min_mapq: 1,
            pairs_4end_bin: None,
            threads: 2,
        });
        assert!(err2.is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }

    fn read_tcgm(path: &Path) -> Vec<(u32, u32, u64)> {
        let bytes = std::fs::read(path).unwrap();
        assert_eq!(&bytes[0..8], b"TCGM0001");
        let n = u64::from_le_bytes(bytes[8..16].try_into().unwrap()) as usize;
        assert_eq!(bytes.len(), 16 + n * 16);
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let off = 16 + i * 16;
            let u = u32::from_le_bytes(bytes[off..off + 4].try_into().unwrap());
            let v = u32::from_le_bytes(bytes[off + 4..off + 8].try_into().unwrap());
            let cnt = u64::from_le_bytes(bytes[off + 8..off + 16].try_into().unwrap());
            out.push((u, v, cnt));
        }
        out
    }

    #[test]
    fn multi_rg_categorical_pqs_pruning_dual_counts_and_4end_match_tsv_exact() {
        let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("target")
            .join(format!(
                "gm_multirg_{}_{}",
                std::process::id(),
                std::time::SystemTime::now()
                    .duration_since(std::time::UNIX_EPOCH)
                    .unwrap()
                    .as_nanos()
            ));
        let q0_dir = dir.join("p.pairs.pqs").join("q0");
        std::fs::create_dir_all(&q0_dir).unwrap();
        let cs = dir.join("c.contigsizes");
        let set_a = dir.join("a.txt");
        let set_b = dir.join("b.txt");
        let pf = dir.join("all.pairs");
        std::fs::write(
            &cs,
            "u0\t100000\nu1\t100000\nu2\t100000\nu3\t100000\nu4\t100000\n",
        )
        .unwrap();
        std::fs::write(&set_a, "u0\nu3\n").unwrap();
        std::fs::write(&set_b, "u1\nu2\n").unwrap();

        // Build 3-RG Parquet file (row_group_size=40) with sorted chrom1 runs & mixed mapq:
        // RG0: pure self u0-u0 (40 rows, footer-pruned for inter-contig)
        // RG1: u0 -> u1 (25 rows: 15 q0 + 10 q1), u0 -> u2 (15 rows: 5 q0 + 10 q1)
        // RG2: u2 -> u0 (20 rows: 8 q0 + 12 q1, reversed order id1 > id2),
        //      u3 -> u1 (10 rows: all q0), u4 -> u4 (10 rows: inactive)
        let mut c1s: Vec<&str> = Vec::new();
        let mut p1s: Vec<u32> = Vec::new();
        let mut c2s: Vec<&str> = Vec::new();
        let mut p2s: Vec<u32> = Vec::new();
        let mut mqs: Vec<u8> = Vec::new();
        let mut tsv_lines = String::new();
        let mut rid = 0usize;
        let mut push = |a: &'static str, pa: u32, b: &'static str, pb: u32, mq: u8| {
            c1s.push(a);
            p1s.push(pa);
            c2s.push(b);
            p2s.push(pb);
            mqs.push(mq);
            tsv_lines.push_str(&format!("r{rid}\t{a}\t{pa}\t{b}\t{pb}\t+\t-\t{mq}\t{mq}\n"));
            rid += 1;
        };
        for k in 0..40u32 {
            push("u0", 1000 + k * 10, "u0", 5000 + k * 10, 60);
        }
        for k in 0..25u32 {
            push("u0", 2000 + k * 10, "u1", 92000 - k * 10, if k < 15 { 0 } else { 30 });
        }
        for k in 0..15u32 {
            push("u0", 91000 + k * 10, "u2", 3000 + k * 10, if k < 5 { 0 } else { 40 });
        }
        for k in 0..20u32 {
            push("u2", 4000 + k * 10, "u0", 88000 + k * 10, if k < 8 { 0 } else { 50 });
        }
        for k in 0..10u32 {
            push("u3", 1000 + k * 10, "u1", 2000 + k * 10, 0);
        }
        for k in 0..10u32 {
            push("u4", 1000 + k * 10, "u4", 2000 + k * 10, 60);
        }
        std::fs::write(&pf, &tsv_lines).unwrap();

        let mut df = df!(
            "chrom1" => Series::new("chrom1".into(), &c1s)
                .cast(&DataType::Categorical(None, CategoricalOrdering::Physical))
                .unwrap(),
            "pos1" => &p1s,
            "chrom2" => Series::new("chrom2".into(), &c2s)
                .cast(&DataType::Categorical(None, CategoricalOrdering::Physical))
                .unwrap(),
            "pos2" => &p2s,
            "mapq" => &mqs,
        )
        .unwrap();
        ParquetWriter::new(File::create(q0_dir.join("0.parquet")).unwrap())
            .with_row_group_size(Some(40))
            .with_statistics(StatisticsOptions::full())
            .finish(&mut df)
            .unwrap();

        // Verify shard actually has 3 row groups
        let footer = ShardFooter::open(&q0_dir.join("0.parquet")).unwrap();
        assert_eq!(footer.num_row_groups(), 3);

        // 1. Dual counts-bin from PQS vs TSV reference
        let pqs_q0 = dir.join("pqs_q0.bin");
        let pqs_q1 = dir.join("pqs_q1.bin");
        let tsv_q0 = dir.join("tsv_q0.bin");
        let tsv_q1 = dir.join("tsv_q1.bin");
        run_global_matrix(GlobalMatrixConfig {
            contigs_path: cs.clone(),
            pairs_pqs: Some(dir.join("p.pairs.pqs")),
            pairs_file: None,
            concat_pqs: None,
            min_mapq: 0,
            end_window: 500_000,
            decay_scale: 250_000.0,
            max_order: 16,
            min_count: 1,
            out_pairs: dir.join("unused.tsv"),
            out_nodes: dir.join("unused.nodes"),
            bipartite_a: Some(set_a.clone()),
            bipartite_b: Some(set_b.clone()),
            same_group: None,
            counts_bin: Some(pqs_q0.clone()),
            counts_bin_q1: Some(pqs_q1.clone()),
            q1_min_mapq: 1,
            pairs_4end_bin: None,
            threads: 2,
        })
        .unwrap();
        run_global_matrix(GlobalMatrixConfig {
            contigs_path: cs.clone(),
            pairs_pqs: None,
            pairs_file: Some(pf.clone()),
            concat_pqs: None,
            min_mapq: 0,
            end_window: 500_000,
            decay_scale: 250_000.0,
            max_order: 16,
            min_count: 1,
            out_pairs: dir.join("unused.tsv"),
            out_nodes: dir.join("unused.nodes"),
            bipartite_a: Some(set_a.clone()),
            bipartite_b: Some(set_b.clone()),
            same_group: None,
            counts_bin: Some(tsv_q0.clone()),
            counts_bin_q1: Some(tsv_q1.clone()),
            q1_min_mapq: 1,
            pairs_4end_bin: None,
            threads: 2,
        })
        .unwrap();
        assert_eq!(read_tcgm(&pqs_q0), read_tcgm(&tsv_q0));
        assert_eq!(read_tcgm(&pqs_q1), read_tcgm(&tsv_q1));
        assert_eq!(read_tcgm(&pqs_q0), vec![(0, 1, 25), (0, 2, 35), (1, 3, 10)]);
        assert_eq!(read_tcgm(&pqs_q1), vec![(0, 1, 10), (0, 2, 22)]);

        // 2. 4-end bin from multi-RG PQS vs TSV reference (tests id1 > id2 LR/RL swap too!)
        let pqs_4e = dir.join("pqs_4e.bin");
        let tsv_4e = dir.join("tsv_4e.bin");
        run_global_matrix(GlobalMatrixConfig {
            contigs_path: cs.clone(),
            pairs_pqs: Some(dir.join("p.pairs.pqs")),
            pairs_file: None,
            concat_pqs: None,
            min_mapq: 0,
            end_window: 500_000,
            decay_scale: 250_000.0,
            max_order: 16,
            min_count: 1,
            out_pairs: dir.join("unused.tsv"),
            out_nodes: dir.join("unused.nodes"),
            bipartite_a: Some(set_a.clone()),
            bipartite_b: Some(set_b.clone()),
            same_group: None,
            counts_bin: None,
            counts_bin_q1: None,
            q1_min_mapq: 1,
            pairs_4end_bin: Some(pqs_4e.clone()),
            threads: 2,
        })
        .unwrap();
        run_global_matrix(GlobalMatrixConfig {
            contigs_path: cs,
            pairs_pqs: None,
            pairs_file: Some(pf),
            concat_pqs: None,
            min_mapq: 0,
            end_window: 500_000,
            decay_scale: 250_000.0,
            max_order: 16,
            min_count: 1,
            out_pairs: dir.join("unused.tsv"),
            out_nodes: dir.join("unused.nodes"),
            bipartite_a: Some(set_a),
            bipartite_b: Some(set_b),
            same_group: None,
            counts_bin: None,
            counts_bin_q1: None,
            q1_min_mapq: 1,
            pairs_4end_bin: Some(tsv_4e.clone()),
            threads: 2,
        })
        .unwrap();
        let r_pqs = read_tc4e(&pqs_4e);
        let r_tsv = read_tc4e(&tsv_4e);
        assert_eq!(r_pqs.len(), r_tsv.len());
        for (a, b) in r_pqs.iter().zip(r_tsv.iter()) {
            assert_eq!((a.0, a.1), (b.0, b.1));
            assert!((a.2 - b.2).abs() < 1e-12);
            for j in 0..4 {
                assert!(
                    (a.3[j] - b.3[j]).abs() < 1e-9,
                    "pair ({},{}) end {} mismatch: {} vs {}",
                    a.0,
                    a.1,
                    j,
                    a.3[j],
                    b.3[j]
                );
            }
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}

use anyhow::{Context, Result, bail};
use flate2::read::MultiGzDecoder;
use hashbrown::HashMap;
use polars::prelude::*;
use std::fs::File;
use std::hash::Hasher;
use std::io::{BufRead, BufReader, BufWriter, Cursor, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use twox_hash::XxHash64;
use walkdir::WalkDir;

/// Map an immutable Parquet shard read-only and close its OS FD immediately.
/// On POSIX/Linux, closing the FD after mmap() keeps the mapping valid until unmap
/// while preserving OS demand-paged column projection and avoiding Polars's async
/// mmap-unmap FD buildup (EMFILE under ulimit -n=1024 on multi-thousand-shard PQS).
fn open_parquet_mmap(path: &Path) -> Result<memmap2::Mmap> {
    let f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let mmap = unsafe { memmap2::Mmap::map(&f) }
        .with_context(|| format!("cannot mmap {}", path.display()))?;
    drop(f);
    Ok(mmap)
}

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
    Ok(ContigTable {
        names,
        lens,
        name_to_id,
        has_bipartite,
        roles,
        groups,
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
    CatSlice { slice: &'a [u32], lut: Vec<u32> },
    Cat { phys: &'a UInt32Chunked, lut: Vec<u32> },
    Str { ca: &'a StringChunked, map: &'a HashMap<String, u32> },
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
                let mut any_match = false;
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
            Self::CatSlice { slice, lut } => lut.get(slice[i] as usize).copied().unwrap_or(u32::MAX),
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
    let mmap = open_parquet_mmap(shard)?;
    let mut reader = ParquetReader::new(Cursor::new(&mmap[..]));
    let schema = reader.schema()?.clone();
    if !schema.contains("chrom1")
        || !schema.contains("pos1")
        || !schema.contains("chrom2")
        || !schema.contains("pos2")
    {
        return Ok(acc);
    }
    let has_rid = schema.contains("read_idx");
    let has_mq = schema.contains("mapq");

    let mut cols = vec![
        "chrom1".to_string(),
        "pos1".to_string(),
        "chrom2".to_string(),
        "pos2".to_string(),
    ];
    if has_rid {
        cols.push("read_idx".to_string());
    }
    if has_mq {
        cols.push("mapq".to_string());
    }
    let df = reader
        .with_columns(Some(cols))
        .read_parallel(ParallelStrategy::None)
        .set_rechunk(true)
        .finish()?;
    let nrows = df.height();
    if nrows == 0 {
        return Ok(acc);
    }

    let (c1, any1) = ChromLookup::from_column(df.column("chrom1")?, &table.name_to_id)?;
    let (c2, any2) = ChromLookup::from_column(df.column("chrom2")?, &table.name_to_id)?;
    if !any1 && !any2 {
        return Ok(acc);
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

fn process_concat_shard(
    shard: &Path,
    table: &ContigTable,
    min_mapq: u8,
    max_order: usize,
    emit_pairs: bool,
    end_window: u64,
    inv_decay: f64,
) -> Result<ShardAcc> {
    let mut acc = ShardAcc::new(table.names.len());
    let mmap = open_parquet_mmap(shard)?;
    let mut reader = ParquetReader::new(Cursor::new(&mmap[..]));
    let schema = reader.schema()?.clone();
    if !schema.contains("read_idx") || !schema.contains("chrom") {
        return Ok(acc);
    }
    let use_pos = emit_pairs && schema.contains("start") && schema.contains("end");
    let mq_col = if schema.contains("mapping_quality") {
        Some("mapping_quality")
    } else if schema.contains("mapq") {
        Some("mapq")
    } else {
        None
    };

    let mut cols = vec!["read_idx".to_string(), "chrom".to_string()];
    if use_pos {
        cols.push("start".to_string());
        cols.push("end".to_string());
    }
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
        return Ok(acc);
    }

    let (chrom, any_c) = ChromLookup::from_column(df.column("chrom")?, &table.name_to_id)?;
    if !any_c {
        return Ok(acc);
    }

    let st_cast = if use_pos {
        let c = df.column("start")?;
        if !matches!(c.dtype(), DataType::UInt32 | DataType::UInt64) {
            Some(c.cast(&DataType::UInt64)?)
        } else {
            None
        }
    } else {
        None
    };
    let en_cast = if use_pos {
        let c = df.column("end")?;
        if !matches!(c.dtype(), DataType::UInt32 | DataType::UInt64) {
            Some(c.cast(&DataType::UInt64)?)
        } else {
            None
        }
    } else {
        None
    };
    let start_col = if use_pos {
        Some(PosSlice::from_column(
            st_cast
                .as_ref()
                .unwrap_or_else(|| df.column("start").unwrap()),
        )?)
    } else {
        None
    };
    let end_col = if use_pos {
        Some(PosSlice::from_column(
            en_cast
                .as_ref()
                .unwrap_or_else(|| df.column("end").unwrap()),
        )?)
    } else {
        None
    };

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
    if use_pos {
        let st = start_col.as_ref().unwrap();
        let en = end_col.as_ref().unwrap();
        let mut uniq_buf: Vec<u32> = Vec::with_capacity(32);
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
                let mut hits: Vec<(u32, u64)> = Vec::with_capacity(32);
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
                    if rv != cur_rid {
                        if hits.len() >= 2 {
                            flush_concat_hits_with_pos(
                                &mut acc,
                                table,
                                hash_is_held_u64(cur_rid),
                                &mut hits,
                                &mut uniq_buf,
                                max_order,
                                true,
                                end_window,
                                inv_decay,
                            );
                        } else {
                            hits.clear();
                        }
                        cur_rid = rv;
                    }
                    hits.push((u, mid));
                }
                if hits.len() >= 2 {
                    flush_concat_hits_with_pos(
                        &mut acc,
                        table,
                        hash_is_held_u64(cur_rid),
                        &mut hits,
                        &mut uniq_buf,
                        max_order,
                        true,
                        end_window,
                        inv_decay,
                    );
                }
            } else {
                let mut by_read: HashMap<u64, Vec<(u32, u64)>> = HashMap::new();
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
                    let (Some(rv), Some(s), Some(e)) =
                        (ridx.get(i), st.get(i), en.get(i))
                    else {
                        continue;
                    };
                    let mid = s + (e.saturating_sub(s)) / 2;
                    by_read.entry(rv).or_default().push((u, mid));
                }
                for (rv, mut hits) in by_read {
                    flush_concat_hits_with_pos(
                        &mut acc,
                        table,
                        hash_is_held_u64(rv),
                        &mut hits,
                        &mut uniq_buf,
                        max_order,
                        true,
                        end_window,
                        inv_decay,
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
                by_read.entry(rs.to_string()).or_default().push((u, mid));
            }
            for (rs, mut hits) in by_read {
                flush_concat_hits_with_pos(
                    &mut acc,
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
        return Ok(acc);
    }

    if ridx_is_u64 {
        let r_raw = df.column("read_idx")?;
        let r_cast = if !matches!(r_raw.dtype(), DataType::UInt64) {
            Some(r_raw.cast(&DataType::UInt64)?)
        } else {
            None
        };
        let ridx = r_cast.as_ref().unwrap_or(r_raw).u64()?;
        // Check if monotonic / grouped by read_idx
        let mut mono = true;
        let mut prev = 0u64;
        for i in 0..nrows {
            if let Some(rv) = ridx.get(i) {
                if i > 0 && rv < prev {
                    mono = false;
                    break;
                }
                prev = rv;
            }
        }
        if mono {
            let mut cur_rid = u64::MAX;
            let mut hits: Vec<u32> = Vec::with_capacity(16);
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
                if rv != cur_rid {
                    flush_concat_hits(&mut acc, table, &mut hits, max_order);
                    cur_rid = rv;
                }
                hits.push(u);
            }
            flush_concat_hits(&mut acc, table, &mut hits, max_order);
        } else {
            let mut by_read: HashMap<u64, Vec<u32>> = HashMap::new();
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
                if let Some(rv) = ridx.get(i) {
                    by_read.entry(rv).or_default().push(u);
                }
            }
            for (_, mut hits) in by_read {
                flush_concat_hits(&mut acc, table, &mut hits, max_order);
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
        let mut by_read: HashMap<String, Vec<u32>> = HashMap::new();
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
                by_read.entry(rs.to_string()).or_default().push(u);
            }
        }
        for (_, mut hits) in by_read {
            flush_concat_hits(&mut acc, table, &mut hits, max_order);
        }
    }
    Ok(acc)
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

fn process_pairs_shard_counts(
    shard: &Path,
    table: &ContigTable,
    min_mapq: u8,
) -> Result<HashMap<u64, u64>> {
    let mut counts: HashMap<u64, u64> = HashMap::new();
    let mmap = open_parquet_mmap(shard)?;
    let mut reader = ParquetReader::new(Cursor::new(&mmap[..]));
    let schema = reader.schema()?.clone();
    if !schema.contains("chrom1") || !schema.contains("chrom2") {
        return Ok(counts);
    }
    let need_mq = min_mapq > 0 && schema.contains("mapq");
    let mut cols = vec!["chrom1".to_string(), "chrom2".to_string()];
    if need_mq {
        cols.push("mapq".to_string());
    }
    let df = reader
        .with_columns(Some(cols))
        .read_parallel(ParallelStrategy::None)
        .set_rechunk(true)
        .finish()?;
    let nrows = df.height();
    if nrows == 0 {
        return Ok(counts);
    }
    let (c1, any1) = ChromLookup::from_column_table(df.column("chrom1")?, table)?;
    let (c2, any2) = ChromLookup::from_column_table(df.column("chrom2")?, table)?;
    if !any1 || !any2 {
        return Ok(counts);
    }
    let mq_cast = if need_mq && !matches!(df.column("mapq")?.dtype(), DataType::UInt8) {
        Some(df.column("mapq")?.cast(&DataType::UInt8)?)
    } else {
        None
    };
    let mq = if need_mq {
        Some(U8Slice::from_column(
            mq_cast
                .as_ref()
                .unwrap_or_else(|| df.column("mapq").unwrap()),
        )?)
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
        if id2 == u32::MAX || id1 == id2 {
            continue;
        }
        if !table.pair_allowed(id1, id2) {
            continue;
        }
        if table.lens[id1 as usize] == 0 || table.lens[id2 as usize] == 0 {
            continue;
        }
        let (u, v) = if id1 < id2 { (id1, id2) } else { (id2, id1) };
        *counts.entry(pack_pair(u, v)).or_insert(0) += 1;
    }
    Ok(counts)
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
    let mmap = open_parquet_mmap(shard)?;
    let mut reader = ParquetReader::new(Cursor::new(&mmap[..]));
    let schema = reader.schema()?.clone();
    if !schema.contains("read_idx") || !schema.contains("chrom") {
        return Ok(counts);
    }
    let mq_col = if min_mapq > 0 {
        if schema.contains("mapping_quality") {
            Some("mapping_quality")
        } else if schema.contains("mapq") {
            Some("mapq")
        } else {
            None
        }
    } else {
        None
    };
    let mut cols = vec!["read_idx".to_string(), "chrom".to_string()];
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
        return Ok(counts);
    }
    let (chrom, any_c) = ChromLookup::from_column(df.column("chrom")?, &table.name_to_id)?;
    if !any_c {
        return Ok(counts);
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
    let max_pair_order = max_order.max(50);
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
            let mut hits: Vec<u32> = Vec::with_capacity(16);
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
                    let rv = sl[i];
                    if rv != cur_rid {
                        flush_concat_counts(&mut counts, table, &mut hits, max_pair_order);
                        cur_rid = rv;
                    }
                    hits.push(u);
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
                    if rv != cur_rid {
                        flush_concat_counts(&mut counts, table, &mut hits, max_pair_order);
                        cur_rid = rv;
                    }
                    hits.push(u);
                }
            }
            flush_concat_counts(&mut counts, table, &mut hits, max_pair_order);
        } else {
            let mut by_read: HashMap<u64, Vec<u32>> = HashMap::new();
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
                if let Some(rv) = ridx.get(i) {
                    by_read.entry(rv).or_default().push(u);
                }
            }
            for (_, mut hits) in by_read {
                flush_concat_counts(&mut counts, table, &mut hits, max_pair_order);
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
        let mut by_read: HashMap<String, Vec<u32>> = HashMap::new();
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
                by_read.entry(rs.to_string()).or_default().push(u);
            }
        }
        for (_, mut hits) in by_read {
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
    let mmap = open_parquet_mmap(shard)?;
    let mut reader = ParquetReader::new(Cursor::new(&mmap[..]));
    let schema = reader.schema()?.clone();
    if !schema.contains("chrom1")
        || !schema.contains("pos1")
        || !schema.contains("chrom2")
        || !schema.contains("pos2")
    {
        return Ok(map);
    }
    let need_mq = min_mapq > 0 && schema.contains("mapq");
    let mut cols = vec![
        "chrom1".to_string(),
        "pos1".to_string(),
        "chrom2".to_string(),
        "pos2".to_string(),
    ];
    if need_mq {
        cols.push("mapq".to_string());
    }
    let df = reader
        .with_columns(Some(cols))
        .read_parallel(ParallelStrategy::None)
        .set_rechunk(true)
        .finish()?;
    let nrows = df.height();
    if nrows == 0 {
        return Ok(map);
    }
    let (c1, any1) = ChromLookup::from_column_table(df.column("chrom1")?, table)?;
    let (c2, any2) = ChromLookup::from_column_table(df.column("chrom2")?, table)?;
    if !any1 || !any2 {
        return Ok(map);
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

    let mq_cast = if need_mq && !matches!(df.column("mapq")?.dtype(), DataType::UInt8) {
        Some(df.column("mapq")?.cast(&DataType::UInt8)?)
    } else {
        None
    };
    let mq = if need_mq {
        Some(U8Slice::from_column(
            mq_cast
                .as_ref()
                .unwrap_or_else(|| df.column("mapq").unwrap()),
        )?)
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
        if id2 == u32::MAX || id1 == id2 || !table.pair_allowed(id1, id2) {
            continue;
        }
        let (Some(pos1), Some(pos2)) = (p1.get(i), p2.get(i)) else {
            continue;
        };
        record_pair_4end(&mut map, table, id1, pos1, id2, pos2, end_window, inv_decay);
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
            let merged = run_shards_scoped(
                &shards,
                cfg.threads,
                || ShardAcc::new(n_nodes),
                |sh| {
                    process_concat_shard(
                        sh,
                        &table,
                        cfg.min_mapq,
                        cfg.max_order,
                        true,
                        cfg.end_window,
                        inv_decay,
                    )
                },
                |a, b| a.merge(b),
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

fn run_global_matrix_counts_bin(cfg: &GlobalMatrixConfig, out_bin: &Path) -> Result<()> {
    let table = load_contigs(
        &cfg.contigs_path,
        cfg.bipartite_a.as_deref(),
        cfg.bipartite_b.as_deref(),
        cfg.same_group.as_deref(),
    )?;
    let mut total: HashMap<u64, u64> = HashMap::new();
    if let Some(ref pqs) = cfg.pairs_pqs {
        let shards = collect_pqs_shards(pqs, cfg.min_mapq)?;
        let merged = run_shards_scoped(
            &shards,
            cfg.threads,
            HashMap::new,
            |sh| process_pairs_shard_counts(sh, &table, cfg.min_mapq),
            merge_count_maps,
        )?;
        total = merge_count_maps(total, merged);
    } else if let Some(ref pf) = cfg.pairs_file {
        let merged = process_pairs_file_counts(pf, &table, cfg.min_mapq)?;
        total = merge_count_maps(total, merged);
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
        }
    }

    let mut items: Vec<(u64, u64)> = total
        .into_iter()
        .filter(|&(_, cnt)| cnt >= cfg.min_count)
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

pub fn run_global_matrix(cfg: GlobalMatrixConfig) -> Result<()> {
    if cfg.counts_bin.is_some() && cfg.pairs_4end_bin.is_some() {
        bail!("--counts-bin and --pairs-4end-bin are mutually exclusive");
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
            let merged = run_shards_scoped(
                &shards,
                cfg.threads,
                || ShardAcc::new(n_nodes),
                |sh| {
                    process_concat_shard(
                        sh,
                        &table,
                        cfg.min_mapq,
                        cfg.max_order,
                        emit_pairs_from_concat,
                        cfg.end_window,
                        inv_decay,
                    )
                },
                |a, b| a.merge(b),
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
            pairs_4end_bin: Some(dir.join("p.bin")),
            threads: 2,
        });
        assert!(err.is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }
}

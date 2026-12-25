use super::pqs_fast::{
    ConcatU64Grouper, ShardFooter, is_numeric_ridx_arrow_dtype, is_u64_col_non_decreasing,
    range_has_any,
};
use anyhow::{Context, Result, bail};
use flate2::read::MultiGzDecoder;
use hashbrown::{Equivalent, HashMap, HashSet};
use polars::prelude::*;
use rayon::prelude::*;
use std::fs::File;
use std::hash::{Hash, Hasher};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use twox_hash::XxHash64;
use walkdir::WalkDir;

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

const SPLIT_SEED: u64 = 0x5443_4f52_455f_3031;

pub struct EvidenceConfig {
    pub meta_path: PathBuf,
    pub pairs_pqs: Option<PathBuf>,
    pub pairs_file: Option<PathBuf>,
    pub concat_pqs: Option<PathBuf>,
    pub concat_file: Option<PathBuf>,
    pub min_mapq: u8,
    pub end_window: u64,
    pub decay_scale: f64,
    pub max_order: usize,
    pub out_pairs: PathBuf,
    pub out_exposure: PathBuf,
    pub out_hyperedges: Option<PathBuf>,
    pub out_hyperedges_bin: Option<PathBuf>,
    pub threads: usize,
}

#[derive(Clone, Debug)]
struct NodeMeta {
    name: String,
    length: u64,
    core_start: u64,
    core_end: u64,
    cn: u32,
    comp_id: u32,
    bubble_id: i32,
    pos_in_comp: u64,
}

struct NodeTable {
    ids: HashMap<String, u32>,
    nodes: Vec<NodeMeta>,
    sorted_cn1_names: Vec<String>,
}

#[derive(Clone, Default)]
struct PairStats {
    fit_pair_cnt: u64,
    held_pair_cnt: u64,
    fit_pair_w: f64,
    held_pair_w: f64,
    fit_ends: [f64; 4], // 0:LL, 1:LR, 2:RL, 3:RR (ordered by u < v)
    held_ends: [f64; 4],
    fit_pc_w: f64,
    held_pc_w: f64,
}

impl PairStats {
    fn merge(&mut self, other: &PairStats) {
        self.fit_pair_cnt += other.fit_pair_cnt;
        self.held_pair_cnt += other.held_pair_cnt;
        self.fit_pair_w += other.fit_pair_w;
        self.held_pair_w += other.held_pair_w;
        for i in 0..4 {
            self.fit_ends[i] += other.fit_ends[i];
            self.held_ends[i] += other.held_ends[i];
        }
        self.fit_pc_w += other.fit_pc_w;
        self.held_pc_w += other.held_pc_w;
    }
}

#[derive(Clone, Default)]
struct Top2 {
    first: Option<(u32, f64)>,
    second: Option<(u32, f64)>,
}

impl Top2 {
    fn update(&mut self, partner: u32, score: f64) {
        if score <= 0.0 {
            return;
        }
        if let Some((p1, s1)) = self.first {
            if p1 == partner {
                if score > s1 {
                    self.first = Some((partner, score));
                }
                return;
            }
            if score > s1 {
                self.second = self.first;
                self.first = Some((partner, score));
                return;
            }
        } else {
            self.first = Some((partner, score));
            return;
        }
        if let Some((p2, s2)) = self.second {
            if p2 == partner {
                if score > s2 {
                    self.second = Some((partner, score));
                }
            } else if score > s2 {
                self.second = Some((partner, score));
            }
        } else {
            self.second = Some((partner, score));
        }
    }

    fn format(&self, nodes: &[NodeMeta]) -> String {
        match (self.first, self.second) {
            (Some((p1, s1)), Some((p2, s2))) => {
                format!("{}:{:.6}|{}:{:.6}", nodes[p1 as usize].name, s1, nodes[p2 as usize].name, s2)
            }
            (Some((p1, s1)), None) => format!("{}:{:.6}", nodes[p1 as usize].name, s1),
            _ => ".".to_string(),
        }
    }
}

#[derive(Clone, Default)]
struct ExposureStats {
    fit_exp: f64,
    held_exp: f64,
    fit_cis: u64,
    held_cis: u64,
}

#[derive(Clone, Eq, PartialEq, Hash)]
struct HeKey(bool, Vec<u32>);

#[derive(Eq, PartialEq)]
struct HeKeyRef<'a>(bool, &'a [u32]);

impl<'a> Hash for HeKeyRef<'a> {
    #[inline]
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.0.hash(state);
        self.1.hash(state);
    }
}

impl<'a> Equivalent<HeKey> for HeKeyRef<'a> {
    #[inline]
    fn equivalent(&self, key: &HeKey) -> bool {
        self.0 == key.0 && self.1 == key.1.as_slice()
    }
}

#[derive(Default)]
struct ShardAcc {
    pairs: HashMap<(u32, u32), PairStats>,
    /// Genome-wide end-partner weights indexed by `(u as usize) * 2 + side`.
    global_end_fit: Vec<HashMap<u32, f64>>,
    global_end_held: Vec<HashMap<u32, f64>>,
    exposure: Vec<ExposureStats>,
    /// Aggregated unique hyperedges: (is_held, sorted_nodes) -> summed weight
    hyperedges: HashMap<HeKey, f64>,
}

fn merge_slot_vecs(dst: &mut Vec<HashMap<u32, f64>>, src: Vec<HashMap<u32, f64>>) {
    for (d, mut s) in dst.iter_mut().zip(src.into_iter()) {
        if s.is_empty() {
            continue;
        }
        if d.is_empty() {
            *d = s;
        } else if d.len() < s.len() {
            for (k, v) in d.drain() {
                *s.entry(k).or_insert(0.0) += v;
            }
            *d = s;
        } else {
            for (k, v) in s {
                *d.entry(k).or_insert(0.0) += v;
            }
        }
    }
}

impl ShardAcc {
    fn new(n_nodes: usize) -> Self {
        Self {
            pairs: HashMap::new(),
            global_end_fit: vec![HashMap::new(); n_nodes * 2],
            global_end_held: vec![HashMap::new(); n_nodes * 2],
            exposure: vec![ExposureStats::default(); n_nodes],
            hyperedges: HashMap::new(),
        }
    }

    fn merge(mut self, other: ShardAcc) -> Self {
        if self.pairs.len() < other.pairs.len() {
            return other.merge(self);
        }
        for (k, v) in other.pairs {
            self.pairs.entry(k).or_default().merge(&v);
        }
        merge_slot_vecs(&mut self.global_end_fit, other.global_end_fit);
        merge_slot_vecs(&mut self.global_end_held, other.global_end_held);
        for (dst, src) in self.exposure.iter_mut().zip(other.exposure.iter()) {
            dst.fit_exp += src.fit_exp;
            dst.held_exp += src.held_exp;
            dst.fit_cis += src.fit_cis;
            dst.held_cis += src.held_cis;
        }
        for (k, w) in other.hyperedges {
            *self.hyperedges.entry(k).or_insert(0.0) += w;
        }
        self
    }
}

fn open_text_reader(path: &Path) -> Result<Box<dyn BufRead>> {
    let file = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    if path.extension().and_then(|s| s.to_str()) == Some("gz") {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(file))))
    } else {
        Ok(Box::new(BufReader::new(file)))
    }
}

fn load_meta(path: &Path) -> Result<NodeTable> {
    let reader = open_text_reader(path)?;
    let mut ids = HashMap::new();
    let mut nodes = Vec::new();
    for (idx, line) in reader.lines().enumerate() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 8 {
            bail!(
                "invalid metadata row {} in {}: expected 8 columns",
                idx + 1,
                path.display()
            );
        }
        let name = cols[0].to_string();
        let meta = NodeMeta {
            name: name.clone(),
            length: cols[1].parse()?,
            core_start: cols[2].parse()?,
            core_end: cols[3].parse()?,
            cn: cols[4].parse()?,
            comp_id: cols[5].parse()?,
            bubble_id: cols[6].parse()?,
            pos_in_comp: cols[7].parse()?,
        };
        let id = nodes.len() as u32;
        ids.insert(name, id);
        nodes.push(meta);
    }
    let mut sorted_cn1_names: Vec<String> = nodes
        .iter()
        .filter(|m| m.cn == 1)
        .map(|m| m.name.clone())
        .collect();
    sorted_cn1_names.sort_unstable_by(|a, b| a.as_bytes().cmp(b.as_bytes()));
    sorted_cn1_names.dedup();
    Ok(NodeTable {
        ids,
        nodes,
        sorted_cn1_names,
    })
}

#[inline]
fn hash_is_held(read_id: &str) -> bool {
    let mut h = XxHash64::with_seed(SPLIT_SEED);
    read_id.hash(&mut h);
    (h.finish() & 1) == 1
}

#[inline]
fn hash_is_held_u64(read_id: u64) -> bool {
    let mut h = XxHash64::with_seed(SPLIT_SEED);
    h.write_u64(read_id);
    (h.finish() & 1) == 1
}

enum ChromNodeLut<'a> {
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
        table: &'a NodeTable,
        cn1_only: bool,
    },
}

impl<'a> ChromNodeLut<'a> {
    fn from_column(col: &'a Column, table: &'a NodeTable, cn1_only: bool) -> Result<(Self, bool)> {
        match col.dtype() {
            DataType::Categorical(_, _) => {
                let ca = col.categorical()?;
                let rev = ca.get_rev_map();
                let entries: Vec<(u32, &str)> = match &**rev {
                    RevMapping::Local(a, _) => (0..a.len())
                        .filter_map(|i| a.get(i).map(|s| (i as u32, s)))
                        .collect(),
                    RevMapping::Global(map, a, _) => map
                        .iter()
                        .filter_map(|(&k, &v)| a.get(v as usize).map(|s| (k, s)))
                        .collect(),
                };
                let max_code = entries.iter().map(|&(c, _)| c as usize).max().unwrap_or(0);
                let mut lut = vec![u32::MAX; max_code + 1];
                let mut any = false;
                for (code, s) in entries {
                    if let Some(&id) = table.ids.get(s) {
                        if !cn1_only || table.nodes[id as usize].cn == 1 {
                            lut[code as usize] = id;
                            any = true;
                        }
                    }
                }
                let phys = ca.physical();
                if phys.null_count() == 0 {
                    if let Ok(slice) = phys.cont_slice() {
                        return Ok((Self::CatSlice { slice, lut }, any));
                    }
                }
                Ok((Self::Cat { phys, lut }, any))
            }
            _ => Ok((
                Self::Str {
                    ca: col.str()?,
                    table,
                    cn1_only,
                },
                true,
            )),
        }
    }

    #[inline]
    fn get_node(&self, i: usize) -> u32 {
        match self {
            Self::CatSlice { slice, lut } => {
                let code = slice[i] as usize;
                lut.get(code).copied().unwrap_or(u32::MAX)
            }
            Self::Cat { phys, lut } => phys
                .get(i)
                .and_then(|c| lut.get(c as usize).copied())
                .unwrap_or(u32::MAX),
            Self::Str { ca, table, cn1_only } => ca
                .get(i)
                .and_then(|s| table.ids.get(s).copied())
                .filter(|&id| !cn1_only || table.nodes[id as usize].cn == 1)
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
fn in_unique_core(node: &NodeMeta, pos: u64) -> bool {
    if node.core_end <= node.core_start {
        return false;
    }
    pos >= node.core_start && pos <= node.core_end
}

#[inline]
fn end_side_and_dist(node: &NodeMeta, pos: u64) -> (usize, u64) {
    let half = node.length / 2;
    if pos <= half {
        (0, pos.saturating_sub(node.core_start))
    } else {
        (1, node.core_end.saturating_sub(pos))
    }
}

#[inline]
fn pair_weight(
    n1: &NodeMeta,
    p1: u64,
    n2: &NodeMeta,
    p2: u64,
    end_window: u64,
    decay_scale: f64,
) -> (f64, usize) {
    let (s1, d1) = end_side_and_dist(n1, p1);
    let (s2, d2) = end_side_and_dist(n2, p2);
    let topo_dist = n1.pos_in_comp.abs_diff(n2.pos_in_comp);
    let approx_dist = (topo_dist as f64) + ((d1 + d2) as f64) * 0.25;
    let base_w = 1.0 / (1.0 + approx_dist / decay_scale.max(1.0));
    let flank_boost = if d1 <= end_window && d2 <= end_window {
        1.5
    } else {
        1.0
    };
    let end_idx = s1 * 2 + s2;
    (base_w * flank_boost, end_idx)
}

#[inline]
fn record_pair(
    acc: &mut ShardAcc,
    table: &NodeTable,
    u: u32,
    p1: u64,
    v: u32,
    p2: u64,
    is_held: bool,
    end_window: u64,
    decay_scale: f64,
) {
    let n1 = &table.nodes[u as usize];
    let n2 = &table.nodes[v as usize];
    if n1.cn != 1 || n2.cn != 1 {
        return;
    }
    if !in_unique_core(n1, p1) || !in_unique_core(n2, p2) {
        return;
    }
    if u == v {
        let e = &mut acc.exposure[u as usize];
        if is_held {
            e.held_cis += 1;
            e.held_exp += 1.0;
        } else {
            e.fit_cis += 1;
            e.fit_exp += 1.0;
        }
        return;
    }

    if is_held {
        acc.exposure[u as usize].held_exp += 1.0;
        acc.exposure[v as usize].held_exp += 1.0;
    } else {
        acc.exposure[u as usize].fit_exp += 1.0;
        acc.exposure[v as usize].fit_exp += 1.0;
    }

    // Track genome-wide per-end partner contact weight (including inter-component)
    // on the exact same distance-decayed scale as intra-component end_contact.
    let (su, du) = end_side_and_dist(n1, p1);
    let (sv, dv) = end_side_and_dist(n2, p2);
    let flank_boost = if du <= end_window && dv <= end_window { 1.5 } else { 1.0 };
    let approx_dist = if n1.comp_id == n2.comp_id {
        (n1.pos_in_comp.abs_diff(n2.pos_in_comp) as f64) + ((du + dv) as f64) * 0.25
    } else {
        ((du + dv) as f64) * 0.25
    };
    let gw = (1.0 / (1.0 + approx_dist / decay_scale.max(1.0))) * flank_boost;
    if is_held {
        *acc.global_end_held[(u as usize) * 2 + su].entry(v).or_insert(0.0) += gw;
        *acc.global_end_held[(v as usize) * 2 + sv].entry(u).or_insert(0.0) += gw;
    } else {
        *acc.global_end_fit[(u as usize) * 2 + su].entry(v).or_insert(0.0) += gw;
        *acc.global_end_fit[(v as usize) * 2 + sv].entry(u).or_insert(0.0) += gw;
    }

    if n1.comp_id != n2.comp_id {
        return;
    }

    let (a, pa, b, pb) = if u < v { (u, p1, v, p2) } else { (v, p2, u, p1) };
    let na = &table.nodes[a as usize];
    let nb = &table.nodes[b as usize];
    let (w, end_idx) = pair_weight(na, pa, nb, pb, end_window, decay_scale);

    let entry = acc.pairs.entry((a, b)).or_default();
    if is_held {
        entry.held_pair_cnt += 1;
        entry.held_pair_w += w;
        entry.held_ends[end_idx] += w;
    } else {
        entry.fit_pair_cnt += 1;
        entry.fit_pair_w += w;
        entry.fit_ends[end_idx] += w;
    }
}

fn collect_pqs_shards(pqs_dir: &Path, min_mapq: u8) -> Result<Vec<PathBuf>> {
    let sub = if min_mapq >= 1 { "q1" } else { "q0" };
    let dir = pqs_dir.join(sub);
    if !dir.is_dir() {
        bail!("missing PQS partition directory: {}", dir.display());
    }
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

fn process_pairs_shard_into(
    acc: &mut ShardAcc,
    path: &Path,
    table: &NodeTable,
    min_mapq: u8,
    end_window: u64,
    decay_scale: f64,
) -> Result<()> {
    if table.sorted_cn1_names.is_empty() {
        return Ok(());
    }
    let footer = ShardFooter::open(path)?;
    let has_read_idx = footer.schema.contains("read_idx");
    let has_mapq = footer.schema.contains("mapq");
    let c1_col = footer.find_rg_col_idx("chrom1");
    let c2_col = footer.find_rg_col_idx("chrom2");

    let mut rg_row_offset = 0usize;
    for rg_idx in 0..footer.num_row_groups() {
        let rg_rows = footer.rg_num_rows(rg_idx);
        let row_base = rg_row_offset;
        rg_row_offset += rg_rows;
        if rg_rows == 0 {
            continue;
        }
        if let Some((lo1, hi1)) = c1_col.and_then(|c| footer.rg_str_bounds(rg_idx, c)) {
            if !range_has_any(&table.sorted_cn1_names, lo1, hi1) {
                continue;
            }
        }
        if let Some((lo2, hi2)) = c2_col.and_then(|c| footer.rg_str_bounds(rg_idx, c)) {
            if !range_has_any(&table.sorted_cn1_names, lo2, hi2) {
                continue;
            }
        }

        // Stage 1: read only (chrom1, chrom2) for this single row group (zero rechunking)
        let df_c = footer.read_single_rg(
            path,
            rg_idx,
            vec!["chrom1".to_string(), "chrom2".to_string()],
        )?;
        let nrows = df_c.height();
        if nrows == 0 {
            continue;
        }
        let (c1, any1) = ChromNodeLut::from_column(df_c.column("chrom1")?, table, true)?;
        if !any1 {
            continue;
        }
        let (c2, any2) = ChromNodeLut::from_column(df_c.column("chrom2")?, table, true)?;
        if !any2 {
            continue;
        }

        // Stage 2: decompress positions, optional read_idx, and optional mapq only for surviving RGs
        let mut cols2 = vec!["pos1".to_string(), "pos2".to_string()];
        if has_read_idx {
            cols2.push("read_idx".to_string());
        }
        if has_mapq {
            cols2.push("mapq".to_string());
        }
        let df = footer.read_single_rg(path, rg_idx, cols2)?;
        if df.height() != nrows {
            continue;
        }

        let ridx_is_u64 = has_read_idx
            && matches!(
                df.column("read_idx")?.dtype(),
                DataType::UInt64 | DataType::Int64 | DataType::UInt32 | DataType::Int32
            );

        let pos1_raw = df.column("pos1")?;
        let pos1_cast = if !matches!(pos1_raw.dtype(), DataType::UInt32 | DataType::UInt64) {
            Some(pos1_raw.cast(&DataType::UInt64)?)
        } else {
            None
        };
        let pos2_raw = df.column("pos2")?;
        let pos2_cast = if !matches!(pos2_raw.dtype(), DataType::UInt32 | DataType::UInt64) {
            Some(pos2_raw.cast(&DataType::UInt64)?)
        } else {
            None
        };

        let p1 = PosSlice::from_column(pos1_cast.as_ref().unwrap_or(pos1_raw))?;
        let p2 = PosSlice::from_column(pos2_cast.as_ref().unwrap_or(pos2_raw))?;

        let ridx_cast = if has_read_idx {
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
        let ridx_u64 = if has_read_idx && ridx_is_u64 {
            let rc = ridx_cast
                .as_ref()
                .unwrap_or_else(|| df.column("read_idx").unwrap());
            let ca = rc.u64()?;
            Some(ca)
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
        let ridx_str = if has_read_idx && !ridx_is_u64 {
            let rc = ridx_cast
                .as_ref()
                .unwrap_or_else(|| df.column("read_idx").unwrap());
            Some(rc.str()?)
        } else {
            None
        };

        let mq_cast = if has_mapq {
            let mc = df.column("mapq")?;
            if !matches!(mc.dtype(), DataType::UInt8) {
                Some(mc.cast(&DataType::UInt8)?)
            } else {
                None
            }
        } else {
            None
        };
        let mq = if has_mapq {
            Some(U8Slice::from_column(
                mq_cast.as_ref().unwrap_or_else(|| df.column("mapq").unwrap()),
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
            let u = c1.get_node(i);
            if u == u32::MAX {
                continue;
            }
            let v = c2.get_node(i);
            if v == u32::MAX {
                continue;
            }
            let (Some(pos1), Some(pos2)) = (p1.get(i), p2.get(i)) else {
                continue;
            };
            let n1 = &table.nodes[u as usize];
            let n2 = &table.nodes[v as usize];
            if !in_unique_core(n1, pos1) || !in_unique_core(n2, pos2) {
                continue;
            }
            let global_i = row_base + i;
            let is_held = if let Some(sl) = ridx_u64_sl {
                hash_is_held_u64(sl[i])
            } else if let Some(ru) = ridx_u64 {
                ru.get(i)
                    .map(hash_is_held_u64)
                    .unwrap_or((global_i & 1) == 1)
            } else if let Some(rs) = ridx_str {
                rs.get(i).map(hash_is_held).unwrap_or((global_i & 1) == 1)
            } else {
                (global_i & 1) == 1
            };
            record_pair(
                acc,
                table,
                u,
                pos1,
                v,
                pos2,
                is_held,
                end_window,
                decay_scale,
            );
        }
    }
    Ok(())
}

fn process_pairs_file(
    path: &Path,
    table: &NodeTable,
    min_mapq: u8,
    end_window: u64,
    decay_scale: f64,
) -> Result<ShardAcc> {
    let mut acc = ShardAcc::new(table.nodes.len());
    let reader = open_text_reader(path)?;
    for line in reader.lines() {
        let line = line?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 7 {
            continue;
        }
        if cols.len() >= 8 {
            let mq: u8 = cols[7].parse().unwrap_or(0);
            if mq < min_mapq {
                continue;
            }
        }
        let (Some(&u), Some(&v)) = (table.ids.get(cols[1]), table.ids.get(cols[3])) else {
            continue;
        };
        let Ok(pos1) = cols[2].parse::<u64>() else { continue };
        let Ok(pos2) = cols[4].parse::<u64>() else { continue };
        let is_held = hash_is_held(cols[0]);
        record_pair(&mut acc, table, u, pos1, v, pos2, is_held, end_window, decay_scale);
    }
    Ok(acc)
}

#[inline]
fn has_intra_bubble_conflict(comp_nodes: &[u32], table: &NodeTable) -> bool {
    if comp_nodes.len() <= 64 {
        let mut seen = [-1i32; 64];
        let mut n_seen = 0usize;
        for &u in comp_nodes {
            let bid = table.nodes[u as usize].bubble_id;
            if bid >= 0 {
                if seen[..n_seen].contains(&bid) {
                    return true;
                }
                seen[n_seen] = bid;
                n_seen += 1;
            }
        }
        false
    } else {
        let mut seen = HashSet::<i32>::new();
        for &u in comp_nodes {
            let bid = table.nodes[u as usize].bubble_id;
            if bid >= 0 && !seen.insert(bid) {
                return true;
            }
        }
        false
    }
}

fn flush_concat_read_flag(
    acc: &mut ShardAcc,
    table: &NodeTable,
    is_held: bool,
    hits: &mut Vec<u32>,
    max_order: usize,
    keep_hyperedges: bool,
) {
    if hits.len() < 2 {
        hits.clear();
        return;
    }
    hits.sort_unstable();
    hits.dedup();
    if hits.len() < 2 || hits.len() > max_order {
        hits.clear();
        return;
    }

    // Group deduplicated hits by (comp_id, u) in-place with zero heap allocations
    hits.sort_unstable_by_key(|&u| (table.nodes[u as usize].comp_id, u));

    let n = hits.len();
    let mut cs = 0usize;
    while cs < n {
        let cid = table.nodes[hits[cs] as usize].comp_id;
        let mut ce = cs + 1;
        while ce < n && table.nodes[hits[ce] as usize].comp_id == cid {
            ce += 1;
        }
        let comp_nodes = &hits[cs..ce];
        cs = ce;
        if comp_nodes.len() < 2 {
            continue;
        }
        if has_intra_bubble_conflict(comp_nodes, table) {
            continue;
        }

        let k = comp_nodes.len();
        let w = 1.0 / ((k - 1) as f64);

        for i in 0..k {
            let u = comp_nodes[i];
            if is_held {
                acc.exposure[u as usize].held_exp += 1.0;
            } else {
                acc.exposure[u as usize].fit_exp += 1.0;
            }
            for j in (i + 1)..k {
                let v = comp_nodes[j];
                let entry = acc.pairs.entry((u, v)).or_default();
                if is_held {
                    entry.held_pc_w += w;
                } else {
                    entry.fit_pc_w += w;
                }
            }
        }
        if keep_hyperedges && k >= 2 {
            let key_ref = HeKeyRef(is_held, comp_nodes);
            if let Some(slot) = acc.hyperedges.get_mut(&key_ref) {
                *slot += w;
            } else {
                acc.hyperedges.insert(HeKey(is_held, comp_nodes.to_vec()), w);
            }
        }
    }
    hits.clear();
}

fn flush_concat_read_with_pos(
    acc: &mut ShardAcc,
    table: &NodeTable,
    is_held: bool,
    hits: &mut Vec<(u32, u64)>,
    uniq_buf: &mut Vec<u32>,
    max_order: usize,
    keep_hyperedges: bool,
    emit_pairs: bool,
    end_window: u64,
    decay_scale: f64,
) {
    if hits.len() < 2 {
        hits.clear();
        return;
    }
    if emit_pairs {
        let m = hits.len();
        let max_pair_order = max_order.max(50);
        if m <= max_pair_order {
            for i in 0..m {
                let (u, p1) = hits[i];
                for j in (i + 1)..m {
                    let (v, p2) = hits[j];
                    record_pair(
                        acc,
                        table,
                        u,
                        p1,
                        v,
                        p2,
                        is_held,
                        end_window,
                        decay_scale,
                    );
                }
            }
        }
    }
    uniq_buf.clear();
    uniq_buf.extend(hits.iter().map(|&(u, _)| u));
    hits.clear();
    flush_concat_read_flag(acc, table, is_held, uniq_buf, max_order, keep_hyperedges);
}

fn process_concat_shard_into(
    acc: &mut ShardAcc,
    u64_grouper: &mut ConcatU64Grouper<(u32, u64)>,
    path: &Path,
    table: &NodeTable,
    min_mapq: u8,
    max_order: usize,
    keep_hyperedges: bool,
    emit_pairs: bool,
    end_window: u64,
    decay_scale: f64,
) -> Result<()> {
    if table.sorted_cn1_names.is_empty() {
        return Ok(());
    }
    let footer = ShardFooter::open(path)?;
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

    let mut uniq_buf: Vec<u32> = Vec::with_capacity(32);
    u64_grouper.reset(rg_bounds);
    let mut str_read_hits: HashMap<String, Vec<(u32, u64)>> = HashMap::new();

    let mut stage2_cols = vec![
        "read_idx".to_string(),
        "start".to_string(),
        "end".to_string(),
    ];
    if let Some(m) = mq_col {
        stage2_cols.push(m.to_string());
    }

    for rg_idx in 0..footer.num_row_groups() {
        if footer.rg_num_rows(rg_idx) == 0 {
            continue;
        }
        if let Some((lo, hi)) = chrom_col_idx.and_then(|c| footer.rg_str_bounds(rg_idx, c)) {
            if !range_has_any(&table.sorted_cn1_names, lo, hi) {
                continue;
            }
        }

        // Stage 1: read only `chrom` for this single row group (zero rechunking)
        let df_c = footer.read_single_rg(path, rg_idx, vec!["chrom".to_string()])?;
        let nrows = df_c.height();
        if nrows == 0 {
            continue;
        }
        let (chrom, any_c) = ChromNodeLut::from_column(df_c.column("chrom")?, table, true)?;
        if !any_c {
            continue;
        }

        // Stage 2: decompress read_idx, start, end, and optional mapq only for surviving RGs
        let df = footer.read_single_rg(path, rg_idx, stage2_cols.clone())?;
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
        let start = PosSlice::from_column(st_cast.as_ref().unwrap_or(st_raw))?;
        let end = PosSlice::from_column(en_cast.as_ref().unwrap_or(en_raw))?;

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
                    let u = chrom.get_node(i);
                    if u == u32::MAX {
                        continue;
                    }
                    let (Some(rid), Some(s), Some(e)) = (
                        ridx_sl.map(|sl| sl[i]).or_else(|| ridx.get(i)),
                        start.get(i),
                        end.get(i),
                    ) else {
                        continue;
                    };
                    let node = &table.nodes[u as usize];
                    let mid = s.min(e) + s.abs_diff(e) / 2;
                    if !in_unique_core(node, mid) {
                        continue;
                    }
                    u64_grouper.push_stream(rid, (u, mid), |crid, hits| {
                        if hits.len() >= 2 {
                            flush_concat_read_with_pos(
                                acc,
                                table,
                                hash_is_held_u64(crid),
                                hits,
                                &mut uniq_buf,
                                max_order,
                                keep_hyperedges,
                                emit_pairs,
                                end_window,
                                decay_scale,
                            );
                        }
                    });
                }
            } else {
                u64_grouper.prepare_non_streaming_rg(rg_idx, |crid, hits| {
                    if hits.len() >= 2 {
                        flush_concat_read_with_pos(
                            acc,
                            table,
                            hash_is_held_u64(crid),
                            hits,
                            &mut uniq_buf,
                            max_order,
                            keep_hyperedges,
                            emit_pairs,
                            end_window,
                            decay_scale,
                        );
                    }
                });
                for i in 0..nrows {
                    if let Some(ref m) = mq {
                        if m.get(i) < min_mapq {
                            continue;
                        }
                    }
                    let u = chrom.get_node(i);
                    if u == u32::MAX {
                        continue;
                    }
                    let (Some(rid), Some(s), Some(e)) = (
                        ridx_sl.map(|sl| sl[i]).or_else(|| ridx.get(i)),
                        start.get(i),
                        end.get(i),
                    ) else {
                        continue;
                    };
                    let node = &table.nodes[u as usize];
                    let mid = s.min(e) + s.abs_diff(e) / 2;
                    if !in_unique_core(node, mid) {
                        continue;
                    }
                    u64_grouper.push_non_streaming(rid, (u, mid));
                }
                u64_grouper.finish_non_streaming_rg(rg_idx, |crid, hits| {
                    if hits.len() >= 2 {
                        flush_concat_read_with_pos(
                            acc,
                            table,
                            hash_is_held_u64(crid),
                            hits,
                            &mut uniq_buf,
                            max_order,
                            keep_hyperedges,
                            emit_pairs,
                            end_window,
                            decay_scale,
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
                let u = chrom.get_node(i);
                if u == u32::MAX {
                    continue;
                }
                let (Some(rid), Some(s), Some(e)) = (ridx.get(i), start.get(i), end.get(i)) else {
                    continue;
                };
                let node = &table.nodes[u as usize];
                let mid = s.min(e) + s.abs_diff(e) / 2;
                if !in_unique_core(node, mid) {
                    continue;
                }
                str_read_hits
                    .entry(rid.to_string())
                    .or_default()
                    .push((u, mid));
            }
        }
    }

    if ridx_is_u64 {
        u64_grouper.finish_reuse_min(2, |crid, hits| {
            flush_concat_read_with_pos(
                acc,
                table,
                hash_is_held_u64(crid),
                hits,
                &mut uniq_buf,
                max_order,
                keep_hyperedges,
                emit_pairs,
                end_window,
                decay_scale,
            );
        });
    } else {
        for (rid, mut hits) in str_read_hits {
            flush_concat_read_with_pos(
                acc,
                table,
                hash_is_held(&rid),
                &mut hits,
                &mut uniq_buf,
                max_order,
                keep_hyperedges,
                emit_pairs,
                end_window,
                decay_scale,
            );
        }
    }
    Ok(())
}

fn process_concat_file(
    path: &Path,
    table: &NodeTable,
    min_mapq: u8,
    max_order: usize,
    keep_hyperedges: bool,
    emit_pairs: bool,
    end_window: u64,
    decay_scale: f64,
) -> Result<ShardAcc> {
    let mut acc = ShardAcc::new(table.nodes.len());
    let reader = open_text_reader(path)?;
    let mut read_hits: HashMap<String, Vec<(u32, u64)>> = HashMap::new();
    for line in reader.lines() {
        let line = line?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 4 {
            continue;
        }
        // Supports standard 5-column (read_idx, chrom, start, end, mapq) or porec table
        let (rid, c, s, e, mq_val) = if cols.len() >= 10 {
            let s: u64 = cols[6].parse().unwrap_or(0);
            let e: u64 = cols[7].parse().unwrap_or(0);
            let mq: u8 = cols[8].parse().unwrap_or(0);
            (cols[0], cols[5], s, e, mq)
        } else {
            let s: u64 = cols[2].parse().unwrap_or(0);
            let e: u64 = cols[3].parse().unwrap_or(0);
            let mq: u8 = cols.get(4).and_then(|v| v.parse().ok()).unwrap_or(60);
            (cols[0], cols[1], s, e, mq)
        };
        if mq_val < min_mapq {
            continue;
        }
        let Some(&u) = table.ids.get(c) else { continue };
        let node = &table.nodes[u as usize];
        if node.cn != 1 {
            continue;
        }
        let mid = s.min(e) + s.abs_diff(e) / 2;
        if !in_unique_core(node, mid) {
            continue;
        }
        read_hits.entry(rid.to_string()).or_default().push((u, mid));
    }

    let mut uniq_buf: Vec<u32> = Vec::with_capacity(32);
    for (rid, mut hits) in read_hits {
        flush_concat_read_with_pos(
            &mut acc,
            table,
            hash_is_held(&rid),
            &mut hits,
            &mut uniq_buf,
            max_order,
            keep_hyperedges,
            emit_pairs,
            end_window,
            decay_scale,
        );
    }
    Ok(acc)
}

fn write_csr_split_section<W: Write>(
    w: &mut W,
    n_nodes: usize,
    items: &[(&[u32], f64)],
) -> Result<()> {
    let n_he = items.len() as u32;
    let total_he_nodes: u64 = items.iter().map(|(nodes, _)| nodes.len() as u64).sum();
    w.write_all(&n_he.to_le_bytes())?;
    w.write_all(&total_he_nodes.to_le_bytes())?;

    let mut off = 0u64;
    w.write_all(&off.to_le_bytes())?;
    for (nodes, _) in items {
        off += nodes.len() as u64;
        w.write_all(&off.to_le_bytes())?;
    }
    for (_, weight) in items {
        w.write_all(&weight.to_le_bytes())?;
    }
    let mut node_counts = vec![0u64; n_nodes];
    for (nodes, _) in items {
        for &nid in *nodes {
            w.write_all(&nid.to_le_bytes())?;
            node_counts[nid as usize] += 1;
        }
    }

    let mut inv_indptr = vec![0u64; n_nodes + 1];
    for i in 0..n_nodes {
        inv_indptr[i + 1] = inv_indptr[i] + node_counts[i];
        w.write_all(&inv_indptr[i].to_le_bytes())?;
    }
    w.write_all(&inv_indptr[n_nodes].to_le_bytes())?;

    let mut cursor = inv_indptr[..n_nodes].to_vec();
    let mut inv_he_ids = vec![0u32; total_he_nodes as usize];
    for (hid, (nodes, _)) in items.iter().enumerate() {
        let h_u32 = hid as u32;
        for &nid in *nodes {
            let pos = cursor[nid as usize] as usize;
            inv_he_ids[pos] = h_u32;
            cursor[nid as usize] = (pos + 1) as u64;
        }
    }
    for &hid in &inv_he_ids {
        w.write_all(&hid.to_le_bytes())?;
    }
    Ok(())
}

fn write_hyperedges_bin(
    path: &Path,
    nodes: &[NodeMeta],
    hyperedges: &HashMap<HeKey, f64>,
) -> Result<()> {
    let mut fit_items: Vec<(&[u32], f64)> = Vec::new();
    let mut held_items: Vec<(&[u32], f64)> = Vec::new();
    for (key, &w) in hyperedges {
        if key.0 {
            held_items.push((key.1.as_slice(), w));
        } else {
            fit_items.push((key.1.as_slice(), w));
        }
    }

    let mut w = BufWriter::with_capacity(8 * 1024 * 1024, File::create(path)?);
    w.write_all(b"TC7HE001")?;
    w.write_all(&1u32.to_le_bytes())?;
    w.write_all(&(nodes.len() as u32).to_le_bytes())?;
    for n in nodes {
        let b = n.name.as_bytes();
        w.write_all(&(b.len() as u32).to_le_bytes())?;
        w.write_all(b)?;
    }
    write_csr_split_section(&mut w, nodes.len(), &fit_items)?;
    write_csr_split_section(&mut w, nodes.len(), &held_items)?;
    w.flush()?;
    Ok(())
}

pub fn run(cfg: EvidenceConfig) -> Result<()> {
    let table = load_meta(&cfg.meta_path)?;
    let mut total = ShardAcc::new(table.nodes.len());

    if let Some(ref pqs_dir) = cfg.pairs_pqs {
        let shards = collect_pqs_shards(pqs_dir, cfg.min_mapq)?;
        let merged = run_shards_scoped_fold(
            &shards,
            cfg.threads,
            || ShardAcc::new(table.nodes.len()),
            |acc, p| {
                process_pairs_shard_into(
                    acc,
                    p,
                    &table,
                    cfg.min_mapq,
                    cfg.end_window,
                    cfg.decay_scale,
                )
            },
            |a, b| a.merge(b),
        )?;
        total = total.merge(merged);
    }

    if let Some(ref pairs_file) = cfg.pairs_file {
        let acc = process_pairs_file(
            pairs_file,
            &table,
            cfg.min_mapq,
            cfg.end_window,
            cfg.decay_scale,
        )?;
        total = total.merge(acc);
    }

    let keep_he = cfg.out_hyperedges.is_some() || cfg.out_hyperedges_bin.is_some();
    let emit_pairs_from_concat = cfg.pairs_pqs.is_none() && cfg.pairs_file.is_none();
    if let Some(ref concat_pqs) = cfg.concat_pqs {
        let shards = collect_pqs_shards(concat_pqs, cfg.min_mapq)?;
        let (merged, _) = run_shards_scoped_fold(
            &shards,
            cfg.threads,
            || {
                (
                    ShardAcc::new(table.nodes.len()),
                    ConcatU64Grouper::<(u32, u64)>::new(None),
                )
            },
            |(acc, grouper), p| {
                process_concat_shard_into(
                    acc,
                    grouper,
                    p,
                    &table,
                    cfg.min_mapq,
                    cfg.max_order,
                    keep_he,
                    emit_pairs_from_concat,
                    cfg.end_window,
                    cfg.decay_scale,
                )
            },
            |(a, g), (b, _)| (a.merge(b), g),
        )?;
        total = total.merge(merged);
    }

    if let Some(ref concat_file) = cfg.concat_file {
        let acc = process_concat_file(
            concat_file,
            &table,
            cfg.min_mapq,
            cfg.max_order,
            keep_he,
            emit_pairs_from_concat,
            cfg.end_window,
            cfg.decay_scale,
        )?;
        total = total.merge(acc);
    }

    // Write pairwise evidence TSV
    {
        let mut w = BufWriter::with_capacity(4 * 1024 * 1024, File::create(&cfg.out_pairs)?);
        writeln!(
            w,
            "#seg1\tseg2\tfit_pair_cnt\theld_pair_cnt\tfit_pair_w\theld_pair_w\tfit_ll\tfit_lr\tfit_rl\tfit_rr\theld_ll\theld_lr\theld_rl\theld_rr\tfit_pc_w\theld_pc_w"
        )?;
        let mut keys: Vec<(u32, u32)> = total.pairs.keys().copied().collect();
        keys.sort_unstable();
        for (u, v) in keys {
            let st = &total.pairs[&(u, v)];
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}",
                table.nodes[u as usize].name,
                table.nodes[v as usize].name,
                st.fit_pair_cnt,
                st.held_pair_cnt,
                st.fit_pair_w,
                st.held_pair_w,
                st.fit_ends[0],
                st.fit_ends[1],
                st.fit_ends[2],
                st.fit_ends[3],
                st.held_ends[0],
                st.held_ends[1],
                st.held_ends[2],
                st.held_ends[3],
                st.fit_pc_w,
                st.held_pc_w,
            )?;
        }
        w.flush()?;
    }

    // Compute genome-wide exposure-normalized top-2 partners per (segment, end) in parallel
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(cfg.threads)
        .build()
        .context("failed to build worker thread pool")?;
    let n_nodes = table.nodes.len();
    let pseudo = 10.0_f64;
    let tops: Vec<([Top2; 2], [Top2; 2])> = pool.install(|| {
        (0..n_nodes)
            .into_par_iter()
            .map(|u| {
                let mut f = [Top2::default(), Top2::default()];
                let mut h = [Top2::default(), Top2::default()];
                let eu_f = total.exposure[u].fit_exp;
                let eu_h = total.exposure[u].held_exp;
                for side in 0..2 {
                    let slot = u * 2 + side;
                    for (&v, &w) in &total.global_end_fit[slot] {
                        let ev = total.exposure[v as usize].fit_exp;
                        let norm = w / ((eu_f + pseudo) * (ev + pseudo)).sqrt();
                        f[side].update(v, norm);
                    }
                    for (&v, &w) in &total.global_end_held[slot] {
                        let ev = total.exposure[v as usize].held_exp;
                        let norm = w / ((eu_h + pseudo) * (ev + pseudo)).sqrt();
                        h[side].update(v, norm);
                    }
                }
                (f, h)
            })
            .collect()
    });

    // Write exposure + global top-2 end competitor TSV
    {
        let mut w = BufWriter::new(File::create(&cfg.out_exposure)?);
        writeln!(
            w,
            "#segment\tfit_exp\theld_exp\tfit_cis\theld_cis\tfit_top_l\tfit_top_r\theld_top_l\theld_top_r"
        )?;
        for (idx, node) in table.nodes.iter().enumerate() {
            let ex = &total.exposure[idx];
            let (ref ft, ref ht) = tops[idx];
            writeln!(
                w,
                "{}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{}\t{}",
                node.name,
                ex.fit_exp,
                ex.held_exp,
                ex.fit_cis,
                ex.held_cis,
                ft[0].format(&table.nodes),
                ft[1].format(&table.nodes),
                ht[0].format(&table.nodes),
                ht[1].format(&table.nodes),
            )?;
        }
        w.flush()?;
    }

    if let Some(ref he_bin_path) = cfg.out_hyperedges_bin {
        write_hyperedges_bin(he_bin_path, &table.nodes, &total.hyperedges)?;
    }

    // Write optional aggregated hyperedges TSV
    if let Some(ref he_path) = cfg.out_hyperedges {
        let mut w = BufWriter::with_capacity(4 * 1024 * 1024, File::create(he_path)?);
        writeln!(w, "#split\tweight\tnodes")?;
        for (key, weight) in &total.hyperedges {
            let split = if key.0 { "held" } else { "fit" };
            let names: Vec<&str> = key
                .1
                .iter()
                .map(|&u| table.nodes[u as usize].name.as_str())
                .collect();
            writeln!(w, "{}\t{:.6}\t{}", split, weight, names.join(","))?;
        }
        w.flush()?;
    }

    Ok(())
}

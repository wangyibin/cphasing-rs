use anyhow::{Context, Result, bail};
use hashbrown::{HashMap, HashSet};
use polars::prelude::*;
use serde::Deserialize;
use std::fs::{self, File};
use std::hash::Hasher;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use twox_hash::XxHash64;
use walkdir::WalkDir;

#[derive(Clone, Debug)]
struct SegBlockMap {
    block_uid: u32,
    rev: bool,
    trim_start: u64,
    trim_end: u64,
    block_offset: u64,
    block_len: u64,
}

impl SegBlockMap {
    #[inline]
    fn map_pos(&self, pos: u64) -> Option<u64> {
        if pos < self.trim_start || pos > self.trim_end {
            return None;
        }
        let local = if self.rev {
            self.trim_end.saturating_sub(pos)
        } else {
            pos.saturating_sub(self.trim_start)
        };
        let mapped = self.block_offset.saturating_add(local);
        Some(mapped.min(self.block_len))
    }

    #[inline]
    fn map_interval(&self, start: u64, end: u64) -> Option<(u64, u64)> {
        let s = start.max(self.trim_start);
        let e = end.min(self.trim_end);
        if e <= s {
            return None;
        }
        if self.rev {
            let ns = self.block_offset + (self.trim_end - e);
            let ne = self.block_offset + (self.trim_end - s);
            Some((ns.min(self.block_len), ne.min(self.block_len)))
        } else {
            let ns = self.block_offset + (s - self.trim_start);
            let ne = self.block_offset + (e - self.trim_start);
            Some((ns.min(self.block_len), ne.min(self.block_len)))
        }
    }

    #[inline]
    fn map_strand_code(&self, code: u32) -> u32 {
        if !self.rev {
            return code;
        }
        match code {
            0 => 1, // '+' -> '-'
            1 => 0, // '-' -> '+'
            other => other,
        }
    }
}

#[derive(Clone, Debug, Deserialize)]
struct BridgeOwnerJson {
    block_id: String,
    rev: bool,
    trim_start: u64,
    trim_end: u64,
    block_offset: u64,
    block_len: u64,
    prior_mult: f64,
    is_residual: bool,
}

#[derive(Clone, Debug)]
struct BridgeOwner {
    block_uid: u32,
    rev: bool,
    trim_start: u64,
    trim_end: u64,
    block_offset: u64,
    block_len: u64,
    prior_mult: f64,
    is_residual: bool,
}

impl BridgeOwner {
    #[inline]
    fn map_pos(&self, pos: u64) -> Option<u64> {
        if pos < self.trim_start || pos > self.trim_end {
            return None;
        }
        let local = if self.rev {
            self.trim_end.saturating_sub(pos)
        } else {
            pos.saturating_sub(self.trim_start)
        };
        let mapped = self.block_offset.saturating_add(local);
        Some(mapped.min(self.block_len))
    }

    #[inline]
    fn map_interval(&self, start: u64, end: u64) -> Option<(u64, u64)> {
        let s = start.max(self.trim_start);
        let e = end.min(self.trim_end);
        if e <= s {
            return None;
        }
        if self.rev {
            let ns = self.block_offset + (self.trim_end - e);
            let ne = self.block_offset + (self.trim_end - s);
            Some((ns.min(self.block_len), ne.min(self.block_len)))
        } else {
            let ns = self.block_offset + (s - self.trim_start);
            let ne = self.block_offset + (e - self.trim_start);
            Some((ns.min(self.block_len), ne.min(self.block_len)))
        }
    }

    #[inline]
    fn map_strand_code(&self, code: u32) -> u32 {
        if !self.rev {
            return code;
        }
        match code {
            0 => 1,
            1 => 0,
            other => other,
        }
    }
}

#[derive(Deserialize)]
struct BridgeRoutingJson {
    #[serde(default)]
    multi_owners: std::collections::HashMap<String, Vec<BridgeOwnerJson>>,
    #[serde(default)]
    partner_likes: std::collections::HashMap<String, std::collections::HashMap<String, Vec<f64>>>,
    #[serde(default)]
    joint_likes: std::collections::HashMap<String, std::collections::HashMap<String, Vec<f64>>>,
    #[serde(default)]
    cn1_core: std::collections::HashMap<String, (u64, u64)>,
    #[serde(default)]
    utg_alleles: std::collections::HashMap<String, Vec<String>>,
}

/// Dense integer-indexed contraction & bridge routing tables shared read-only across all shards.
struct ContractContext {
    block_rev_map: Arc<RevMapping>,
    strand_rev_map: Arc<RevMapping>,
    /// Single-owner segment table: dense index -> SegBlockMap
    singles: Vec<SegBlockMap>,
    single_name_to_idx: HashMap<String, u32>,
    /// Multi-owner bridges: dense index -> owners
    multi_owners: Vec<Vec<BridgeOwner>>,
    multi_name_to_idx: HashMap<String, u32>,
    /// Sparse likelihoods indexed by (bridge_idx -> (single_idx -> Vec<f64>))
    partner_likes: Vec<HashMap<u32, Vec<f64>>>,
    /// Whether multi-owner bridge has a unit-copy residual owner preferred by >=1 partner
    multi_has_res_pref: Vec<bool>,
    /// Sparse joint likelihoods indexed by (b1_idx -> (b2_idx -> Vec<f64>))
    joint_likes: Vec<HashMap<u32, Vec<f64>>>,
    /// CN=1 core intervals indexed by single_idx: (0, 0) if not CN=1
    single_cn1_core: Vec<(u64, u64)>,
    /// Allelic neighbors indexed by single_idx
    single_alleles: Vec<HashSet<u32>>,
}

impl ContractContext {
    fn build(
        map_path: &Path,
        block_sizes_path: &Path,
        bridge_routing_path: Option<&Path>,
    ) -> Result<Self> {
        let mut block_names: Vec<String> = Vec::new();
        let mut block_to_uid: HashMap<String, u32> = HashMap::new();
        let mut intern_block = |name: &str| -> u32 {
            if let Some(&id) = block_to_uid.get(name) {
                return id;
            }
            let id = block_names.len() as u32;
            block_names.push(name.to_string());
            block_to_uid.insert(name.to_string(), id);
            id
        };

        // Pre-intern all block IDs in deterministic order from block_sizes
        if block_sizes_path.is_file() {
            let reader = BufReader::new(File::open(block_sizes_path)?);
            for line in reader.lines() {
                let line = line?;
                let t = line.trim();
                if t.is_empty() || t.starts_with('#') {
                    continue;
                }
                if let Some(bid) = t.split('\t').next() {
                    intern_block(bid);
                }
            }
        }

        let mut singles: Vec<SegBlockMap> = Vec::new();
        let mut single_name_to_idx: HashMap<String, u32> = HashMap::new();
        {
            let reader = BufReader::new(File::open(map_path)?);
            for (idx, line) in reader.lines().enumerate() {
                let line = line?;
                let trimmed = line.trim();
                if trimmed.is_empty() || trimmed.starts_with('#') {
                    continue;
                }
                let cols: Vec<&str> = trimmed.split('\t').collect();
                if cols.len() < 7 {
                    bail!(
                        "invalid block map line {} in {}: expected 7 columns",
                        idx + 1,
                        map_path.display()
                    );
                }
                let rev = match cols[2] {
                    "+" => false,
                    "-" => true,
                    other => bail!("invalid orientation `{other}` at line {}", idx + 1),
                };
                let buid = intern_block(cols[1]);
                let sidx = singles.len() as u32;
                single_name_to_idx.insert(cols[0].to_string(), sidx);
                singles.push(SegBlockMap {
                    block_uid: buid,
                    rev,
                    trim_start: cols[3].parse()?,
                    trim_end: cols[4].parse()?,
                    block_offset: cols[5].parse()?,
                    block_len: cols[6].parse()?,
                });
            }
        }

        let mut multi_names: Vec<String> = Vec::new();
        let mut multi_owners: Vec<Vec<BridgeOwner>> = Vec::new();
        let mut multi_name_to_idx: HashMap<String, u32> = HashMap::new();
        let mut partner_likes: Vec<HashMap<u32, Vec<f64>>> = Vec::new();
        let mut joint_likes: Vec<HashMap<u32, Vec<f64>>> = Vec::new();
        let mut single_cn1_core: Vec<(u64, u64)> = vec![(0, 0); singles.len()];
        let mut single_alleles: Vec<HashSet<u32>> = vec![HashSet::new(); singles.len()];

        if let Some(br_path) = bridge_routing_path {
            let raw = fs::read_to_string(br_path)
                .with_context(|| format!("failed reading bridge routing JSON {}", br_path.display()))?;
            let parsed: BridgeRoutingJson = serde_json::from_str(&raw)
                .with_context(|| format!("failed parsing bridge routing JSON {}", br_path.display()))?;

            let mut sorted_keys: Vec<String> = parsed.multi_owners.keys().cloned().collect();
            sorted_keys.sort();
            for bname in sorted_keys {
                let raw_owners = &parsed.multi_owners[&bname];
                let owners: Vec<BridgeOwner> = raw_owners
                    .iter()
                    .map(|o| BridgeOwner {
                        block_uid: intern_block(&o.block_id),
                        rev: o.rev,
                        trim_start: o.trim_start,
                        trim_end: o.trim_end,
                        block_offset: o.block_offset,
                        block_len: o.block_len,
                        prior_mult: o.prior_mult,
                        is_residual: o.is_residual,
                    })
                    .collect();
                let bidx = multi_names.len() as u32;
                multi_name_to_idx.insert(bname.clone(), bidx);
                multi_names.push(bname);
                multi_owners.push(owners);
            }

            partner_likes = vec![HashMap::new(); multi_names.len()];
            for (bname, wmap) in parsed.partner_likes {
                if let Some(&bidx) = multi_name_to_idx.get(&bname) {
                    let dst = &mut partner_likes[bidx as usize];
                    for (wname, lks) in wmap {
                        if let Some(&sidx) = single_name_to_idx.get(&wname) {
                            dst.insert(sidx, lks);
                        }
                    }
                }
            }

            joint_likes = vec![HashMap::new(); multi_names.len()];
            for (b1, b2map) in parsed.joint_likes {
                if let Some(&b1_idx) = multi_name_to_idx.get(&b1) {
                    let dst = &mut joint_likes[b1_idx as usize];
                    for (b2, lks) in b2map {
                        if let Some(&b2_idx) = multi_name_to_idx.get(&b2) {
                            dst.insert(b2_idx, lks);
                        }
                    }
                }
            }

            for (seg, core) in parsed.cn1_core {
                if let Some(&sidx) = single_name_to_idx.get(&seg) {
                    single_cn1_core[sidx as usize] = core;
                }
            }

            for (seg, alist) in parsed.utg_alleles {
                if let Some(&sidx) = single_name_to_idx.get(&seg) {
                    let dst = &mut single_alleles[sidx as usize];
                    for a in alist {
                        if let Some(&aidx) = single_name_to_idx.get(&a) {
                            dst.insert(aidx);
                        }
                    }
                }
            }
        }

        let mut multi_has_res_pref: Vec<bool> = vec![false; multi_owners.len()];
        for bidx in 0..multi_owners.len() {
            let owners = &multi_owners[bidx];
            if owners.len() < 2 {
                continue;
            }
            let res_indices: Vec<usize> = owners
                .iter()
                .enumerate()
                .filter_map(|(i, o)| {
                    if o.is_residual && o.prior_mult <= 1.0 + 1e-6 {
                        Some(i)
                    } else {
                        None
                    }
                })
                .collect();
            if res_indices.is_empty() {
                continue;
            }
            let mut has_pref = false;
            for lks in partner_likes[bidx].values() {
                if lks.len() != owners.len() {
                    continue;
                }
                for &ri in &res_indices {
                    let other_max = lks
                        .iter()
                        .enumerate()
                        .filter(|&(j, _)| j != ri)
                        .map(|(_, &v)| v)
                        .fold(f64::NEG_INFINITY, f64::max);
                    if lks[ri] > other_max + 1e-6 {
                        has_pref = true;
                        break;
                    }
                }
                if has_pref {
                    break;
                }
            }
            multi_has_res_pref[bidx] = has_pref;
        }

        let block_rev_map = make_local_rev_map(&block_names)?;
        let strand_dict = vec!["+".to_string(), "-".to_string(), ".".to_string()];
        let strand_rev_map = make_local_rev_map(&strand_dict)?;

        Ok(Self {
            block_rev_map,
            strand_rev_map,
            singles,
            single_name_to_idx,
            multi_owners,
            multi_name_to_idx,
            partner_likes,
            multi_has_res_pref,
            joint_likes,
            single_cn1_core,
            single_alleles,
        })
    }

    #[inline]
    fn has_multi(&self) -> bool {
        !self.multi_owners.is_empty()
    }

    #[inline]
    fn det_u01_pair(rid: &str, p1: u64, p2: u64, row_i: usize) -> f64 {
        let mut h = XxHash64::with_seed(0x517c_c1b7_2722_0a95);
        h.write(rid.as_bytes());
        h.write_u64(p1);
        h.write_u64(p2);
        h.write_u64(row_i as u64);
        (h.finish() as f64) / ((u64::MAX as f64) + 1.0)
    }

    #[inline]
    fn det_u01_concat_u64(rid: u64, b_idx: u32) -> f64 {
        let mut h = XxHash64::with_seed(0x517c_c1b7_2722_0a95);
        h.write_u64(rid);
        h.write_u32(b_idx);
        (h.finish() as f64) / ((u64::MAX as f64) + 1.0)
    }

    #[inline]
    fn det_u01_concat_str(rid: &str, b_idx: u32) -> f64 {
        let mut h = XxHash64::with_seed(0x517c_c1b7_2722_0a95);
        h.write(rid.as_bytes());
        h.write_u32(b_idx);
        (h.finish() as f64) / ((u64::MAX as f64) + 1.0)
    }

    #[inline]
    fn sample_weighted(weights: &[f64], u: f64) -> usize {
        let tot: f64 = weights.iter().copied().filter(|w| *w > 0.0).sum();
        if tot <= 0.0 {
            return (u * (weights.len() as f64)).min((weights.len() - 1) as f64) as usize;
        }
        let target = u * tot;
        let mut acc = 0.0f64;
        for (idx, &w) in weights.iter().enumerate() {
            if w > 0.0 {
                acc += w;
                if target <= acc {
                    return idx;
                }
            }
        }
        weights.len() - 1
    }

    fn choose_self_owner(&self, b_idx: u32, u: f64) -> &BridgeOwner {
        let owners = &self.multi_owners[b_idx as usize];
        if owners.len() == 1 {
            return &owners[0];
        }
        let mut w_buf = [0.0f64; 32];
        if owners.len() <= 32 {
            for (i, o) in owners.iter().enumerate() {
                w_buf[i] = o.prior_mult;
            }
            let idx = Self::sample_weighted(&w_buf[..owners.len()], u);
            &owners[idx]
        } else {
            let weights: Vec<f64> = owners.iter().map(|o| o.prior_mult).collect();
            let idx = Self::sample_weighted(&weights, u);
            &owners[idx]
        }
    }

    fn choose_partner_owner(&self, b_idx: u32, w_sidx: u32, u: f64) -> (&BridgeOwner, bool) {
        let owners = &self.multi_owners[b_idx as usize];
        if owners.len() == 1 {
            return (&owners[0], false);
        }
        let lks = self.partner_likes[b_idx as usize].get(&w_sidx);
        let Some(lk_vec) = lks else {
            return (self.choose_self_owner(b_idx, u), false);
        };
        let n = owners.len();
        if n <= 32 {
            let mut weights = [0.0f64; 32];
            for ((o, &lk), dst) in owners.iter().zip(lk_vec.iter()).zip(weights.iter_mut()) {
                *dst = o.prior_mult * lk;
            }
            let idx = Self::sample_weighted(&weights[..n], u);
            (&owners[idx], lk_vec[idx] < 0.5)
        } else {
            let mut weights = Vec::with_capacity(n);
            for (o, &lk) in owners.iter().zip(lk_vec.iter()) {
                weights.push(o.prior_mult * lk);
            }
            let idx = Self::sample_weighted(&weights, u);
            (&owners[idx], lk_vec[idx] < 0.5)
        }
    }

    fn choose_joint_owners(&self, b1_idx: u32, b2_idx: u32, u: f64) -> (&BridgeOwner, &BridgeOwner, bool) {
        let o1s = &self.multi_owners[b1_idx as usize];
        let o2s = &self.multi_owners[b2_idx as usize];
        let n2 = o2s.len();
        let j_lks = self.joint_likes[b1_idx as usize].get(&b2_idx);
        let Some(lk_vec) = j_lks else {
            let weights: Vec<f64> = o1s
                .iter()
                .flat_map(|o1| o2s.iter().map(move |o2| o1.prior_mult * o2.prior_mult))
                .collect();
            let chosen = Self::sample_weighted(&weights, u);
            return (&o1s[chosen / n2], &o2s[chosen % n2], false);
        };
        let mut weights = Vec::with_capacity(o1s.len() * n2);
        let mut idx = 0usize;
        for o1 in o1s {
            for o2 in o2s {
                let lk = lk_vec[idx];
                idx += 1;
                weights.push(o1.prior_mult * o2.prior_mult * lk);
            }
        }
        let chosen = Self::sample_weighted(&weights, u);
        (&o1s[chosen / n2], &o2s[chosen % n2], lk_vec[chosen] < 0.5)
    }

    fn choose_concat_owner(
        &self,
        b_idx: u32,
        siblings: &[u32],
        u: f64,
        had_other: bool,
    ) -> (&BridgeOwner, bool) {
        let owners = &self.multi_owners[b_idx as usize];
        if owners.len() == 1 {
            return (&owners[0], true);
        }
        if siblings.is_empty() {
            if had_other {
                return (self.choose_self_owner(b_idx, u), false);
            }
            return (self.choose_self_owner(b_idx, u), true);
        }
        let n = owners.len();
        let pmap = &self.partner_likes[b_idx as usize];
        let mut log_scores = [0.0f64; 32];
        let mut dyn_scores: Vec<f64> = Vec::new();
        let scores: &mut [f64] = if n <= 32 {
            &mut log_scores[..n]
        } else {
            dyn_scores.resize(n, 0.0);
            &mut dyn_scores
        };
        for &w_sidx in siblings {
            if let Some(lk_vec) = pmap.get(&w_sidx) {
                for (sc, &lk) in scores.iter_mut().zip(lk_vec.iter()) {
                    *sc += lk.max(1e-3).ln();
                }
            }
        }
        let max_ls = scores.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let mut mn_like = f64::INFINITY;
        let mut mx_like = f64::NEG_INFINITY;
        for (i, sc) in scores.iter_mut().enumerate() {
            let rel = (*sc - max_ls).clamp(-50.0, 0.0).exp();
            if rel < mn_like { mn_like = rel; }
            if rel > mx_like { mx_like = rel; }
            *sc = owners[i].prior_mult * rel;
        }
        let is_conf = mx_like >= 2.0 * mn_like;
        let idx = Self::sample_weighted(scores, u);
        (&owners[idx], is_conf)
    }

    #[inline]
    fn in_cn1_core(&self, single_idx: u32, start: u64, end: u64) -> bool {
        let (cs, ce) = self.single_cn1_core[single_idx as usize];
        if ce <= cs {
            return false;
        }
        let mid = start + (end.saturating_sub(start)) / 2;
        mid >= cs && mid <= ce
    }

    fn strip_allelic_siblings(&self, siblings: &[u32]) -> (Vec<u32>, bool) {
        if siblings.len() <= 1 {
            return (siblings.to_vec(), false);
        }
        let mut conflicting = vec![false; siblings.len()];
        let mut had_conflict = false;
        for i in 0..siblings.len() {
            let u = siblings[i];
            let al = &self.single_alleles[u as usize];
            if al.is_empty() {
                continue;
            }
            for j in (i + 1)..siblings.len() {
                let v = siblings[j];
                if al.contains(&v) {
                    conflicting[i] = true;
                    conflicting[j] = true;
                    had_conflict = true;
                }
            }
        }
        if !had_conflict {
            return (siblings.to_vec(), false);
        }
        let filtered = siblings
            .iter()
            .zip(conflicting.iter())
            .filter_map(|(&u, &c)| if !c { Some(u) } else { None })
            .collect();
        (filtered, true)
    }
}

fn make_local_rev_map(dict: &[String]) -> Result<Arc<RevMapping>> {
    let owned: Vec<&str> = dict.iter().map(|s| s.as_str()).collect();
    let ca = StringChunked::from_slice("".into(), &owned);
    let arr = ca.downcast_iter().next().unwrap().clone();
    Ok(Arc::new(RevMapping::build_local(arr)))
}

fn cat_series_from_u32(name: &str, vals: Vec<u32>, rev: &Arc<RevMapping>) -> Series {
    let ca = UInt32Chunked::from_vec(name.into(), vals);
    unsafe {
        CategoricalChunked::from_cats_and_rev_map_unchecked(
            ca,
            rev.clone(),
            false,
            CategoricalOrdering::Physical,
        )
    }
    .into_series()
}

#[derive(Clone, Copy)]
enum SegAction {
    Drop,
    Single(u32),
    Multi(u32),
}

enum ChromActionCol<'a> {
    CatSlice {
        slice: &'a [u32],
        lut: Vec<SegAction>,
    },
    Cat {
        phys: &'a UInt32Chunked,
        lut: Vec<SegAction>,
    },
    Str {
        ca: &'a StringChunked,
        ctx: &'a ContractContext,
    },
}

fn rev_map_entries<'a>(rev: &'a RevMapping) -> Vec<(u32, &'a str)> {
    match rev {
        RevMapping::Local(a, _) => (0..a.len())
            .filter_map(|i| a.get(i).map(|s| (i as u32, s)))
            .collect(),
        RevMapping::Global(map, a, _) => map
            .iter()
            .filter_map(|(&k, &v)| a.get(v as usize).map(|s| (k, s)))
            .collect(),
    }
}

impl<'a> ChromActionCol<'a> {
    fn from_column(col: &'a Column, ctx: &'a ContractContext) -> Result<Self> {
        match col.dtype() {
            DataType::Categorical(_, _) => {
                let ca = col.categorical()?;
                let entries = rev_map_entries(ca.get_rev_map());
                let max_code = entries.iter().map(|&(c, _)| c as usize).max().unwrap_or(0);
                let mut lut = vec![SegAction::Drop; max_code + 1];
                for (code, s) in entries {
                    if let Some(&sidx) = ctx.single_name_to_idx.get(s) {
                        lut[code as usize] = SegAction::Single(sidx);
                    } else if let Some(&midx) = ctx.multi_name_to_idx.get(s) {
                        lut[code as usize] = SegAction::Multi(midx);
                    }
                }
                let phys = ca.physical();
                if phys.null_count() == 0 {
                    if let Ok(slice) = phys.cont_slice() {
                        return Ok(Self::CatSlice { slice, lut });
                    }
                }
                Ok(Self::Cat { phys, lut })
            }
            _ => Ok(Self::Str {
                ca: col.str()?,
                ctx,
            }),
        }
    }

    #[inline]
    fn get_action(&self, i: usize) -> SegAction {
        match self {
            Self::CatSlice { slice, lut } => lut.get(slice[i] as usize).copied().unwrap_or(SegAction::Drop),
            Self::Cat { phys, lut } => phys
                .get(i)
                .and_then(|c| lut.get(c as usize).copied())
                .unwrap_or(SegAction::Drop),
            Self::Str { ca, ctx } => match ca.get(i) {
                Some(s) => {
                    if let Some(&sidx) = ctx.single_name_to_idx.get(s) {
                        SegAction::Single(sidx)
                    } else if let Some(&midx) = ctx.multi_name_to_idx.get(s) {
                        SegAction::Multi(midx)
                    } else {
                        SegAction::Drop
                    }
                }
                None => SegAction::Drop,
            },
        }
    }
}

enum StrandCol<'a> {
    CatSlice {
        slice: &'a [u32],
        lut: Vec<u32>,
    },
    Cat {
        phys: &'a UInt32Chunked,
        lut: Vec<u32>,
    },
    Str(&'a StringChunked),
}

impl<'a> StrandCol<'a> {
    fn from_column(col: &'a Column) -> Result<Self> {
        match col.dtype() {
            DataType::Categorical(_, _) => {
                let ca = col.categorical()?;
                let entries = rev_map_entries(ca.get_rev_map());
                let max_code = entries.iter().map(|&(c, _)| c as usize).max().unwrap_or(0);
                let mut lut = vec![0u32; max_code + 1];
                for (code, s) in entries {
                    lut[code as usize] = match s {
                        "+" => 0,
                        "-" => 1,
                        _ => 2,
                    };
                }
                let phys = ca.physical();
                if phys.null_count() == 0 {
                    if let Ok(slice) = phys.cont_slice() {
                        return Ok(Self::CatSlice { slice, lut });
                    }
                }
                Ok(Self::Cat { phys, lut })
            }
            _ => Ok(Self::Str(col.str()?)),
        }
    }

    #[inline]
    fn get_code(&self, i: usize) -> u32 {
        match self {
            Self::CatSlice { slice, lut } => lut.get(slice[i] as usize).copied().unwrap_or(0),
            Self::Cat { phys, lut } => phys
                .get(i)
                .and_then(|c| lut.get(c as usize).copied())
                .unwrap_or(0),
            Self::Str(ca) => match ca.get(i) {
                Some("-") => 1,
                Some("+") | None => 0,
                _ => 2,
            },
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
    fn get_or(&self, i: usize, default: u8) -> u8 {
        match self {
            Self::Slice(sl) => sl[i],
            Self::Ca(ca) => ca.get(i).unwrap_or(default),
        }
    }
}

#[inline]
fn is_ridx_slice_grouped(ridx: &[u64]) -> bool {
    let mut seen = HashSet::with_capacity(ridx.len() / 3 + 16);
    let mut prev = u64::MAX;
    for (idx, &rv) in ridx.iter().enumerate() {
        if idx == 0 || rv != prev {
            if !seen.insert(rv) {
                return false;
            }
            prev = rv;
        }
    }
    true
}

fn gather_u64_col(col: &Column, indices: &[u32], nrows: usize) -> Result<Column> {
    if indices.len() == nrows && col.null_count() == 0 {
        return Ok(col.clone());
    }
    let ca = col.u64()?;
    let mut out = Vec::<u64>::with_capacity(indices.len());
    if ca.null_count() == 0 {
        if let Ok(sl) = ca.cont_slice() {
            for &idx in indices {
                out.push(sl[idx as usize]);
            }
            return Ok(Series::new(col.name().clone(), out).into_column());
        }
    }
    for &idx in indices {
        out.push(ca.get(idx as usize).unwrap_or(0));
    }
    Ok(Series::new(col.name().clone(), out).into_column())
}

fn gather_u32_col(col: &Column, indices: &[u32], nrows: usize) -> Result<Column> {
    if indices.len() == nrows && col.null_count() == 0 {
        return Ok(col.clone());
    }
    let ca = col.u32()?;
    let mut out = Vec::<u32>::with_capacity(indices.len());
    if ca.null_count() == 0 {
        if let Ok(sl) = ca.cont_slice() {
            for &idx in indices {
                out.push(sl[idx as usize]);
            }
            return Ok(Series::new(col.name().clone(), out).into_column());
        }
    }
    for &idx in indices {
        out.push(ca.get(idx as usize).unwrap_or(0));
    }
    Ok(Series::new(col.name().clone(), out).into_column())
}

fn gather_f32_col(col: &Column, indices: &[u32], nrows: usize) -> Result<Column> {
    if indices.len() == nrows && col.null_count() == 0 {
        return Ok(col.clone());
    }
    let ca = col.f32()?;
    let mut out = Vec::<f32>::with_capacity(indices.len());
    if ca.null_count() == 0 {
        if let Ok(sl) = ca.cont_slice() {
            for &idx in indices {
                out.push(sl[idx as usize]);
            }
            return Ok(Series::new(col.name().clone(), out).into_column());
        }
    }
    for &idx in indices {
        out.push(ca.get(idx as usize).unwrap_or(100.0));
    }
    Ok(Series::new(col.name().clone(), out).into_column())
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

fn write_pqs_metadata(
    input: &Path,
    output: &Path,
    format: &str,
    block_sizes: &Path,
    q0_total: u64,
    q1_total: u64,
) -> Result<()> {
    fs::copy(block_sizes, output.join("_contigsizes"))?;
    let src_meta = input.join("_metadata");
    if src_meta.is_file() {
        fs::copy(&src_meta, output.join("_metadata"))?;
    } else if format == "pairs" {
        let meta = "{'format-version': '0.1.0', 'is_pqs': True, 'format': 'pairs', 'is_with_mapq': True, 'columns': ['read_idx', 'chrom1', 'pos1', 'chrom2', 'pos2', 'strand1', 'strand2', 'mapq'], 'dtypes': {'read_idx': 'U', 'chrom1': 'U', 'pos1': 'uint32', 'chrom2': 'U', 'pos2': 'uint32', 'strand1': 'U', 'strand2': 'U', 'mapq': 'uint8'}, 'schema': {'read_idx': String, 'chrom1': Categorical, 'pos1': UInt32, 'chrom2': Categorical, 'pos2': UInt32, 'strand1': Categorical, 'strand2': Categorical, 'mapq': UInt8}}\n";
        fs::write(output.join("_metadata"), meta)?;
    } else {
        let meta = "{'format-version': '0.2.0', 'is_pqs': True, 'format': 'concat', 'is_with_mapq': True, 'columns': ['read_idx', 'chrom', 'start', 'end', 'mapping_quality'], 'dtypes': {'read_idx': 'U', 'chrom': 'U', 'start': 'uint32', 'end': 'uint32', 'mapping_quality': 'uint8'}, 'schema': {'read_idx': String, 'chrom': Categorical, 'start': UInt32, 'end': UInt32, 'mapping_quality': UInt8}}\n";
        fs::write(output.join("_metadata"), meta)?;
    }
    let mut counts = BufWriter::new(File::create(output.join("_metadata_counts"))?);
    writeln!(counts, "q0_records {}", q0_total)?;
    writeln!(counts, "q1_records {}", q1_total)?;
    counts.flush()?;
    Ok(())
}

fn write_parquet_fast(path: &Path, df: &mut DataFrame) -> Result<()> {
    let f = File::create(path)?;
    let mut bw = BufWriter::with_capacity(4 * 1024 * 1024, f);
    let zstd_lvl = ZstdLevel::try_new(1).ok();
    ParquetWriter::new(&mut bw)
        .with_compression(ParquetCompression::Zstd(zstd_lvl))
        .with_statistics(StatisticsOptions::empty())
        .set_parallel(false)
        .finish(df)?;
    bw.flush()?;
    Ok(())
}

fn contract_pairs_shard(
    shard: &Path,
    idx: usize,
    ctx: &ContractContext,
    output: &Path,
    q1_only: bool,
) -> Result<(u64, u64, u64, u64)> {
    // Read whole shard sequentially and close the OS FD immediately so fast multi-thousand-shard
    // runs never hit EMFILE under default ulimit -n=1024 from Polars async mmap unmap queues.
    let bytes = fs::read(shard).with_context(|| format!("cannot open {}", shard.display()))?;
    let mut reader = ParquetReader::new(std::io::Cursor::new(bytes));
    let schema = reader.schema()?.clone();
    let has_read_idx = schema.contains("read_idx");
    let has_mapq = schema.contains("mapq");

    let mut cols = vec![
        "chrom1".to_string(),
        "pos1".to_string(),
        "chrom2".to_string(),
        "pos2".to_string(),
        "strand1".to_string(),
        "strand2".to_string(),
    ];
    if has_read_idx {
        cols.push("read_idx".to_string());
    }
    if has_mapq {
        cols.push("mapq".to_string());
    }
    let df = reader
        .with_columns(Some(cols))
        .read_parallel(ParallelStrategy::None)
        .set_rechunk(true)
        .finish()?;
    let nrows = df.height();

    let mut o_src_idx = if has_read_idx {
        Vec::<u32>::with_capacity(nrows)
    } else {
        Vec::new()
    };
    let mut o_ridx_fallback = if has_read_idx {
        Vec::new()
    } else {
        Vec::<String>::with_capacity(nrows)
    };
    let mut o_c1 = Vec::<u32>::with_capacity(nrows);
    let mut o_p1 = Vec::<u32>::with_capacity(nrows);
    let mut o_c2 = Vec::<u32>::with_capacity(nrows);
    let mut o_p2 = Vec::<u32>::with_capacity(nrows);
    let mut o_s1 = Vec::<u32>::with_capacity(nrows);
    let mut o_s2 = Vec::<u32>::with_capacity(nrows);
    let mut o_mq = Vec::<u8>::with_capacity(nrows);
    let mut q1_idx = Vec::<u32>::with_capacity(nrows);
    let mut deconv_q0 = 0u64;
    let mut deconv_q1 = 0u64;

    if nrows > 0 {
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
        let mq_cast = if has_mapq && !matches!(df.column("mapq")?.dtype(), DataType::UInt8) {
            Some(df.column("mapq")?.cast(&DataType::UInt8)?)
        } else {
            None
        };
        let ridx_cast = if has_read_idx && !matches!(df.column("read_idx")?.dtype(), DataType::String) {
            Some(df.column("read_idx")?.cast(&DataType::String)?)
        } else {
            None
        };

        let c1 = ChromActionCol::from_column(df.column("chrom1")?, ctx)?;
        let p1 = PosSlice::from_column(p1_cast.as_ref().unwrap_or(p1_raw))?;
        let c2 = ChromActionCol::from_column(df.column("chrom2")?, ctx)?;
        let p2 = PosSlice::from_column(p2_cast.as_ref().unwrap_or(p2_raw))?;
        let s1 = StrandCol::from_column(df.column("strand1")?)?;
        let s2 = StrandCol::from_column(df.column("strand2")?)?;
        let ridx = if has_read_idx {
            Some(ridx_cast.as_ref().unwrap_or_else(|| df.column("read_idx").unwrap()).str()?)
        } else {
            None
        };
        let mq = if has_mapq {
            Some(U8Slice::from_column(mq_cast.as_ref().unwrap_or_else(|| df.column("mapq").unwrap()))?)
        } else {
            None
        };

        for i in 0..nrows {
            let a1 = c1.get_action(i);
            let a2 = c2.get_action(i);
            match (a1, a2) {
                (SegAction::Single(i1), SegAction::Single(i2)) => {
                    let (Some(pos1), Some(pos2)) = (p1.get(i), p2.get(i)) else {
                        continue;
                    };
                    let m1 = &ctx.singles[i1 as usize];
                    let m2 = &ctx.singles[i2 as usize];
                    let (Some(np1), Some(np2)) = (m1.map_pos(pos1), m2.map_pos(pos2)) else {
                        continue;
                    };
                    let mapq_v = mq.as_ref().map(|m| m.get_or(i, 60)).unwrap_or(60);
                    if q1_only && mapq_v < 1 {
                        continue;
                    }
                    let out_row = o_c1.len() as u32;
                    if mapq_v >= 1 {
                        q1_idx.push(out_row);
                    }
                    if has_read_idx {
                        o_src_idx.push(i as u32);
                    } else {
                        o_ridx_fallback.push(format!("r{}_{}", idx, i));
                    }
                    o_c1.push(m1.block_uid);
                    o_p1.push(np1.min(u32::MAX as u64) as u32);
                    o_c2.push(m2.block_uid);
                    o_p2.push(np2.min(u32::MAX as u64) as u32);
                    o_s1.push(m1.map_strand_code(s1.get_code(i)));
                    o_s2.push(m2.map_strand_code(s2.get_code(i)));
                    o_mq.push(mapq_v);
                }
                (SegAction::Drop, _) | (_, SegAction::Drop) => continue,
                (a1, a2) => {
                    let (Some(pos1), Some(pos2)) = (p1.get(i), p2.get(i)) else {
                        continue;
                    };
                    let mapq_v = mq.as_ref().map(|m| m.get_or(i, 60)).unwrap_or(60);
                    if q1_only && mapq_v < 1 {
                        continue;
                    }
                    let u = if let Some(s) = ridx.and_then(|r| r.get(i)) {
                        ContractContext::det_u01_pair(s, pos1, pos2, i)
                    } else {
                        let tmp = format!("br{}_{}", idx, i);
                        ContractContext::det_u01_pair(&tmp, pos1, pos2, i)
                    };

                    let (b1_uid, np1, st1, b2_uid, np2, st2, is_conflict) = match (a1, a2) {
                        (SegAction::Multi(b1), SegAction::Multi(b2)) => {
                            if b1 == b2 {
                                let m = ctx.choose_self_owner(b1, u);
                                let (Some(p1m), Some(p2m)) = (m.map_pos(pos1), m.map_pos(pos2))
                                else {
                                    continue;
                                };
                                (
                                    m.block_uid,
                                    p1m,
                                    m.map_strand_code(s1.get_code(i)),
                                    m.block_uid,
                                    p2m,
                                    m.map_strand_code(s2.get_code(i)),
                                    false,
                                )
                            } else {
                                let (m1, m2, conf) = ctx.choose_joint_owners(b1, b2, u);
                                let (Some(p1m), Some(p2m)) = (m1.map_pos(pos1), m2.map_pos(pos2))
                                else {
                                    continue;
                                };
                                (
                                    m1.block_uid,
                                    p1m,
                                    m1.map_strand_code(s1.get_code(i)),
                                    m2.block_uid,
                                    p2m,
                                    m2.map_strand_code(s2.get_code(i)),
                                    conf,
                                )
                            }
                        }
                        (SegAction::Multi(b1), SegAction::Single(i2)) => {
                            let m2 = &ctx.singles[i2 as usize];
                            let (m1, conf) = ctx.choose_partner_owner(b1, i2, u);
                            let (Some(p1m), Some(p2m)) = (m1.map_pos(pos1), m2.map_pos(pos2))
                            else {
                                continue;
                            };
                            (
                                m1.block_uid,
                                p1m,
                                m1.map_strand_code(s1.get_code(i)),
                                m2.block_uid,
                                p2m,
                                m2.map_strand_code(s2.get_code(i)),
                                conf,
                            )
                        }
                        (SegAction::Single(i1), SegAction::Multi(b2)) => {
                            let m1 = &ctx.singles[i1 as usize];
                            let (m2, conf) = ctx.choose_partner_owner(b2, i1, u);
                            let (Some(p1m), Some(p2m)) = (m1.map_pos(pos1), m2.map_pos(pos2))
                            else {
                                continue;
                            };
                            (
                                m1.block_uid,
                                p1m,
                                m1.map_strand_code(s1.get_code(i)),
                                m2.block_uid,
                                p2m,
                                m2.map_strand_code(s2.get_code(i)),
                                conf,
                            )
                        }
                        _ => continue,
                    };

                    let eff_mq = if is_conflict && b1_uid != b2_uid {
                        0u8
                    } else {
                        mapq_v
                    };
                    if q1_only && eff_mq < 1 {
                        continue;
                    }
                    deconv_q0 += 1;
                    let out_row = o_c1.len() as u32;
                    if eff_mq >= 1 {
                        deconv_q1 += 1;
                        q1_idx.push(out_row);
                    }
                    if has_read_idx {
                        o_src_idx.push(i as u32);
                    } else {
                        o_ridx_fallback.push(format!("br{}_{}", idx, i));
                    }
                    o_c1.push(b1_uid);
                    o_p1.push(np1.min(u32::MAX as u64) as u32);
                    o_c2.push(b2_uid);
                    o_p2.push(np2.min(u32::MAX as u64) as u32);
                    o_s1.push(st1);
                    o_s2.push(st2);
                    o_mq.push(eff_mq);
                }
            }
        }
    }

    let q0_n = o_c1.len() as u64;
    let q1_n = q1_idx.len() as u64;
    let ridx_col = if has_read_idx {
        let rc = df.column("read_idx")?;
        if o_src_idx.len() == nrows {
            if matches!(rc.dtype(), DataType::String) {
                rc.clone()
            } else {
                rc.cast(&DataType::String)?
            }
        } else {
            let src_ca = UInt32Chunked::from_vec("idx".into(), o_src_idx);
            let taken = rc.take(&src_ca)?;
            if matches!(taken.dtype(), DataType::String) {
                taken
            } else {
                taken.cast(&DataType::String)?
            }
        }
    } else {
        Series::new("read_idx".into(), o_ridx_fallback).into_column()
    };
    let mut out_q0 = DataFrame::new(vec![
        ridx_col,
        cat_series_from_u32("chrom1", o_c1, &ctx.block_rev_map).into_column(),
        Series::new("pos1".into(), o_p1).into_column(),
        cat_series_from_u32("chrom2", o_c2, &ctx.block_rev_map).into_column(),
        Series::new("pos2".into(), o_p2).into_column(),
        cat_series_from_u32("strand1", o_s1, &ctx.strand_rev_map).into_column(),
        cat_series_from_u32("strand2", o_s2, &ctx.strand_rev_map).into_column(),
        Series::new("mapq".into(), o_mq).into_column(),
    ])?;

    if q1_only {
        write_parquet_fast(&output.join("q1").join(format!("{idx}.parquet")), &mut out_q0)?;
        return Ok((0, q1_n, 0, deconv_q1));
    }

    write_parquet_fast(&output.join("q0").join(format!("{idx}.parquet")), &mut out_q0)?;

    let mut out_q1 = if q1_n == q0_n {
        out_q0
    } else {
        let idx_ca = UInt32Chunked::from_vec("idx".into(), q1_idx);
        out_q0.take(&idx_ca)?
    };
    write_parquet_fast(&output.join("q1").join(format!("{idx}.parquet")), &mut out_q1)?;
    Ok((q0_n, q1_n, deconv_q0, deconv_q1))
}

fn contract_concat_shard(
    shard: &Path,
    idx: usize,
    ctx: &ContractContext,
    output: &Path,
    q1_only: bool,
) -> Result<(u64, u64, u64, u64)> {
    let bytes = fs::read(shard).with_context(|| format!("cannot open {}", shard.display()))?;
    let mut reader = ParquetReader::new(std::io::Cursor::new(bytes));
    let schema = reader.schema()?.clone();
    let is_v02_full = schema.contains("read_length")
        && schema.contains("read_start")
        && schema.contains("read_end")
        && schema.contains("strand")
        && schema.contains("identity")
        && schema.contains("filter_reason");
    let mq_col = if schema.contains("mapping_quality") {
        Some("mapping_quality")
    } else if schema.contains("mapq") {
        Some("mapq")
    } else {
        None
    };

    let mut deconv_q0 = 0u64;
    let mut deconv_q1 = 0u64;

    if is_v02_full {
        let cols = vec![
            "read_idx".to_string(),
            "read_length".to_string(),
            "read_start".to_string(),
            "read_end".to_string(),
            "strand".to_string(),
            "chrom".to_string(),
            "start".to_string(),
            "end".to_string(),
            mq_col.unwrap_or("mapping_quality").to_string(),
            "identity".to_string(),
            "filter_reason".to_string(),
        ];
        let df = reader
            .with_columns(Some(cols))
            .read_parallel(ParallelStrategy::None)
            .set_rechunk(true)
            .finish()?;
        let nrows = df.height();
        let mut o_src_idx = Vec::<u32>::with_capacity(nrows);
        let mut o_str = Vec::<u32>::with_capacity(nrows);
        let mut o_c = Vec::<u32>::with_capacity(nrows);
        let mut o_s = Vec::<u32>::with_capacity(nrows);
        let mut o_e = Vec::<u32>::with_capacity(nrows);
        let mut o_mq = Vec::<u8>::with_capacity(nrows);
        let mut o_fr_idx = Vec::<u32>::with_capacity(nrows);
        let mut q1_idx = Vec::<u32>::with_capacity(nrows);

        // Safely normalize filter_reason into a compact Local RevMapping (handles Global & Local inputs)
        let fr_col = df.column("filter_reason")?;
        let (fr_rev_map, fr_is_cat, fr_phys_sl_opt, fr_phys_opt, fr_str_opt, fr_code_lut, fr_pass_lut) =
            match fr_col.dtype() {
                DataType::Categorical(_, _) => {
                    let ca = fr_col.categorical()?;
                    let entries = rev_map_entries(ca.get_rev_map());
                    let max_code = entries.iter().map(|&(c, _)| c as usize).max().unwrap_or(0);
                    let mut local_dict: Vec<String> = Vec::new();
                    let mut local_map: HashMap<String, u32> = HashMap::new();
                    let mut code_lut = vec![0u32; max_code + 1];
                    let mut pass_lut = vec![true; max_code + 1];
                    for (code, s) in entries {
                        let lid = if let Some(&id) = local_map.get(s) {
                            id
                        } else {
                            let id = local_dict.len() as u32;
                            local_dict.push(s.to_string());
                            local_map.insert(s.to_string(), id);
                            id
                        };
                        code_lut[code as usize] = lid;
                        pass_lut[code as usize] = s == "pass" || s.is_empty() || s == ".";
                    }
                    if local_dict.is_empty() {
                        local_dict.push("pass".to_string());
                    }
                    let rev = make_local_rev_map(&local_dict)?;
                    let phys = ca.physical();
                    let sl = if phys.null_count() == 0 {
                        phys.cont_slice().ok()
                    } else {
                        None
                    };
                    (rev, true, sl, Some(phys), None, code_lut, pass_lut)
                }
                _ => {
                    let rev = make_local_rev_map(&["pass".to_string(), "fail".to_string()])?;
                    (rev, false, None, None, Some(fr_col.str()?), vec![0u32, 1u32], vec![true, false])
                }
            };

        let r_raw = df.column("read_idx")?;
        let r_cast = if !matches!(r_raw.dtype(), DataType::UInt64) {
            Some(r_raw.cast(&DataType::UInt64)?)
        } else {
            None
        };
        let rlen_raw = df.column("read_length")?;
        let rlen_cast = if !matches!(rlen_raw.dtype(), DataType::UInt32) {
            Some(rlen_raw.cast(&DataType::UInt32)?)
        } else {
            None
        };
        let rst_raw = df.column("read_start")?;
        let rst_cast = if !matches!(rst_raw.dtype(), DataType::UInt32) {
            Some(rst_raw.cast(&DataType::UInt32)?)
        } else {
            None
        };
        let ren_raw = df.column("read_end")?;
        let ren_cast = if !matches!(ren_raw.dtype(), DataType::UInt32) {
            Some(ren_raw.cast(&DataType::UInt32)?)
        } else {
            None
        };
        let id_raw = df.column("identity")?;
        let id_cast = if !matches!(id_raw.dtype(), DataType::Float32) {
            Some(id_raw.cast(&DataType::Float32)?)
        } else {
            None
        };

        let ridx_col_ref = r_cast.as_ref().unwrap_or(r_raw);
        let rlen_col_ref = rlen_cast.as_ref().unwrap_or(rlen_raw);
        let rst_col_ref = rst_cast.as_ref().unwrap_or(rst_raw);
        let ren_col_ref = ren_cast.as_ref().unwrap_or(ren_raw);
        let id_col_ref = id_cast.as_ref().unwrap_or(id_raw);

        if nrows > 0 {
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
            let mq_name = mq_col.unwrap_or("mapping_quality");
            let mq_raw = df.column(mq_name)?;
            let mq_cast = if !matches!(mq_raw.dtype(), DataType::UInt8) {
                Some(mq_raw.cast(&DataType::UInt8)?)
            } else {
                None
            };

            let ridx = ridx_col_ref.u64()?;
            let ridx_sl = if ridx.null_count() == 0 {
                ridx.cont_slice().ok()
            } else {
                None
            };
            let strand = StrandCol::from_column(df.column("strand")?)?;
            let chrom = ChromActionCol::from_column(df.column("chrom")?, ctx)?;
            let start = PosSlice::from_column(st_cast.as_ref().unwrap_or(st_raw))?;
            let end = PosSlice::from_column(en_cast.as_ref().unwrap_or(en_raw))?;
            let mq = U8Slice::from_column(mq_cast.as_ref().unwrap_or(mq_raw))?;

            #[inline]
            fn get_fr_code(
                i: usize,
                fr_is_cat: bool,
                fr_phys_sl_opt: Option<&[u32]>,
                fr_phys_opt: Option<&UInt32Chunked>,
                fr_str_opt: Option<&StringChunked>,
                fr_code_lut: &[u32],
            ) -> u32 {
                if fr_is_cat {
                    if let Some(sl) = fr_phys_sl_opt {
                        fr_code_lut.get(sl[i] as usize).copied().unwrap_or(0)
                    } else {
                        fr_phys_opt
                            .and_then(|p| p.get(i))
                            .and_then(|c| fr_code_lut.get(c as usize).copied())
                            .unwrap_or(0)
                    }
                } else {
                    let s = fr_str_opt.and_then(|ca| ca.get(i)).unwrap_or("pass");
                    if s == "pass" || s.is_empty() || s == "." { 0 } else { 1 }
                }
            }

            #[inline]
            fn get_fr_pass(
                i: usize,
                fr_is_cat: bool,
                fr_phys_sl_opt: Option<&[u32]>,
                fr_phys_opt: Option<&UInt32Chunked>,
                fr_str_opt: Option<&StringChunked>,
                fr_pass_lut: &[bool],
            ) -> bool {
                if fr_is_cat {
                    if let Some(sl) = fr_phys_sl_opt {
                        fr_pass_lut.get(sl[i] as usize).copied().unwrap_or(true)
                    } else {
                        fr_phys_opt
                            .and_then(|p| p.get(i))
                            .and_then(|c| fr_pass_lut.get(c as usize).copied())
                            .unwrap_or(true)
                    }
                } else {
                    let s = fr_str_opt.and_then(|ca| ca.get(i)).unwrap_or("pass");
                    s == "pass" || s.is_empty() || s == "."
                }
            }

            let is_grouped = ctx.has_multi() && ridx_sl.map(is_ridx_slice_grouped).unwrap_or(false);

            if !ctx.has_multi() {
                for i in 0..nrows {
                    if let SegAction::Single(s_idx) = chrom.get_action(i) {
                        let (Some(_rid), Some(st), Some(en)) =
                            (ridx_sl.map(|sl| sl[i]).or_else(|| ridx.get(i)), start.get(i), end.get(i))
                        else {
                            continue;
                        };
                        let m = &ctx.singles[s_idx as usize];
                        let Some((ns, ne)) = m.map_interval(st, en) else {
                            continue;
                        };
                        let mq_v = mq.get_or(i, 60);
                        if q1_only && mq_v < 1 {
                            continue;
                        }
                        let out_row = o_c.len() as u32;
                        if mq_v >= 1 {
                            q1_idx.push(out_row);
                        }
                        o_src_idx.push(i as u32);
                        o_str.push(m.map_strand_code(strand.get_code(i)));
                        o_c.push(m.block_uid);
                        o_s.push(ns.min(u32::MAX as u64) as u32);
                        o_e.push(ne.min(u32::MAX as u64) as u32);
                        o_mq.push(mq_v);
                        o_fr_idx.push(get_fr_code(
                            i,
                            fr_is_cat,
                            fr_phys_sl_opt,
                            fr_phys_opt,
                            fr_str_opt,
                            &fr_code_lut,
                        ));
                    }
                }
            } else if is_grouped {
                let r_sl = ridx_sl.unwrap();
                let mut raw_sibs: Vec<u32> = Vec::with_capacity(16);
                let mut local_owners: Vec<(u32, (&BridgeOwner, bool))> = Vec::with_capacity(8);
                let mut g_start = 0usize;
                while g_start < nrows {
                    let rid = r_sl[g_start];
                    let mut g_end = g_start + 1;
                    let mut has_any_multi = matches!(chrom.get_action(g_start), SegAction::Multi(_));
                    while g_end < nrows && r_sl[g_end] == rid {
                        if !has_any_multi && matches!(chrom.get_action(g_end), SegAction::Multi(_)) {
                            has_any_multi = true;
                        }
                        g_end += 1;
                    }

                    if !has_any_multi {
                        for i in g_start..g_end {
                            if let SegAction::Single(s_idx) = chrom.get_action(i) {
                                let (Some(st), Some(en)) = (start.get(i), end.get(i)) else {
                                    continue;
                                };
                                let m = &ctx.singles[s_idx as usize];
                                let Some((ns, ne)) = m.map_interval(st, en) else {
                                    continue;
                                };
                                let mq_v = mq.get_or(i, 60);
                                if q1_only && mq_v < 1 {
                                    continue;
                                }
                                let out_row = o_c.len() as u32;
                                if mq_v >= 1 {
                                    q1_idx.push(out_row);
                                }
                                o_src_idx.push(i as u32);
                                o_str.push(m.map_strand_code(strand.get_code(i)));
                                o_c.push(m.block_uid);
                                o_s.push(ns.min(u32::MAX as u64) as u32);
                                o_e.push(ne.min(u32::MAX as u64) as u32);
                                o_mq.push(mq_v);
                                o_fr_idx.push(get_fr_code(
                                    i,
                                    fr_is_cat,
                                    fr_phys_sl_opt,
                                    fr_phys_opt,
                                    fr_str_opt,
                                    &fr_code_lut,
                                ));
                            }
                        }
                    } else {
                        raw_sibs.clear();
                        local_owners.clear();
                        let mut had_other = false;
                        for i in g_start..g_end {
                            match chrom.get_action(i) {
                                SegAction::Multi(_) => continue,
                                SegAction::Drop => {
                                    had_other = true;
                                }
                                SegAction::Single(s_idx) => {
                                    had_other = true;
                                    if mq.get_or(i, 60) < 1 {
                                        continue;
                                    }
                                    if !get_fr_pass(
                                        i,
                                        fr_is_cat,
                                        fr_phys_sl_opt,
                                        fr_phys_opt,
                                        fr_str_opt,
                                        &fr_pass_lut,
                                    ) {
                                        continue;
                                    }
                                    let (Some(st), Some(en)) = (start.get(i), end.get(i)) else {
                                        continue;
                                    };
                                    if !ctx.in_cn1_core(s_idx, st, en) {
                                        continue;
                                    }
                                    if ctx.singles[s_idx as usize].map_interval(st, en).is_some()
                                        && !raw_sibs.contains(&s_idx)
                                    {
                                        raw_sibs.push(s_idx);
                                    }
                                }
                            }
                        }
                        let (clean_sibs, has_conf) = ctx.strip_allelic_siblings(&raw_sibs);

                        for i in g_start..g_end {
                            match chrom.get_action(i) {
                                SegAction::Drop => continue,
                                SegAction::Single(s_idx) => {
                                    let (Some(st), Some(en)) = (start.get(i), end.get(i)) else {
                                        continue;
                                    };
                                    let m = &ctx.singles[s_idx as usize];
                                    let Some((ns, ne)) = m.map_interval(st, en) else {
                                        continue;
                                    };
                                    let mq_v = mq.get_or(i, 60);
                                    if q1_only && mq_v < 1 {
                                        continue;
                                    }
                                    let out_row = o_c.len() as u32;
                                    if mq_v >= 1 {
                                        q1_idx.push(out_row);
                                    }
                                    o_src_idx.push(i as u32);
                                    o_str.push(m.map_strand_code(strand.get_code(i)));
                                    o_c.push(m.block_uid);
                                    o_s.push(ns.min(u32::MAX as u64) as u32);
                                    o_e.push(ne.min(u32::MAX as u64) as u32);
                                    o_mq.push(mq_v);
                                    o_fr_idx.push(get_fr_code(
                                        i,
                                        fr_is_cat,
                                        fr_phys_sl_opt,
                                        fr_phys_opt,
                                        fr_str_opt,
                                        &fr_code_lut,
                                    ));
                                }
                                SegAction::Multi(b_idx) => {
                                    let (Some(st), Some(en)) = (start.get(i), end.get(i)) else {
                                        continue;
                                    };
                                    let (m, is_conf) = if let Some(&(_, chosen)) =
                                        local_owners.iter().find(|&&(bi, _)| bi == b_idx)
                                    {
                                        chosen
                                    } else {
                                        let u = ContractContext::det_u01_concat_u64(rid, b_idx);
                                        let chosen =
                                            ctx.choose_concat_owner(b_idx, &clean_sibs, u, had_other);
                                        local_owners.push((b_idx, chosen));
                                        chosen
                                    };
                                    let Some((ns, ne)) = m.map_interval(st, en) else {
                                        continue;
                                    };
                                    let raw_mq = mq.get_or(i, 60);
                                    let allow_unconf_res = m.is_residual
                                        && (m.prior_mult > 1.0 + 1e-6
                                            || !ctx.multi_has_res_pref[b_idx as usize]);
                                    let keep_q1 = !has_conf && (is_conf || allow_unconf_res);
                                    let eff_mq = if keep_q1 { raw_mq } else { 0u8 };
                                    if q1_only && eff_mq < 1 {
                                        continue;
                                    }
                                    deconv_q0 += 1;
                                    let out_row = o_c.len() as u32;
                                    if eff_mq >= 1 {
                                        deconv_q1 += 1;
                                        q1_idx.push(out_row);
                                    }
                                    o_src_idx.push(i as u32);
                                    o_str.push(m.map_strand_code(strand.get_code(i)));
                                    o_c.push(m.block_uid);
                                    o_s.push(ns.min(u32::MAX as u64) as u32);
                                    o_e.push(ne.min(u32::MAX as u64) as u32);
                                    o_mq.push(eff_mq);
                                    o_fr_idx.push(get_fr_code(
                                        i,
                                        fr_is_cat,
                                        fr_phys_sl_opt,
                                        fr_phys_opt,
                                        fr_str_opt,
                                        &fr_code_lut,
                                    ));
                                }
                            }
                        }
                    }
                    g_start = g_end;
                }
            } else {
                // Non-grouped u64 fallback
                let mut rid_siblings: HashMap<u64, Vec<u32>> = HashMap::new();
                let mut rid_has_other: HashMap<u64, bool> = HashMap::new();
                let mut rid_conflict: HashMap<u64, bool> = HashMap::new();
                let mut owner_cache: HashMap<(u64, u32), (&BridgeOwner, bool)> = HashMap::new();

                let mut hit_rids: HashSet<u64> = HashSet::new();
                for i in 0..nrows {
                    if let SegAction::Multi(_) = chrom.get_action(i) {
                        if let Some(rid) = ridx.get(i) {
                            hit_rids.insert(rid);
                        }
                    }
                }
                if !hit_rids.is_empty() {
                    let mut raw_sibs: HashMap<u64, Vec<u32>> = HashMap::new();
                    for i in 0..nrows {
                        let Some(rid) = ridx.get(i) else { continue };
                        if !hit_rids.contains(&rid) {
                            continue;
                        }
                        match chrom.get_action(i) {
                            SegAction::Multi(_) => continue,
                            SegAction::Drop => {
                                rid_has_other.insert(rid, true);
                                continue;
                            }
                            SegAction::Single(s_idx) => {
                                rid_has_other.insert(rid, true);
                                if mq.get_or(i, 60) < 1 {
                                    continue;
                                }
                                if !get_fr_pass(
                                    i,
                                    fr_is_cat,
                                    fr_phys_sl_opt,
                                    fr_phys_opt,
                                    fr_str_opt,
                                    &fr_pass_lut,
                                ) {
                                    continue;
                                }
                                let (Some(st), Some(en)) = (start.get(i), end.get(i)) else {
                                    continue;
                                };
                                if !ctx.in_cn1_core(s_idx, st, en) {
                                    continue;
                                }
                                if ctx.singles[s_idx as usize].map_interval(st, en).is_some() {
                                    let entry = raw_sibs.entry(rid).or_default();
                                    if !entry.contains(&s_idx) {
                                        entry.push(s_idx);
                                    }
                                }
                            }
                        }
                    }
                    for (rid, sibs) in raw_sibs {
                        let (clean, had_c) = ctx.strip_allelic_siblings(&sibs);
                        if had_c {
                            rid_conflict.insert(rid, true);
                        }
                        rid_siblings.insert(rid, clean);
                    }
                }

                for i in 0..nrows {
                    match chrom.get_action(i) {
                        SegAction::Drop => continue,
                        SegAction::Single(s_idx) => {
                            let (Some(_rid), Some(st), Some(en)) =
                                (ridx.get(i), start.get(i), end.get(i))
                            else {
                                continue;
                            };
                            let m = &ctx.singles[s_idx as usize];
                            let Some((ns, ne)) = m.map_interval(st, en) else {
                                continue;
                            };
                            let mq_v = mq.get_or(i, 60);
                            if q1_only && mq_v < 1 {
                                continue;
                            }
                            let out_row = o_c.len() as u32;
                            if mq_v >= 1 {
                                q1_idx.push(out_row);
                            }
                            o_src_idx.push(i as u32);
                            o_str.push(m.map_strand_code(strand.get_code(i)));
                            o_c.push(m.block_uid);
                            o_s.push(ns.min(u32::MAX as u64) as u32);
                            o_e.push(ne.min(u32::MAX as u64) as u32);
                            o_mq.push(mq_v);
                            o_fr_idx.push(get_fr_code(
                                i,
                                fr_is_cat,
                                fr_phys_sl_opt,
                                fr_phys_opt,
                                fr_str_opt,
                                &fr_code_lut,
                            ));
                        }
                        SegAction::Multi(b_idx) => {
                            let (Some(rid), Some(st), Some(en)) =
                                (ridx.get(i), start.get(i), end.get(i))
                            else {
                                continue;
                            };
                            let key = (rid, b_idx);
                            let (m, is_conf) = if let Some(&cached) = owner_cache.get(&key) {
                                cached
                            } else {
                                let sibs = rid_siblings.get(&rid).map(Vec::as_slice).unwrap_or(&[]);
                                let had_other = rid_has_other.get(&rid).copied().unwrap_or(false);
                                let u = ContractContext::det_u01_concat_u64(rid, b_idx);
                                let chosen = ctx.choose_concat_owner(b_idx, sibs, u, had_other);
                                owner_cache.insert(key, chosen);
                                chosen
                            };
                            let Some((ns, ne)) = m.map_interval(st, en) else {
                                continue;
                            };
                            let raw_mq = mq.get_or(i, 60);
                            let has_conf = rid_conflict.get(&rid).copied().unwrap_or(false);
                            let allow_unconf_res = m.is_residual
                                && (m.prior_mult > 1.0 + 1e-6
                                    || !ctx.multi_has_res_pref[b_idx as usize]);
                            let keep_q1 = !has_conf && (is_conf || allow_unconf_res);
                            let eff_mq = if keep_q1 { raw_mq } else { 0u8 };
                            if q1_only && eff_mq < 1 {
                                continue;
                            }
                            deconv_q0 += 1;
                            let out_row = o_c.len() as u32;
                            if eff_mq >= 1 {
                                deconv_q1 += 1;
                                q1_idx.push(out_row);
                            }
                            o_src_idx.push(i as u32);
                            o_str.push(m.map_strand_code(strand.get_code(i)));
                            o_c.push(m.block_uid);
                            o_s.push(ns.min(u32::MAX as u64) as u32);
                            o_e.push(ne.min(u32::MAX as u64) as u32);
                            o_mq.push(eff_mq);
                            o_fr_idx.push(get_fr_code(
                                i,
                                fr_is_cat,
                                fr_phys_sl_opt,
                                fr_phys_opt,
                                fr_str_opt,
                                &fr_code_lut,
                            ));
                        }
                    }
                }
            }
        }

        let q0_n = o_c.len() as u64;
        let q1_n = q1_idx.len() as u64;
        let mut out_q0 = DataFrame::new(vec![
            gather_u64_col(ridx_col_ref, &o_src_idx, nrows)?,
            gather_u32_col(rlen_col_ref, &o_src_idx, nrows)?,
            gather_u32_col(rst_col_ref, &o_src_idx, nrows)?,
            gather_u32_col(ren_col_ref, &o_src_idx, nrows)?,
            cat_series_from_u32("strand", o_str, &ctx.strand_rev_map).into_column(),
            cat_series_from_u32("chrom", o_c, &ctx.block_rev_map).into_column(),
            Series::new("start".into(), o_s).into_column(),
            Series::new("end".into(), o_e).into_column(),
            Series::new("mapping_quality".into(), o_mq).into_column(),
            gather_f32_col(id_col_ref, &o_src_idx, nrows)?,
            cat_series_from_u32("filter_reason", o_fr_idx, &fr_rev_map).into_column(),
        ])?;

        if q1_only {
            write_parquet_fast(&output.join("q1").join(format!("{idx}.parquet")), &mut out_q0)?;
            return Ok((0, q1_n, 0, deconv_q1));
        }
        write_parquet_fast(&output.join("q0").join(format!("{idx}.parquet")), &mut out_q0)?;
        let mut out_q1 = if q1_n == q0_n {
            out_q0
        } else {
            let idx_ca = UInt32Chunked::from_vec("idx".into(), q1_idx);
            out_q0.take(&idx_ca)?
        };
        write_parquet_fast(&output.join("q1").join(format!("{idx}.parquet")), &mut out_q1)?;
        return Ok((q0_n, q1_n, deconv_q0, deconv_q1));
    }

    // Legacy 5-column concat schema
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
    let mut o_src_idx = Vec::<u32>::with_capacity(nrows);
    let mut o_c = Vec::<u32>::with_capacity(nrows);
    let mut o_s = Vec::<u32>::with_capacity(nrows);
    let mut o_e = Vec::<u32>::with_capacity(nrows);
    let mut o_mq = Vec::<u8>::with_capacity(nrows);
    let mut q1_idx = Vec::<u32>::with_capacity(nrows);

    if nrows > 0 {
        let r_raw = df.column("read_idx")?;
        let r_cast = if !matches!(r_raw.dtype(), DataType::String) {
            Some(r_raw.cast(&DataType::String)?)
        } else {
            None
        };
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

        let ridx = r_cast.as_ref().unwrap_or(r_raw).str()?;
        let chrom = ChromActionCol::from_column(df.column("chrom")?, ctx)?;
        let start = PosSlice::from_column(st_cast.as_ref().unwrap_or(st_raw))?;
        let end = PosSlice::from_column(en_cast.as_ref().unwrap_or(en_raw))?;
        let mq = if let Some(m) = mq_col {
            Some(U8Slice::from_column(mq_cast.as_ref().unwrap_or_else(|| df.column(m).unwrap()))?)
        } else {
            None
        };

        let mut rid_siblings: HashMap<String, Vec<u32>> = HashMap::new();
        let mut rid_has_other: HashMap<String, bool> = HashMap::new();
        let mut rid_conflict: HashMap<String, bool> = HashMap::new();
        let mut owner_cache: HashMap<(String, u32), (&BridgeOwner, bool)> = HashMap::new();

        if ctx.has_multi() {
            let mut hit_rids: HashSet<String> = HashSet::new();
            for i in 0..nrows {
                if let SegAction::Multi(_) = chrom.get_action(i) {
                    if let Some(rid) = ridx.get(i) {
                        hit_rids.insert(rid.to_string());
                    }
                }
            }
            if !hit_rids.is_empty() {
                let mut raw_sibs: HashMap<String, Vec<u32>> = HashMap::new();
                for i in 0..nrows {
                    let Some(rid) = ridx.get(i) else { continue };
                    if !hit_rids.contains(rid) {
                        continue;
                    }
                    match chrom.get_action(i) {
                        SegAction::Multi(_) => continue,
                        SegAction::Drop => {
                            rid_has_other.insert(rid.to_string(), true);
                            continue;
                        }
                        SegAction::Single(s_idx) => {
                            rid_has_other.insert(rid.to_string(), true);
                            let mq_v = mq.as_ref().map(|v| v.get_or(i, 60)).unwrap_or(60);
                            if mq_v < 1 {
                                continue;
                            }
                            let (Some(st), Some(en)) = (start.get(i), end.get(i)) else {
                                continue;
                            };
                            if !ctx.in_cn1_core(s_idx, st, en) {
                                continue;
                            }
                            if ctx.singles[s_idx as usize].map_interval(st, en).is_some() {
                                let entry = raw_sibs.entry(rid.to_string()).or_default();
                                if !entry.contains(&s_idx) {
                                    entry.push(s_idx);
                                }
                            }
                        }
                    }
                }
                for (rid, sibs) in raw_sibs {
                    let (clean, had_c) = ctx.strip_allelic_siblings(&sibs);
                    if had_c {
                        rid_conflict.insert(rid.clone(), true);
                    }
                    rid_siblings.insert(rid, clean);
                }
            }
        }

        for i in 0..nrows {
            match chrom.get_action(i) {
                SegAction::Drop => continue,
                SegAction::Single(s_idx) => {
                    let (Some(_rid), Some(st), Some(en)) =
                        (ridx.get(i), start.get(i), end.get(i))
                    else {
                        continue;
                    };
                    let m = &ctx.singles[s_idx as usize];
                    let Some((ns, ne)) = m.map_interval(st, en) else {
                        continue;
                    };
                    let mq_v = mq.as_ref().map(|v| v.get_or(i, 60)).unwrap_or(60);
                    if q1_only && mq_v < 1 {
                        continue;
                    }
                    let out_row = o_c.len() as u32;
                    if mq_v >= 1 {
                        q1_idx.push(out_row);
                    }
                    o_src_idx.push(i as u32);
                    o_c.push(m.block_uid);
                    o_s.push(ns.min(u32::MAX as u64) as u32);
                    o_e.push(ne.min(u32::MAX as u64) as u32);
                    o_mq.push(mq_v);
                }
                SegAction::Multi(b_idx) => {
                    let (Some(rid), Some(st), Some(en)) =
                        (ridx.get(i), start.get(i), end.get(i))
                    else {
                        continue;
                    };
                    let key = (rid.to_string(), b_idx);
                    let (m, is_conf) = if let Some(&cached) = owner_cache.get(&key) {
                        cached
                    } else {
                        let sibs = rid_siblings.get(rid).map(Vec::as_slice).unwrap_or(&[]);
                        let had_other = rid_has_other.get(rid).copied().unwrap_or(false);
                        let u = ContractContext::det_u01_concat_str(rid, b_idx);
                        let chosen = ctx.choose_concat_owner(b_idx, sibs, u, had_other);
                        owner_cache.insert(key, chosen);
                        chosen
                    };
                    let Some((ns, ne)) = m.map_interval(st, en) else {
                        continue;
                    };
                    let raw_mq = mq.as_ref().map(|v| v.get_or(i, 60)).unwrap_or(60);
                    let has_conf = rid_conflict.get(rid).copied().unwrap_or(false);
                    let allow_unconf_res = m.is_residual
                        && (m.prior_mult > 1.0 + 1e-6
                            || !ctx.multi_has_res_pref[b_idx as usize]);
                    let keep_q1 = !has_conf && (is_conf || allow_unconf_res);
                    let eff_mq = if keep_q1 { raw_mq } else { 0u8 };
                    if q1_only && eff_mq < 1 {
                        continue;
                    }
                    deconv_q0 += 1;
                    let out_row = o_c.len() as u32;
                    if eff_mq >= 1 {
                        deconv_q1 += 1;
                        q1_idx.push(out_row);
                    }
                    o_src_idx.push(i as u32);
                    o_c.push(m.block_uid);
                    o_s.push(ns.min(u32::MAX as u64) as u32);
                    o_e.push(ne.min(u32::MAX as u64) as u32);
                    o_mq.push(eff_mq);
                }
            }
        }
    }

    let q0_n = o_c.len() as u64;
    let q1_n = q1_idx.len() as u64;
    let ridx_col = if o_src_idx.len() == nrows {
        let rc = df.column("read_idx")?;
        if matches!(rc.dtype(), DataType::String) {
            rc.clone()
        } else {
            rc.cast(&DataType::String)?
        }
    } else {
        let src_ca = UInt32Chunked::from_vec("idx".into(), o_src_idx);
        let taken = df.column("read_idx")?.take(&src_ca)?;
        if matches!(taken.dtype(), DataType::String) {
            taken
        } else {
            taken.cast(&DataType::String)?
        }
    };
    let mut out_q0 = DataFrame::new(vec![
        ridx_col,
        cat_series_from_u32("chrom", o_c, &ctx.block_rev_map).into_column(),
        Series::new("start".into(), o_s).into_column(),
        Series::new("end".into(), o_e).into_column(),
        Series::new("mapping_quality".into(), o_mq).into_column(),
    ])?;

    if q1_only {
        write_parquet_fast(&output.join("q1").join(format!("{idx}.parquet")), &mut out_q0)?;
        return Ok((0, q1_n, 0, deconv_q1));
    }
    write_parquet_fast(&output.join("q0").join(format!("{idx}.parquet")), &mut out_q0)?;
    let mut out_q1 = if q1_n == q0_n {
        out_q0
    } else {
        let idx_ca = UInt32Chunked::from_vec("idx".into(), q1_idx);
        out_q0.take(&idx_ca)?
    };
    write_parquet_fast(&output.join("q1").join(format!("{idx}.parquet")), &mut out_q1)?;
    Ok((q0_n, q1_n, deconv_q0, deconv_q1))
}

#[derive(Clone, Copy)]
struct FaiEntry {
    len: u64,
    offset: u64,
    line_bases: u64,
    line_bytes: u64,
}

const fn build_comp_lut() -> [u8; 256] {
    let mut lut = [0u8; 256];
    let mut i = 0usize;
    while i < 256 {
        lut[i] = i as u8;
        i += 1;
    }
    lut[b'A' as usize] = b'T';
    lut[b'C' as usize] = b'G';
    lut[b'G' as usize] = b'C';
    lut[b'T' as usize] = b'A';
    lut[b'N' as usize] = b'N';
    lut[b'a' as usize] = b't';
    lut[b'c' as usize] = b'g';
    lut[b'g' as usize] = b'c';
    lut[b't' as usize] = b'a';
    lut[b'n' as usize] = b'n';
    lut
}

const COMP_LUT: [u8; 256] = build_comp_lut();

pub fn write_block_fasta_from_plan(
    plan_path: &Path,
    source_fasta: &Path,
    out_fasta: &Path,
) -> Result<bool> {
    if source_fasta
        .extension()
        .and_then(|s| s.to_str())
        .map(|s| s.eq_ignore_ascii_case("gz"))
        .unwrap_or(false)
    {
        return Ok(false);
    }
    let fai_path = PathBuf::from(format!("{}.fai", source_fasta.display()));
    if !fai_path.is_file() {
        return Ok(false);
    }

    let mut fai: HashMap<String, FaiEntry> = HashMap::new();
    {
        let rdr = BufReader::new(File::open(&fai_path)?);
        for line in rdr.lines() {
            let line = line?;
            let t = line.trim();
            if t.is_empty() {
                continue;
            }
            let cols: Vec<&str> = t.split('\t').collect();
            if cols.len() < 5 {
                continue;
            }
            fai.insert(
                cols[0].to_string(),
                FaiEntry {
                    len: cols[1].parse()?,
                    offset: cols[2].parse()?,
                    line_bases: cols[3].parse()?,
                    line_bytes: cols[4].parse()?,
                },
            );
        }
    }

    struct PlanStep {
        seg: String,
        rev: bool,
        trim_start: u64,
        trim_end: u64,
    }
    struct BlockPlan {
        block_id: String,
        steps: Vec<PlanStep>,
    }

    let mut blocks: Vec<BlockPlan> = Vec::new();
    {
        let rdr = BufReader::new(File::open(plan_path)?);
        for line in rdr.lines() {
            let line = line?;
            let t = line.trim();
            if t.is_empty() || t.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = t.split('\t').collect();
            if cols.len() < 5 {
                continue;
            }
            let bid = cols[0];
            let step = PlanStep {
                seg: cols[1].to_string(),
                rev: cols[2] == "-",
                trim_start: cols[3].parse()?,
                trim_end: cols[4].parse()?,
            };
            if blocks.last().map(|b| b.block_id.as_str()) == Some(bid) {
                blocks.last_mut().unwrap().steps.push(step);
            } else {
                blocks.push(BlockPlan {
                    block_id: bid.to_string(),
                    steps: vec![step],
                });
            }
        }
    }

    let mut src_file = File::open(source_fasta)
        .with_context(|| format!("cannot open source fasta {}", source_fasta.display()))?;
    let mut out = BufWriter::with_capacity(16 * 1024 * 1024, File::create(out_fasta)?);
    let mut buf: Vec<u8> = Vec::with_capacity(4 * 1024 * 1024);

    for blk in &blocks {
        let mut missing = false;
        for st in &blk.steps {
            if !fai.contains_key(&st.seg) {
                missing = true;
                break;
            }
        }
        if missing {
            continue;
        }
        out.write_all(b">")?;
        out.write_all(blk.block_id.as_bytes())?;
        out.write_all(b"\n")?;
        for st in &blk.steps {
            let fe = &fai[&st.seg];
            let ts = st.trim_start.min(fe.len);
            let te = st.trim_end.min(fe.len);
            if te <= ts {
                continue;
            }
            let expect_len = (te - ts) as usize;
            let lb = fe.line_bases.max(1);
            let lbytes = fe.line_bytes.max(lb);
            let start_byte = fe.offset + (ts / lb) * lbytes + (ts % lb);
            let last = te - 1;
            let end_byte = fe.offset + (last / lb) * lbytes + (last % lb) + 1;
            let raw_len = (end_byte - start_byte) as usize;
            if buf.len() < raw_len {
                buf.resize(raw_len, 0);
            }
            src_file.seek(SeekFrom::Start(start_byte))?;
            src_file.read_exact(&mut buf[..raw_len])?;

            let keep_len = if lb == lbytes {
                raw_len
            } else {
                let mut w = 0usize;
                for r in 0..raw_len {
                    let b = buf[r];
                    if b != b'\n' && b != b'\r' {
                        buf[w] = b;
                        w += 1;
                    }
                }
                w
            };
            if keep_len != expect_len {
                bail!(
                    "FAI slice mismatch on {} [{}, {}): expected {}, got {}",
                    st.seg,
                    ts,
                    te,
                    expect_len,
                    keep_len
                );
            }
            let seq = &mut buf[..keep_len];
            if st.rev {
                seq.reverse();
                for b in seq.iter_mut() {
                    *b = COMP_LUT[*b as usize];
                }
            }
            out.write_all(seq)?;
        }
        out.write_all(b"\n")?;
    }
    out.flush()?;
    Ok(true)
}

pub fn run_contract_batch(
    map_path: &Path,
    bridge_routing: Option<&Path>,
    block_sizes: &Path,
    pairs_input: Option<&Path>,
    pairs_output: Option<&Path>,
    concat_input: Option<&Path>,
    concat_output: Option<&Path>,
    fasta_plan: Option<&Path>,
    source_fasta: Option<&Path>,
    out_fasta: Option<&Path>,
    q1_only: bool,
    threads: usize,
) -> Result<()> {
    let ctx = ContractContext::build(map_path, block_sizes, bridge_routing)?;

    enum Job {
        Pairs {
            idx: usize,
            shard: PathBuf,
            out_dir: PathBuf,
        },
        Concat {
            idx: usize,
            shard: PathBuf,
            out_dir: PathBuf,
        },
    }

    let mut jobs: Vec<Job> = Vec::new();
    if let (Some(inp), Some(out)) = (pairs_input, pairs_output) {
        if !q1_only {
            fs::create_dir_all(out.join("q0"))?;
        }
        fs::create_dir_all(out.join("q1"))?;
        let src_dir = if q1_only && inp.join("q1").is_dir() {
            inp.join("q1")
        } else {
            inp.join("q0")
        };
        for (idx, shard) in collect_shards(&src_dir)?.into_iter().enumerate() {
            jobs.push(Job::Pairs {
                idx,
                shard,
                out_dir: out.to_path_buf(),
            });
        }
    }
    if let (Some(inp), Some(out)) = (concat_input, concat_output) {
        if !q1_only {
            fs::create_dir_all(out.join("q0"))?;
        }
        fs::create_dir_all(out.join("q1"))?;
        let src_dir = if q1_only && !ctx.has_multi() && inp.join("q1").is_dir() {
            inp.join("q1")
        } else {
            inp.join("q0")
        };
        for (idx, shard) in collect_shards(&src_dir)?.into_iter().enumerate() {
            jobs.push(Job::Concat {
                idx,
                shard,
                out_dir: out.to_path_buf(),
            });
        }
    }

    let pq0 = AtomicU64::new(0);
    let pq1 = AtomicU64::new(0);
    let pd0 = AtomicU64::new(0);
    let pd1 = AtomicU64::new(0);
    let cq0 = AtomicU64::new(0);
    let cq1 = AtomicU64::new(0);
    let cd0 = AtomicU64::new(0);
    let cd1 = AtomicU64::new(0);
    let mut fasta_res: Result<bool> = Ok(false);

    // Use std::thread::scope + lock-free AtomicUsize queue instead of rayon par_iter:
    // Polars Categorical deserialization dispatches onto its internal rayon pool, and running
    // thousands of shards inside an outer rayon pool causes wait_until_cold() to recursively
    // work-steal new shards onto the same thread stack until stack overflow.
    let next_job = AtomicUsize::new(0);
    let aborted = AtomicBool::new(false);
    let first_err: Mutex<Option<anyhow::Error>> = Mutex::new(None);
    let n_workers = if jobs.is_empty() {
        0
    } else {
        threads.max(1).min(jobs.len())
    };

    std::thread::scope(|s| {
        if let (Some(fp), Some(sf), Some(of)) = (fasta_plan, source_fasta, out_fasta) {
            s.spawn(|| {
                fasta_res = write_block_fasta_from_plan(fp, sf, of);
            });
        }
        for _ in 0..n_workers {
            s.spawn(|| loop {
                if aborted.load(Ordering::Relaxed) {
                    break;
                }
                let i = next_job.fetch_add(1, Ordering::Relaxed);
                if i >= jobs.len() {
                    break;
                }
                let res: Result<()> = match &jobs[i] {
                    Job::Pairs { idx, shard, out_dir } => {
                        match contract_pairs_shard(shard, *idx, &ctx, out_dir, q1_only) {
                            Ok((n0, n1, d0, d1)) => {
                                pq0.fetch_add(n0, Ordering::Relaxed);
                                pq1.fetch_add(n1, Ordering::Relaxed);
                                pd0.fetch_add(d0, Ordering::Relaxed);
                                pd1.fetch_add(d1, Ordering::Relaxed);
                                Ok(())
                            }
                            Err(e) => Err(e),
                        }
                    }
                    Job::Concat { idx, shard, out_dir } => {
                        match contract_concat_shard(shard, *idx, &ctx, out_dir, q1_only) {
                            Ok((n0, n1, d0, d1)) => {
                                cq0.fetch_add(n0, Ordering::Relaxed);
                                cq1.fetch_add(n1, Ordering::Relaxed);
                                cd0.fetch_add(d0, Ordering::Relaxed);
                                cd1.fetch_add(d1, Ordering::Relaxed);
                                Ok(())
                            }
                            Err(e) => Err(e),
                        }
                    }
                };
                if let Err(e) = res {
                    aborted.store(true, Ordering::Relaxed);
                    let mut guard = first_err.lock().unwrap();
                    if guard.is_none() {
                        *guard = Some(e);
                    }
                    break;
                }
            });
        }
    });
    if let Some(e) = first_err.into_inner().unwrap() {
        return Err(e);
    }
    let fasta_written = fasta_res?;

    let pfq0 = pq0.load(Ordering::Relaxed);
    let pfq1 = pq1.load(Ordering::Relaxed);
    let pdq0 = pd0.load(Ordering::Relaxed);
    let pdq1 = pd1.load(Ordering::Relaxed);
    if let (Some(inp), Some(out)) = (pairs_input, pairs_output) {
        write_pqs_metadata(inp, out, "pairs", block_sizes, pfq0, pfq1)?;
    }

    let cfq0 = cq0.load(Ordering::Relaxed);
    let cfq1 = cq1.load(Ordering::Relaxed);
    let cdq0 = cd0.load(Ordering::Relaxed);
    let cdq1 = cd1.load(Ordering::Relaxed);
    if let (Some(inp), Some(out)) = (concat_input, concat_output) {
        write_pqs_metadata(inp, out, "concat", block_sizes, cfq0, cfq1)?;
    }

    println!(
        "{{\"pairs\":{{\"q0_records\":{},\"q1_records\":{},\"deconvolved_q0\":{},\"deconvolved_q1\":{}}},\"concat\":{{\"q0_records\":{},\"q1_records\":{},\"deconvolved_q0\":{},\"deconvolved_q1\":{}}},\"fasta_written\":{}}}",
        pfq0, pfq1, pdq0, pdq1, cfq0, cfq1, cdq0, cdq1, fasta_written
    );
    Ok(())
}

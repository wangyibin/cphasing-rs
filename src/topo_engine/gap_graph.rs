use anyhow::{Context, Result, bail};
use hashbrown::HashMap;
use rayon::prelude::*;
use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;

const CMD_SYNC_STATE: u8 = 1;
const CMD_SET_CHR: u8 = 2;
const CMD_SYNC_HF: u8 = 3;
const CMD_SET_HF_CTX: u8 = 4;
const CMD_CLASSIFY_BRIDGE_BATCH: u8 = 5;
const CMD_WINDOW_REPAIR_BATCH: u8 = 6;
const CMD_ENUM_PATHS_BATCH: u8 = 7;
const CMD_ENUM_PASS4_BATCH: u8 = 8;
const CMD_QUIT: u8 = 255;

const MAX_STACK_HOPS: usize = 26;
const INVALID_HANDLE: u32 = u32::MAX;

#[derive(Clone)]
struct BitMask {
    words: Vec<u64>,
}

impl BitMask {
    fn new(n_bits: usize) -> Self {
        Self {
            words: vec![0u64; (n_bits + 63) >> 6],
        }
    }

    #[inline]
    fn clear(&mut self) {
        self.words.fill(0);
    }

    #[inline]
    fn set(&mut self, idx: u32) {
        let i = idx as usize;
        if (i >> 6) < self.words.len() {
            self.words[i >> 6] |= 1u64 << (i & 63);
        }
    }

    #[inline]
    fn unset(&mut self, idx: u32) {
        let i = idx as usize;
        if (i >> 6) < self.words.len() {
            self.words[i >> 6] &= !(1u64 << (i & 63));
        }
    }

    #[inline]
    fn contains(&self, idx: u32) -> bool {
        let i = idx as usize;
        let w = i >> 6;
        w < self.words.len() && ((self.words[w] >> (i & 63)) & 1) != 0
    }

    #[inline]
    fn intersects_slice(&self, slice: &[u32]) -> bool {
        for &x in slice {
            if self.contains(x) {
                return true;
            }
        }
        false
    }
}

#[inline]
fn slices_intersect_sorted_or_small(sorted_al: &[u32], small_set: &[u32]) -> bool {
    if sorted_al.is_empty() || small_set.is_empty() {
        return false;
    }
    if sorted_al.len() <= 16 {
        for &v in small_set {
            if sorted_al.contains(&v) {
                return true;
            }
        }
        false
    } else {
        for &v in small_set {
            if sorted_al.binary_search(&v).is_ok() {
                return true;
            }
        }
        false
    }
}

#[derive(Clone, Default)]
struct SmallNr {
    len: u8,
    items: [u32; MAX_STACK_HOPS],
}

impl SmallNr {
    #[inline]
    fn as_slice(&self) -> &[u32] {
        &self.items[..self.len as usize]
    }

    #[inline]
    fn push(&mut self, v: u32) {
        let l = self.len as usize;
        if l < MAX_STACK_HOPS {
            self.items[l] = v;
            self.len += 1;
        }
    }
}

#[derive(Clone)]
struct BridgeState {
    cur_h: u32,
    hops: u8,
    added_bp: i64,
    nr: SmallNr,
    vis_len: u8,
    vis: [u32; MAX_STACK_HOPS],
    vis_cn1_len: u8,
    vis_cn1: [u32; MAX_STACK_HOPS],
}

impl BridgeState {
    #[inline]
    fn vis_contains(&self, seg: u32) -> bool {
        self.vis[..self.vis_len as usize].contains(&seg)
    }

    #[inline]
    fn vis_cn1_slice(&self) -> &[u32] {
        &self.vis_cn1[..self.vis_cn1_len as usize]
    }
}

#[derive(Clone)]
struct EnumPathState {
    cur_h: u32,
    hops: u8,
    added_bp: i64,
    nr_cnt: u8,
    all_red: bool,
    mids_len: u8,
    mids: [(u32, i64); MAX_STACK_HOPS],
    vis_len: u8,
    vis: [u32; MAX_STACK_HOPS],
    vis_cn1_len: u8,
    vis_cn1: [u32; MAX_STACK_HOPS],
}

impl EnumPathState {
    #[inline]
    fn vis_contains(&self, seg: u32) -> bool {
        self.vis[..self.vis_len as usize].contains(&seg)
    }

    #[inline]
    fn vis_cn1_slice(&self) -> &[u32] {
        &self.vis_cn1[..self.vis_cn1_len as usize]
    }
}

struct HfCtx<'a> {
    obj_id: u32,
    obj_grp_id: u32,
    chr_len: i64,
    gap_frac: f64,
    local_cn1_win: &'a BitMask,
}

#[derive(Clone, Copy)]
struct CtgMeta {
    len: i64,
    en_h: [u32; 2],
    ex_h: [u32; 2],
    en_e: [i32; 2],
    ex_e: [i32; 2],
}

impl CtgMeta {
    #[inline]
    fn flipped(self) -> Self {
        Self {
            len: self.len,
            en_h: [self.en_h[1], self.en_h[0]],
            ex_h: [self.ex_h[1], self.ex_h[0]],
            en_e: [self.en_e[1], self.en_e[0]],
            ex_e: [self.ex_e[1], self.ex_e[0]],
        }
    }
}

struct WindowTask {
    chr_segs: Vec<u32>,
    ctgs: Vec<CtgMeta>,
    end_pair_sig: HashMap<(u32, u32), (f64, f64)>,
}

struct WindowMove {
    start_s: u32,
    seq: Vec<(u8, u8)>,
}

struct EnumGapTask {
    obj_idx: usize,
    lh: u32,
    rh: u32,
    local_cn1_win: Vec<u32>,
}

struct EnumPathResult {
    mids: Vec<(u32, i64)>,
    target_ov: i64,
    added_bp: i64,
}

struct EnumGapOutput {
    tier_bp_hop: u8,
    is_ext_hop: u8,
    paths: Vec<EnumPathResult>,
}

struct Pass4ObjCtx {
    obj_hf_id: u32,
    obj_grp_id: u32,
    chr_len: i64,
    chr_mask: BitMask,
    float_ok_mask: BitMask,
    cn_dup_ok_mask: BitMask,
    avail_float_mask: BitMask,
}

struct Pass4GapTask {
    obj_idx: usize,
    lh: u32,
    rh: u32,
    gap_frac: f64,
    local_cn1_win: Vec<u32>,
}

struct Pass4GapOutput {
    tier_p4: u8,
    paths: Vec<EnumPathResult>,
}

pub struct GraphEngine {
    n_segs: usize,
    ploidy: u32,
    max_added_bp: i64,
    seg_len: Vec<i64>,
    seg_cn: Vec<u32>,
    raw_comp_id: Vec<i32>,
    is_redundant: Vec<bool>,
    hf_max_copies: Vec<u32>,
    t3_rd_ok: Vec<bool>,
    has_in_edge: Vec<bool>,
    raw_adj: Vec<Vec<(u32, i64)>>,
    short_red_adj: Vec<Vec<u32>>,
    allelic_nb: Vec<Vec<u32>>,
    allelic_nb_nophys: Vec<Vec<u32>>,
    allelic_nb_strict_nophys: Vec<Vec<u32>>,

    // Dynamic placement state
    placed_counts: Vec<u32>,
    unp_avail: Vec<bool>,
    rem_cap: Vec<u32>,

    // Dynamic homolog-flow index
    hf_obj_grp: Vec<u32>,
    hf_chr_len: Vec<i64>,
    hf_solo: Vec<bool>,
    hf_places: Vec<Vec<(u32, f64)>>,

    // Active single-chr / HF query context
    chr_mask: BitMask,
    chr_cn1_mask: BitMask,
    hf_win_mask: BitMask,
    hf_cur_obj: u32,
    hf_cur_grp: u32,
    hf_cur_frac: f64,
}

impl GraphEngine {
    fn load_init(path: &Path) -> Result<Self> {
        let f = File::open(path).with_context(|| format!("open graph init {:?}", path))?;
        let mut r = BufReader::with_capacity(1 << 20, f);

        let n_segs = read_u32(&mut r)? as usize;
        let ploidy = read_u32(&mut r)?;
        let max_added_bp = read_i64(&mut r)?;
        let hap_depth = read_f64(&mut r)?;
        let hf_min_rd_ratio = read_f64(&mut r)?;

        let mut seg_len = vec![0i64; n_segs];
        let mut seg_cn = vec![1u32; n_segs];
        let mut raw_comp_id = vec![-1i32; n_segs];
        let mut is_redundant = vec![false; n_segs];
        let mut read_depths = vec![0.0f64; n_segs];

        for i in 0..n_segs {
            seg_len[i] = read_i64(&mut r)?;
            seg_cn[i] = read_u32(&mut r)?;
            raw_comp_id[i] = read_i32(&mut r)?;
            is_redundant[i] = read_u8(&mut r)? != 0;
            read_depths[i] = read_f64(&mut r)?;
        }

        let n_handles = n_segs * 2;
        let mut raw_adj = Vec::with_capacity(n_handles);
        let mut has_in_edge = vec![false; n_handles];
        let mut max_ov_in = vec![0i64; n_handles];
        for _ in 0..n_handles {
            let deg = read_u32(&mut r)? as usize;
            let mut edges = Vec::with_capacity(deg);
            for _ in 0..deg {
                let nxt_h = read_u32(&mut r)?;
                let tov = read_i64(&mut r)?;
                if (nxt_h as usize) < n_handles {
                    has_in_edge[nxt_h as usize] = true;
                    if tov > max_ov_in[nxt_h as usize] {
                        max_ov_in[nxt_h as usize] = tov;
                    }
                }
                edges.push((nxt_h, tov));
            }
            raw_adj.push(edges);
        }

        let mut short_red_adj = Vec::with_capacity(n_handles);
        for _ in 0..n_handles {
            let deg = read_u32(&mut r)? as usize;
            let mut targets = Vec::with_capacity(deg);
            for _ in 0..deg {
                targets.push(read_u32(&mut r)?);
            }
            targets.sort_unstable();
            short_red_adj.push(targets);
        }

        let allelic_nb = read_adj_u32_sorted(&mut r, n_segs)?;
        let allelic_nb_nophys = read_adj_u32_sorted(&mut r, n_segs)?;
        let allelic_nb_strict_nophys = read_adj_u32_sorted(&mut r, n_segs)?;

        let mut hf_max_copies = vec![0u32; n_segs];
        let mut t3_rd_ok = vec![true; n_segs];
        let t3_rd_floor = if hap_depth > 0.0 {
            1.15 * hap_depth
        } else {
            0.0
        };
        let p_cap = ploidy.max(1);
        for s in 0..n_segs {
            if t3_rd_floor > 0.0 && read_depths[s] < t3_rd_floor {
                t3_rd_ok[s] = false;
            }
            let slen = seg_len[s];
            if is_redundant[s] || slen <= 0 || slen > 350_000 {
                continue;
            }
            if hap_depth <= 0.0 {
                if slen <= 120_000 {
                    hf_max_copies[s] = p_cap;
                }
                continue;
            }
            let rd_r = read_depths[s] / hap_depth;
            let dp = raw_adj[s << 1].len();
            let dm = raw_adj[(s << 1) | 1].len();
            let min_d = dp.min(dm);
            let ov_f = (max_ov_in[s << 1] + max_ov_in[(s << 1) | 1]) as f64 / (slen as f64);
            if slen > 120_000 {
                if rd_r >= 1.10_f64.max(hf_min_rd_ratio) {
                    let nr_p = raw_adj[s << 1]
                        .iter()
                        .filter(|&&(nh, _)| !is_redundant[(nh >> 1) as usize])
                        .count();
                    if nr_p >= 2 {
                        let nr_m = raw_adj[(s << 1) | 1]
                            .iter()
                            .filter(|&&(nh, _)| !is_redundant[(nh >> 1) as usize])
                            .count();
                        if nr_m >= 2 {
                            let est = ((rd_r + 0.85).floor() as i64).max(2) as u32;
                            hf_max_copies[s] = p_cap.min(est);
                        }
                    }
                }
            } else if slen > 95_000 {
                if rd_r < hf_min_rd_ratio || (ov_f <= 0.50 && min_d < 2 && rd_r < 1.20) {
                    hf_max_copies[s] = 0;
                } else {
                    let mut c_cap: u32 = 2;
                    while c_cap < p_cap && min_d >= 2 && rd_r >= (c_cap as f64 + 0.15) {
                        c_cap += 1;
                    }
                    hf_max_copies[s] = p_cap.min(c_cap);
                }
            } else {
                let is_near_red = hf_min_rd_ratio < 1.35
                    && ((slen <= 55_000 && ov_f >= 0.75)
                        || (slen <= 60_000 && ov_f >= 0.65 && min_d >= 2));
                let ok_first = is_near_red
                    || (hf_min_rd_ratio <= 0.0 && (rd_r >= 0.35 || ov_f >= 0.55))
                    || (hf_min_rd_ratio > 0.0 && rd_r >= hf_min_rd_ratio);
                if ok_first {
                    let mut c_cap: u32 = 2;
                    while c_cap < p_cap
                        && min_d >= 2
                        && (rd_r >= (c_cap as f64 + 0.15)
                            || (slen <= 45_000 && ov_f > 0.60 && rd_r >= 0.85 * (c_cap as f64)))
                    {
                        c_cap += 1;
                    }
                    hf_max_copies[s] = p_cap.min(c_cap);
                }
            }
        }

        Ok(Self {
            n_segs,
            ploidy,
            max_added_bp,
            seg_len,
            seg_cn,
            raw_comp_id,
            is_redundant,
            hf_max_copies,
            t3_rd_ok,
            has_in_edge,
            raw_adj,
            short_red_adj,
            allelic_nb,
            allelic_nb_nophys,
            allelic_nb_strict_nophys,
            placed_counts: vec![0u32; n_segs],
            unp_avail: vec![false; n_segs],
            rem_cap: vec![0u32; n_segs],
            hf_obj_grp: Vec::new(),
            hf_chr_len: Vec::new(),
            hf_solo: vec![false; n_segs],
            hf_places: vec![Vec::new(); n_segs],
            chr_mask: BitMask::new(n_segs),
            chr_cn1_mask: BitMask::new(n_segs),
            hf_win_mask: BitMask::new(n_segs),
            hf_cur_obj: 0,
            hf_cur_grp: 0,
            hf_cur_frac: 0.0,
        })
    }

    #[inline]
    fn has_short_red(&self, h1: u32, h2: u32) -> bool {
        let Some(lst) = self.short_red_adj.get(h1 as usize) else {
            return false;
        };
        if lst.len() <= 16 {
            lst.contains(&h2)
        } else {
            lst.binary_search(&h2).is_ok()
        }
    }

    fn sync_state(&mut self, placed_nz: &[(u32, u32)], unp_avail_ids: &[u32]) {
        self.placed_counts.fill(0);
        for &(s, cnt) in placed_nz {
            if (s as usize) < self.n_segs {
                self.placed_counts[s as usize] = cnt;
            }
        }
        self.unp_avail.fill(false);
        for &s in unp_avail_ids {
            if (s as usize) < self.n_segs {
                self.unp_avail[s as usize] = true;
            }
        }
        for s in 0..self.n_segs {
            if self.is_redundant[s] {
                self.rem_cap[s] = 0;
                continue;
            }
            let c = self.seg_cn[s];
            let p = self.placed_counts[s];
            if self.unp_avail[s] {
                self.rem_cap[s] = c.saturating_sub(p).max(1);
            } else if c >= 2 && p < c {
                self.rem_cap[s] = c - p;
            } else {
                self.rem_cap[s] = 0;
            }
        }
    }

    #[inline]
    fn is_hf_promotable(&self, m: usize, hf: &HfCtx<'_>) -> bool {
        if self.seg_cn[m] == 1
            && hf
                .local_cn1_win
                .intersects_slice(&self.allelic_nb_strict_nophys[m])
        {
            return false;
        }
        let hf_cap = self.hf_max_copies[m];
        let pl = self.placed_counts[m];
        if pl < 1 || pl >= hf_cap {
            return false;
        }
        if self.hf_solo[m] {
            return false;
        }
        let plcs = &self.hf_places[m];
        if plcs.is_empty() {
            return false;
        }
        for &(p_obj, _) in plcs {
            if p_obj == hf.obj_id {
                return false;
            }
            let p_grp = self.hf_obj_grp.get(p_obj as usize).copied().unwrap_or(u32::MAX);
            if p_grp != hf.obj_grp_id {
                return false;
            }
        }
        if hf.chr_len >= 5_000_000 {
            let mut ok_syn = false;
            for &(_, f) in plcs {
                let d1 = (hf.gap_frac - f).abs();
                let d2 = (hf.gap_frac - (1.0 - f)).abs();
                if d1.min(d2) <= 0.25 {
                    ok_syn = true;
                    break;
                }
            }
            if !ok_syn {
                return false;
            }
        }
        true
    }

    fn classify_bridge_link(
        &self,
        h1: u32,
        h2: u32,
        chr_mask: &BitMask,
        chr_cn1_mask: &BitMask,
        max_br_hops: u32,
        allow_phys_allele: bool,
        max_br_bp: i64,
        hf: Option<&HfCtx<'_>>,
    ) -> (u8, SmallNr) {
        if self.has_short_red(h1, h2) {
            return (3, SmallNr::default());
        }
        if (h1 as usize) >= self.raw_adj.len() || self.raw_adj[h1 as usize].is_empty() {
            return (0, SmallNr::default());
        }
        if (h2 as usize) >= self.has_in_edge.len() || !self.has_in_edge[h2 as usize] {
            return (0, SmallNr::default());
        }
        let s1 = (h1 >> 1) as usize;
        let s2 = (h2 >> 1) as usize;
        if s1 >= self.n_segs || s2 >= self.n_segs {
            return (0, SmallNr::default());
        }
        let c1 = self.raw_comp_id[s1];
        if c1 < 0 || c1 != self.raw_comp_id[s2] {
            return (0, SmallNr::default());
        }

        let al_map = if allow_phys_allele {
            &self.allelic_nb_nophys
        } else {
            &self.allelic_nb
        };
        let ext_mode = max_br_hops > 5;
        let max_mid_cn = self.ploidy.max(1);
        let pop_limit: u32 = if ext_mode { 1000 } else { 360 };
        let red_lim = max_br_hops.max(6);
        let eff_hops = red_lim;
        let bp_cap_1 = self.max_added_bp.max(600_000);
        let bp_cap_2 = self.max_added_bp.max(350_000);

        let mut q: VecDeque<BridgeState> = VecDeque::with_capacity(64);
        let mut init_vis = [0u32; MAX_STACK_HOPS];
        init_vis[0] = s1 as u32;
        q.push_back(BridgeState {
            cur_h: h1,
            hops: 0,
            added_bp: 0,
            nr: SmallNr::default(),
            vis_len: 1,
            vis: init_vis,
            vis_cn1_len: 0,
            vis_cn1: [0u32; MAX_STACK_HOPS],
        });

        let mut best_depth: HashMap<u32, u8> = if ext_mode {
            let mut m = HashMap::with_capacity(128);
            m.insert(h1, 0);
            m
        } else {
            HashMap::new()
        };

        let mut pops: u32 = 0;
        let mut best_tier: u8 = 0;
        let mut best_nr = SmallNr::default();

        while pops < pop_limit {
            let Some(st) = q.pop_front() else {
                break;
            };
            pops += 1;
            let lim = if st.nr.len == 0 { red_lim } else { max_br_hops };
            if (st.hops as u32) >= lim {
                continue;
            }
            for &(nxt_h, tov) in &self.raw_adj[st.cur_h as usize] {
                if nxt_h == h2 {
                    if st.nr.len == 0 {
                        return (3, SmallNr::default());
                    }
                    let all_uniq = st.nr.as_slice().iter().all(|&s| {
                        let su = s as usize;
                        self.seg_cn[su] == 1 && self.placed_counts[su] < self.seg_cn[su]
                    });
                    let tier: u8 = if all_uniq { 2 } else { 1 };
                    if tier > best_tier {
                        best_tier = tier;
                        best_nr = st.nr.clone();
                        if best_tier == 2 {
                            return (2, best_nr);
                        }
                    }
                    continue;
                }
                let nxt = nxt_h >> 1;
                let nxt_u = nxt as usize;
                if st.vis_contains(nxt) || nxt_u == s2 {
                    continue;
                }
                let next_hops = st.hops + 1;
                if ext_mode {
                    if let Some(&prev_d) = best_depth.get(&nxt_h) {
                        if prev_d < next_hops {
                            continue;
                        }
                    }
                }
                let nxt_red = self.is_redundant[nxt_u];
                let nxt_lim = if st.nr.len == 0 && nxt_red {
                    red_lim
                } else {
                    max_br_hops
                };
                if (next_hops as u32) >= nxt_lim || (next_hops as u32) >= eff_hops {
                    continue;
                }

                // _ok_mid(nxt)
                if !nxt_red {
                    if chr_mask.contains(nxt) {
                        continue;
                    }
                    let m_cn = self.seg_cn[nxt_u];
                    if ext_mode && m_cn > max_mid_cn {
                        continue;
                    }
                    if m_cn == 1 && chr_cn1_mask.intersects_slice(&al_map[nxt_u]) {
                        continue;
                    }
                    let cap_ok = self.unp_avail[nxt_u]
                        || (m_cn >= 2 && self.placed_counts[nxt_u] < m_cn)
                        || hf.is_some_and(|ctx| self.is_hf_promotable(nxt_u, ctx));
                    if !cap_ok {
                        continue;
                    }
                    if m_cn == 1
                        && st.vis_cn1_len > 0
                        && slices_intersect_sorted_or_small(&al_map[nxt_u], st.vis_cn1_slice())
                    {
                        continue;
                    }
                }

                let mlen = self.seg_len[nxt_u];
                if tov >= mlen || mlen <= 0 {
                    continue;
                }
                let step_add = mlen - tov;
                let next_nr_len = if nxt_red { st.nr.len } else { st.nr.len + 1 };
                let bp_cap = if max_br_bp >= 0 {
                    max_br_bp
                } else if next_nr_len <= 1 {
                    bp_cap_1
                } else if next_nr_len == 2 {
                    bp_cap_2
                } else {
                    self.max_added_bp
                };
                if st.added_bp + step_add > bp_cap {
                    continue;
                }
                if (st.vis_len as usize) >= MAX_STACK_HOPS {
                    continue;
                }

                if ext_mode {
                    best_depth
                        .entry(nxt_h)
                        .and_modify(|d| {
                            if next_hops < *d {
                                *d = next_hops;
                            }
                        })
                        .or_insert(next_hops);
                }

                let mut nst = BridgeState {
                    cur_h: nxt_h,
                    hops: next_hops,
                    added_bp: st.added_bp + step_add,
                    nr: st.nr.clone(),
                    vis_len: st.vis_len,
                    vis: st.vis,
                    vis_cn1_len: st.vis_cn1_len,
                    vis_cn1: st.vis_cn1,
                };
                if !nxt_red {
                    nst.nr.push(nxt);
                    if self.seg_cn[nxt_u] == 1 && (nst.vis_cn1_len as usize) < MAX_STACK_HOPS {
                        nst.vis_cn1[nst.vis_cn1_len as usize] = nxt;
                        nst.vis_cn1_len += 1;
                    }
                }
                nst.vis[nst.vis_len as usize] = nxt;
                nst.vis_len += 1;
                q.push_back(nst);
            }
        }

        (best_tier, best_nr)
    }

    fn ss_bfs_from(
        &self,
        h1: u32,
        chr_mask: &BitMask,
        chr_cn1_mask: &BitMask,
    ) -> Option<HashMap<u32, (u8, SmallNr)>> {
        let al_map = &self.allelic_nb_nophys;
        let bp_cap_1 = self.max_added_bp.max(600_000);
        let bp_cap_2 = self.max_added_bp.max(350_000);

        let mut reached: HashMap<u32, (u8, SmallNr)> = HashMap::new();
        let mut q: VecDeque<BridgeState> = VecDeque::with_capacity(64);
        let mut init_vis = [0u32; MAX_STACK_HOPS];
        init_vis[0] = h1 >> 1;
        q.push_back(BridgeState {
            cur_h: h1,
            hops: 0,
            added_bp: 0,
            nr: SmallNr::default(),
            vis_len: 1,
            vis: init_vis,
            vis_cn1_len: 0,
            vis_cn1: [0u32; MAX_STACK_HOPS],
        });

        let mut pops: u32 = 0;
        while pops < 360 {
            let Some(st) = q.pop_front() else {
                break;
            };
            pops += 1;
            let lim: u8 = if st.nr.len == 0 { 6 } else { 5 };
            if st.hops >= lim {
                continue;
            }
            for &(nxt_h, tov) in &self.raw_adj[st.cur_h as usize] {
                let nxt = nxt_h >> 1;
                let nxt_u = nxt as usize;
                if chr_mask.contains(nxt) {
                    let prev_t = reached.get(&nxt_h).map(|x| x.0).unwrap_or(0);
                    if prev_t < 2 {
                        if st.nr.len == 0 {
                            reached.insert(nxt_h, (3, SmallNr::default()));
                        } else {
                            let all_uniq = st.nr.as_slice().iter().all(|&s| {
                                let su = s as usize;
                                self.seg_cn[su] == 1 && self.placed_counts[su] < self.seg_cn[su]
                            });
                            let tier: u8 = if all_uniq { 2 } else { 1 };
                            if tier > prev_t {
                                reached.insert(nxt_h, (tier, st.nr.clone()));
                            }
                        }
                    }
                }
                if st.vis_contains(nxt) {
                    continue;
                }
                let nxt_red = self.is_redundant[nxt_u];
                if !nxt_red && chr_mask.contains(nxt) {
                    continue;
                }
                let next_hops = st.hops + 1;
                let nxt_lim: u8 = if st.nr.len == 0 && nxt_red { 6 } else { 5 };
                if next_hops >= nxt_lim || next_hops >= 6 {
                    continue;
                }
                let mut m_cn = 0u32;
                if !nxt_red {
                    m_cn = self.seg_cn[nxt_u];
                    if m_cn == 1 && chr_cn1_mask.intersects_slice(&al_map[nxt_u]) {
                        continue;
                    }
                    if !(self.unp_avail[nxt_u] || (m_cn >= 2 && self.placed_counts[nxt_u] < m_cn)) {
                        continue;
                    }
                    if m_cn == 1
                        && st.vis_cn1_len > 0
                        && slices_intersect_sorted_or_small(&al_map[nxt_u], st.vis_cn1_slice())
                    {
                        continue;
                    }
                }
                let mlen = self.seg_len[nxt_u];
                if tov >= mlen || mlen <= 0 {
                    continue;
                }
                let step_add = mlen - tov;
                let next_nr_len = if nxt_red { st.nr.len } else { st.nr.len + 1 };
                let bp_cap = if next_nr_len <= 1 {
                    bp_cap_1
                } else if next_nr_len == 2 {
                    bp_cap_2
                } else {
                    self.max_added_bp
                };
                if st.added_bp + step_add > bp_cap {
                    continue;
                }
                if (st.vis_len as usize) >= MAX_STACK_HOPS {
                    continue;
                }
                let mut nst = BridgeState {
                    cur_h: nxt_h,
                    hops: next_hops,
                    added_bp: st.added_bp + step_add,
                    nr: st.nr.clone(),
                    vis_len: st.vis_len,
                    vis: st.vis,
                    vis_cn1_len: st.vis_cn1_len,
                    vis_cn1: st.vis_cn1,
                };
                if !nxt_red {
                    nst.nr.push(nxt);
                    if m_cn == 1 && (nst.vis_cn1_len as usize) < MAX_STACK_HOPS {
                        nst.vis_cn1[nst.vis_cn1_len as usize] = nxt;
                        nst.vis_cn1_len += 1;
                    }
                }
                nst.vis[nst.vis_len as usize] = nxt;
                nst.vis_len += 1;
                q.push_back(nst);
            }
        }
        if !q.is_empty() {
            return None;
        }
        Some(reached)
    }

    fn run_window_repair_one(
        &self,
        task: &WindowTask,
        max_win: usize,
        backbone_bp: i64,
        max_single_flip_bp: i64,
        has_evidence: bool,
    ) -> Vec<WindowMove> {
        let n_ctgs = task.ctgs.len();
        if n_ctgs < 2 {
            return Vec::new();
        }

        let mut chr_mask = BitMask::new(self.n_segs);
        let mut chr_cn1_mask = BitMask::new(self.n_segs);
        for &s in &task.chr_segs {
            let su = s as usize;
            if su < self.n_segs {
                chr_mask.set(s);
                if !self.is_redundant[su] && self.seg_cn[su] == 1 {
                    chr_cn1_mask.set(s);
                }
            }
        }

        let mut ctg_meta = task.ctgs.clone();
        let mut link_cache: HashMap<(u32, u32), (u8, SmallNr)> = HashMap::new();
        let mut ss_bfs_cache: HashMap<u32, Option<HashMap<u32, (u8, SmallNr)>>> = HashMap::new();
        let mut edge_cache: HashMap<(u32, i32, u32, i32), (u8, SmallNr, f64, f64, f64, f64)> =
            HashMap::new();

        let get_link = |h1: u32,
                        h2: u32,
                        link_cache: &mut HashMap<(u32, u32), (u8, SmallNr)>,
                        ss_bfs_cache: &mut HashMap<u32, Option<HashMap<u32, (u8, SmallNr)>>>|
         -> (u8, SmallNr) {
            if let Some(res) = link_cache.get(&(h1, h2)) {
                return res.clone();
            }
            let res = if self.has_short_red(h1, h2) {
                (3, SmallNr::default())
            } else if (h1 as usize) >= self.raw_adj.len() || self.raw_adj[h1 as usize].is_empty() {
                (0, SmallNr::default())
            } else {
                let s1 = (h1 >> 1) as usize;
                let s2 = (h2 >> 1) as usize;
                let c1 = if s1 < self.n_segs {
                    self.raw_comp_id[s1]
                } else {
                    -1
                };
                let c2 = if s2 < self.n_segs {
                    self.raw_comp_id[s2]
                } else {
                    -2
                };
                if c1 < 0 || c1 != c2 {
                    (0, SmallNr::default())
                } else if chr_mask.contains(s2 as u32) && !self.is_redundant[s2] && s2 != s1 {
                    if !ss_bfs_cache.contains_key(&h1) {
                        let m = self.ss_bfs_from(h1, &chr_mask, &chr_cn1_mask);
                        ss_bfs_cache.insert(h1, m);
                    }
                    if let Some(Some(ss_map)) = ss_bfs_cache.get(&h1) {
                        ss_map
                            .get(&h2)
                            .cloned()
                            .unwrap_or_else(|| (0, SmallNr::default()))
                    } else {
                        self.classify_bridge_link(
                            h1,
                            h2,
                            &chr_mask,
                            &chr_cn1_mask,
                            5,
                            true,
                            -1,
                            None,
                        )
                    }
                } else {
                    self.classify_bridge_link(
                        h1,
                        h2,
                        &chr_mask,
                        &chr_cn1_mask,
                        5,
                        true,
                        -1,
                        None,
                    )
                }
            };
            link_cache.insert((h1, h2), res.clone());
            res
        };

        let edge_eval = |h_out: u32,
                         e_out: i32,
                         h_in: u32,
                         e_in: i32,
                         link_cache: &mut HashMap<(u32, u32), (u8, SmallNr)>,
                         ss_bfs_cache: &mut HashMap<u32, Option<HashMap<u32, (u8, SmallNr)>>>,
                         edge_cache: &mut HashMap<
            (u32, i32, u32, i32),
            (u8, SmallNr, f64, f64, f64, f64),
        >|
         -> (u8, SmallNr, f64, f64, f64, f64) {
            if h_out == INVALID_HANDLE || h_in == INVALID_HANDLE {
                return (0, SmallNr::default(), 0.0, 0.0, 0.0, 0.0);
            }
            let ekey = (h_out, e_out, h_in, e_in);
            if let Some(v) = edge_cache.get(&ekey) {
                return v.clone();
            }
            let (tier, nrs) = get_link(h_out, h_in, link_cache, ss_bfs_cache);
            let (sf, sh) = if has_evidence && e_out >= 0 && e_in >= 0 {
                let a = e_out as u32;
                let b = e_in as u32;
                let pk = if a <= b { (a, b) } else { (b, a) };
                task.end_pair_sig.get(&pk).copied().unwrap_or((0.0, 0.0))
            } else {
                (0.0, 0.0)
            };
            let comb = sf + sh + if sf > 0.0 && sh > 0.0 { 2.0 * (sf * sh).sqrt() } else { 0.0 };
            let base_w = match tier {
                3 => 1000.0,
                2 => 650.0,
                1 => 420.0,
                _ => 0.0,
            };
            let val = (tier, nrs, sf, sh, comb, base_w + (12.0 * comb).min(25.0));
            edge_cache.insert(ekey, val.clone());
            val
        };

        let max_w = max_win.clamp(1, 6);
        let mut accepted_moves: Vec<WindowMove> = Vec::new();
        let mut s = 0usize;

        while s + 1 < n_ctgs {
            let w = max_w.min(n_ctgs - s);

            // Fast skip if all internal boundaries already have tier >= 2
            let mut all_locked = true;
            for k in 0..(w - 1) {
                let (t_k, _) = get_link(
                    ctg_meta[s + k].ex_h[0],
                    ctg_meta[s + k + 1].en_h[0],
                    &mut link_cache,
                    &mut ss_bfs_cache,
                );
                if t_k < 2 {
                    all_locked = false;
                    break;
                }
            }
            if all_locked {
                s += 1;
                continue;
            }

            let mut all_too_big = true;
            for k in 0..w {
                let ln = ctg_meta[s + k].len;
                if ln <= backbone_bp || ln <= max_single_flip_bp {
                    all_too_big = false;
                    break;
                }
            }
            if all_too_big {
                s += 1;
                continue;
            }

            let mut big_mask: usize = 0;
            let mut barrier_mask: usize = 0;
            let mut can_flip = [false; 6];
            for k in 0..w {
                let ln = ctg_meta[s + k].len;
                if ln > backbone_bp {
                    big_mask |= 1usize << k;
                }
                if ln > 5_000_000 {
                    barrier_mask |= 1usize << k;
                }
                can_flip[k] = ln <= max_single_flip_bp;
            }

            let (l_anc_h, l_anc_e) = if s > 0 {
                (ctg_meta[s - 1].ex_h[0], ctg_meta[s - 1].ex_e[0])
            } else {
                (INVALID_HANDLE, -1)
            };
            let (r_anc_h, r_anc_e) = if s + w < n_ctgs {
                (ctg_meta[s + w].en_h[0], ctg_meta[s + w].en_e[0])
            } else {
                (INVALID_HANDLE, -1)
            };

            let zero_e = || (0u8, SmallNr::default(), 0.0f64, 0.0f64, 0.0f64, 0.0f64);
            let mut l_edges: [[(u8, SmallNr, f64, f64, f64, f64); 2]; 6] =
                std::array::from_fn(|_| std::array::from_fn(|_| zero_e()));
            let mut r_edges: [[(u8, SmallNr, f64, f64, f64, f64); 2]; 6] =
                std::array::from_fn(|_| std::array::from_fn(|_| zero_e()));
            let mut mid_edges: [[[[(u8, SmallNr, f64, f64, f64, f64); 2]; 6]; 2]; 6] =
                std::array::from_fn(|_| {
                    std::array::from_fn(|_| {
                        std::array::from_fn(|_| std::array::from_fn(|_| zero_e()))
                    })
                });

            for k in 0..w {
                let mk = ctg_meta[s + k];
                for o in 0..2 {
                    l_edges[k][o] = edge_eval(
                        l_anc_h,
                        l_anc_e,
                        mk.en_h[o],
                        mk.en_e[o],
                        &mut link_cache,
                        &mut ss_bfs_cache,
                        &mut edge_cache,
                    );
                    r_edges[k][o] = edge_eval(
                        mk.ex_h[o],
                        mk.ex_e[o],
                        r_anc_h,
                        r_anc_e,
                        &mut link_cache,
                        &mut ss_bfs_cache,
                        &mut edge_cache,
                    );
                }
            }
            for a in 0..w {
                let ma = ctg_meta[s + a];
                for oa in 0..2 {
                    for b in 0..w {
                        let mb = ctg_meta[s + b];
                        for ob in 0..2 {
                            if a != b {
                                mid_edges[a][oa][b][ob] = edge_eval(
                                    ma.ex_h[oa],
                                    ma.ex_e[oa],
                                    mb.en_h[ob],
                                    mb.en_e[ob],
                                    &mut link_cache,
                                    &mut ss_bfs_cache,
                                    &mut edge_cache,
                                );
                            } else {
                                mid_edges[a][oa][b][ob] =
                                    (0, SmallNr::default(), 0.0, 0.0, 0.0, -1e18);
                            }
                        }
                    }
                }
            }

            // Exact mathematical pruning
            let mut has_alt_tier = false;
            for k in 0..w {
                if (k != 0 && l_edges[k][0].0 > 0) || (can_flip[k] && l_edges[k][1].0 > 0) {
                    has_alt_tier = true;
                    break;
                }
                if (k != w - 1 && r_edges[k][0].0 > 0) || (can_flip[k] && r_edges[k][1].0 > 0) {
                    has_alt_tier = true;
                    break;
                }
            }
            if !has_alt_tier {
                'outer_alt: for a in 0..w {
                    let oa_lim = if can_flip[a] { 2 } else { 1 };
                    for oa in 0..oa_lim {
                        for b in 0..w {
                            if a == b {
                                continue;
                            }
                            if (oa != 0 || b != a + 1) && mid_edges[a][oa][b][0].0 > 0 {
                                has_alt_tier = true;
                                break 'outer_alt;
                            }
                            if can_flip[b] && mid_edges[a][oa][b][1].0 > 0 {
                                has_alt_tier = true;
                                break 'outer_alt;
                            }
                        }
                    }
                }
            }
            if !has_alt_tier {
                s += 1;
                continue;
            }

            let n_masks = 1usize << w;
            let n_states = 2 * w;
            let mut dp = [[-1e18f64; 12]; 64];
            let mut parent = [[-1i8; 12]; 64];

            for k in 0..w {
                if ((big_mask >> k) & 1) != 0 && (big_mask & ((1usize << k) - 1)) != 0 {
                    continue;
                }
                let bit_k = 1usize << k;
                if (((barrier_mask & bit_k) != 0 || (barrier_mask & 1) != 0) && k != 0)
                    || (barrier_mask & (bit_k - 1)) != 0
                {
                    continue;
                }
                let ok_lim = if can_flip[k] { 2 } else { 1 };
                for ok in 0..ok_lim {
                    let st = k * 2 + ok;
                    let mut val =
                        l_edges[k][ok].5 - (if ok != 0 { 0.5 } else { 0.0 }) - 0.15 * (k as f64);
                    if w == 1 {
                        val += r_edges[k][ok].5;
                    }
                    dp[1usize << k][st] = val;
                }
            }

            for mask in 1..(n_masks - 1) {
                let step = mask.count_ones() as usize;
                let is_last = step == w - 1;
                for st in 0..n_states {
                    let cur_v = dp[mask][st];
                    if cur_v <= -1e15 {
                        continue;
                    }
                    let a = st >> 1;
                    let oa = st & 1;
                    for bk in 0..w {
                        let bit_b = 1usize << bk;
                        if (mask & bit_b) != 0 {
                            continue;
                        }
                        if (big_mask & bit_b) != 0 {
                            let req = big_mask & (bit_b - 1);
                            if (mask & req) != req {
                                continue;
                            }
                        }
                        let bit_s = 1usize << step;
                        if (((barrier_mask & bit_b) != 0 || (barrier_mask & bit_s) != 0)
                            && bk != step)
                            || (barrier_mask & (bit_b - 1)) != (barrier_mask & (bit_s - 1))
                        {
                            continue;
                        }
                        let nxt_mask = mask | bit_b;
                        let sp_b = 0.15 * (step.abs_diff(bk) as f64);
                        let nst0 = bk << 1;
                        let mut nv0 = cur_v + mid_edges[a][oa][bk][0].5 - sp_b;
                        if is_last {
                            nv0 += r_edges[bk][0].5;
                        }
                        if nv0 > dp[nxt_mask][nst0] {
                            dp[nxt_mask][nst0] = nv0;
                            parent[nxt_mask][nst0] = st as i8;
                        }
                        if can_flip[bk] {
                            let nst1 = nst0 | 1;
                            let mut nv1 = cur_v + mid_edges[a][oa][bk][1].5 - 0.5 - sp_b;
                            if is_last {
                                nv1 += r_edges[bk][1].5;
                            }
                            if nv1 > dp[nxt_mask][nst1] {
                                dp[nxt_mask][nst1] = nv1;
                                parent[nxt_mask][nst1] = st as i8;
                            }
                        }
                    }
                }
            }

            let full_mask = n_masks - 1;
            let mut best_st = 0usize;
            let mut best_v = dp[full_mask][0];
            for st in 1..n_states {
                if dp[full_mask][st] > best_v {
                    best_v = dp[full_mask][st];
                    best_st = st;
                }
            }
            if best_v <= -1e15 {
                s += 1;
                continue;
            }

            let mut best_seq = [(0u8, 0u8); 6];
            let mut seq_len = 0usize;
            let mut cur_m = full_mask;
            let mut cur_st = best_st as i8;
            while cur_m > 0 && cur_st >= 0 {
                let bk = (cur_st as usize) >> 1;
                let bo = (cur_st as usize) & 1;
                best_seq[seq_len] = (bk as u8, bo as u8);
                seq_len += 1;
                let prev_st = parent[cur_m][cur_st as usize];
                cur_m ^= 1usize << bk;
                cur_st = prev_st;
            }
            best_seq[..seq_len].reverse();

            let mut is_orig = seq_len == w;
            if is_orig {
                for k in 0..w {
                    if best_seq[k] != (k as u8, 0u8) {
                        is_orig = false;
                        break;
                    }
                }
            }
            if is_orig {
                s += 1;
                continue;
            }

            let eval_realizable = |seq: &[(u8, u8)]| -> (u32, u32, u32, f64, f64, f64) {
                let mut used_nr: [(u32, u32); 64] = [(0, 0); 64];
                let mut used_len = 0usize;
                let mut t3 = 0u32;
                let mut t2 = 0u32;
                let mut t1 = 0u32;
                let mut f_sum = 0.0f64;
                let mut h_sum = 0.0f64;
                let mut c_sum = 0.0f64;

                let mut apply_edge = |e: &(u8, SmallNr, f64, f64, f64, f64)| {
                    f_sum += e.2;
                    h_sum += e.3;
                    c_sum += e.4;
                    if e.0 == 3 {
                        t3 += 1;
                    } else if e.0 == 1 || e.0 == 2 {
                        let nrs = e.1.as_slice();
                        let mut ok_cap = true;
                        for &m in nrs {
                            let prev_c = used_nr[..used_len]
                                .iter()
                                .find(|&&(k, _)| k == m)
                                .map(|&(_, c)| c)
                                .unwrap_or(0);
                            let cap = self.rem_cap.get(m as usize).copied().unwrap_or(0);
                            if prev_c + 1 > cap {
                                ok_cap = false;
                                break;
                            }
                        }
                        if ok_cap {
                            for &m in nrs {
                                if let Some(slot) =
                                    used_nr[..used_len].iter_mut().find(|(k, _)| *k == m)
                                {
                                    slot.1 += 1;
                                } else if used_len < used_nr.len() {
                                    used_nr[used_len] = (m, 1);
                                    used_len += 1;
                                }
                            }
                            if e.0 == 2 {
                                t2 += 1;
                            } else {
                                t1 += 1;
                            }
                        }
                    }
                };

                apply_edge(&l_edges[seq[0].0 as usize][seq[0].1 as usize]);
                for idx_s in 0..(w - 1) {
                    let (a_i, oa_i) = seq[idx_s];
                    let (b_i, ob_i) = seq[idx_s + 1];
                    apply_edge(&mid_edges[a_i as usize][oa_i as usize][b_i as usize][ob_i as usize]);
                }
                apply_edge(&r_edges[seq[w - 1].0 as usize][seq[w - 1].1 as usize]);

                (t3, t2, t1, f_sum, h_sum, c_sum)
            };

            let orig_seq: [(u8, u8); 6] = std::array::from_fn(|k| (k as u8, 0u8));
            let (o_t3, o_t2, o_t1, o_f, o_h, o_c) = eval_realizable(&orig_seq[..w]);
            let (b_t3, b_t2, b_t1, b_f, b_h, b_c) = eval_realizable(&best_seq[..w]);
            let o_tot = o_t3 + o_t2 + o_t1;
            let b_tot = b_t3 + b_t2 + b_t1;

            let mut accept = false;
            if b_t3 >= o_t3 && (b_t3 + b_t2) >= (o_t3 + o_t2) && b_tot > o_tot {
                if (b_t3 + b_t2) == (o_t3 + o_t2) && b_tot == o_tot + 1 {
                    if has_evidence && b_c > o_c + 0.02 && b_f >= o_f && b_h >= o_h {
                        accept = true;
                    }
                } else if b_tot == o_tot + 1 && has_evidence && o_c > 0.08 {
                    if b_c >= 0.5 * o_c {
                        accept = true;
                    }
                } else {
                    accept = true;
                }
            }

            if !accept {
                s += 1;
                continue;
            }

            let mut new_meta = [ctg_meta[s]; 6];
            for idx_p in 0..w {
                let (pk, po) = best_seq[idx_p];
                let m = ctg_meta[s + pk as usize];
                new_meta[idx_p] = if po == 1 { m.flipped() } else { m };
            }
            for idx_p in 0..w {
                ctg_meta[s + idx_p] = new_meta[idx_p];
            }
            accepted_moves.push(WindowMove {
                start_s: s as u32,
                seq: best_seq[..w].to_vec(),
            });
            s += 1;
        }

        accepted_moves
    }

    #[allow(clippy::too_many_arguments)]
    fn enumerate_raw_paths<F>(
        &self,
        start_h: u32,
        target_h: u32,
        allowed_mid: F,
        use_nophys_allele: bool,
        max_paths: usize,
        max_hops: u32,
        max_red_only_hops: u32,
        max_added_bp: i64,
        max_pops: u32,
        max_single_nr_bp: i64,
        prune_by_depth: bool,
        strict_bp_cap: bool,
        max_handle_visits: u32,
    ) -> (Vec<EnumPathResult>, bool)
    where
        F: Fn(usize) -> bool,
    {
        if (start_h as usize) >= self.raw_adj.len() || self.raw_adj[start_h as usize].is_empty() {
            return (Vec::new(), true);
        }
        if (target_h as usize) >= self.has_in_edge.len() || !self.has_in_edge[target_h as usize] {
            return (Vec::new(), true);
        }
        let s1 = (start_h >> 1) as usize;
        let s2 = (target_h >> 1) as usize;
        if s1 >= self.n_segs || s2 >= self.n_segs {
            return (Vec::new(), true);
        }
        let c1 = self.raw_comp_id[s1];
        if c1 < 0 || c1 != self.raw_comp_id[s2] {
            return (Vec::new(), true);
        }

        let al_map = if use_nophys_allele {
            &self.allelic_nb_nophys
        } else {
            &self.allelic_nb
        };

        // (hops, added_bp, mids, target_ov, nr_sig)
        let mut results: Vec<(u32, i64, Vec<(u32, i64)>, i64, Vec<u32>)> = Vec::new();
        for &(nxt_h, tov) in &self.raw_adj[start_h as usize] {
            if nxt_h == target_h {
                results.push((1, 0, Vec::new(), tov, Vec::new()));
            }
        }

        let mut q: VecDeque<EnumPathState> = VecDeque::with_capacity(64);
        let mut init_vis = [0u32; MAX_STACK_HOPS];
        init_vis[0] = s1 as u32;
        q.push_back(EnumPathState {
            cur_h: start_h,
            hops: 0,
            added_bp: 0,
            nr_cnt: 0,
            all_red: true,
            mids_len: 0,
            mids: [(0u32, 0i64); MAX_STACK_HOPS],
            vis_len: 1,
            vis: init_vis,
            vis_cn1_len: 0,
            vis_cn1: [0u32; MAX_STACK_HOPS],
        });

        let mut best_depth: HashMap<u32, (u8, u32)> = if prune_by_depth {
            let mut m = HashMap::with_capacity(128);
            m.insert(start_h, (0, 1));
            m
        } else {
            HashMap::new()
        };

        let mut pops: u32 = 0;
        let eff_max = max_hops.max(max_red_only_hops);
        let mut hit_limit = false;

        while pops < max_pops {
            let Some(st) = q.pop_front() else {
                break;
            };
            pops += 1;
            let limit = if st.all_red {
                max_red_only_hops
            } else {
                max_hops
            };
            if (st.hops as u32) >= limit {
                hit_limit = true;
                continue;
            }
            for &(nxt_h, tov) in &self.raw_adj[st.cur_h as usize] {
                if nxt_h == target_h {
                    let mids_vec: Vec<(u32, i64)> = st.mids[..st.mids_len as usize].to_vec();
                    let nr_sig: Vec<u32> = mids_vec
                        .iter()
                        .map(|&(mh, _)| mh >> 1)
                        .filter(|&seg| !self.is_redundant[seg as usize])
                        .collect();
                    let cand_hops = (st.hops as u32) + 1;
                    let ex_i = results.iter().position(|it| it.4 == nr_sig);
                    if let Some(ei) = ex_i {
                        if (cand_hops, st.added_bp) < (results[ei].0, results[ei].1) {
                            results[ei] = (cand_hops, st.added_bp, mids_vec, tov, nr_sig);
                        }
                    } else {
                        results.push((cand_hops, st.added_bp, mids_vec, tov, nr_sig));
                        results.sort_by(|a, b| (a.0, a.1, &a.4).cmp(&(b.0, b.1, &b.4)));
                        if results.len() > max_paths {
                            results.pop();
                        }
                    }
                    continue;
                }

                let nxt = nxt_h >> 1;
                let nxt_u = nxt as usize;
                if st.vis_contains(nxt) || nxt_u == s2 {
                    continue;
                }
                let next_hops = st.hops + 1;
                if prune_by_depth {
                    if let Some(&(prev_d, prev_v)) = best_depth.get(&nxt_h) {
                        if prev_d < next_hops {
                            continue;
                        }
                        if max_handle_visits > 0
                            && prev_d == next_hops
                            && prev_v >= max_handle_visits
                        {
                            continue;
                        }
                    }
                }
                let nxt_is_red = self.is_redundant[nxt_u];
                let next_all_red = st.all_red && nxt_is_red;
                let next_limit = if next_all_red {
                    max_red_only_hops
                } else {
                    max_hops
                };
                if (next_hops as u32) >= next_limit || (next_hops as u32) >= eff_max {
                    hit_limit = true;
                    continue;
                }
                if !allowed_mid(nxt_u) {
                    continue;
                }
                let nxt_cn = if nxt_is_red { 0 } else { self.seg_cn[nxt_u] };
                if !nxt_is_red
                    && nxt_cn == 1
                    && st.vis_cn1_len > 0
                    && slices_intersect_sorted_or_small(&al_map[nxt_u], st.vis_cn1_slice())
                {
                    continue;
                }
                let mlen = self.seg_len[nxt_u];
                if tov >= mlen || mlen <= 0 {
                    continue;
                }
                let step_add = mlen - tov;
                let next_nr_cnt = if nxt_is_red { st.nr_cnt } else { st.nr_cnt + 1 };
                let eff_bp_cap = if strict_bp_cap {
                    max_added_bp
                } else if next_nr_cnt <= 1 {
                    max_added_bp.max(max_single_nr_bp)
                } else if next_nr_cnt == 2 {
                    max_added_bp.max(350_000)
                } else {
                    max_added_bp
                };
                if st.added_bp + step_add > eff_bp_cap {
                    hit_limit = true;
                    continue;
                }
                if (st.vis_len as usize) >= MAX_STACK_HOPS
                    || (st.mids_len as usize) >= MAX_STACK_HOPS
                {
                    hit_limit = true;
                    continue;
                }
                if prune_by_depth {
                    best_depth
                        .entry(nxt_h)
                        .and_modify(|e| {
                            if next_hops < e.0 {
                                *e = (next_hops, 1);
                            } else if max_handle_visits > 0 && next_hops == e.0 {
                                e.1 += 1;
                            }
                        })
                        .or_insert((next_hops, 1));
                }

                let mut nst = EnumPathState {
                    cur_h: nxt_h,
                    hops: next_hops,
                    added_bp: st.added_bp + step_add,
                    nr_cnt: next_nr_cnt,
                    all_red: next_all_red,
                    mids_len: st.mids_len,
                    mids: st.mids,
                    vis_len: st.vis_len,
                    vis: st.vis,
                    vis_cn1_len: st.vis_cn1_len,
                    vis_cn1: st.vis_cn1,
                };
                nst.mids[nst.mids_len as usize] = (nxt_h, tov);
                nst.mids_len += 1;
                nst.vis[nst.vis_len as usize] = nxt;
                nst.vis_len += 1;
                if !nxt_is_red && nxt_cn == 1 && (nst.vis_cn1_len as usize) < MAX_STACK_HOPS {
                    nst.vis_cn1[nst.vis_cn1_len as usize] = nxt;
                    nst.vis_cn1_len += 1;
                }
                q.push_back(nst);
            }
        }

        let exhausted = q.is_empty() && !hit_limit;
        results.sort_by(|a, b| (a.0, a.1, &a.4).cmp(&(b.0, b.1, &b.4)));
        let out = results
            .into_iter()
            .map(|(_, added_bp, mids, target_ov, _)| EnumPathResult {
                mids,
                target_ov,
                added_bp,
            })
            .collect();
        (out, exhausted)
    }

    fn run_enum_gap_pass3a(
        &self,
        lh: u32,
        rh: u32,
        max_red_only_hops: u32,
        max_added_bp: i64,
    ) -> EnumGapOutput {
        let (mut paths, _) = self.enumerate_raw_paths(
            lh,
            rh,
            |s| self.is_redundant[s],
            false,
            1,
            max_red_only_hops,
            max_red_only_hops,
            max_added_bp,
            2500,
            600_000,
            false,
            false,
            0,
        );
        let mut is_ext: u8 = 0;
        if paths.is_empty() && max_red_only_hops < 12 {
            paths = self
                .enumerate_raw_paths(
                    lh,
                    rh,
                    |s| self.is_redundant[s],
                    false,
                    1,
                    12,
                    12,
                    max_added_bp.min(250_000),
                    1200,
                    600_000,
                    true,
                    true,
                    0,
                )
                .0;
            if !paths.is_empty() && (paths[0].mids.len() as u32) + 1 > max_red_only_hops {
                is_ext = 1;
            }
        }
        if paths.is_empty() {
            paths = self
                .enumerate_raw_paths(
                    lh,
                    rh,
                    |s| self.is_redundant[s],
                    false,
                    1,
                    16,
                    16,
                    max_added_bp.max(500_000),
                    1600,
                    600_000,
                    true,
                    true,
                    0,
                )
                .0;
            if !paths.is_empty() && (paths[0].mids.len() as u32) + 1 > max_red_only_hops {
                is_ext = 1;
            }
        }
        EnumGapOutput {
            tier_bp_hop: 0,
            is_ext_hop: is_ext,
            paths,
        }
    }

    fn run_enum_gap_pass3b(
        &self,
        task: &EnumGapTask,
        chr_mask: &BitMask,
        max_hops: u32,
        max_red_only_hops: u32,
        max_added_bp: i64,
    ) -> EnumGapOutput {
        let mut loc_win = BitMask::new(self.n_segs);
        for &s in &task.local_cn1_win {
            loc_win.set(s);
        }

        let allowed_base = |s: usize| -> bool {
            if self.is_redundant[s] {
                return true;
            }
            if chr_mask.contains(s as u32) {
                return false;
            }
            if self.seg_cn[s] == 1 {
                if loc_win.intersects_slice(&self.allelic_nb_strict_nophys[s]) {
                    return false;
                }
                if loc_win.intersects_slice(&self.allelic_nb_nophys[s]) {
                    return false;
                }
            }
            self.rem_cap[s] >= 1
        };

        let (mut paths, _) = self.enumerate_raw_paths(
            task.lh,
            task.rh,
            &allowed_base,
            true,
            8,
            max_hops,
            max_red_only_hops,
            max_added_bp,
            2500,
            600_000,
            false,
            false,
            0,
        );
        let mut is_ext_hop: u8 = 0;
        let mut tier_bp_hop: u8 = 0;
        let max_ext_cn = self.ploidy.max(1);

        if paths.is_empty() && max_hops < 12 {
            let bp1 = max_added_bp.min(250_000);
            paths = self
                .enumerate_raw_paths(
                    task.lh,
                    task.rh,
                    |s| allowed_base(s) && (self.is_redundant[s] || self.seg_cn[s] <= max_ext_cn),
                    true,
                    6,
                    12,
                    12,
                    bp1,
                    1500,
                    bp1,
                    true,
                    true,
                    0,
                )
                .0;
            if !paths.is_empty() {
                is_ext_hop = 1;
                tier_bp_hop = 1;
            }
        }
        if paths.is_empty() {
            let bp2 = max_added_bp.max(500_000);
            paths = self
                .enumerate_raw_paths(
                    task.lh,
                    task.rh,
                    |s| {
                        if self.is_redundant[s] {
                            return true;
                        }
                        let c = self.seg_cn[s];
                        if c < 2 || c > max_ext_cn {
                            return false;
                        }
                        allowed_base(s)
                    },
                    true,
                    4,
                    16,
                    16,
                    bp2,
                    1800,
                    bp2,
                    true,
                    true,
                    0,
                )
                .0;
            if !paths.is_empty() {
                is_ext_hop = 1;
                tier_bp_hop = 2;
            }
        }

        EnumGapOutput {
            tier_bp_hop,
            is_ext_hop,
            paths,
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn run_enum_gap_pass4(
        &self,
        task: &Pass4GapTask,
        obj_ctx: &Pass4ObjCtx,
        unpl_base_ok: &BitMask,
        t3_deg22_ok: &BitMask,
        max_added_bp: i64,
        max_relocate_bp: i64,
        loc_win: &mut BitMask,
    ) -> Pass4GapOutput {
        let lh = task.lh;
        let rh = task.rh;
        let rh_rev = rh ^ 1;
        let lh_rev = lh ^ 1;
        if (lh as usize) >= self.raw_adj.len() || (rh_rev as usize) >= self.raw_adj.len() {
            return Pass4GapOutput {
                tier_p4: 0,
                paths: Vec::new(),
            };
        }
        let s1 = (lh >> 1) as usize;
        let s2 = (rh >> 1) as usize;
        if s1 >= self.n_segs || s2 >= self.n_segs {
            return Pass4GapOutput {
                tier_p4: 0,
                paths: Vec::new(),
            };
        }
        let c1 = self.raw_comp_id[s1];
        if c1 < 0 || c1 != self.raw_comp_id[s2] {
            return Pass4GapOutput {
                tier_p4: 0,
                paths: Vec::new(),
            };
        }
        let lh_adj = &self.raw_adj[lh as usize];
        let rh_rev_adj = &self.raw_adj[rh_rev as usize];
        if lh_adj.is_empty()
            || (rh as usize) >= self.has_in_edge.len()
            || !self.has_in_edge[rh as usize]
        {
            return Pass4GapOutput {
                tier_p4: 0,
                paths: Vec::new(),
            };
        }

        for &s in &task.local_cn1_win {
            loc_win.set(s);
        }

        let res = {
            let hf_ctx = HfCtx {
                obj_id: obj_ctx.obj_hf_id,
                obj_grp_id: obj_ctx.obj_grp_id,
                chr_len: obj_ctx.chr_len,
                gap_frac: task.gap_frac,
                local_cn1_win: loc_win,
            };

            let allowed_t12 = |s: usize| -> bool {
                if self.is_redundant[s] {
                    return true;
                }
                let su = s as u32;
                if obj_ctx.chr_mask.contains(su) {
                    return false;
                }
                if obj_ctx.float_ok_mask.contains(su) {
                    return true;
                }
                if self.seg_cn[s] == 1
                    && loc_win.intersects_slice(&self.allelic_nb_strict_nophys[s])
                {
                    return false;
                }
                if obj_ctx.cn_dup_ok_mask.contains(su) {
                    return true;
                }
                self.is_hf_promotable(s, &hf_ctx)
            };

            let has_t12_entry = lh_adj
                .iter()
                .any(|&(nh, _)| nh == rh || allowed_t12((nh >> 1) as usize))
                && (rh_rev_adj.is_empty()
                    || rh_rev_adj
                        .iter()
                        .any(|&(nh, _)| nh == lh_rev || allowed_t12((nh >> 1) as usize)));

            let mut tier_p4: u8 = 0;
            let mut found: Vec<EnumPathResult> = Vec::new();
            if has_t12_entry {
                let (p1, t1_exh) = self.enumerate_raw_paths(
                    lh,
                    rh,
                    &allowed_t12,
                    true,
                    4,
                    12,
                    12,
                    max_added_bp.min(250_000),
                    1500,
                    600_000,
                    true,
                    true,
                    0,
                );
                if !p1.is_empty() {
                    tier_p4 = 1;
                    found = p1;
                } else if !t1_exh {
                    let (p2, _) = self.enumerate_raw_paths(
                        lh,
                        rh,
                        &allowed_t12,
                        true,
                        4,
                        16,
                        16,
                        max_added_bp.max(500_000),
                        2000,
                        max_relocate_bp.max(500_000),
                        true,
                        true,
                        0,
                    );
                    if !p2.is_empty() {
                        tier_p4 = 2;
                        found = p2;
                    }
                }
            }

            if found.is_empty() {
                let allowed_t3 = |s: usize| -> bool {
                    let su = s as u32;
                    if unpl_base_ok.contains(su) && !obj_ctx.chr_mask.contains(su) {
                        if self.seg_cn[s] != 1
                            || (!loc_win.intersects_slice(&self.allelic_nb_strict_nophys[s])
                                && !loc_win.intersects_slice(&self.allelic_nb_nophys[s]))
                        {
                            return true;
                        }
                    }
                    if !allowed_t12(s) {
                        return false;
                    }
                    if self.is_redundant[s] {
                        return true;
                    }
                    if obj_ctx.avail_float_mask.contains(su) {
                        return true;
                    }
                    if t3_deg22_ok.contains(su) {
                        return true;
                    }
                    self.t3_rd_ok[s]
                };

                let has_t3_entry = lh_adj
                    .iter()
                    .any(|&(nh, _)| nh == rh || allowed_t3((nh >> 1) as usize))
                    && (rh_rev_adj.is_empty()
                        || rh_rev_adj
                            .iter()
                            .any(|&(nh, _)| nh == lh_rev || allowed_t3((nh >> 1) as usize)));
                if has_t3_entry {
                    let (p3, _) = self.enumerate_raw_paths(
                        lh,
                        rh,
                        &allowed_t3,
                        true,
                        4,
                        24,
                        16,
                        max_added_bp.max(750_000),
                        2400,
                        max_relocate_bp.max(500_000),
                        true,
                        true,
                        2,
                    );
                    if !p3.is_empty() {
                        tier_p4 = 3;
                        found = p3;
                    }
                }
            }

            Pass4GapOutput {
                tier_p4,
                paths: found,
            }
        };

        for &s in &task.local_cn1_win {
            loc_win.unset(s);
        }
        res
    }
}

pub fn run_graph_engine(init_path: &Path, threads: usize) -> Result<()> {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()
        .context("build rayon threadpool for graph-engine")?;

    let mut engine = GraphEngine::load_init(init_path)?;

    let stdin = io::stdin();
    let stdout = io::stdout();
    let mut r = BufReader::with_capacity(1 << 16, stdin.lock());
    let mut w = BufWriter::with_capacity(1 << 16, stdout.lock());

    // Ready handshake byte (0x01)
    write_u8(&mut w, 1)?;
    w.flush()?;

    loop {
        let mut cmd_buf = [0u8; 1];
        match r.read_exact(&mut cmd_buf) {
            Ok(()) => {}
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => break,
            Err(e) => return Err(e.into()),
        }
        let cmd = cmd_buf[0];
        match cmd {
            CMD_QUIT => break,
            CMD_SYNC_STATE => {
                let n_placed = read_u32(&mut r)? as usize;
                let mut placed = Vec::with_capacity(n_placed);
                for _ in 0..n_placed {
                    let s = read_u32(&mut r)?;
                    let c = read_u32(&mut r)?;
                    placed.push((s, c));
                }
                let n_unp = read_u32(&mut r)? as usize;
                let mut unp = Vec::with_capacity(n_unp);
                for _ in 0..n_unp {
                    unp.push(read_u32(&mut r)?);
                }
                engine.sync_state(&placed, &unp);
                write_u8(&mut w, 1)?;
                w.flush()?;
            }
            CMD_SET_CHR => {
                let n_chr = read_u32(&mut r)? as usize;
                engine.chr_mask.clear();
                engine.chr_cn1_mask.clear();
                for _ in 0..n_chr {
                    let s = read_u32(&mut r)?;
                    let su = s as usize;
                    if su < engine.n_segs {
                        engine.chr_mask.set(s);
                        if !engine.is_redundant[su] && engine.seg_cn[su] == 1 {
                            engine.chr_cn1_mask.set(s);
                        }
                    }
                }
                write_u8(&mut w, 1)?;
                w.flush()?;
            }
            CMD_SYNC_HF => {
                let n_objs = read_u32(&mut r)? as usize;
                engine.hf_obj_grp.clear();
                engine.hf_chr_len.clear();
                engine.hf_obj_grp.reserve(n_objs);
                engine.hf_chr_len.reserve(n_objs);
                for _ in 0..n_objs {
                    engine.hf_obj_grp.push(read_u32(&mut r)?);
                    engine.hf_chr_len.push(read_i64(&mut r)?);
                }
                engine.hf_solo.fill(false);
                let n_solo = read_u32(&mut r)? as usize;
                for _ in 0..n_solo {
                    let s = read_u32(&mut r)? as usize;
                    if s < engine.n_segs {
                        engine.hf_solo[s] = true;
                    }
                }
                for v in &mut engine.hf_places {
                    v.clear();
                }
                let n_p_segs = read_u32(&mut r)? as usize;
                for _ in 0..n_p_segs {
                    let s = read_u32(&mut r)? as usize;
                    let cnt = read_u32(&mut r)? as usize;
                    let mut lst = Vec::with_capacity(cnt);
                    for _ in 0..cnt {
                        let o = read_u32(&mut r)?;
                        let f = read_f64(&mut r)?;
                        lst.push((o, f));
                    }
                    if s < engine.n_segs {
                        engine.hf_places[s] = lst;
                    }
                }
                write_u8(&mut w, 1)?;
                w.flush()?;
            }
            CMD_SET_HF_CTX => {
                engine.hf_cur_obj = read_u32(&mut r)?;
                engine.hf_cur_grp = read_u32(&mut r)?;
                engine.hf_cur_frac = read_f64(&mut r)?;
                let n_win = read_u32(&mut r)? as usize;
                engine.hf_win_mask.clear();
                for _ in 0..n_win {
                    engine.hf_win_mask.set(read_u32(&mut r)?);
                }
                write_u8(&mut w, 1)?;
                w.flush()?;
            }
            CMD_CLASSIFY_BRIDGE_BATCH => {
                let flags = read_u8(&mut r)?;
                let has_chr_override = (flags & 1) != 0;
                let has_chr_excl = (flags & 2) != 0;
                let has_chr_incl = (flags & 4) != 0;
                let mut ov_chr_mask = None;
                let mut ov_chr_cn1_mask = None;
                if has_chr_override {
                    let n_c = read_u32(&mut r)? as usize;
                    let mut cm = BitMask::new(engine.n_segs);
                    let mut c1 = BitMask::new(engine.n_segs);
                    for _ in 0..n_c {
                        let s = read_u32(&mut r)?;
                        let su = s as usize;
                        if su < engine.n_segs {
                            cm.set(s);
                            if !engine.is_redundant[su] && engine.seg_cn[su] == 1 {
                                c1.set(s);
                            }
                        }
                    }
                    ov_chr_mask = Some(cm);
                    ov_chr_cn1_mask = Some(c1);
                }
                let mut saved_excl: Vec<(u32, bool, bool)> = Vec::new();
                if has_chr_excl {
                    let n_excl = read_u32(&mut r)? as usize;
                    saved_excl.reserve(n_excl);
                    for _ in 0..n_excl {
                        let s = read_u32(&mut r)?;
                        if let (Some(cm), Some(c1)) = (ov_chr_mask.as_mut(), ov_chr_cn1_mask.as_mut())
                        {
                            cm.unset(s);
                            c1.unset(s);
                        } else {
                            let was_m = engine.chr_mask.contains(s);
                            let was_1 = engine.chr_cn1_mask.contains(s);
                            if was_m || was_1 {
                                saved_excl.push((s, was_m, was_1));
                                engine.chr_mask.unset(s);
                                engine.chr_cn1_mask.unset(s);
                            }
                        }
                    }
                }
                let mut saved_incl: Vec<(u32, bool, bool)> = Vec::new();
                if has_chr_incl {
                    let n_incl = read_u32(&mut r)? as usize;
                    saved_incl.reserve(n_incl);
                    for _ in 0..n_incl {
                        let s = read_u32(&mut r)?;
                        let su = s as usize;
                        if su >= engine.n_segs {
                            continue;
                        }
                        let is_c1 = !engine.is_redundant[su] && engine.seg_cn[su] == 1;
                        if let (Some(cm), Some(c1)) = (ov_chr_mask.as_mut(), ov_chr_cn1_mask.as_mut())
                        {
                            cm.set(s);
                            if is_c1 {
                                c1.set(s);
                            }
                        } else {
                            let was_m = engine.chr_mask.contains(s);
                            let was_1 = engine.chr_cn1_mask.contains(s);
                            let add_m = !was_m;
                            let add_1 = is_c1 && !was_1;
                            if add_m || add_1 {
                                saved_incl.push((s, add_m, add_1));
                                if add_m {
                                    engine.chr_mask.set(s);
                                }
                                if add_1 {
                                    engine.chr_cn1_mask.set(s);
                                }
                            }
                        }
                    }
                }

                let n_q = read_u32(&mut r)? as usize;
                {
                    let cm_ref = ov_chr_mask.as_ref().unwrap_or(&engine.chr_mask);
                    let c1_ref = ov_chr_cn1_mask.as_ref().unwrap_or(&engine.chr_cn1_mask);
                    let hf_ctx = HfCtx {
                        obj_id: engine.hf_cur_obj,
                        obj_grp_id: engine.hf_cur_grp,
                        chr_len: engine
                            .hf_chr_len
                            .get(engine.hf_cur_obj as usize)
                            .copied()
                            .unwrap_or(0),
                        gap_frac: engine.hf_cur_frac,
                        local_cn1_win: &engine.hf_win_mask,
                    };

                    for _ in 0..n_q {
                        let h1 = read_u32(&mut r)?;
                        let h2 = read_u32(&mut r)?;
                        let max_br_hops = read_u32(&mut r)?;
                        let allow_phys = read_u8(&mut r)? != 0;
                        let max_br_bp = read_i64(&mut r)?;
                        let use_hf = read_u8(&mut r)? != 0;
                        let want_mids = read_u8(&mut r)? != 0;

                        let (tier, nrs) = engine.classify_bridge_link(
                            h1,
                            h2,
                            cm_ref,
                            c1_ref,
                            max_br_hops,
                            allow_phys,
                            max_br_bp,
                            if use_hf { Some(&hf_ctx) } else { None },
                        );
                        write_u8(&mut w, tier)?;
                        if want_mids {
                            let sl = nrs.as_slice();
                            write_u32(&mut w, sl.len() as u32)?;
                            for &s in sl {
                                write_u32(&mut w, s)?;
                            }
                        }
                    }
                }
                for (s, added_m, added_1) in saved_incl {
                    if added_m {
                        engine.chr_mask.unset(s);
                    }
                    if added_1 {
                        engine.chr_cn1_mask.unset(s);
                    }
                }
                for (s, was_m, was_1) in saved_excl {
                    if was_m {
                        engine.chr_mask.set(s);
                    }
                    if was_1 {
                        engine.chr_cn1_mask.set(s);
                    }
                }
                w.flush()?;
            }
            CMD_WINDOW_REPAIR_BATCH => {
                let max_win = read_u32(&mut r)? as usize;
                let backbone_bp = read_i64(&mut r)?;
                let max_single_flip_bp = read_i64(&mut r)?;
                let has_evidence = read_u8(&mut r)? != 0;
                let n_tasks = read_u32(&mut r)? as usize;
                let mut tasks = Vec::with_capacity(n_tasks);

                for _ in 0..n_tasks {
                    let n_chr = read_u32(&mut r)? as usize;
                    let mut chr_segs = Vec::with_capacity(n_chr);
                    for _ in 0..n_chr {
                        chr_segs.push(read_u32(&mut r)?);
                    }
                    let n_ctgs = read_u32(&mut r)? as usize;
                    let mut ctgs = Vec::with_capacity(n_ctgs);
                    for _ in 0..n_ctgs {
                        let len = read_i64(&mut r)?;
                        let en0 = read_u32(&mut r)?;
                        let en1 = read_u32(&mut r)?;
                        let ex0 = read_u32(&mut r)?;
                        let ex1 = read_u32(&mut r)?;
                        let le = read_i32(&mut r)?;
                        let re = read_i32(&mut r)?;
                        ctgs.push(CtgMeta {
                            len,
                            en_h: [en0, en1],
                            ex_h: [ex0, ex1],
                            en_e: [le, re],
                            ex_e: [re, le],
                        });
                    }
                    let n_sig = read_u32(&mut r)? as usize;
                    let mut end_pair_sig = HashMap::with_capacity(n_sig);
                    for _ in 0..n_sig {
                        let e1 = read_u32(&mut r)?;
                        let e2 = read_u32(&mut r)?;
                        let sf = read_f64(&mut r)?;
                        let sh = read_f64(&mut r)?;
                        let pk = if e1 <= e2 { (e1, e2) } else { (e2, e1) };
                        end_pair_sig.insert(pk, (sf, sh));
                    }
                    tasks.push(WindowTask {
                        chr_segs,
                        ctgs,
                        end_pair_sig,
                    });
                }

                let results: Vec<Vec<WindowMove>> = pool.install(|| {
                    tasks
                        .par_iter()
                        .map(|t| {
                            engine.run_window_repair_one(
                                t,
                                max_win,
                                backbone_bp,
                                max_single_flip_bp,
                                has_evidence,
                            )
                        })
                        .collect()
                });

                write_u32(&mut w, results.len() as u32)?;
                for moves in results {
                    write_u32(&mut w, moves.len() as u32)?;
                    for mv in moves {
                        write_u32(&mut w, mv.start_s)?;
                        write_u8(&mut w, mv.seq.len() as u8)?;
                        for &(pk, po) in &mv.seq {
                            write_u8(&mut w, pk)?;
                            write_u8(&mut w, po)?;
                        }
                    }
                }
                w.flush()?;
            }
            CMD_ENUM_PATHS_BATCH => {
                let mode = read_u8(&mut r)?; // 0 = Pass 3a (red-only), 1 = Pass 3b (capacitated)
                let max_hops = read_u32(&mut r)?;
                let max_red_only_hops = read_u32(&mut r)?;
                let max_added_bp = read_i64(&mut r)?;

                let n_objs = read_u32(&mut r)? as usize;
                let mut obj_chr_masks = Vec::with_capacity(n_objs);
                for _ in 0..n_objs {
                    let n_c = read_u32(&mut r)? as usize;
                    let mut cm = BitMask::new(engine.n_segs);
                    for _ in 0..n_c {
                        cm.set(read_u32(&mut r)?);
                    }
                    obj_chr_masks.push(cm);
                }

                let n_gaps = read_u32(&mut r)? as usize;
                let mut gap_tasks = Vec::with_capacity(n_gaps);
                for _ in 0..n_gaps {
                    let obj_idx = read_u32(&mut r)? as usize;
                    let lh = read_u32(&mut r)?;
                    let rh = read_u32(&mut r)?;
                    let n_loc = read_u32(&mut r)? as usize;
                    let mut local_cn1_win = Vec::with_capacity(n_loc);
                    for _ in 0..n_loc {
                        local_cn1_win.push(read_u32(&mut r)?);
                    }
                    gap_tasks.push(EnumGapTask {
                        obj_idx,
                        lh,
                        rh,
                        local_cn1_win,
                    });
                }

                let outputs: Vec<EnumGapOutput> = pool.install(|| {
                    gap_tasks
                        .par_iter()
                        .map(|t| {
                            if mode == 0 {
                                engine.run_enum_gap_pass3a(
                                    t.lh,
                                    t.rh,
                                    max_red_only_hops,
                                    max_added_bp,
                                )
                            } else {
                                engine.run_enum_gap_pass3b(
                                    t,
                                    &obj_chr_masks[t.obj_idx],
                                    max_hops,
                                    max_red_only_hops,
                                    max_added_bp,
                                )
                            }
                        })
                        .collect()
                });

                write_u32(&mut w, outputs.len() as u32)?;
                for out in outputs {
                    write_u8(&mut w, out.tier_bp_hop)?;
                    write_u8(&mut w, out.is_ext_hop)?;
                    write_u32(&mut w, out.paths.len() as u32)?;
                    for p in out.paths {
                        write_u32(&mut w, p.mids.len() as u32)?;
                        for &(mh, tov) in &p.mids {
                            write_u32(&mut w, mh)?;
                            write_i64(&mut w, tov)?;
                        }
                        write_i64(&mut w, p.target_ov)?;
                        write_i64(&mut w, p.added_bp)?;
                    }
                }
                w.flush()?;
            }
            CMD_ENUM_PASS4_BATCH => {
                let max_added_bp = read_i64(&mut r)?;
                let max_relocate_bp = read_i64(&mut r)?;

                let n_unpl = read_u32(&mut r)? as usize;
                let mut unpl_base_ok = BitMask::new(engine.n_segs);
                for _ in 0..n_unpl {
                    unpl_base_ok.set(read_u32(&mut r)?);
                }
                let n_deg22 = read_u32(&mut r)? as usize;
                let mut t3_deg22_ok = BitMask::new(engine.n_segs);
                for _ in 0..n_deg22 {
                    t3_deg22_ok.set(read_u32(&mut r)?);
                }

                let n_objs = read_u32(&mut r)? as usize;
                let mut obj_ctxs = Vec::with_capacity(n_objs);
                for _ in 0..n_objs {
                    let obj_hf_id = read_u32(&mut r)?;
                    let obj_grp_id = read_u32(&mut r)?;
                    let chr_len = engine
                        .hf_chr_len
                        .get(obj_hf_id as usize)
                        .copied()
                        .unwrap_or(0);
                    let n_chr = read_u32(&mut r)? as usize;
                    let mut chr_mask = BitMask::new(engine.n_segs);
                    for _ in 0..n_chr {
                        chr_mask.set(read_u32(&mut r)?);
                    }
                    let n_fok = read_u32(&mut r)? as usize;
                    let mut float_ok_mask = BitMask::new(engine.n_segs);
                    for _ in 0..n_fok {
                        float_ok_mask.set(read_u32(&mut r)?);
                    }
                    let n_cd = read_u32(&mut r)? as usize;
                    let mut cn_dup_ok_mask = BitMask::new(engine.n_segs);
                    for _ in 0..n_cd {
                        cn_dup_ok_mask.set(read_u32(&mut r)?);
                    }
                    let n_af = read_u32(&mut r)? as usize;
                    let mut avail_float_mask = BitMask::new(engine.n_segs);
                    for _ in 0..n_af {
                        avail_float_mask.set(read_u32(&mut r)?);
                    }
                    obj_ctxs.push(Pass4ObjCtx {
                        obj_hf_id,
                        obj_grp_id,
                        chr_len,
                        chr_mask,
                        float_ok_mask,
                        cn_dup_ok_mask,
                        avail_float_mask,
                    });
                }

                let n_gaps = read_u32(&mut r)? as usize;
                let mut gap_tasks = Vec::with_capacity(n_gaps);
                for _ in 0..n_gaps {
                    let obj_idx = read_u32(&mut r)? as usize;
                    let lh = read_u32(&mut r)?;
                    let rh = read_u32(&mut r)?;
                    let gap_frac = read_f64(&mut r)?;
                    let n_loc = read_u32(&mut r)? as usize;
                    let mut local_cn1_win = Vec::with_capacity(n_loc);
                    for _ in 0..n_loc {
                        local_cn1_win.push(read_u32(&mut r)?);
                    }
                    gap_tasks.push(Pass4GapTask {
                        obj_idx,
                        lh,
                        rh,
                        gap_frac,
                        local_cn1_win,
                    });
                }

                let outputs: Vec<Pass4GapOutput> = pool.install(|| {
                    gap_tasks
                        .par_iter()
                        .map_init(
                            || BitMask::new(engine.n_segs),
                            |loc_win, t| {
                                engine.run_enum_gap_pass4(
                                    t,
                                    &obj_ctxs[t.obj_idx],
                                    &unpl_base_ok,
                                    &t3_deg22_ok,
                                    max_added_bp,
                                    max_relocate_bp,
                                    loc_win,
                                )
                            },
                        )
                        .collect()
                });

                write_u32(&mut w, outputs.len() as u32)?;
                for out in outputs {
                    write_u8(&mut w, out.tier_p4)?;
                    write_u32(&mut w, out.paths.len() as u32)?;
                    for p in out.paths {
                        write_u32(&mut w, p.mids.len() as u32)?;
                        for &(mh, tov) in &p.mids {
                            write_u32(&mut w, mh)?;
                            write_i64(&mut w, tov)?;
                        }
                        write_i64(&mut w, p.target_ov)?;
                        write_i64(&mut w, p.added_bp)?;
                    }
                }
                w.flush()?;
            }
            other => bail!("unknown graph-engine command byte: {}", other),
        }
    }

    Ok(())
}

fn read_adj_u32_sorted<R: Read>(r: &mut R, n_segs: usize) -> Result<Vec<Vec<u32>>> {
    let mut out = Vec::with_capacity(n_segs);
    for _ in 0..n_segs {
        let deg = read_u32(r)? as usize;
        let mut lst = Vec::with_capacity(deg);
        for _ in 0..deg {
            lst.push(read_u32(r)?);
        }
        lst.sort_unstable();
        out.push(lst);
    }
    Ok(out)
}

#[inline]
fn read_u8<R: Read>(r: &mut R) -> Result<u8> {
    let mut b = [0u8; 1];
    r.read_exact(&mut b)?;
    Ok(b[0])
}

#[inline]
fn read_u32<R: Read>(r: &mut R) -> Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

#[inline]
fn read_i32<R: Read>(r: &mut R) -> Result<i32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(i32::from_le_bytes(b))
}

#[inline]
fn read_i64<R: Read>(r: &mut R) -> Result<i64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(i64::from_le_bytes(b))
}

#[inline]
fn read_f64<R: Read>(r: &mut R) -> Result<f64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(f64::from_le_bytes(b))
}

#[inline]
fn write_u8<W: Write>(w: &mut W, v: u8) -> Result<()> {
    w.write_all(&[v])?;
    Ok(())
}

#[inline]
fn write_u32<W: Write>(w: &mut W, v: u32) -> Result<()> {
    w.write_all(&v.to_le_bytes())?;
    Ok(())
}

#[inline]
fn write_i64<W: Write>(w: &mut W, v: i64) -> Result<()> {
    w.write_all(&v.to_le_bytes())?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_test_engine(n_segs: usize) -> GraphEngine {
        GraphEngine {
            n_segs,
            ploidy: 4,
            max_added_bp: 250_000,
            seg_len: vec![100_000; n_segs],
            seg_cn: vec![1; n_segs],
            raw_comp_id: vec![0; n_segs],
            is_redundant: vec![false; n_segs],
            hf_max_copies: vec![4; n_segs],
            t3_rd_ok: vec![true; n_segs],
            has_in_edge: vec![true; n_segs * 2],
            raw_adj: vec![Vec::new(); n_segs * 2],
            short_red_adj: vec![Vec::new(); n_segs * 2],
            allelic_nb: vec![Vec::new(); n_segs],
            allelic_nb_nophys: vec![Vec::new(); n_segs],
            allelic_nb_strict_nophys: vec![Vec::new(); n_segs],
            placed_counts: vec![0; n_segs],
            unp_avail: vec![false; n_segs],
            rem_cap: vec![0; n_segs],
            hf_obj_grp: vec![0, 0],
            hf_chr_len: vec![10_000_000, 10_000_000],
            hf_solo: vec![false; n_segs],
            hf_places: vec![Vec::new(); n_segs],
            chr_mask: BitMask::new(n_segs),
            chr_cn1_mask: BitMask::new(n_segs),
            hf_win_mask: BitMask::new(n_segs),
            hf_cur_obj: 0,
            hf_cur_grp: 0,
            hf_cur_frac: 0.5,
        }
    }

    #[inline]
    fn h_plus(s: u32) -> u32 {
        s << 1
    }

    #[inline]
    fn h_minus(s: u32) -> u32 {
        (s << 1) | 1
    }

    #[test]
    fn test_classify_bridge_tiers_and_homolog_flow() {
        // 0+ -> 2+ -> 1+ where 2 is unplaced CN=1 (tier 2)
        // 0+ -> 3+ -> 1+ where 3 is CN=2 spare (tier 1)
        // 0+ -> 4+ -> 1+ where 4 is placed on sibling homolog obj=1 (tier 1 only with HF)
        let mut eng = make_test_engine(5);
        eng.seg_cn[3] = 2;
        eng.raw_adj[h_plus(0) as usize].push((h_plus(2), 1000));
        eng.raw_adj[h_plus(2) as usize].push((h_plus(1), 1000));
        eng.raw_adj[h_plus(0) as usize].push((h_plus(3), 1000));
        eng.raw_adj[h_plus(3) as usize].push((h_plus(1), 1000));
        eng.raw_adj[h_plus(0) as usize].push((h_plus(4), 1000));
        eng.raw_adj[h_plus(4) as usize].push((h_plus(1), 1000));

        eng.sync_state(&[(0, 1), (1, 1), (3, 1), (4, 1)], &[2]);
        let mut cm = BitMask::new(5);
        let mut c1 = BitMask::new(5);
        cm.set(0);
        cm.set(1);
        c1.set(0);
        c1.set(1);

        let (t, nrs) = eng.classify_bridge_link(h_plus(0), h_plus(1), &cm, &c1, 5, true, -1, None);
        assert_eq!(t, 2);
        assert_eq!(nrs.as_slice(), &[2]);

        // Consume 2 -> falls back to CN=2 spare segment 3 (tier 1)
        eng.sync_state(&[(0, 1), (1, 1), (2, 1), (3, 1), (4, 1)], &[]);
        let (t2, nrs2) = eng.classify_bridge_link(h_plus(0), h_plus(1), &cm, &c1, 5, true, -1, None);
        assert_eq!(t2, 1);
        assert_eq!(nrs2.as_slice(), &[3]);

        // Saturate 3 -> no standard link, but HF unlocks 4 placed on sibling obj=1 at pos 0.52
        eng.sync_state(&[(0, 1), (1, 1), (2, 1), (3, 2), (4, 1)], &[]);
        eng.hf_places[4] = vec![(1, 0.52)];
        let (t3, _) = eng.classify_bridge_link(h_plus(0), h_plus(1), &cm, &c1, 10, true, 250_000, None);
        assert_eq!(t3, 0);

        let win = BitMask::new(5);
        let hf = HfCtx {
            obj_id: 0,
            obj_grp_id: 0,
            chr_len: 10_000_000,
            gap_frac: 0.50,
            local_cn1_win: &win,
        };
        let (t4, nrs4) =
            eng.classify_bridge_link(h_plus(0), h_plus(1), &cm, &c1, 10, true, 250_000, Some(&hf));
        assert_eq!(t4, 1);
        assert_eq!(nrs4.as_slice(), &[4]);
    }

    #[test]
    fn test_window_repair_flips_and_reorders_with_capacity() {
        // True order: 0+ -> 2- -> 1+ -> 3+
        // Initial order: [0+, 1+, 2+, 3+]
        // Links: 0+ -> 2- (short_red, tier 3), 2- -> 1+ (via unplaced 4, tier 2), 1+ -> 3+ (short_red, tier 3)
        let mut eng = make_test_engine(5);
        eng.raw_adj[h_plus(0) as usize].push((h_minus(2), 1000));
        eng.short_red_adj[h_plus(0) as usize].push(h_minus(2));
        eng.raw_adj[h_minus(2) as usize].push((h_plus(4), 1000));
        eng.raw_adj[h_plus(4) as usize].push((h_plus(1), 1000));
        eng.raw_adj[h_plus(1) as usize].push((h_plus(3), 1000));
        eng.short_red_adj[h_plus(1) as usize].push(h_plus(3));
        eng.sync_state(&[(0, 1), (1, 1), (2, 1), (3, 1)], &[4]);

        let make_ctg = |s: u32| CtgMeta {
            len: 200_000,
            en_h: [h_plus(s), h_minus(s)],
            ex_h: [h_plus(s), h_minus(s)],
            en_e: [(s << 1) as i32, ((s << 1) | 1) as i32],
            ex_e: [((s << 1) | 1) as i32, (s << 1) as i32],
        };
        let task = WindowTask {
            chr_segs: vec![0, 1, 2, 3],
            ctgs: vec![make_ctg(0), make_ctg(1), make_ctg(2), make_ctg(3)],
            end_pair_sig: HashMap::new(),
        };

        let moves = eng.run_window_repair_one(&task, 6, 2_500_000, 2_000_000, false);
        assert_eq!(moves.len(), 1);
        assert_eq!(moves[0].start_s, 0);
        assert_eq!(moves[0].seq, vec![(0, 0), (2, 1), (1, 0), (3, 0)]);
    }

    #[test]
    fn test_window_repair_giant_backbone_barrier_blocks_leapfrog() {
        // Initial order: [0 (500k), 1 (10M giant barrier), 2 (500k), 3 (500k)]
        // Spurious repeat-hub short_red links try to teleport 0 across the 10M barrier 1
        // to sit between 2 and 3 (1+ -> 2+, 2+ -> 0-, 0- -> 3+). Barrier must block crossing 1,
        // while still allowing local flip of 3 on the right side of barrier 1 (2+ -> 3-).
        let mut eng = make_test_engine(4);
        eng.raw_adj[h_plus(1) as usize].push((h_plus(2), 1000));
        eng.short_red_adj[h_plus(1) as usize].push(h_plus(2));
        eng.raw_adj[h_plus(2) as usize].push((h_minus(0), 1000));
        eng.short_red_adj[h_plus(2) as usize].push(h_minus(0));
        eng.raw_adj[h_minus(0) as usize].push((h_plus(3), 1000));
        eng.short_red_adj[h_minus(0) as usize].push(h_plus(3));
        // Genuine local flip on the right side of the barrier: 2+ -> 3-
        eng.raw_adj[h_plus(2) as usize].push((h_minus(3), 1000));
        eng.short_red_adj[h_plus(2) as usize].push(h_minus(3));
        eng.sync_state(&[(0, 1), (1, 1), (2, 1), (3, 1)], &[]);

        let make_ctg = |s: u32, len: i64| CtgMeta {
            len,
            en_h: [h_plus(s), h_minus(s)],
            ex_h: [h_plus(s), h_minus(s)],
            en_e: [(s << 1) as i32, ((s << 1) | 1) as i32],
            ex_e: [((s << 1) | 1) as i32, (s << 1) as i32],
        };
        let task = WindowTask {
            chr_segs: vec![0, 1, 2, 3],
            ctgs: vec![
                make_ctg(0, 500_000),
                make_ctg(1, 10_000_000),
                make_ctg(2, 500_000),
                make_ctg(3, 500_000),
            ],
            end_pair_sig: HashMap::new(),
        };

        let moves = eng.run_window_repair_one(&task, 6, 2_500_000, 2_000_000, false);
        assert_eq!(moves.len(), 1);
        // Contig 0 stays at slot 0, barrier 1 stays at slot 1, and local flip of 3 still succeeds!
        assert_eq!(moves[0].seq, vec![(0, 0), (1, 0), (2, 0), (3, 1)]);
    }

    #[test]
    fn test_enum_paths_pass3b_tiers_and_lex_order() {
        // 0+ -> 2+ -> 1+ and 0+ -> 3+ -> 1+ (both unplaced CN=1, equal bp -> 2 before 3)
        let mut eng = make_test_engine(4);
        eng.raw_adj[h_plus(0) as usize].push((h_plus(3), 1000));
        eng.raw_adj[h_plus(3) as usize].push((h_plus(1), 1000));
        eng.raw_adj[h_plus(0) as usize].push((h_plus(2), 1000));
        eng.raw_adj[h_plus(2) as usize].push((h_plus(1), 1000));
        eng.sync_state(&[(0, 1), (1, 1)], &[2, 3]);

        let mut cm = BitMask::new(4);
        cm.set(0);
        cm.set(1);
        let task = EnumGapTask {
            obj_idx: 0,
            lh: h_plus(0),
            rh: h_plus(1),
            local_cn1_win: vec![0, 1],
        };
        let out = eng.run_enum_gap_pass3b(&task, &cm, 6, 8, 250_000);
        assert_eq!(out.is_ext_hop, 0);
        assert_eq!(out.tier_bp_hop, 0);
        assert_eq!(out.paths.len(), 2);
        assert_eq!(out.paths[0].mids, vec![(h_plus(2), 1000)]);
        assert_eq!(out.paths[1].mids, vec![(h_plus(3), 1000)]);
    }
}

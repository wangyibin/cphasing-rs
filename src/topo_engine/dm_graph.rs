use anyhow::{Context, Result, bail};
use hashbrown::{HashMap, HashSet};
use rayon::prelude::*;
use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;

const CMD_MULTIHOP_BATCH: u8 = 1;
const CMD_RUN_L2B: u8 = 2;
const CMD_QUIT: u8 = 255;

const MAX_DM_HOPS: usize = 12;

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
    fn contains(&self, idx: u32) -> bool {
        let i = idx as usize;
        let w = i >> 6;
        w < self.words.len() && ((self.words[w] >> (i & 63)) & 1) != 0
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Rec {
    u: u32,
    cs: i64,
    ce: i64,
    ori: u8, // 0 = '+', 1 = '-'
}

#[derive(Clone, Copy)]
struct MidStep {
    u: u32,
    ori: u8,
    ov: i64,
}

#[derive(Clone)]
struct MultihopHit {
    target_tip: u32,
    hop: u8,
    net_added_bp: i64,
    last_ov: i64,
    mids_len: u8,
    mids: [MidStep; MAX_DM_HOPS],
}

#[derive(Clone)]
struct MultihopQuery {
    start_tip: u32,
    extra_blocked: Vec<u32>,
    extra_virt_blocked: Vec<u32>,
    virt_same_as_extra: bool,
}

#[derive(Clone)]
struct BfsNode {
    cu: u32,
    c_out: u8, // 0 = 'L', 1 = 'R'
    h: u8,
    end_pos: i64,
    mids_len: u8,
    mids: [MidStep; MAX_DM_HOPS],
    seen_len: u8,
    seen_u: [u32; MAX_DM_HOPS + 1],
    emit_ok: bool,
}

impl BfsNode {
    #[inline]
    fn seen_contains(&self, u: u32) -> bool {
        self.seen_u[..self.seen_len as usize].contains(&u)
    }
}

struct L2bHit {
    i: usize,
    j: usize,
    flip_i: bool,
    flip_j: bool,
    mids_len: u8,
    mids: [MidStep; MAX_DM_HOPS],
    end_ov: i64,
}

struct L2bResult {
    closed_2b: u32,
    l2_multihop_intra: u32,
    l2_multihop_unitigs: u32,
    l2_virtual_ov_intra: u32,
    changed_scafs: Vec<(u32, Vec<Vec<Rec>>)>,
}

struct DmEngine {
    n_segs: usize,
    ploidy: i32,
    hap_depth: f64,
    rd_min_frac: f64,
    has_utg_rd: bool,
    seg_len: Vec<i64>,
    utg_rd: Vec<f64>,
    utg_cn: Vec<i32>,
    utg_deg: Vec<u32>,
    init_red_mask: BitMask,
    dir_adj_ov: Vec<Vec<(u32, i64)>>, // tip = (u << 1) | side (0=L, 1=R)
    al_nb_loc: Vec<Vec<u32>>,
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

fn read_u32_vec<R: Read>(r: &mut R) -> Result<Vec<u32>> {
    let n = read_u32(r)? as usize;
    if n == 0 {
        return Ok(Vec::new());
    }
    let mut raw = vec![0u8; n * 4];
    r.read_exact(&mut raw)?;
    let mut out = Vec::with_capacity(n);
    for ch in raw.chunks_exact(4) {
        out.push(u32::from_le_bytes([ch[0], ch[1], ch[2], ch[3]]));
    }
    Ok(out)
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

impl DmEngine {
    fn from_init_file(path: &Path) -> Result<Self> {
        let f = File::open(path).with_context(|| format!("open dm-engine init {}", path.display()))?;
        let mut r = BufReader::with_capacity(1 << 20, f);

        let n_segs = read_u32(&mut r)? as usize;
        let ploidy = read_i32(&mut r)?;
        let hap_depth = read_f64(&mut r)?;
        let rd_min_frac = read_f64(&mut r)?;
        let has_utg_rd = read_u8(&mut r)? != 0;

        let mut seg_len = vec![0i64; n_segs];
        let mut utg_rd = vec![0.0f64; n_segs];
        let mut utg_cn = vec![0i32; n_segs];
        let mut utg_deg = vec![0u32; n_segs];
        let mut init_red_mask = BitMask::new(n_segs);

        for u in 0..n_segs {
            seg_len[u] = read_i64(&mut r)?;
            utg_rd[u] = read_f64(&mut r)?;
            utg_cn[u] = read_i32(&mut r)?;
            utg_deg[u] = read_u32(&mut r)?;
            let is_red = read_u8(&mut r)? != 0;
            if is_red {
                init_red_mask.set(u as u32);
            }
        }

        let mut dir_adj_ov = vec![Vec::new(); n_segs * 2];
        for tip in 0..(n_segs * 2) {
            let deg = read_u32(&mut r)? as usize;
            if deg > 0 {
                let mut edges = Vec::with_capacity(deg);
                for _ in 0..deg {
                    let nb_tip = read_u32(&mut r)?;
                    let ov = read_i64(&mut r)?;
                    edges.push((nb_tip, ov));
                }
                dir_adj_ov[tip] = edges;
            }
        }

        let mut al_nb_loc = vec![Vec::new(); n_segs];
        for u in 0..n_segs {
            al_nb_loc[u] = read_u32_vec(&mut r)?;
        }

        Ok(Self {
            n_segs,
            ploidy,
            hap_depth,
            rd_min_frac,
            has_utg_rd,
            seg_len,
            utg_rd,
            utg_cn,
            utg_deg,
            init_red_mask,
            dir_adj_ov,
            al_nb_loc,
        })
    }

    #[inline]
    fn est_cn(&self, active_cn: &[i32], u: u32) -> i32 {
        let ui = u as usize;
        if ui < active_cn.len() && active_cn[ui] > 0 {
            let cn = active_cn[ui];
            return if self.ploidy > 0 { cn.min(self.ploidy) } else { cn };
        }
        if self.hap_depth > 0.0 && ui < self.utg_rd.len() && self.utg_rd[ui] > 0.0 {
            let cn = (self.utg_rd[ui] / self.hap_depth).round_ties_even() as i32;
            let cn = cn.max(1);
            return if self.ploidy > 0 { cn.min(self.ploidy) } else { cn };
        }
        1
    }

    #[inline]
    fn passes_rd(&self, u: u32) -> bool {
        if self.hap_depth <= 0.0 || !self.has_utg_rd {
            return true;
        }
        let ui = u as usize;
        let rd = if ui < self.utg_rd.len() { self.utg_rd[ui] } else { 0.0 };
        rd >= self.rd_min_frac * self.hap_depth
    }

    #[inline]
    fn trim_join_safe_rec(&self, prev: Rec, next: Rec, raw_ov: i64) -> Rec {
        let p_len = if (prev.u as usize) < self.seg_len.len() {
            self.seg_len[prev.u as usize]
        } else {
            prev.ce
        };
        let n_len = if (next.u as usize) < self.seg_len.len() {
            self.seg_len[next.u as usize]
        } else {
            next.ce
        };
        let prev_exit_trim = if prev.ori == 0 { p_len - prev.ce } else { prev.cs - 1 };
        let next_entry_trim = if next.ori == 0 { next.cs - 1 } else { n_len - next.ce };
        let rem_ov = (raw_ov - prev_exit_trim.max(0) - next_entry_trim.max(0)).max(0);
        if rem_ov > 0 && (next.ce - next.cs + 1) > rem_ov {
            if next.ori == 0 {
                Rec {
                    u: next.u,
                    cs: next.cs + rem_ov,
                    ce: next.ce,
                    ori: next.ori,
                }
            } else {
                Rec {
                    u: next.u,
                    cs: next.cs,
                    ce: next.ce - rem_ov,
                    ori: next.ori,
                }
            }
        } else {
            next
        }
    }

    #[inline]
    fn ctg_len(ctg: &[Rec]) -> i64 {
        let mut tot = 0i64;
        for r in ctg {
            tot += r.ce - r.cs + 1;
        }
        tot
    }

    #[inline]
    fn tip_l(ctg: &[Rec]) -> u32 {
        let r = ctg[0];
        (r.u << 1) | (r.ori as u32)
    }

    #[inline]
    fn tip_r(ctg: &[Rec]) -> u32 {
        let r = ctg[ctg.len() - 1];
        (r.u << 1) | ((1 - r.ori) as u32)
    }

    #[inline]
    fn rev_ctg(ctg: &[Rec]) -> Vec<Rec> {
        ctg.iter()
            .rev()
            .map(|r| Rec {
                u: r.u,
                cs: r.cs,
                ce: r.ce,
                ori: 1 - r.ori,
            })
            .collect()
    }

    #[inline]
    fn is_bb_ctg(ctg: &[Rec], has_bb_set: bool, bb_mask: &BitMask) -> bool {
        if has_bb_set {
            ctg.iter().any(|r| bb_mask.contains(r.u))
        } else {
            Self::ctg_len(ctg) > 120_000
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn find_multihop_one(
        &self,
        q: &MultihopQuery,
        red_mask: Option<&BitMask>,
        target_mask: &BitMask,
        base_blocked: &BitMask,
        emit_extra: Option<&BitMask>,
        base_virt_blocked: Option<&BitMask>,
        max_hops: u8,
        max_deg: u32,
        max_added_bp: i64,
        max_pops: u32,
        allow_virtual_all: bool,
        max_virt_deg: u32,
    ) -> Vec<MultihopHit> {
        let u0 = q.start_tip >> 1;
        let side0 = (q.start_tip & 1) as u8;
        if (u0 as usize) >= self.n_segs {
            return Vec::new();
        }
        let lu0 = self.seg_len[u0 as usize];
        if lu0 <= 0 {
            return Vec::new();
        }
        let max_h = (max_hops as usize).min(MAX_DM_HOPS) as u8;
        let empty_mid = MidStep { u: 0, ori: 0, ov: 0 };

        let mut best: HashMap<u32, MultihopHit> = HashMap::new();
        let mut queue: VecDeque<BfsNode> = VecDeque::with_capacity(64);
        let mut init_seen = [0u32; MAX_DM_HOPS + 1];
        init_seen[0] = u0;
        queue.push_back(BfsNode {
            cu: u0,
            c_out: side0,
            h: 0,
            end_pos: 0,
            mids_len: 0,
            mids: [empty_mid; MAX_DM_HOPS],
            seen_len: 1,
            seen_u: init_seen,
            emit_ok: true,
        });
        let mut vis_tip: HashSet<u32> = HashSet::with_capacity(64);
        vis_tip.insert((q.start_tip << 1) | 1);

        let mut pops: u32 = 0;
        while pops < max_pops {
            let cur = match queue.pop_front() {
                Some(c) => c,
                None => break,
            };
            pops += 1;
            if cur.h >= max_h {
                continue;
            }
            let nh = cur.h + 1;
            let lcu = self.seg_len[cur.cu as usize];
            let cur_tip = ((cur.cu as usize) << 1) | (cur.c_out as usize);
            let edges = &self.dir_adj_ov[cur_tip];
            for &(v_tip, ov) in edges {
                let v = v_tip >> 1;
                if v == u0 || cur.seen_contains(v) {
                    continue;
                }
                let vi = v as usize;
                if vi >= self.n_segs {
                    continue;
                }
                let lv = self.seg_len[vi];
                if lv <= 0 || ov >= lv || (lcu > 0 && ov >= lcu) {
                    continue;
                }
                let w_start = cur.end_pos - ov;
                let is_tgt = target_mask.contains(v);
                if is_tgt {
                    let cand_opt: Option<(u8, i64, u8, [MidStep; MAX_DM_HOPS], i64)> = if nh == 1 {
                        Some((1, 0, 0, [empty_mid; MAX_DM_HOPS], ov))
                    } else if w_start <= 0 && (-w_start) < lu0.min(lv) {
                        Some((nh, 0, 0, [empty_mid; MAX_DM_HOPS], -w_start))
                    } else if cur.emit_ok && w_start > 0 && w_start <= max_added_bp {
                        Some((nh, w_start, cur.mids_len, cur.mids, ov))
                    } else {
                        None
                    };
                    if let Some((c_hop, c_nbp, c_mlen, c_mids, c_lov)) = cand_opt {
                        let replace = match best.get(&v_tip) {
                            None => true,
                            Some(prev) => {
                                (c_hop, c_nbp, -c_lov) < (prev.hop, prev.net_added_bp, -prev.last_ov)
                            }
                        };
                        if replace {
                            best.insert(
                                v_tip,
                                MultihopHit {
                                    target_tip: v_tip,
                                    hop: c_hop,
                                    net_added_bp: c_nbp,
                                    last_ov: c_lov,
                                    mids_len: c_mlen,
                                    mids: c_mids,
                                },
                            );
                        }
                    }
                    if !(allow_virtual_all && nh < max_h && w_start <= 0) {
                        continue;
                    }
                }
                if nh >= max_h {
                    continue;
                }
                let deg_v = self.utg_deg[vi];
                let is_blk_emit = base_blocked.contains(v)
                    || (!q.extra_blocked.is_empty() && q.extra_blocked.contains(&v));
                let is_red_v = match red_mask {
                    Some(rm) => rm.contains(v),
                    None => false,
                };
                let is_extra_v = match emit_extra {
                    Some(em) => em.contains(v),
                    None => false,
                };
                let can_emit_v = !is_tgt
                    && cur.emit_ok
                    && !is_blk_emit
                    && (is_red_v || is_extra_v)
                    && deg_v <= max_deg
                    && w_start <= max_added_bp;

                let is_vblk = if !allow_virtual_all {
                    true
                } else {
                    let b_hit = match base_virt_blocked {
                        Some(bm) => bm.contains(v),
                        None => false,
                    };
                    if b_hit {
                        true
                    } else if q.virt_same_as_extra {
                        !q.extra_blocked.is_empty() && q.extra_blocked.contains(&v)
                    } else {
                        !q.extra_virt_blocked.is_empty() && q.extra_virt_blocked.contains(&v)
                    }
                };
                let can_virt_v = allow_virtual_all
                    && w_start <= 0
                    && !is_vblk
                    && deg_v <= max_virt_deg;

                if !can_emit_v && !can_virt_v {
                    continue;
                }
                let next_emit = can_emit_v;
                let v_end = w_start + lv;
                let v_exit_tip = v_tip ^ 1;
                let vis_key = (v_exit_tip << 1) | (next_emit as u32);
                if !vis_tip.insert(vis_key) {
                    continue;
                }
                let wori = (v_tip & 1) as u8;
                let mut next_mids = [empty_mid; MAX_DM_HOPS];
                let next_mlen = if next_emit {
                    next_mids[..cur.mids_len as usize]
                        .copy_from_slice(&cur.mids[..cur.mids_len as usize]);
                    let ml = cur.mids_len as usize;
                    if ml < MAX_DM_HOPS {
                        next_mids[ml] = MidStep { u: v, ori: wori, ov };
                        (ml + 1) as u8
                    } else {
                        cur.mids_len
                    }
                } else {
                    0
                };
                let mut next_seen = cur.seen_u;
                let sl = cur.seen_len as usize;
                let next_slen = if sl < MAX_DM_HOPS + 1 {
                    next_seen[sl] = v;
                    (sl + 1) as u8
                } else {
                    cur.seen_len
                };
                queue.push_back(BfsNode {
                    cu: v,
                    c_out: (v_exit_tip & 1) as u8,
                    h: nh,
                    end_pos: v_end,
                    mids_len: next_mlen,
                    mids: next_mids,
                    seen_len: next_slen,
                    seen_u: next_seen,
                    emit_ok: next_emit,
                });
            }
        }

        let mut out: Vec<MultihopHit> = best.into_values().collect();
        out.sort_unstable_by_key(|h| h.target_tip);
        out
    }

    #[allow(clippy::too_many_arguments)]
    fn run_l2b_all(
        &self,
        mut scafs: Vec<Vec<Vec<Rec>>>,
        red_mask: &BitMask,
        has_bb_set: bool,
        bb_mask: &BitMask,
        active_cn: &[i32],
        max_win_bridge: usize,
        max_bridge_hops: u8,
        max_bridge_bp: i64,
    ) -> L2bResult {
        let max_h = (max_bridge_hops as usize).min(MAX_DM_HOPS) as u8;
        let empty_mid = MidStep { u: 0, ori: 0, ov: 0 };

        let n_scafs = scafs.len();
        let mut uc = vec![0i32; self.n_segs];
        let mut placed_all = BitMask::new(self.n_segs);
        for ctgs in &scafs {
            for c in ctgs {
                for r in c {
                    let ui = r.u as usize;
                    if ui < self.n_segs {
                        uc[ui] += 1;
                        placed_all.set(r.u);
                    }
                }
            }
        }

        let mut su = BitMask::new(self.n_segs);
        let mut sb = BitMask::new(self.n_segs);

        let mut closed_2b: u32 = 0;
        let mut l2_multihop_intra: u32 = 0;
        let mut l2_multihop_unitigs: u32 = 0;
        let mut l2_virtual_ov_intra: u32 = 0;
        let mut changed_flags = vec![false; n_scafs];

        let mut queue: VecDeque<BfsNode> = VecDeque::with_capacity(256);
        let mut vis: HashSet<u32> = HashSet::with_capacity(256);
        let mut tmap: HashMap<u32, Vec<(usize, u8)>> = HashMap::new();

        for s_idx in 0..n_scafs {
            let ctgs = &mut scafs[s_idx];
            if ctgs.len() < 2 {
                continue;
            }
            su.clear();
            sb.clear();
            for c in ctgs.iter() {
                for r in c {
                    su.set(r.u);
                    let ui = r.u as usize;
                    if ui < self.al_nb_loc.len() {
                        for &nb in &self.al_nb_loc[ui] {
                            sb.set(nb);
                        }
                    }
                }
            }

            let mut changed = true;
            while changed {
                changed = false;
                let n = ctgs.len();
                if n < 2 {
                    break;
                }
                tmap.clear();
                let mut lens: Vec<i64> = Vec::with_capacity(n);
                let mut mids_2b: Vec<f64> = Vec::with_capacity(n);
                let mut pos_2b: i64 = 0;
                for (ci, c) in ctgs.iter().enumerate() {
                    let ln = Self::ctg_len(c);
                    lens.push(ln);
                    mids_2b.push(pos_2b as f64 + 0.5 * (ln as f64));
                    pos_2b += ln + 100;
                    tmap.entry(Self::tip_l(c)).or_default().push((ci, 0));
                    tmap.entry(Self::tip_r(c)).or_default().push((ci, 1));
                }
                let bp_win_2b = (0.15 * ((pos_2b - 100).max(1) as f64)).min(8_000_000.0);

                let mut found_m: Option<L2bHit> = None;

                'outer: for pass_flip_i in [false, true] {
                    for i in 0..n {
                        if pass_flip_i
                            && Self::is_bb_ctg(&ctgs[i], has_bb_set, bb_mask)
                            && lens[i] > max_bridge_bp
                        {
                            continue;
                        }
                        let flip_i = pass_flip_i;
                        let ti_start = if flip_i {
                            Self::tip_l(&ctgs[i])
                        } else {
                            Self::tip_r(&ctgs[i])
                        };
                        if (ti_start as usize) >= self.dir_adj_ov.len()
                            || self.dir_adj_ov[ti_start as usize].is_empty()
                        {
                            continue;
                        }
                        let u0 = ti_start >> 1;
                        let lu0 = self.seg_len[u0 as usize];
                        if lu0 <= 0 {
                            continue;
                        }

                        queue.clear();
                        vis.clear();
                        let mut init_seen = [0u32; MAX_DM_HOPS + 1];
                        init_seen[0] = u0;
                        queue.push_back(BfsNode {
                            cu: u0,
                            c_out: (ti_start & 1) as u8,
                            h: 0,
                            end_pos: 0,
                            mids_len: 0,
                            mids: [empty_mid; MAX_DM_HOPS],
                            seen_len: 1,
                            seen_u: init_seen,
                            emit_ok: true,
                        });
                        vis.insert((ti_start << 1) | 1);

                        while vis.len() < 220 {
                            let cur = match queue.pop_front() {
                                Some(c) => c,
                                None => break,
                            };
                            if cur.h >= max_h {
                                continue;
                            }
                            let lcu = self.seg_len[cur.cu as usize];
                            let cur_tip = ((cur.cu as usize) << 1) | (cur.c_out as usize);
                            for &(nv_tip, ov) in &self.dir_adj_ov[cur_tip] {
                                let nv = nv_tip >> 1;
                                let nvi = nv as usize;
                                if nvi >= self.n_segs {
                                    continue;
                                }
                                let lnv = self.seg_len[nvi];
                                if lnv <= 0 || ov >= lnv || (lcu > 0 && ov >= lcu) {
                                    continue;
                                }
                                let w_start = cur.end_pos - ov;

                                if let Some(hits_j) = tmap.get(&nv_tip) {
                                    for &(j, jside) in hits_j {
                                        if j == i {
                                            continue;
                                        }
                                        let idx_d = i.abs_diff(j);
                                        if idx_d > max_win_bridge
                                            && (mids_2b[j] - mids_2b[i]).abs() > bp_win_2b
                                        {
                                            continue;
                                        }
                                        let flip_j = jside == 1;
                                        if flip_i && flip_j {
                                            continue;
                                        }
                                        if flip_j
                                            && Self::is_bb_ctg(&ctgs[j], has_bb_set, bb_mask)
                                            && lens[j] > max_bridge_bp
                                        {
                                            continue;
                                        }
                                        if flip_i
                                            && Self::is_bb_ctg(&ctgs[i], has_bb_set, bb_mask)
                                            && lens[i] > max_bridge_bp
                                        {
                                            continue;
                                        }
                                        if j != i + 1 && lens[i].min(lens[j]) > max_bridge_bp {
                                            continue;
                                        }
                                        if cur.h == 0 {
                                            found_m = Some(L2bHit {
                                                i,
                                                j,
                                                flip_i,
                                                flip_j,
                                                mids_len: 0,
                                                mids: [empty_mid; MAX_DM_HOPS],
                                                end_ov: ov,
                                            });
                                            break 'outer;
                                        } else if w_start <= 0 && (-w_start) < lu0.min(lnv) {
                                            found_m = Some(L2bHit {
                                                i,
                                                j,
                                                flip_i,
                                                flip_j,
                                                mids_len: 0,
                                                mids: [empty_mid; MAX_DM_HOPS],
                                                end_ov: -w_start,
                                            });
                                            break 'outer;
                                        } else if cur.emit_ok
                                            && w_start > 0
                                            && w_start <= max_bridge_bp
                                        {
                                            found_m = Some(L2bHit {
                                                i,
                                                j,
                                                flip_i,
                                                flip_j,
                                                mids_len: cur.mids_len,
                                                mids: cur.mids,
                                                end_ov: ov,
                                            });
                                            break 'outer;
                                        }
                                    }
                                }

                                // Check expansion of nv
                                if cur.h + 1 >= max_h
                                    || nv == u0
                                    || cur.seen_contains(nv)
                                    || su.contains(nv)
                                {
                                    continue;
                                }
                                let is_red_nv = red_mask.contains(nv);
                                let mut can_emit_nv = false;
                                if cur.emit_ok && w_start <= max_bridge_bp {
                                    let is_placed = placed_all.contains(nv);
                                    let rd_high = self.hap_depth <= 0.0
                                        || !self.has_utg_rd
                                        || self.utg_rd[nvi] >= 1.45 * self.hap_depth;
                                    if is_red_nv {
                                        if self.utg_deg[nvi] <= 32
                                            && (!is_placed
                                                || (uc[nvi] < self.est_cn(active_cn, nv) && rd_high))
                                        {
                                            can_emit_nv = true;
                                        }
                                    } else if self.passes_rd(nv)
                                        && uc[nvi] < self.est_cn(active_cn, nv)
                                        && !sb.contains(nv)
                                        && (!is_placed || rd_high)
                                    {
                                        can_emit_nv = true;
                                    }
                                }
                                let can_virt_nv = (w_start <= 0) && (self.utg_deg[nvi] <= 24);
                                if !can_emit_nv && !can_virt_nv {
                                    continue;
                                }
                                let next_emit = can_emit_nv;
                                let v_end = w_start + lnv;
                                let v_exit_tip = nv_tip ^ 1;
                                let vis_key = (v_exit_tip << 1) | (next_emit as u32);
                                if !vis.insert(vis_key) {
                                    continue;
                                }
                                let wori = (nv_tip & 1) as u8;
                                let mut next_mids = [empty_mid; MAX_DM_HOPS];
                                let next_mlen = if next_emit {
                                    next_mids[..cur.mids_len as usize]
                                        .copy_from_slice(&cur.mids[..cur.mids_len as usize]);
                                    let ml = cur.mids_len as usize;
                                    if ml < MAX_DM_HOPS {
                                        next_mids[ml] = MidStep { u: nv, ori: wori, ov };
                                        (ml + 1) as u8
                                    } else {
                                        cur.mids_len
                                    }
                                } else {
                                    0
                                };
                                let mut next_seen = cur.seen_u;
                                let sl = cur.seen_len as usize;
                                let next_slen = if sl < MAX_DM_HOPS + 1 {
                                    next_seen[sl] = nv;
                                    (sl + 1) as u8
                                } else {
                                    cur.seen_len
                                };
                                queue.push_back(BfsNode {
                                    cu: nv,
                                    c_out: (v_exit_tip & 1) as u8,
                                    h: cur.h + 1,
                                    end_pos: v_end,
                                    mids_len: next_mlen,
                                    mids: next_mids,
                                    seen_len: next_slen,
                                    seen_u: next_seen,
                                    emit_ok: next_emit,
                                });
                            }
                        }
                    }
                }

                if let Some(hit) = found_m {
                    let ci_ctg = if hit.flip_i {
                        Self::rev_ctg(&ctgs[hit.i])
                    } else {
                        ctgs[hit.i].clone()
                    };
                    let cj_ctg = if hit.flip_j {
                        Self::rev_ctg(&ctgs[hit.j])
                    } else {
                        ctgs[hit.j].clone()
                    };
                    let mut cur_p = ci_ctg[ci_ctg.len() - 1];
                    let n_add = hit.mids_len as usize;
                    let mut add_recs: Vec<Rec> = Vec::with_capacity(n_add);
                    for k in 0..n_add {
                        let ms = hit.mids[k];
                        let raw_rec = Rec {
                            u: ms.u,
                            cs: 1,
                            ce: self.seg_len[ms.u as usize],
                            ori: ms.ori,
                        };
                        let v_rec = self.trim_join_safe_rec(cur_p, raw_rec, ms.ov);
                        add_recs.push(v_rec);
                        cur_p = v_rec;
                    }
                    for r in &add_recs {
                        let vi = r.u as usize;
                        uc[vi] += 1;
                        placed_all.set(r.u);
                        su.set(r.u);
                        if !red_mask.contains(r.u) && vi < self.al_nb_loc.len() {
                            for &nb in &self.al_nb_loc[vi] {
                                sb.set(nb);
                            }
                        }
                    }
                    let j_first = if hit.end_ov > 0 {
                        self.trim_join_safe_rec(cur_p, cj_ctg[0], hit.end_ov)
                    } else {
                        cj_ctg[0]
                    };
                    let mut merged: Vec<Rec> =
                        Vec::with_capacity(ci_ctg.len() + add_recs.len() + cj_ctg.len());
                    merged.extend_from_slice(&ci_ctg);
                    merged.extend_from_slice(&add_recs);
                    merged.push(j_first);
                    if cj_ctg.len() > 1 {
                        merged.extend_from_slice(&cj_ctg[1..]);
                    }
                    if lens[hit.i] >= lens[hit.j] {
                        ctgs[hit.i] = merged;
                        ctgs.remove(hit.j);
                    } else {
                        ctgs[hit.j] = merged;
                        ctgs.remove(hit.i);
                    }
                    l2_multihop_intra += 1;
                    l2_multihop_unitigs += n_add as u32;
                    if n_add == 0 {
                        l2_virtual_ov_intra += 1;
                    }
                    closed_2b += 1;
                    changed_flags[s_idx] = true;
                    changed = true;
                }
            }
        }

        let mut changed_scafs = Vec::new();
        for (s_idx, ctgs) in scafs.into_iter().enumerate() {
            if changed_flags[s_idx] {
                changed_scafs.push((s_idx as u32, ctgs));
            }
        }

        L2bResult {
            closed_2b,
            l2_multihop_intra,
            l2_multihop_unitigs,
            l2_virtual_ov_intra,
            changed_scafs,
        }
    }
}

pub fn run_dm_engine(init_path: &Path, threads: usize) -> Result<()> {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()
        .context("build rayon thread pool for dm-engine")?;

    let engine = DmEngine::from_init_file(init_path)?;

    let stdin = io::stdin();
    let stdout = io::stdout();
    let mut r = BufReader::with_capacity(1 << 20, stdin.lock());
    let mut w = BufWriter::with_capacity(1 << 20, stdout.lock());

    // Handshake byte
    write_u8(&mut w, 1)?;
    w.flush()?;

    loop {
        let mut cmd_b = [0u8; 1];
        match r.read_exact(&mut cmd_b) {
            Ok(()) => {}
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => break,
            Err(e) => return Err(e.into()),
        }
        match cmd_b[0] {
            CMD_QUIT => break,
            CMD_MULTIHOP_BATCH => {
                let max_hops = read_u8(&mut r)?;
                let max_deg = read_u32(&mut r)?;
                let max_added_bp = read_i64(&mut r)?;
                let max_pops = read_u32(&mut r)?;
                let allow_virtual_all = read_u8(&mut r)? != 0;
                let max_virt_deg = read_u32(&mut r)?;
                let use_custom_red = read_u8(&mut r)?;

                let custom_red_mask: Option<BitMask> = if use_custom_red == 1 {
                    let ids = read_u32_vec(&mut r)?;
                    let mut m = BitMask::new(engine.n_segs);
                    for u in ids {
                        m.set(u);
                    }
                    Some(m)
                } else {
                    None
                };
                let red_ref: Option<&BitMask> = match use_custom_red {
                    0 => Some(&engine.init_red_mask),
                    1 => custom_red_mask.as_ref(),
                    _ => None,
                };

                let target_ids = read_u32_vec(&mut r)?;
                let mut target_mask = BitMask::new(engine.n_segs);
                for u in target_ids {
                    target_mask.set(u);
                }

                let base_blk_ids = read_u32_vec(&mut r)?;
                let mut base_blocked = BitMask::new(engine.n_segs);
                for u in base_blk_ids {
                    base_blocked.set(u);
                }

                let emit_extra_ids = read_u32_vec(&mut r)?;
                let emit_extra_mask: Option<BitMask> = if emit_extra_ids.is_empty() {
                    None
                } else {
                    let mut m = BitMask::new(engine.n_segs);
                    for u in emit_extra_ids {
                        m.set(u);
                    }
                    Some(m)
                };

                let base_vblk_ids = read_u32_vec(&mut r)?;
                let base_virt_mask: Option<BitMask> = if base_vblk_ids.is_empty() {
                    None
                } else {
                    let mut m = BitMask::new(engine.n_segs);
                    for u in base_vblk_ids {
                        m.set(u);
                    }
                    Some(m)
                };

                let n_q = read_u32(&mut r)? as usize;
                let mut queries = Vec::with_capacity(n_q);
                for _ in 0..n_q {
                    let start_tip = read_u32(&mut r)?;
                    let virt_same_as_extra = read_u8(&mut r)? != 0;
                    let extra_blocked = read_u32_vec(&mut r)?;
                    let extra_virt_blocked = if virt_same_as_extra {
                        Vec::new()
                    } else {
                        read_u32_vec(&mut r)?
                    };
                    queries.push(MultihopQuery {
                        start_tip,
                        extra_blocked,
                        extra_virt_blocked,
                        virt_same_as_extra,
                    });
                }

                let results: Vec<Vec<MultihopHit>> = pool.install(|| {
                    queries
                        .par_iter()
                        .map(|q| {
                            engine.find_multihop_one(
                                q,
                                red_ref,
                                &target_mask,
                                &base_blocked,
                                emit_extra_mask.as_ref(),
                                base_virt_mask.as_ref(),
                                max_hops,
                                max_deg,
                                max_added_bp,
                                max_pops,
                                allow_virtual_all,
                                max_virt_deg,
                            )
                        })
                        .collect()
                });

                write_u32(&mut w, results.len() as u32)?;
                for hits in results {
                    write_u32(&mut w, hits.len() as u32)?;
                    for h in hits {
                        write_u32(&mut w, h.target_tip)?;
                        write_u8(&mut w, h.hop)?;
                        write_i64(&mut w, h.net_added_bp)?;
                        write_i64(&mut w, h.last_ov)?;
                        write_u8(&mut w, h.mids_len)?;
                        for k in 0..(h.mids_len as usize) {
                            let ms = h.mids[k];
                            write_u32(&mut w, ms.u)?;
                            write_u8(&mut w, ms.ori)?;
                            write_i64(&mut w, ms.ov)?;
                        }
                    }
                }
                w.flush()?;
            }
            CMD_RUN_L2B => {
                let max_win_bridge = read_u32(&mut r)? as usize;
                let max_bridge_hops = read_u8(&mut r)?;
                let max_bridge_bp = read_i64(&mut r)?;

                let red_ids = read_u32_vec(&mut r)?;
                let mut red_mask = BitMask::new(engine.n_segs);
                for u in red_ids {
                    red_mask.set(u);
                }

                let bb_ids = read_u32_vec(&mut r)?;
                let has_bb_set = !bb_ids.is_empty();
                let mut bb_mask = BitMask::new(engine.n_segs);
                for u in bb_ids {
                    bb_mask.set(u);
                }

                let n_cn_ov = read_u32(&mut r)? as usize;
                let mut active_cn = engine.utg_cn.clone();
                for _ in 0..n_cn_ov {
                    let u = read_u32(&mut r)? as usize;
                    let c = read_i32(&mut r)?;
                    if u < active_cn.len() {
                        active_cn[u] = c;
                    }
                }

                let n_scafs = read_u32(&mut r)? as usize;
                let mut scafs: Vec<Vec<Vec<Rec>>> = Vec::with_capacity(n_scafs);
                for _ in 0..n_scafs {
                    let n_ctgs = read_u32(&mut r)? as usize;
                    let mut ctgs = Vec::with_capacity(n_ctgs);
                    for _ in 0..n_ctgs {
                        let n_recs = read_u32(&mut r)? as usize;
                        let mut recs = Vec::with_capacity(n_recs);
                        for _ in 0..n_recs {
                            let u = read_u32(&mut r)?;
                            let cs = read_i64(&mut r)?;
                            let ce = read_i64(&mut r)?;
                            let ori = read_u8(&mut r)?;
                            recs.push(Rec { u, cs, ce, ori });
                        }
                        ctgs.push(recs);
                    }
                    scafs.push(ctgs);
                }

                let res = engine.run_l2b_all(
                    scafs,
                    &red_mask,
                    has_bb_set,
                    &bb_mask,
                    &active_cn,
                    max_win_bridge,
                    max_bridge_hops,
                    max_bridge_bp,
                );

                write_u32(&mut w, res.closed_2b)?;
                write_u32(&mut w, res.l2_multihop_intra)?;
                write_u32(&mut w, res.l2_multihop_unitigs)?;
                write_u32(&mut w, res.l2_virtual_ov_intra)?;
                write_u32(&mut w, res.changed_scafs.len() as u32)?;
                for (s_idx, ctgs) in res.changed_scafs {
                    write_u32(&mut w, s_idx)?;
                    write_u32(&mut w, ctgs.len() as u32)?;
                    for c in ctgs {
                        write_u32(&mut w, c.len() as u32)?;
                        for rec in c {
                            write_u32(&mut w, rec.u)?;
                            write_i64(&mut w, rec.cs)?;
                            write_i64(&mut w, rec.ce)?;
                            write_u8(&mut w, rec.ori)?;
                        }
                    }
                }
                w.flush()?;
            }
            other => bail!("Unknown dm-engine command byte: {}", other),
        }
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tip(u: u32, side: u8) -> u32 {
        (u << 1) | (side as u32)
    }

    fn make_engine(lens: &[i64], reds: &[u32], edges: &[(u32, u8, u32, u8, i64)]) -> DmEngine {
        let n = lens.len();
        let mut dir_adj_ov = vec![Vec::new(); n * 2];
        for &(u, su, v, sv, ov) in edges {
            dir_adj_ov[tip(u, su) as usize].push((tip(v, sv), ov));
            dir_adj_ov[tip(v, sv) as usize].push((tip(u, su), ov));
        }
        let mut utg_deg = vec![0u32; n];
        for u in 0..n {
            utg_deg[u] = (dir_adj_ov[u << 1].len() + dir_adj_ov[(u << 1) | 1].len()) as u32;
        }
        let mut init_red_mask = BitMask::new(n);
        for &r in reds {
            init_red_mask.set(r);
        }
        DmEngine {
            n_segs: n,
            ploidy: 4,
            hap_depth: 30.0,
            rd_min_frac: 0.30,
            has_utg_rd: true,
            seg_len: lens.to_vec(),
            utg_rd: vec![30.0; n],
            utg_cn: (0..n)
                .map(|u| if init_red_mask.contains(u as u32) { 0 } else { 1 })
                .collect(),
            utg_deg,
            init_red_mask,
            dir_adj_ov,
            al_nb_loc: vec![Vec::new(); n],
        }
    }

    #[test]
    fn test_dm_multihop_positive_virtual_and_blocked() {
        // 0: u0(50k), 1: r1(20k), 2: r2(20k), 3: r3(20k), 4: w_pos(50k)
        // 5: m1(30k), 6: m2(30k), 7: w_virt(50k) [virtual ov=12k, 0 mids]
        // 8: m_blk(40k), 9: w_bad(50k) [blocked positive -> rejected]
        let eng = make_engine(
            &[50_000, 20_000, 20_000, 20_000, 50_000, 30_000, 30_000, 50_000, 40_000, 50_000],
            &[1, 2, 3],
            &[
                (0, 1, 1, 0, 5_000),
                (1, 1, 2, 0, 5_000),
                (2, 1, 3, 0, 5_000),
                (3, 1, 4, 0, 5_000),
                (0, 1, 5, 0, 22_000),
                (5, 1, 6, 0, 25_000),
                (6, 1, 7, 0, 25_000),
                (0, 1, 8, 0, 5_000),
                (8, 1, 9, 0, 5_000),
            ],
        );
        let mut tgt = BitMask::new(eng.n_segs);
        for u in [4, 7, 9] {
            tgt.set(u);
        }
        let mut blk = BitMask::new(eng.n_segs);
        for u in [5, 6, 8] {
            blk.set(u);
        }
        let q = MultihopQuery {
            start_tip: tip(0, 1),
            extra_blocked: Vec::new(),
            extra_virt_blocked: Vec::new(),
            virt_same_as_extra: true,
        };
        let hits = eng.find_multihop_one(
            &q,
            Some(&eng.init_red_mask),
            &tgt,
            &blk,
            None,
            None,
            6,
            32,
            150_000,
            100,
            true,
            16,
        );
        let by_t: HashMap<u32, &MultihopHit> = hits.iter().map(|h| (h.target_tip, h)).collect();
        let hp = by_t.get(&tip(4, 0)).expect("expected 4-hop positive hit");
        assert_eq!(hp.hop, 4);
        assert_eq!(hp.net_added_bp, 40_000);
        assert_eq!(hp.last_ov, 5_000);
        assert_eq!(hp.mids_len, 3);
        assert_eq!([hp.mids[0].u, hp.mids[1].u, hp.mids[2].u], [1, 2, 3]);

        let hv = by_t.get(&tip(7, 0)).expect("expected 3-hop virtual hit");
        assert_eq!(hv.hop, 3);
        assert_eq!(hv.net_added_bp, 0);
        assert_eq!(hv.mids_len, 0);
        assert_eq!(hv.last_ov, 12_000);

        assert!(!by_t.contains_key(&tip(9, 0)));
    }

    #[test]
    fn test_dm_l2b_virtual_bridge_and_zero_double_flip() {
        // Out-of-order contigs [c_right(1), c_left(0)] on Chr01g1 bridged by sibling-placed m_sib(2)
        // with overlap-contained 20k+20k-30k=10k -> must merge as [c_left(+), c_right(+)] with 0 flips
        // and ZERO duplication of m_sib!
        let eng = make_engine(
            &[80_000, 80_000, 30_000, 500_000, 500_000],
            &[],
            &[(0, 1, 2, 0, 20_000), (2, 1, 1, 0, 20_000)],
        );
        let scafs = vec![
            vec![
                vec![Rec { u: 1, cs: 1, ce: 80_000, ori: 0 }],
                vec![Rec { u: 0, cs: 1, ce: 80_000, ori: 0 }],
            ],
            vec![vec![
                Rec { u: 3, cs: 1, ce: 500_000, ori: 0 },
                Rec { u: 2, cs: 1, ce: 30_000, ori: 0 },
                Rec { u: 4, cs: 1, ce: 500_000, ori: 0 },
            ]],
        ];
        let mut bb = BitMask::new(eng.n_segs);
        bb.set(3);
        bb.set(4);
        let res = eng.run_l2b_all(
            scafs,
            &eng.init_red_mask,
            true,
            &bb,
            &eng.utg_cn,
            40,
            6,
            500_000,
        );
        assert_eq!(res.closed_2b, 1);
        assert_eq!(res.l2_virtual_ov_intra, 1);
        assert_eq!(res.l2_multihop_unitigs, 0);
        assert_eq!(res.changed_scafs.len(), 1);
        assert_eq!(res.changed_scafs[0].0, 0);
        let merged = &res.changed_scafs[0].1;
        assert_eq!(merged.len(), 1);
        assert_eq!(
            merged[0],
            vec![
                Rec { u: 0, cs: 1, ce: 80_000, ori: 0 },
                Rec { u: 1, cs: 10_001, ce: 80_000, ori: 0 },
            ]
        );
    }
}

use anyhow::{Context, Result};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufReader, BufWriter};
use std::path::Path;

#[derive(Deserialize)]
struct ScaffoldBatchInput {
    clusters: Vec<ClusterTask>,
}

#[derive(Deserialize)]
struct ClusterTask {
    name: String,
    lengths: Vec<f64>,
    x_con: Vec<f64>,
    edges: Vec<(usize, usize, f64)>,
    #[serde(default)]
    raw_edges: Vec<(usize, usize, f64)>,
    t4_edges: Vec<(usize, usize, f64, f64, f64, f64)>,
    gfa_links: Vec<(usize, u8, usize, u8)>,
    inits: Vec<Vec<usize>>,
    gfa_order_bonus: f64,
    d0: f64,
    #[serde(default)]
    orient_only: bool,
}

#[derive(Serialize)]
struct ScaffoldBatchOutput {
    solutions: Vec<ClusterSolution>,
}

#[derive(Serialize)]
struct ClusterSolution {
    name: String,
    order: Vec<usize>,
    orient: Vec<u8>,
    order_cost: f64,
    coupled_inversions: usize,
}

/// Contiguous single-cache-line coordinate/position record per node (avoids 3 random array gathers).
#[derive(Clone, Copy, Default)]
#[repr(C)]
struct NodePos {
    pos: usize,
    st: f64,
    en: f64,
}

/// Branchless degree-5 atanh-series natural logarithm for strictly positive `f64` (`max |err| < 1.1e-6`).
/// Used strictly for candidate ranking; every accepted move is verified with exact `f64::ln()`.
#[inline(always)]
fn fast_ln(x: f64) -> f64 {
    let bits = x.to_bits();
    let exp = ((bits >> 52) as i64) - 1023;
    let m = f64::from_bits((bits & 0x000f_ffff_ffff_ffff) | 0x3ff0_0000_0000_0000);
    let y = (m - 1.0) / (m + 1.0);
    let y2 = y * y;
    let poly = y
        * (2.0
            + y2 * (0.6666666666666666
                + y2 * (0.4 + y2 * (0.2857142857142857 + y2 * 0.2222222222222222))));
    (exp as f64) * std::f64::consts::LN_2 + poly
}

#[inline]
fn fill_node_pos(pi: &[usize], lengths: &[f64], npos: &mut [NodePos]) {
    let mut cur = 0.0_f64;
    for (idx, &u) in pi.iter().enumerate() {
        let st = cur;
        cur += lengths[u];
        npos[u] = NodePos { pos: idx, st, en: cur };
    }
}

fn eval_order_cost(
    pi: &[usize],
    lengths: &[f64],
    edges: &[(usize, usize, f64)],
    gfa_pairs: &HashSet<(usize, usize)>,
    gfa_bonus: f64,
    d0: f64,
    npos: &mut [NodePos],
) -> f64 {
    fill_node_pos(pi, lengths, npos);
    let mut cost = 0.0_f64;
    for &(u, v, w) in edges {
        let nu = npos[u];
        let nv = npos[v];
        let gap = (nv.st - nu.en).max(nu.st - nv.en).max(0.0);
        cost += w * (d0 + gap).ln();
    }
    if gfa_bonus > 0.0 && !gfa_pairs.is_empty() {
        for win in pi.windows(2) {
            if gfa_pairs.contains(&(win[0], win[1])) {
                cost -= gfa_bonus;
            }
        }
    }
    cost
}

#[derive(Clone, Copy)]
struct PosEdge {
    px: u32,
    py: u32,
    gap: f64,
    inv_d0_g: f64,
    w: f64,
}

fn build_pos_edges(
    edges: &[(usize, usize, f64)],
    npos: &[NodePos],
    d0: f64,
    out: &mut Vec<PosEdge>,
) {
    out.clear();
    out.reserve(edges.len());
    for &(u, v, w) in edges {
        let nu = npos[u];
        let nv = npos[v];
        let (nl, nr) = if nu.pos < nv.pos {
            (nu, nv)
        } else {
            (nv, nu)
        };
        let gap = nr.st - nl.en;
        let g_old = gap.max(0.0);
        out.push(PosEdge {
            px: nl.pos as u32,
            py: nr.pos as u32,
            gap,
            inv_d0_g: 1.0 / (d0 + g_old),
            w,
        });
    }
}

#[derive(Clone, Copy)]
struct PosNbr {
    pv: u32,
    st: f64,
    en: f64,
    inv_d0_g: f64,
    w: f64,
}

#[derive(Default)]
struct PosAdj {
    offsets: Vec<usize>,
    nbrs: Vec<PosNbr>,
}

impl PosAdj {
    fn rebuild(
        &mut self,
        pi: &[usize],
        npos: &[NodePos],
        inc: &[Vec<(usize, f64)>],
        d0: f64,
    ) {
        let m = pi.len();
        self.offsets.clear();
        self.offsets.reserve(m + 1);
        self.nbrs.clear();
        self.offsets.push(0);
        for (p, &u) in pi.iter().enumerate() {
            let np = npos[u];
            let start = self.nbrs.len();
            for &(v, w) in &inc[u] {
                let nv = npos[v];
                let g_old = if nv.pos > p {
                    (nv.st - np.en).max(0.0)
                } else {
                    (np.st - nv.en).max(0.0)
                };
                self.nbrs.push(PosNbr {
                    pv: nv.pos as u32,
                    st: nv.st,
                    en: nv.en,
                    inv_d0_g: 1.0 / (d0 + g_old),
                    w,
                });
            }
            let end = self.nbrs.len();
            self.nbrs[start..end].sort_unstable_by_key(|e| e.pv);
            self.offsets.push(end);
        }
    }

    #[inline]
    fn row(&self, p: usize) -> &[PosNbr] {
        &self.nbrs[self.offsets[p]..self.offsets[p + 1]]
    }
}

/// Position-ordered `delta_2opt_reversal`: skips internal `[a..=b]` edges without inspecting them,
/// avoids random `npos[v]` lookups, and replaces `/(d0 + g_old)` with `* inv_d0_g`.
#[inline]
fn delta_2opt_pos<const EXACT: bool>(
    pi: &[usize],
    a: usize,
    b: usize,
    npos: &[NodePos],
    pos_adj: &PosAdj,
    gfa_pairs: &HashSet<(usize, usize)>,
    gfa_bonus: f64,
    d0: f64,
) -> f64 {
    let m = pi.len();
    if a >= b || (a == 0 && b + 1 == m) {
        return 0.0;
    }
    let seg_sum = npos[pi[a]].st + npos[pi[b]].en;
    let seg_len = b - a + 1;
    let mut delta = 0.0_f64;

    if seg_len <= m - seg_len {
        for p in a..=b {
            let nu = npos[pi[p]];
            let u_st_new = seg_sum - nu.en;
            let u_en_new = seg_sum - nu.st;
            let row = pos_adj.row(p);
            for e in row {
                if (e.pv as usize) >= a {
                    break;
                }
                let g_new = (u_st_new - e.en).max(0.0);
                let r = (d0 + g_new) * e.inv_d0_g;
                delta += e.w * if EXACT { r.ln() } else { fast_ln(r) };
            }
            for e in row.iter().rev() {
                if (e.pv as usize) <= b {
                    break;
                }
                let g_new = (e.st - u_en_new).max(0.0);
                let r = (d0 + g_new) * e.inv_d0_g;
                delta += e.w * if EXACT { r.ln() } else { fast_ln(r) };
            }
        }
    } else {
        for p in 0..a {
            let ve = npos[pi[p]].en;
            let row = pos_adj.row(p);
            let start = row.partition_point(|e| (e.pv as usize) < a);
            for e in &row[start..] {
                if (e.pv as usize) > b {
                    break;
                }
                let g_new = ((seg_sum - e.en) - ve).max(0.0);
                let r = (d0 + g_new) * e.inv_d0_g;
                delta += e.w * if EXACT { r.ln() } else { fast_ln(r) };
            }
        }
        for p in (b + 1)..m {
            let vs = npos[pi[p]].st;
            let row = pos_adj.row(p);
            let start = row.partition_point(|e| (e.pv as usize) < a);
            for e in &row[start..] {
                if (e.pv as usize) > b {
                    break;
                }
                let g_new = (vs - (seg_sum - e.st)).max(0.0);
                let r = (d0 + g_new) * e.inv_d0_g;
                delta += e.w * if EXACT { r.ln() } else { fast_ln(r) };
            }
        }
    }

    if gfa_bonus > 0.0 && !gfa_pairs.is_empty() {
        if a > 0 {
            let left = pi[a - 1];
            if gfa_pairs.contains(&(left, pi[a])) {
                delta += gfa_bonus;
            }
            if gfa_pairs.contains(&(left, pi[b])) {
                delta -= gfa_bonus;
            }
        }
        if b + 1 < m {
            let right = pi[b + 1];
            if gfa_pairs.contains(&(pi[b], right)) {
                delta += gfa_bonus;
            }
            if gfa_pairs.contains(&(pi[a], right)) {
                delta -= gfa_bonus;
            }
        }
    }
    delta
}

/// Exact `O(|E|)` difference-array sweep computing `delta_relocate_g2(pi, a, k, q)` for ALL
/// destination slots `q in 0..=(m - k)` simultaneously in a single sequential pass over `pos_edges`.
fn compute_relocate_g2_sweep<const EXACT: bool>(
    m: usize,
    a: usize,
    k: usize,
    seg_bp: f64,
    pos_edges: &[PosEdge],
    d0: f64,
    diff_l: &mut [f64],
    diff_r: &mut [f64],
    out_g2: &mut [f64],
) {
    let rlen = m - k;
    let seg_end = a + k;
    diff_l[..=a].fill(0.0);
    diff_r[(a + 1)..=(rlen + 1)].fill(0.0);

    for e in pos_edges {
        let px = e.px as usize;
        let py = e.py as usize;
        if py < a {
            let g_new = (e.gap + seg_bp).max(0.0);
            let r = (d0 + g_new) * e.inv_d0_g;
            let c = e.w * if EXACT { r.ln() } else { fast_ln(r) };
            diff_l[px + 1] += c;
            diff_l[py + 1] -= c;
        } else if px >= seg_end {
            let g_new = (e.gap + seg_bp).max(0.0);
            let r = (d0 + g_new) * e.inv_d0_g;
            let c = e.w * if EXACT { r.ln() } else { fast_ln(r) };
            diff_r[px - k + 1] += c;
            diff_r[py - k + 1] -= c;
        } else if px < a && py >= seg_end {
            let g_new = (e.gap - seg_bp).max(0.0);
            let r = (d0 + g_new) * e.inv_d0_g;
            let c = e.w * if EXACT { r.ln() } else { fast_ln(r) };
            diff_l[0] += c;
            diff_l[px + 1] -= c;
            diff_r[py - k + 1] += c;
        }
    }

    let mut acc = 0.0_f64;
    for q in 0..a {
        acc += diff_l[q];
        out_g2[q] = acc;
    }
    out_g2[a] = 0.0;
    let mut acc_r = 0.0_f64;
    for q in (a + 1)..=rlen {
        acc_r += diff_r[q];
        out_g2[q] = acc_r;
    }
}

/// Incremental O(min(|seg|, m - |seg|) * deg) objective delta for reversing `pi[a..=b]`.
/// When `EXACT == true`, uses exact `f64::ln()`; when `EXACT == false`, uses `fast_ln` (`< 1.1e-6` error)
/// for ultra-fast candidate screening followed by exact verification on the winning candidate.
#[inline]
fn delta_2opt_reversal<const EXACT: bool>(
    pi: &[usize],
    a: usize,
    b: usize,
    npos: &[NodePos],
    inc: &[Vec<(usize, f64)>],
    gfa_pairs: &HashSet<(usize, usize)>,
    gfa_bonus: f64,
    d0: f64,
) -> f64 {
    let m = pi.len();
    if a >= b || (a == 0 && b + 1 == m) {
        return 0.0;
    }
    let seg_sum = npos[pi[a]].st + npos[pi[b]].en;
    let seg_len = b - a + 1;
    let mut delta = 0.0_f64;

    if seg_len <= m - seg_len {
        for &u in &pi[a..=b] {
            let nu = npos[u];
            let u_st_new = seg_sum - nu.en;
            let u_en_new = seg_sum - nu.st;
            for &(v, w) in &inc[u] {
                let nv = npos[v];
                if nv.pos >= a && nv.pos <= b {
                    continue;
                }
                let (g_old, g_new) = if nv.pos > b {
                    ((nv.st - nu.en).max(0.0), (nv.st - u_en_new).max(0.0))
                } else {
                    ((nu.st - nv.en).max(0.0), (u_st_new - nv.en).max(0.0))
                };
                let ratio = (d0 + g_new) / (d0 + g_old);
                delta += w * if EXACT { ratio.ln() } else { fast_ln(ratio) };
            }
        }
    } else {
        for &v in &pi[..a] {
            let ve = npos[v].en;
            for &(u, w) in &inc[v] {
                let nu = npos[u];
                if nu.pos < a || nu.pos > b {
                    continue;
                }
                let g_old = (nu.st - ve).max(0.0);
                let g_new = ((seg_sum - nu.en) - ve).max(0.0);
                let ratio = (d0 + g_new) / (d0 + g_old);
                delta += w * if EXACT { ratio.ln() } else { fast_ln(ratio) };
            }
        }
        for &v in &pi[(b + 1)..m] {
            let vs = npos[v].st;
            for &(u, w) in &inc[v] {
                let nu = npos[u];
                if nu.pos < a || nu.pos > b {
                    continue;
                }
                let g_old = (vs - nu.en).max(0.0);
                let g_new = (vs - (seg_sum - nu.st)).max(0.0);
                let ratio = (d0 + g_new) / (d0 + g_old);
                delta += w * if EXACT { ratio.ln() } else { fast_ln(ratio) };
            }
        }
    }

    if gfa_bonus > 0.0 && !gfa_pairs.is_empty() {
        if a > 0 {
            let left = pi[a - 1];
            if gfa_pairs.contains(&(left, pi[a])) {
                delta += gfa_bonus;
            }
            if gfa_pairs.contains(&(left, pi[b])) {
                delta -= gfa_bonus;
            }
        }
        if b + 1 < m {
            let right = pi[b + 1];
            if gfa_pairs.contains(&(pi[b], right)) {
                delta += gfa_bonus;
            }
            if gfa_pairs.contains(&(pi[a], right)) {
                delta -= gfa_bonus;
            }
        }
    }
    delta
}

/// Group-1 (incident edges of relocated segment `pi[a..a+k]`) + exact GFA seam delta.
/// Complexity: `O(k * deg)` — ~25x faster than Group-2; used to screen candidate `(q, rev)` slots
/// in Or-opt `k=2..4` before evaluating Group-2 once per top unique `q`.
#[inline]
fn delta_relocate_g1_gfa<const EXACT: bool>(
    pi: &[usize],
    a: usize,
    k: usize,
    q: usize,
    rev: bool,
    npos: &[NodePos],
    inc: &[Vec<(usize, f64)>],
    gfa_pairs: &HashSet<(usize, usize)>,
    gfa_bonus: f64,
    d0: f64,
) -> f64 {
    let m = pi.len();
    if q == a {
        return if rev && k >= 2 {
            delta_2opt_reversal::<EXACT>(pi, a, a + k - 1, npos, inc, gfa_pairs, gfa_bonus, d0)
        } else {
            0.0
        };
    }

    let seg_end = a + k;
    let seg_lo_old = npos[pi[a]].st;
    let seg_hi_old = npos[pi[seg_end - 1]].en;
    let seg_bp = seg_hi_old - seg_lo_old;
    let mut delta = 0.0_f64;

    if q > a {
        let m_lo = seg_end;
        let m_hi = q + k;
        let mid_bp = npos[pi[m_hi - 1]].en - npos[pi[m_lo]].st;
        let seg_new_lo = seg_lo_old + mid_bp;

        for &u in &pi[a..seg_end] {
            let nu = npos[u];
            let (u_st_new, u_en_new) = if rev {
                (seg_new_lo + (seg_hi_old - nu.en), seg_new_lo + (seg_hi_old - nu.st))
            } else {
                (nu.st + mid_bp, nu.en + mid_bp)
            };
            for &(v, w) in &inc[u] {
                let nv = npos[v];
                if nv.pos >= a && nv.pos < seg_end {
                    continue;
                }
                let (v_st_new, v_en_new) = if nv.pos >= m_lo && nv.pos < m_hi {
                    (nv.st - seg_bp, nv.en - seg_bp)
                } else {
                    (nv.st, nv.en)
                };
                let g_old = (nv.st - nu.en).max(nu.st - nv.en).max(0.0);
                let g_new = (v_st_new - u_en_new).max(u_st_new - v_en_new).max(0.0);
                let ratio = (d0 + g_new) / (d0 + g_old);
                delta += w * if EXACT { ratio.ln() } else { fast_ln(ratio) };
            }
        }

        if gfa_bonus > 0.0 && !gfa_pairs.is_empty() {
            let (s_first, s_last) = if rev { (pi[seg_end - 1], pi[a]) } else { (pi[a], pi[seg_end - 1]) };
            if a > 0 && gfa_pairs.contains(&(pi[a - 1], pi[a])) {
                delta += gfa_bonus;
            }
            if gfa_pairs.contains(&(pi[seg_end - 1], pi[seg_end])) {
                delta += gfa_bonus;
            }
            if m_hi < m && gfa_pairs.contains(&(pi[m_hi - 1], pi[m_hi])) {
                delta += gfa_bonus;
            }
            if a > 0 && gfa_pairs.contains(&(pi[a - 1], pi[seg_end])) {
                delta -= gfa_bonus;
            }
            if gfa_pairs.contains(&(pi[m_hi - 1], s_first)) {
                delta -= gfa_bonus;
            }
            if m_hi < m && gfa_pairs.contains(&(s_last, pi[m_hi])) {
                delta -= gfa_bonus;
            }
        }
    } else {
        let m_lo = q;
        let m_hi = a;
        let mid_bp = npos[pi[m_hi - 1]].en - npos[pi[m_lo]].st;
        let seg_new_lo = npos[pi[m_lo]].st;

        for &u in &pi[a..seg_end] {
            let nu = npos[u];
            let (u_st_new, u_en_new) = if rev {
                (seg_new_lo + (seg_hi_old - nu.en), seg_new_lo + (seg_hi_old - nu.st))
            } else {
                (nu.st - mid_bp, nu.en - mid_bp)
            };
            for &(v, w) in &inc[u] {
                let nv = npos[v];
                if nv.pos >= a && nv.pos < seg_end {
                    continue;
                }
                let (v_st_new, v_en_new) = if nv.pos >= m_lo && nv.pos < m_hi {
                    (nv.st + seg_bp, nv.en + seg_bp)
                } else {
                    (nv.st, nv.en)
                };
                let g_old = (nv.st - nu.en).max(nu.st - nv.en).max(0.0);
                let g_new = (v_st_new - u_en_new).max(u_st_new - v_en_new).max(0.0);
                let ratio = (d0 + g_new) / (d0 + g_old);
                delta += w * if EXACT { ratio.ln() } else { fast_ln(ratio) };
            }
        }

        if gfa_bonus > 0.0 && !gfa_pairs.is_empty() {
            let (s_first, s_last) = if rev { (pi[seg_end - 1], pi[a]) } else { (pi[a], pi[seg_end - 1]) };
            if q > 0 && gfa_pairs.contains(&(pi[q - 1], pi[q])) {
                delta += gfa_bonus;
            }
            if gfa_pairs.contains(&(pi[a - 1], pi[a])) {
                delta += gfa_bonus;
            }
            if seg_end < m && gfa_pairs.contains(&(pi[seg_end - 1], pi[seg_end])) {
                delta += gfa_bonus;
            }
            if q > 0 && gfa_pairs.contains(&(pi[q - 1], s_first)) {
                delta -= gfa_bonus;
            }
            if gfa_pairs.contains(&(s_last, pi[q])) {
                delta -= gfa_bonus;
            }
            if seg_end < m && gfa_pairs.contains(&(pi[a - 1], pi[seg_end])) {
                delta -= gfa_bonus;
            }
        }
    }
    delta
}

/// Group-2 (edges crossing between shifted middle block `M` and fixed `L U R`) delta.
/// Strictly independent of `rev` (`fwd` vs `rev` share the exact same Group-2 delta!).
#[inline]
fn delta_relocate_g2<const EXACT: bool>(
    pi: &[usize],
    a: usize,
    k: usize,
    q: usize,
    npos: &[NodePos],
    inc: &[Vec<(usize, f64)>],
    d0: f64,
) -> f64 {
    let m = pi.len();
    if q == a {
        return 0.0;
    }
    let seg_end = a + k;
    let seg_bp = npos[pi[seg_end - 1]].en - npos[pi[a]].st;
    let mut delta = 0.0_f64;

    if q > a {
        let m_lo = seg_end;
        let m_hi = q + k;
        let m_cnt = m_hi - m_lo;
        let lr_cnt = m - k - m_cnt;
        if m_cnt <= lr_cnt {
            for &x in &pi[m_lo..m_hi] {
                let nx = npos[x];
                for &(y, w) in &inc[x] {
                    let ny = npos[y];
                    if ny.pos < a {
                        let g_old = (nx.st - ny.en).max(0.0);
                        let g_new = (nx.st - seg_bp - ny.en).max(0.0);
                        let r = (d0 + g_new) / (d0 + g_old);
                        delta += w * if EXACT { r.ln() } else { fast_ln(r) };
                    } else if ny.pos >= m_hi {
                        let g_old = (ny.st - nx.en).max(0.0);
                        let g_new = (ny.st - (nx.en - seg_bp)).max(0.0);
                        let r = (d0 + g_new) / (d0 + g_old);
                        delta += w * if EXACT { r.ln() } else { fast_ln(r) };
                    }
                }
            }
        } else {
            for &y in &pi[..a] {
                let ye = npos[y].en;
                for &(x, w) in &inc[y] {
                    let nx = npos[x];
                    if nx.pos >= m_lo && nx.pos < m_hi {
                        let g_old = (nx.st - ye).max(0.0);
                        let g_new = (nx.st - seg_bp - ye).max(0.0);
                        let r = (d0 + g_new) / (d0 + g_old);
                        delta += w * if EXACT { r.ln() } else { fast_ln(r) };
                    }
                }
            }
            for &y in &pi[m_hi..m] {
                let ys = npos[y].st;
                for &(x, w) in &inc[y] {
                    let nx = npos[x];
                    if nx.pos >= m_lo && nx.pos < m_hi {
                        let g_old = (ys - nx.en).max(0.0);
                        let g_new = (ys - (nx.en - seg_bp)).max(0.0);
                        let r = (d0 + g_new) / (d0 + g_old);
                        delta += w * if EXACT { r.ln() } else { fast_ln(r) };
                    }
                }
            }
        }
    } else {
        let m_lo = q;
        let m_hi = a;
        let m_cnt = m_hi - m_lo;
        let lr_cnt = m - k - m_cnt;
        if m_cnt <= lr_cnt {
            for &x in &pi[m_lo..m_hi] {
                let nx = npos[x];
                for &(y, w) in &inc[x] {
                    let ny = npos[y];
                    if ny.pos < q {
                        let g_old = (nx.st - ny.en).max(0.0);
                        let g_new = (nx.st + seg_bp - ny.en).max(0.0);
                        let r = (d0 + g_new) / (d0 + g_old);
                        delta += w * if EXACT { r.ln() } else { fast_ln(r) };
                    } else if ny.pos >= seg_end {
                        let g_old = (ny.st - nx.en).max(0.0);
                        let g_new = (ny.st - (nx.en + seg_bp)).max(0.0);
                        let r = (d0 + g_new) / (d0 + g_old);
                        delta += w * if EXACT { r.ln() } else { fast_ln(r) };
                    }
                }
            }
        } else {
            for &y in &pi[..q] {
                let ye = npos[y].en;
                for &(x, w) in &inc[y] {
                    let nx = npos[x];
                    if nx.pos >= m_lo && nx.pos < m_hi {
                        let g_old = (nx.st - ye).max(0.0);
                        let g_new = (nx.st + seg_bp - ye).max(0.0);
                        let r = (d0 + g_new) / (d0 + g_old);
                        delta += w * if EXACT { r.ln() } else { fast_ln(r) };
                    }
                }
            }
            for &y in &pi[seg_end..m] {
                let ys = npos[y].st;
                for &(x, w) in &inc[y] {
                    let nx = npos[x];
                    if nx.pos >= m_lo && nx.pos < m_hi {
                        let g_old = (ys - nx.en).max(0.0);
                        let g_new = (ys - (nx.en + seg_bp)).max(0.0);
                        let r = (d0 + g_new) / (d0 + g_old);
                        delta += w * if EXACT { r.ln() } else { fast_ln(r) };
                    }
                }
            }
        }
    }
    delta
}

#[inline]
fn delta_relocate_exact(
    pi: &[usize],
    a: usize,
    k: usize,
    q: usize,
    rev: bool,
    npos: &[NodePos],
    inc: &[Vec<(usize, f64)>],
    gfa_pairs: &HashSet<(usize, usize)>,
    gfa_bonus: f64,
    d0: f64,
) -> f64 {
    delta_relocate_g1_gfa::<true>(pi, a, k, q, rev, npos, inc, gfa_pairs, gfa_bonus, d0)
        + delta_relocate_g2::<true>(pi, a, k, q, npos, inc, d0)
}

fn polish_single_order(
    init: &[usize],
    lengths: &[f64],
    edges: &[(usize, usize, f64)],
    inc: &[Vec<(usize, f64)>],
    top_nbrs: &[Vec<usize>],
    gfa_pairs: &HashSet<(usize, usize)>,
    gfa_bonus: f64,
    d0: f64,
    by_len_desc: &[usize],
) -> (Vec<usize>, f64) {
    let m = init.len();
    let mut pi = init.to_vec();
    let mut npos = vec![NodePos::default(); m];
    let mut best_c = eval_order_cost(&pi, lengths, edges, gfa_pairs, gfa_bonus, d0, &mut npos);
    if m <= 2 {
        return (pi, best_c);
    }

    let mut rem_st = vec![0.0_f64; m];
    let mut rem_en = vec![0.0_f64; m];
    let mut rem = Vec::with_capacity(m);
    let mut slot_x = Vec::with_capacity(m);
    let mut slot_scores = Vec::with_capacity(m);
    let mut seg_tmp = Vec::with_capacity(4);
    let mut cand_ab_vec: Vec<(usize, usize)> = Vec::with_capacity(m * 32);
    let mut pos_adj = PosAdj::default();
    let mut pos_edges: Vec<PosEdge> = Vec::with_capacity(edges.len());
    let mut diff_l = vec![0.0_f64; m + 2];
    let mut diff_r = vec![0.0_f64; m + 2];
    let mut g2_buf = vec![0.0_f64; m + 1];

    for _round in 0..16 {
        let mut improved = false;

        // 1. Exact steepest 2-opt segment reversal: position-ordered `fast_ln` screens out
        //    non-competitive candidates, and every candidate within `1e-3` of the current best
        //    is verified with exact `f64::ln()`.
        fill_node_pos(&pi, lengths, &mut npos);
        pos_adj.rebuild(&pi, &npos, inc, d0);
        cand_ab_vec.clear();
        let local_w = if m <= 120 { 32 } else { 22 };
        for a in 0..(m - 1) {
            let b_max = (a + local_w).min(m);
            for b in (a + 1)..b_max {
                cand_ab_vec.push((a, b));
            }
            if a > 0 {
                for &v in &top_nbrs[pi[a - 1]] {
                    let b = npos[v].pos;
                    if b > a {
                        cand_ab_vec.push((a, b));
                    }
                }
            }
            for &v in &top_nbrs[pi[a]] {
                let bp1 = npos[v].pos;
                if bp1 > a + 1 {
                    cand_ab_vec.push((a, bp1 - 1));
                }
            }
        }
        let step_arm = (m / 16).max(1);
        let mut a_c = 0;
        while a_c + 1 < m {
            let mut b_c = a_c + step_arm;
            while b_c < m {
                cand_ab_vec.push((a_c, b_c));
                b_c += step_arm;
            }
            a_c += step_arm;
        }
        cand_ab_vec.sort_unstable();
        cand_ab_vec.dedup();

        let mut best_2opt: Option<(usize, usize)> = None;
        let mut best_2delta = -1e-9_f64;
        for &(a, b) in &cand_ab_vec {
            let d_fast =
                delta_2opt_pos::<false>(&pi, a, b, &npos, &pos_adj, gfa_pairs, gfa_bonus, d0);
            if d_fast < best_2delta + 1e-3 {
                let d_exact =
                    delta_2opt_reversal::<true>(&pi, a, b, &npos, inc, gfa_pairs, gfa_bonus, d0);
                if d_exact < best_2delta {
                    best_2delta = d_exact;
                    best_2opt = Some((a, b));
                }
            }
        }
        if let Some((a, b)) = best_2opt {
            pi[a..=b].reverse();
            best_c = eval_order_cost(&pi, lengths, edges, gfa_pairs, gfa_bonus, d0, &mut npos);
            improved = true;
        }

        // 2. Fast Or-opt k=1 (longest-first: fast_ln incident-edge slot ranking -> exact top-4 + GFA verification)
        fill_node_pos(&pi, lengths, &mut npos);
        for &u in by_len_desc {
            let nbrs = &inc[u];
            if nbrs.is_empty() {
                continue;
            }
            let a = npos[u].pos;
            rem.clear();
            rem.extend_from_slice(&pi[..a]);
            rem.extend_from_slice(&pi[(a + 1)..]);

            let mut cur = 0.0_f64;
            slot_x.clear();
            slot_x.push(0.0);
            for &x in &rem {
                let lx = lengths[x];
                rem_st[x] = cur;
                cur += lx;
                rem_en[x] = cur;
                slot_x.push(cur);
            }
            let lu = lengths[u];
            slot_scores.clear();
            for (q, &sx) in slot_x.iter().enumerate() {
                let mut sc = 0.0_f64;
                let u_en = sx + lu;
                for &(v, w) in nbrs {
                    let sh = if rem_st[v] >= sx { lu } else { 0.0 };
                    let vst = rem_st[v] + sh;
                    let ven = rem_en[v] + sh;
                    let gap = (vst - u_en).max(sx - ven).max(0.0);
                    sc += w * fast_ln(d0 + gap);
                }
                slot_scores.push((sc, q));
            }
            slot_scores.sort_unstable_by(|x, y| x.0.total_cmp(&y.0));

            let mut top_qs: Vec<usize> = slot_scores.iter().take(4).map(|&(_, q)| q).collect();
            if !gfa_pairs.is_empty() {
                for q in 0..=rem.len() {
                    let gfa_hit = (q > 0 && gfa_pairs.contains(&(rem[q - 1], u)))
                        || (q < rem.len() && gfa_pairs.contains(&(u, rem[q])));
                    if gfa_hit && !top_qs.contains(&q) {
                        top_qs.push(q);
                    }
                }
            }

            let mut best_q = a;
            let mut best_d = -1e-9_f64;
            for q in top_qs {
                if q == a {
                    continue;
                }
                let d = delta_relocate_exact(&pi, a, 1, q, false, &npos, inc, gfa_pairs, gfa_bonus, d0);
                if d < best_d {
                    best_d = d;
                    best_q = q;
                }
            }
            if best_q != a {
                pi.clear();
                pi.extend_from_slice(&rem[..best_q]);
                pi.push(u);
                pi.extend_from_slice(&rem[best_q..]);
                best_c += best_d;
                fill_node_pos(&pi, lengths, &mut npos);
                improved = true;
            }
        }
        if improved {
            best_c = eval_order_cost(&pi, lengths, edges, gfa_pairs, gfa_bonus, d0, &mut npos);
        }

        // 3. Exact exhaustive Or-opt k=2, 3, 4: computes Group-2 for ALL `q` in one O(|E|) sweep
        //    per `(a, k)` using `fast_ln` screening, and verifies candidates `< 1e-3` via exact `f64::ln()`.
        if !improved && m >= 5 {
            fill_node_pos(&pi, lengths, &mut npos);
            build_pos_edges(edges, &npos, d0, &mut pos_edges);
            'seg_loop: for seg_k in [2usize, 3, 4] {
                if m <= seg_k + 1 {
                    continue;
                }
                let rlen = m - seg_k;
                let step_p = (rlen / 8).max(1);
                for a in 0..=(m - seg_k) {
                    let s_first = pi[a];
                    let s_last = pi[a + seg_k - 1];
                    let mut c_ps: Vec<usize> = Vec::with_capacity(28);
                    let mut p0 = 0;
                    while p0 <= rlen {
                        c_ps.push(p0);
                        p0 += step_p;
                    }
                    if *c_ps.last().unwrap_or(&0) != rlen {
                        c_ps.push(rlen);
                    }
                    for &v in top_nbrs[s_first].iter().chain(top_nbrs[s_last].iter()) {
                        let pv = npos[v].pos;
                        if pv < a {
                            c_ps.push(pv);
                            c_ps.push(pv + 1);
                        } else if pv >= a + seg_k {
                            let pr = pv - seg_k;
                            c_ps.push(pr);
                            c_ps.push(pr + 1);
                        }
                    }
                    c_ps.sort_unstable();
                    c_ps.dedup();

                    let seg_bp = npos[s_last].en - npos[s_first].st;
                    compute_relocate_g2_sweep::<false>(
                        m,
                        a,
                        seg_k,
                        seg_bp,
                        &pos_edges,
                        d0,
                        &mut diff_l,
                        &mut diff_r,
                        &mut g2_buf,
                    );

                    for &q in &c_ps {
                        if q == a {
                            continue;
                        }
                        let d2_fast = g2_buf[q];
                        let d1f_fast = delta_relocate_g1_gfa::<false>(
                            &pi, a, seg_k, q, false, &npos, inc, gfa_pairs, gfa_bonus, d0,
                        );
                        if d1f_fast + d2_fast < 1e-3 {
                            let df_exact = delta_relocate_exact(
                                &pi, a, seg_k, q, false, &npos, inc, gfa_pairs, gfa_bonus, d0,
                            );
                            if df_exact < -1e-9 {
                                seg_tmp.clear();
                                seg_tmp.extend_from_slice(&pi[a..(a + seg_k)]);
                                rem.clear();
                                rem.extend_from_slice(&pi[..a]);
                                rem.extend_from_slice(&pi[(a + seg_k)..]);
                                pi.clear();
                                pi.extend_from_slice(&rem[..q]);
                                pi.extend_from_slice(&seg_tmp);
                                pi.extend_from_slice(&rem[q..]);
                                best_c = eval_order_cost(&pi, lengths, edges, gfa_pairs, gfa_bonus, d0, &mut npos);
                                improved = true;
                                break 'seg_loop;
                            }
                        }
                        let d1r_fast = delta_relocate_g1_gfa::<false>(
                            &pi, a, seg_k, q, true, &npos, inc, gfa_pairs, gfa_bonus, d0,
                        );
                        if d1r_fast + d2_fast < 1e-3 {
                            let dr_exact = delta_relocate_exact(
                                &pi, a, seg_k, q, true, &npos, inc, gfa_pairs, gfa_bonus, d0,
                            );
                            if dr_exact < -1e-9 {
                                seg_tmp.clear();
                                seg_tmp.extend_from_slice(&pi[a..(a + seg_k)]);
                                rem.clear();
                                rem.extend_from_slice(&pi[..a]);
                                rem.extend_from_slice(&pi[(a + seg_k)..]);
                                pi.clear();
                                pi.extend_from_slice(&rem[..q]);
                                for &x in seg_tmp.iter().rev() {
                                    pi.push(x);
                                }
                                pi.extend_from_slice(&rem[q..]);
                                best_c = eval_order_cost(&pi, lengths, edges, gfa_pairs, gfa_bonus, d0, &mut npos);
                                improved = true;
                                break 'seg_loop;
                            }
                        }
                    }
                }
            }
        }

        if !improved {
            break;
        }
    }

    (pi, best_c)
}

fn build_norm_t4(
    m: usize,
    lengths: &[f64],
    t4_edges: &[(usize, usize, f64, f64, f64, f64)],
) -> (Vec<[f64; 4]>, f64, f64) {
    let mut raw = vec![[0.0_f64; 4]; m * m];
    let mut cl_exp = vec![[0.0_f64; 2]; m];
    for &(u, v, w00, w01, w10, w11) in t4_edges {
        if u >= m || v >= m || u == v {
            continue;
        }
        raw[u * m + v] = [w00, w01, w10, w11];
        raw[v * m + u] = [w00, w10, w01, w11];
        cl_exp[u][0] += w00 + w01;
        cl_exp[u][1] += w10 + w11;
        cl_exp[v][0] += w00 + w10;
        cl_exp[v][1] += w01 + w11;
    }
    // Per-endpoint exposure normalization with adaptive cluster floor + smooth length balance:
    // Cancels both CN/mappability asymmetry across halves (e.g. half-repeat blocks) AND prevents
    // low-coverage tiny blocks from inflating 1/sqrt(exp) and overriding giant chromosome backbones.
    let mut pos_exp: Vec<f64> = Vec::with_capacity(2 * m);
    for i in 0..m {
        if cl_exp[i][0] > 0.0 {
            pos_exp.push(cl_exp[i][0]);
        }
        if cl_exp[i][1] > 0.0 {
            pos_exp.push(cl_exp[i][1]);
        }
    }
    let exp_floor = if !pos_exp.is_empty() {
        pos_exp.sort_unstable_by(|a, b| a.total_cmp(b));
        (0.25 * pos_exp[pos_exp.len() / 2]).max(1.0)
    } else {
        1.0
    };
    let mut inv_sq = vec![[1.0_f64; 2]; m];
    for i in 0..m {
        inv_sq[i][0] = 1.0 / (cl_exp[i][0] + exp_floor).sqrt();
        inv_sq[i][1] = 1.0 / (cl_exp[i][1] + exp_floor).sqrt();
    }

    // Scale-invariant smooth length balance ((L_i * L_j) / L_med^2)^0.25 matching W_obj.
    let mut sorted_lens: Vec<f64> = lengths.iter().map(|&l| l.max(1.0)).collect();
    sorted_lens.sort_unstable_by(|a, b| a.total_cmp(b));
    let l_med = if !sorted_lens.is_empty() {
        sorted_lens[sorted_lens.len() / 2].max(1.0)
    } else {
        1.0
    };
    let l_pow: Vec<f64> = lengths.iter().map(|&l| (l.max(1.0) / l_med).powf(0.25)).collect();

    let mut t_norm = vec![[0.0_f64; 4]; m * m];
    let mut nz_vals: Vec<f64> = Vec::new();
    let mut total_tnorm_sum = 0.0_f64;
    for i in 0..m {
        for j in 0..m {
            if i == j {
                continue;
            }
            let r = raw[i * m + j];
            if r[0] == 0.0 && r[1] == 0.0 && r[2] == 0.0 && r[3] == 0.0 {
                continue;
            }
            let sc = l_pow[i] * l_pow[j];
            let n00 = r[0] * inv_sq[i][0] * inv_sq[j][0] * sc;
            let n01 = r[1] * inv_sq[i][0] * inv_sq[j][1] * sc;
            let n10 = r[2] * inv_sq[i][1] * inv_sq[j][0] * sc;
            let n11 = r[3] * inv_sq[i][1] * inv_sq[j][1] * sc;
            t_norm[i * m + j] = [n00, n01, n10, n11];
            if i < j {
                total_tnorm_sum += n00 + n01 + n10 + n11;
            }
            for val in [n00, n01, n10, n11] {
                if val > 0.0 {
                    nz_vals.push(val);
                }
            }
        }
    }
    let gfa_ob = if !nz_vals.is_empty() {
        nz_vals.sort_unstable_by(|a, b| a.total_cmp(b));
        let idx95 = ((nz_vals.len() - 1) as f64 * 0.95).round() as usize;
        (nz_vals[idx95] * 5.0).max(0.5)
    } else {
        1.0
    };
    (t_norm, gfa_ob, total_tnorm_sum)
}

fn orient_viterbi_icm(
    pi: &[usize],
    lengths: &[f64],
    t_norm: &[[f64; 4]],
    m: usize,
    gfa_dir: &HashMap<(usize, usize), Vec<(u8, u8)>>,
    gfa_ob: f64,
) -> (Vec<u8>, f64) {
    if m <= 1 {
        return (vec![0u8; m], 0.0);
    }
    let mut starts = vec![0.0_f64; m];
    let mut ends = vec![0.0_f64; m];
    let mut cur = 0.0_f64;
    for p in 0..m {
        starts[p] = cur;
        cur += lengths[pi[p]];
        ends[p] = cur;
    }

    let lam = 3_000_000.0_f64;
    let max_gap = 25_000_000.0_f64;
    let mut k_mat = vec![0.0_f64; m * m];
    let mut band_lo = vec![0usize; m];
    let mut band_hi = vec![0usize; m];
    for p in 0..m {
        band_lo[p] = p;
        band_hi[p] = p;
    }
    for p in 0..m {
        for q in (p + 1)..m {
            let gap = (starts[q] - ends[p]).max(0.0);
            if gap > max_gap {
                break;
            }
            let kv = 1.0 / (1.0 + gap / lam);
            k_mat[p * m + q] = kv;
            k_mat[q * m + p] = kv;
            band_hi[p] = q;
            if p < band_lo[q] {
                band_lo[q] = p;
            }
        }
    }

    let mut unary = vec![[0.0_f64; 2]; m];
    for p in 0..m {
        let u = pi[p];
        let mut s_plus = 0.0_f64;
        for q in band_lo[p]..=band_hi[p] {
            if q == p {
                continue;
            }
            let kv = k_mat[p * m + q];
            if kv <= 0.0 {
                continue;
            }
            let v = pi[q];
            let t = t_norm[u * m + v];
            let wl = t[0] + t[1];
            let wr = t[2] + t[3];
            if q > p {
                s_plus += kv * (wr - wl);
            } else {
                s_plus += kv * (wl - wr);
            }
        }
        unary[p] = [s_plus, -s_plus];
    }

    let mut dp = vec![[0.0_f64; 2]; m];
    let mut back = vec![[0u8; 2]; m];
    dp[0] = unary[0];
    for p in 1..m {
        let u = pi[p - 1];
        let v = pi[p];
        let t = t_norm[u * m + v];
        let glinks = gfa_dir.get(&(u, v));
        for ov in 0..2usize {
            let ev_in = ov;
            let mut best_val = f64::NEG_INFINITY;
            let mut best_prev = 0u8;
            for ou in 0..2usize {
                let eu_in = 1 - ou;
                let mut tr = t[eu_in * 2 + ev_in] - t[(1 - eu_in) * 2 + (1 - ev_in)];
                if let Some(gl) = glinks {
                    if gl.iter().any(|&(a, b)| a as usize == eu_in && b as usize == ev_in) {
                        tr += gfa_ob;
                    }
                }
                let val = dp[p - 1][ou] + tr;
                if val > best_val {
                    best_val = val;
                    best_prev = ou as u8;
                }
            }
            dp[p][ov] = best_val + unary[p][ov];
            back[p][ov] = best_prev;
        }
    }

    let mut ori = vec![0u8; m];
    ori[m - 1] = if dp[m - 1][0] >= dp[m - 1][1] { 0 } else { 1 };
    for p in (0..(m - 1)).rev() {
        ori[p] = back[p + 1][ori[p + 1] as usize];
    }

    for _ in 0..15 {
        let mut chg = false;
        for p in 0..m {
            let u = pi[p];
            let mut s_plus = 0.0_f64;
            for q in band_lo[p]..=band_hi[p] {
                if q == p {
                    continue;
                }
                let kv = k_mat[p * m + q];
                if kv <= 0.0 {
                    continue;
                }
                let v = pi[q];
                let t = t_norm[u * m + v];
                let oq = ori[q] as usize;
                if q > p {
                    let ej_in = oq;
                    let ej_out = 1 - ej_in;
                    let t0 = 1.025 * t[ej_in] + 0.325 * t[ej_out];
                    let t1 = 1.025 * t[2 + ej_in] + 0.325 * t[2 + ej_out];
                    s_plus += kv * (t1 - t0);
                } else {
                    let ej_in = 1 - oq;
                    let ej_out = 1 - ej_in;
                    let t0 = 1.025 * t[ej_in] + 0.325 * t[ej_out];
                    let t1 = 1.025 * t[2 + ej_in] + 0.325 * t[2 + ej_out];
                    s_plus += kv * (t0 - t1);
                }
            }
            let mut s_minus = -s_plus;
            if p > 0 {
                let epr = 1 - ori[p - 1];
                if let Some(gl) = gfa_dir.get(&(pi[p - 1], u)) {
                    if gl.iter().any(|&(a, b)| a == epr && b == 0) {
                        s_plus += gfa_ob;
                    }
                    if gl.iter().any(|&(a, b)| a == epr && b == 1) {
                        s_minus += gfa_ob;
                    }
                }
            }
            if p + 1 < m {
                let enl = ori[p + 1];
                if let Some(gl) = gfa_dir.get(&(u, pi[p + 1])) {
                    if gl.iter().any(|&(a, b)| a == 1 && b == enl) {
                        s_plus += gfa_ob;
                    }
                    if gl.iter().any(|&(a, b)| a == 0 && b == enl) {
                        s_minus += gfa_ob;
                    }
                }
            }
            let bo = if s_plus >= s_minus { 0u8 } else { 1u8 };
            if bo != ori[p] {
                ori[p] = bo;
                chg = true;
            }
        }
        if !chg {
            break;
        }
    }

    let total_ori_score = eval_total_ori_score(pi, &ori, lengths, t_norm, m, gfa_dir, gfa_ob);
    (ori, total_ori_score)
}

fn eval_total_ori_score(
    pi: &[usize],
    ori: &[u8],
    lengths: &[f64],
    t_norm: &[[f64; 4]],
    m: usize,
    gfa_dir: &HashMap<(usize, usize), Vec<(u8, u8)>>,
    gfa_ob: f64,
) -> f64 {
    let mut starts = vec![0.0_f64; m];
    let mut ends = vec![0.0_f64; m];
    let mut cur = 0.0_f64;
    for p in 0..m {
        starts[p] = cur;
        cur += lengths[pi[p]];
        ends[p] = cur;
    }
    let lam = 3_000_000.0_f64;
    let max_gap = 25_000_000.0_f64;
    let mut score = 0.0_f64;
    for p in 0..m {
        let u = pi[p];
        let eu_in = (1 - ori[p]) as usize;
        let eu_out = 1 - eu_in;
        for q in (p + 1)..m {
            let gap = (starts[q] - ends[p]).max(0.0);
            if gap > max_gap {
                break;
            }
            let kv = 1.0 / (1.0 + gap / lam);
            let v = pi[q];
            let ev_in = ori[q] as usize;
            let ev_out = 1 - ev_in;
            let t = t_norm[u * m + v];
            let s = 0.85 * t[eu_in * 2 + ev_in]
                - 0.175 * (t[eu_in * 2 + ev_out] + t[eu_out * 2 + ev_in])
                - 0.50 * t[eu_out * 2 + ev_out];
            score += kv * s;
        }
        if p + 1 < m {
            let ev_in = ori[p + 1];
            if let Some(gl) = gfa_dir.get(&(u, pi[p + 1])) {
                if gl.iter().any(|&(a, b)| a == (eu_in as u8) && b == ev_in) {
                    score += gfa_ob;
                }
            }
        }
    }
    score
}

struct PreparedCluster {
    gfa_pairs: HashSet<(usize, usize)>,
    gfa_dir: HashMap<(usize, usize), Vec<(u8, u8)>>,
    inc: Vec<Vec<(usize, f64)>>,
    top_nbrs: Vec<Vec<usize>>,
    by_len_desc: Vec<usize>,
    inits: Vec<Vec<usize>>,
}

fn prepare_cluster(task: &ClusterTask) -> PreparedCluster {
    let m = task.lengths.len();
    let mut gfa_pairs: HashSet<(usize, usize)> = HashSet::new();
    let mut gfa_dir: HashMap<(usize, usize), Vec<(u8, u8)>> = HashMap::new();
    for &(u, eu, v, ev) in &task.gfa_links {
        if u < m && v < m && u != v {
            gfa_pairs.insert((u, v));
            gfa_pairs.insert((v, u));
            let entry = gfa_dir.entry((u, v)).or_default();
            if !entry.contains(&(eu, ev)) {
                entry.push((eu, ev));
            }
        }
    }

    let mut inc: Vec<Vec<(usize, f64)>> = vec![Vec::new(); m];
    for &(u, v, w) in &task.edges {
        if u < m && v < m && u != v && w > 0.0 {
            inc[u].push((v, w));
            inc[v].push((u, w));
        }
    }
    let mut top_nbrs: Vec<Vec<usize>> = vec![Vec::new(); m];
    for i in 0..m {
        let mut row = inc[i].clone();
        row.sort_unstable_by(|a, b| b.1.total_cmp(&a.1));
        top_nbrs[i] = row.iter().take(10).map(|&(v, _)| v).collect();
    }
    let mut by_len_desc: Vec<usize> = (0..m).collect();
    by_len_desc.sort_unstable_by(|&a, &b| task.lengths[b].total_cmp(&task.lengths[a]));

    let inits: Vec<Vec<usize>> = if task.inits.is_empty() {
        vec![(0..m).collect()]
    } else {
        task.inits.iter().filter(|p| p.len() == m).cloned().collect()
    };

    PreparedCluster {
        gfa_pairs,
        gfa_dir,
        inc,
        top_nbrs,
        by_len_desc,
        inits,
    }
}

const ORI_LAM: f64 = 3_000_000.0;
const ORI_MAX_GAP: f64 = 25_000_000.0;

#[inline(always)]
fn sym_ori_pair(t: &[f64; 4], eu_in: usize, ev_in: usize) -> f64 {
    let eu_out = 1 - eu_in;
    let ev_out = 1 - ev_in;
    0.85 * t[eu_in * 2 + ev_in]
        - 0.175 * (t[eu_in * 2 + ev_out] + t[eu_out * 2 + ev_in])
        - 0.50 * t[eu_out * 2 + ev_out]
}

#[inline]
fn has_gfa_dir(
    gfa_dir: &HashMap<(usize, usize), Vec<(u8, u8)>>,
    u: usize,
    eu: u8,
    v: usize,
    ev: u8,
) -> bool {
    gfa_dir
        .get(&(u, v))
        .map(|gl| gl.iter().any(|&(a, b)| a == eu && b == ev))
        .unwrap_or(false)
}

/// Exact incremental delta of `eval_total_ori_score` for coupled reversal of `[a..=b]`
/// (including `a == b` single-block flip). Because `sym_ori_pair` is symmetric and zero-sum,
/// all internal pairs inside `[a..=b]` and all external pairs outside `[a..=b]` are 100% invariant.
#[inline]
fn delta_ori_reversal(
    pi: &[usize],
    ori: &[u8],
    a: usize,
    b: usize,
    npos: &[NodePos],
    t_norm: &[[f64; 4]],
    m: usize,
    gfa_dir: &HashMap<(usize, usize), Vec<(u8, u8)>>,
    gfa_ob: f64,
) -> f64 {
    if a == 0 && b + 1 == m {
        return 0.0;
    }
    let seg_sum = npos[pi[a]].st + npos[pi[b]].en;
    let left_edge = if a > 0 { npos[pi[a - 1]].en } else { 0.0 };
    let right_edge = if b + 1 < m { npos[pi[b + 1]].st } else { 0.0 };
    let mut delta = 0.0_f64;

    for p in a..=b {
        let u = pi[p];
        let nu = npos[u];
        let u_st_new = seg_sum - nu.en;
        let u_en_new = seg_sum - nu.st;
        let op = ori[p] as usize;
        let op_flip = 1 - op;

        // External neighbors to the left (q < a), skipped in O(1) if both old & new positions exceed ORI_MAX_GAP
        if a > 0 && ((nu.st - left_edge) <= ORI_MAX_GAP || (u_st_new - left_edge) <= ORI_MAX_GAP) {
            let mut q = a;
            while q > 0 {
                q -= 1;
                let v = pi[q];
                let nv = npos[v];
                let g_old = (nu.st - nv.en).max(0.0);
                let g_new = (u_st_new - nv.en).max(0.0);
                if g_old > ORI_MAX_GAP && g_new > ORI_MAX_GAP {
                    break;
                }
                let t = &t_norm[v * m + u];
                if t[0] == 0.0 && t[1] == 0.0 && t[2] == 0.0 && t[3] == 0.0 {
                    continue;
                }
                let ev_in = (1 - ori[q]) as usize;
                if g_old <= ORI_MAX_GAP {
                    let kv_o = 1.0 / (1.0 + g_old / ORI_LAM);
                    delta -= kv_o * sym_ori_pair(t, ev_in, op);
                }
                if g_new <= ORI_MAX_GAP {
                    let kv_n = 1.0 / (1.0 + g_new / ORI_LAM);
                    delta += kv_n * sym_ori_pair(t, ev_in, op_flip);
                }
            }
        }

        // External neighbors to the right (q > b), skipped in O(1) if both old & new positions exceed ORI_MAX_GAP
        if b + 1 < m
            && ((right_edge - nu.en) <= ORI_MAX_GAP || (right_edge - u_en_new) <= ORI_MAX_GAP)
        {
            for q in (b + 1)..m {
                let v = pi[q];
                let nv = npos[v];
                let g_old = (nv.st - nu.en).max(0.0);
                let g_new = (nv.st - u_en_new).max(0.0);
                if g_old > ORI_MAX_GAP && g_new > ORI_MAX_GAP {
                    break;
                }
                let t = &t_norm[u * m + v];
                if t[0] == 0.0 && t[1] == 0.0 && t[2] == 0.0 && t[3] == 0.0 {
                    continue;
                }
                let ev_in = ori[q] as usize;
                if g_old <= ORI_MAX_GAP {
                    let kv_o = 1.0 / (1.0 + g_old / ORI_LAM);
                    delta -= kv_o * sym_ori_pair(t, op_flip, ev_in);
                }
                if g_new <= ORI_MAX_GAP {
                    let kv_n = 1.0 / (1.0 + g_new / ORI_LAM);
                    delta += kv_n * sym_ori_pair(t, op, ev_in);
                }
            }
        }
    }

    if gfa_ob > 0.0 && !gfa_dir.is_empty() {
        if a > 0 {
            let l_node = pi[a - 1];
            let l_end = 1 - ori[a - 1];
            if has_gfa_dir(gfa_dir, l_node, l_end, pi[a], ori[a]) {
                delta -= gfa_ob;
            }
            if has_gfa_dir(gfa_dir, l_node, l_end, pi[b], 1 - ori[b]) {
                delta += gfa_ob;
            }
        }
        if b + 1 < m {
            let r_node = pi[b + 1];
            let r_end = ori[b + 1];
            if has_gfa_dir(gfa_dir, pi[b], 1 - ori[b], r_node, r_end) {
                delta -= gfa_ob;
            }
            if has_gfa_dir(gfa_dir, pi[a], ori[a], r_node, r_end) {
                delta += gfa_ob;
            }
        }
    }
    delta
}

/// Group-2 (shifted middle nodes vs stationary outside nodes) orientation delta for relocating `pi[a]` to `q`.
/// Independent of `new_ou`, so computed ONCE per `(a, q)` using sparse `t4_inc`.
#[inline]
fn delta_ori_relocate_g2(
    pi: &[usize],
    ori: &[u8],
    a: usize,
    q: usize,
    npos: &[NodePos],
    lengths: &[f64],
    t4_inc: &[Vec<(usize, [f64; 4])>],
) -> f64 {
    if q == a {
        return 0.0;
    }
    let lu = lengths[pi[a]];
    let (m_lo, m_hi, mid_shift) = if q > a {
        (a + 1, q + 1, -lu)
    } else {
        (q, a, lu)
    };
    let mut delta = 0.0_f64;
    let m = pi.len();
    let mid_len = m_hi - m_lo;
    let out_len = m - 1 - mid_len;
    if mid_len <= out_len {
        for pw in m_lo..m_hi {
            let w = pi[pw];
            let nw = npos[w];
            let ow = ori[pw] as usize;
            let w_st_n = nw.st + mid_shift;
            let w_en_n = nw.en + mid_shift;
            for &(v, ref t) in &t4_inc[w] {
                let nv = npos[v];
                let pv = nv.pos;
                if pv == a || (pv >= m_lo && pv < m_hi) {
                    continue;
                }
                let (g_old, g_new) = if pv < m_lo {
                    ((nw.st - nv.en).max(0.0), (w_st_n - nv.en).max(0.0))
                } else {
                    ((nv.st - nw.en).max(0.0), (nv.st - w_en_n).max(0.0))
                };
                if g_old > ORI_MAX_GAP && g_new > ORI_MAX_GAP {
                    continue;
                }
                let kv_o = if g_old <= ORI_MAX_GAP { 1.0 / (1.0 + g_old / ORI_LAM) } else { 0.0 };
                let kv_n = if g_new <= ORI_MAX_GAP { 1.0 / (1.0 + g_new / ORI_LAM) } else { 0.0 };
                if (kv_n - kv_o).abs() > 0.0 {
                    // t is t_norm[w * m + v] = [w0v0, w0v1, w1v0, w1v1]
                    let s = if pv < m_lo {
                        // v is left (right-facing = 1 - ori[pv]), w is right (left-facing = ow)
                        let ev_in = (1 - ori[pv]) as usize;
                        let ev_out = 1 - ev_in;
                        let ew_out = 1 - ow;
                        0.85 * t[ow * 2 + ev_in]
                            - 0.175 * (t[ow * 2 + ev_out] + t[ew_out * 2 + ev_in])
                            - 0.50 * t[ew_out * 2 + ev_out]
                    } else {
                        sym_ori_pair(t, 1 - ow, ori[pv] as usize)
                    };
                    delta += (kv_n - kv_o) * s;
                }
            }
        }
    } else {
        for (pv, &v) in pi.iter().enumerate() {
            if pv == a || (pv >= m_lo && pv < m_hi) {
                continue;
            }
            let nv = npos[v];
            let ov = ori[pv] as usize;
            for &(w, ref t) in &t4_inc[v] {
                let nw = npos[w];
                let pw = nw.pos;
                if pw < m_lo || pw >= m_hi {
                    continue;
                }
                let w_st_n = nw.st + mid_shift;
                let w_en_n = nw.en + mid_shift;
                let (g_old, g_new) = if pv < m_lo {
                    ((nw.st - nv.en).max(0.0), (w_st_n - nv.en).max(0.0))
                } else {
                    ((nv.st - nw.en).max(0.0), (nv.st - w_en_n).max(0.0))
                };
                if g_old > ORI_MAX_GAP && g_new > ORI_MAX_GAP {
                    continue;
                }
                let kv_o = if g_old <= ORI_MAX_GAP { 1.0 / (1.0 + g_old / ORI_LAM) } else { 0.0 };
                let kv_n = if g_new <= ORI_MAX_GAP { 1.0 / (1.0 + g_new / ORI_LAM) } else { 0.0 };
                if (kv_n - kv_o).abs() > 0.0 {
                    // t is t_norm[v * m + w]
                    let ow = ori[pw] as usize;
                    let s = if pv < m_lo {
                        sym_ori_pair(t, 1 - ov, ow)
                    } else {
                        let ew_in = 1 - ow;
                        let ew_out = 1 - ew_in;
                        let ev_out = 1 - ov;
                        0.85 * t[ov * 2 + ew_in]
                            - 0.175 * (t[ov * 2 + ew_out] + t[ev_out * 2 + ew_in])
                            - 0.50 * t[ev_out * 2 + ew_out]
                    };
                    delta += (kv_n - kv_o) * s;
                }
            }
        }
    }
    delta
}

#[derive(Clone, Copy)]
struct PosOriEdge {
    px: u32,
    py: u32,
    gap: f64,
    kv_o: f64,
    s: f64,
}

fn build_pos_ori_edges(
    pi: &[usize],
    ori: &[u8],
    npos: &[NodePos],
    lengths: &[f64],
    t4_inc: &[Vec<(usize, [f64; 4])>],
    out: &mut Vec<PosOriEdge>,
) {
    out.clear();
    let max_blk_len = lengths.iter().copied().fold(0.0_f64, f64::max);
    let max_gap_keep = ORI_MAX_GAP + max_blk_len + 1.0;
    for (px, &u) in pi.iter().enumerate() {
        let nu = npos[u];
        let ou = ori[px] as usize;
        for &(v, ref t) in &t4_inc[u] {
            let nv = npos[v];
            let py = nv.pos;
            if py <= px {
                continue;
            }
            let gap = nv.st - nu.en;
            if gap > max_gap_keep {
                continue;
            }
            let ov = ori[py] as usize;
            let s = sym_ori_pair(t, 1 - ou, ov);
            if s == 0.0 {
                continue;
            }
            let g_old = gap.max(0.0);
            let kv_o = if g_old <= ORI_MAX_GAP {
                1.0 / (1.0 + g_old / ORI_LAM)
            } else {
                0.0
            };
            out.push(PosOriEdge {
                px: px as u32,
                py: py as u32,
                gap,
                kv_o,
                s,
            });
        }
    }
}

/// Exact `O(|E_band|)` difference-array sweep computing `delta_ori_relocate_g2(pi, ori, a, q)` for
/// ALL destination slots `q in 0..m` simultaneously.
fn compute_ori_relocate_g2_sweep(
    m: usize,
    a: usize,
    lu: f64,
    pos_ori_edges: &[PosOriEdge],
    diff_l: &mut [f64],
    diff_r: &mut [f64],
    out_ori_g2: &mut [f64],
) {
    diff_l[..=a].fill(0.0);
    diff_r[(a + 1)..=m].fill(0.0);
    let inv_lam = 1.0 / ORI_LAM;

    for e in pos_ori_edges {
        let px = e.px as usize;
        let py = e.py as usize;
        if py < a {
            let g_new = (e.gap + lu).max(0.0);
            if e.kv_o == 0.0 && g_new > ORI_MAX_GAP {
                continue;
            }
            let kv_n = if g_new <= ORI_MAX_GAP {
                1.0 / (1.0 + g_new * inv_lam)
            } else {
                0.0
            };
            let dk = kv_n - e.kv_o;
            if dk != 0.0 {
                let c = dk * e.s;
                diff_l[px + 1] += c;
                diff_l[py + 1] -= c;
            }
        } else if px > a {
            let g_new = (e.gap + lu).max(0.0);
            if e.kv_o == 0.0 && g_new > ORI_MAX_GAP {
                continue;
            }
            let kv_n = if g_new <= ORI_MAX_GAP {
                1.0 / (1.0 + g_new * inv_lam)
            } else {
                0.0
            };
            let dk = kv_n - e.kv_o;
            if dk != 0.0 {
                let c = dk * e.s;
                diff_r[px] += c;
                diff_r[py] -= c;
            }
        } else if px < a && py > a {
            let g_new = (e.gap - lu).max(0.0);
            if e.kv_o == 0.0 && g_new > ORI_MAX_GAP {
                continue;
            }
            let kv_n = if g_new <= ORI_MAX_GAP {
                1.0 / (1.0 + g_new * inv_lam)
            } else {
                0.0
            };
            let dk = kv_n - e.kv_o;
            if dk != 0.0 {
                let c = dk * e.s;
                diff_l[0] += c;
                diff_l[px + 1] -= c;
                diff_r[py] += c;
            }
        }
    }

    let mut acc = 0.0_f64;
    for q in 0..a {
        acc += diff_l[q];
        out_ori_g2[q] = acc;
    }
    out_ori_g2[a] = 0.0;
    let mut acc_r = 0.0_f64;
    for q in (a + 1)..m {
        acc_r += diff_r[q];
        out_ori_g2[q] = acc_r;
    }
}

/// Group-1 (incident pairs of relocated `pi[a]`) + directed GFA seam orientation delta for `(a, q, new_ou)`.
#[inline]
fn delta_ori_relocate_g1_gfa(
    pi: &[usize],
    ori: &[u8],
    a: usize,
    q: usize,
    new_ou: u8,
    npos: &[NodePos],
    lengths: &[f64],
    t4_inc: &[Vec<(usize, [f64; 4])>],
    gfa_dir: &HashMap<(usize, usize), Vec<(u8, u8)>>,
    gfa_ob: f64,
) -> f64 {
    let m = pi.len();
    let u = pi[a];
    let nu = npos[u];
    let lu = lengths[u];
    let (m_lo, m_hi, mid_shift, u_st_new) = if q > a {
        let m_lo = a + 1;
        let m_hi = q + 1;
        let mid_bp = npos[pi[m_hi - 1]].en - npos[pi[m_lo]].st;
        (m_lo, m_hi, -lu, nu.st + mid_bp)
    } else {
        let m_lo = q;
        let m_hi = a;
        let mid_bp = npos[pi[m_hi - 1]].en - npos[pi[m_lo]].st;
        (m_lo, m_hi, lu, nu.st - mid_bp)
    };
    let u_en_new = u_st_new + lu;
    let old_ou = ori[a] as usize;
    let n_ou = new_ou as usize;
    let mut delta = 0.0_f64;

    for &(v, ref t) in &t4_inc[u] {
        let nv = npos[v];
        let pv = nv.pos;
        let sh = if pv >= m_lo && pv < m_hi { mid_shift } else { 0.0 };
        let v_st_n = nv.st + sh;
        let v_en_n = nv.en + sh;

        let g_old = if pv < a {
            (nu.st - nv.en).max(0.0)
        } else {
            (nv.st - nu.en).max(0.0)
        };
        let v_is_left_new = if q > a { pv < m_hi } else { pv < q };
        let g_new = if v_is_left_new {
            (u_st_new - v_en_n).max(0.0)
        } else {
            (v_st_n - u_en_new).max(0.0)
        };
        if g_old > ORI_MAX_GAP && g_new > ORI_MAX_GAP {
            continue;
        }
        let ov = ori[pv] as usize;
        if g_old <= ORI_MAX_GAP {
            let kv = 1.0 / (1.0 + g_old / ORI_LAM);
            // t is t_norm[u * m + v]
            let s = if pv < a {
                let ev_in = 1 - ov;
                let ev_out = 1 - ev_in;
                let eu_out = 1 - old_ou;
                0.85 * t[old_ou * 2 + ev_in]
                    - 0.175 * (t[old_ou * 2 + ev_out] + t[eu_out * 2 + ev_in])
                    - 0.50 * t[eu_out * 2 + ev_out]
            } else {
                sym_ori_pair(t, 1 - old_ou, ov)
            };
            delta -= kv * s;
        }
        if g_new <= ORI_MAX_GAP {
            let kv = 1.0 / (1.0 + g_new / ORI_LAM);
            let s = if v_is_left_new {
                let ev_in = 1 - ov;
                let ev_out = 1 - ev_in;
                let eu_out = 1 - n_ou;
                0.85 * t[n_ou * 2 + ev_in]
                    - 0.175 * (t[n_ou * 2 + ev_out] + t[eu_out * 2 + ev_in])
                    - 0.50 * t[eu_out * 2 + ev_out]
            } else {
                sym_ori_pair(t, 1 - n_ou, ov)
            };
            delta += kv * s;
        }
    }

    if gfa_ob > 0.0 && !gfa_dir.is_empty() {
        let u_old_l = ori[a];
        let u_old_r = 1 - ori[a];
        let u_new_l = new_ou;
        let u_new_r = 1 - new_ou;

        if a > 0 && has_gfa_dir(gfa_dir, pi[a - 1], 1 - ori[a - 1], u, u_old_l) {
            delta -= gfa_ob;
        }
        if a + 1 < m && has_gfa_dir(gfa_dir, u, u_old_r, pi[a + 1], ori[a + 1]) {
            delta -= gfa_ob;
        }
        if a > 0
            && a + 1 < m
            && has_gfa_dir(gfa_dir, pi[a - 1], 1 - ori[a - 1], pi[a + 1], ori[a + 1])
        {
            delta += gfa_ob;
        }

        let rem_left = if q == 0 {
            None
        } else {
            let idx = if q - 1 < a { q - 1 } else { q };
            Some((pi[idx], 1 - ori[idx]))
        };
        let rem_right = if q == m - 1 {
            None
        } else {
            let idx = if q < a { q } else { q + 1 };
            Some((pi[idx], ori[idx]))
        };
        if let (Some((ln, le)), Some((rn, re))) = (rem_left, rem_right) {
            if has_gfa_dir(gfa_dir, ln, le, rn, re) {
                delta -= gfa_ob;
            }
        }
        if let Some((ln, le)) = rem_left {
            if has_gfa_dir(gfa_dir, ln, le, u, u_new_l) {
                delta += gfa_ob;
            }
        }
        if let Some((rn, re)) = rem_right {
            if has_gfa_dir(gfa_dir, u, u_new_r, rn, re) {
                delta += gfa_ob;
            }
        }
    }
    delta
}

/// Compute 1D geometric-integral-corrected block exposure weights `w_exp[u] = raw_v[u] / I_geom(p)`,
/// canceling the degree inflation of short, densely-fragmented blocks relative to long backbone blocks
/// without depending on contact values (so misordering cannot be absorbed into exposures).
fn compute_geom_exposure(
    pi: &[usize],
    lengths: &[f64],
    x: &[f64],
    raw_v: &[f64],
    d0: f64,
    out_w: &mut [f64],
) {
    let m = pi.len();
    out_w.fill(0.0);
    for p in 0..m {
        let u = pi[p];
        let vu = raw_v[u];
        if vu <= 0.0 {
            continue;
        }
        let xp = x[p];
        let mut geom = 0.0_f64;
        for q in 0..m {
            if q == p {
                continue;
            }
            geom += lengths[pi[q]].max(1.0) / ((xp - x[q]).abs() + d0);
        }
        if geom > 1e-12 {
            out_w[u] = vu / geom;
        }
    }
}

/// Fit a chromosome-specific power-law decay exponent `alpha in [0.45, 1.25]` over short/medium
/// genomic distances (`d <= max(25 Mb, 0.45 * tot_len)`) to avoid opposite-telomere Rabl turn-up
/// distortion while preventing flat-decay false flips.
fn fit_block_decay_alpha(
    pi: &[usize],
    x: &[f64],
    tot_len: f64,
    raw_mat: &[f64],
    w_exp: &[f64],
    m: usize,
    d0: f64,
) -> f64 {
    let d_fit_max = (0.45 * tot_len).max(25_000_000.0);
    let mut u_min = f64::INFINITY;
    let mut u_max = f64::NEG_INFINITY;
    let mut n_pairs = 0usize;
    let mut sum_obs = 0.0_f64;
    for i in 0..m {
        let ui = pi[i];
        if w_exp[ui] <= 0.0 {
            continue;
        }
        let xi = x[i];
        let row = ui * m;
        for j in (i + 1)..m {
            let uj = pi[j];
            if w_exp[uj] <= 0.0 {
                continue;
            }
            let d = (x[j] - xi).abs();
            if d > d_fit_max {
                continue;
            }
            let u = (d + d0).ln();
            if u < u_min {
                u_min = u;
            }
            if u > u_max {
                u_max = u;
            }
            sum_obs += raw_mat[row + uj];
            n_pairs += 1;
        }
    }
    if n_pairs < 16 || sum_obs < 40.0 || (u_max - u_min) < 0.25 {
        return 1.0;
    }
    let k_shells = (n_pairs / 6).clamp(6, 20);
    let mut obs = vec![0.0_f64; k_shells];
    let mut exp = vec![0.0_f64; k_shells];
    let mut u_sum = vec![0.0_f64; k_shells];
    let inv_span = (k_shells - 1) as f64 / (u_max - u_min);
    for i in 0..m {
        let ui = pi[i];
        let vi = w_exp[ui];
        if vi <= 0.0 {
            continue;
        }
        let xi = x[i];
        let row = ui * m;
        for j in (i + 1)..m {
            let uj = pi[j];
            let vj = w_exp[uj];
            if vj <= 0.0 {
                continue;
            }
            let d = (x[j] - xi).abs();
            if d > d_fit_max {
                continue;
            }
            let u = (d + d0).ln();
            let k = (((u - u_min) * inv_span).round() as isize).clamp(0, (k_shells - 1) as isize) as usize;
            let ev = vi * vj;
            obs[k] += raw_mat[row + uj];
            exp[k] += ev;
            u_sum[k] += ev * u;
        }
    }
    let mut pts: Vec<(f64, f64, f64)> = Vec::with_capacity(k_shells);
    let mut w_tot = 0.0_f64;
    for k in 0..k_shells {
        if obs[k] >= 2.0 && exp[k] > 0.0 {
            let uk = u_sum[k] / exp[k];
            let yk = (obs[k] / exp[k]).ln();
            let wk = obs[k].sqrt();
            pts.push((uk, yk, wk));
            w_tot += wk;
        }
    }
    if pts.len() < 4 || w_tot <= 0.0 {
        return 1.0;
    }
    let mu: f64 = pts.iter().map(|&(u, _, w)| u * w).sum::<f64>() / w_tot;
    let my: f64 = pts.iter().map(|&(_, y, w)| y * w).sum::<f64>() / w_tot;
    let mut cov = 0.0_f64;
    let mut var_u = 0.0_f64;
    for &(u, y, w) in &pts {
        let du = u - mu;
        cov += w * du * (y - my);
        var_u += w * du * du;
    }
    if var_u <= 1e-6 {
        return 1.0;
    }
    (-cov / var_u).clamp(0.45, 1.25)
}

#[inline(always)]
fn pp_decay(d: f64, d0: f64, alpha: f64, alpha_is_one: bool) -> (f64, f64) {
    let dn = d + d0;
    let ld = dn.ln();
    if alpha_is_one {
        (-ld, 1.0 / dn)
    } else {
        (-alpha * ld, (-alpha * ld).exp())
    }
}

const DECAY_LUT_N: usize = 1024;

/// 1024-entry piecewise-linear lookup table over `u = fast_ln(d + d0)` for fast Profile-Poisson
/// candidate screening (`< 1.2e-5` relative error), paired with exact `pp_decay` verification.
struct BlockDecayLut {
    d0: f64,
    alpha: f64,
    alpha_is_one: bool,
    u_min: f64,
    inv_step: f64,
    f_tbl: [f64; DECAY_LUT_N + 1],
}

impl BlockDecayLut {
    fn new(d0: f64, alpha: f64, alpha_is_one: bool, max_d: f64) -> Self {
        let u_min = d0.ln();
        let u_max = (max_d.max(1.0) + d0).ln().max(u_min + 1e-6);
        let step = (u_max - u_min) / DECAY_LUT_N as f64;
        let inv_step = 1.0 / step;
        let mut f_tbl = [0.0_f64; DECAY_LUT_N + 1];
        for i in 0..=DECAY_LUT_N {
            let u = u_min + i as f64 * step;
            f_tbl[i] = (-alpha * u).exp();
        }
        Self {
            d0,
            alpha,
            alpha_is_one,
            u_min,
            inv_step,
            f_tbl,
        }
    }

    #[inline(always)]
    fn eval_f(&self, d: f64) -> f64 {
        if self.alpha_is_one {
            return 1.0 / (d + self.d0);
        }
        let u = fast_ln(d + self.d0);
        let t = ((u - self.u_min) * self.inv_step).clamp(0.0, DECAY_LUT_N as f64);
        let idx = (t as usize).min(DECAY_LUT_N - 1);
        let frac = t - idx as f64;
        self.f_tbl[idx] + frac * (self.f_tbl[idx + 1] - self.f_tbl[idx])
    }

    #[inline(always)]
    fn eval_logf(&self, d: f64) -> f64 {
        let u = fast_ln(d + self.d0);
        if self.alpha_is_one {
            -u
        } else {
            -self.alpha * u
        }
    }
}

/// Exact incremental symmetric Profile-Poisson verification for relocating `pi[a]` to slot `q`
/// (`q != a`). Updates only pairs crossing `{u}` or `M x (L U R)` (`L x L`, `M x M`, `R x R`,
/// `L x R` are invariant), matching the full `O(m^2)` verification to `< 1e-11`.
#[allow(clippy::too_many_arguments)]
fn verify_stage_c_relocate_incremental(
    pi: &[usize],
    pos_of: &[usize],
    x: &[f64],
    a: usize,
    q: usize,
    lu: f64,
    xu_new: f64,
    e_new_u: f64,
    sum_dl_u: f64,
    eff_u: f64,
    raw_v: &[f64],
    raw_inc: &[Vec<(usize, f64)>],
    w_exp: &[f64],
    w_exp_pos: &[f64],
    e_old_u: &[f64],
    fo_mat: &[f64],
    lfo_mat: &[f64],
    d0: f64,
    alpha: f64,
    a_is_1: bool,
    de: &mut [f64],
) -> (f64, f64) {
    let m = pi.len();
    let u = pi[a];
    let (l_end, m_lo, m_hi, r_start, mid_shift) = if q > a {
        (a, a + 1, q + 1, q + 1, -lu)
    } else {
        (q, q, a, a + 1, lu)
    };

    de[..m].fill(0.0);
    de[a] = e_new_u - e_old_u[u];
    let wu = w_exp[u];
    let row_a = a * m;
    for p in 0..m {
        if p == a {
            continue;
        }
        let xp_n = if p >= m_lo && p < m_hi {
            x[p] + mid_shift
        } else {
            x[p]
        };
        let (_, fn_uw) = pp_decay((xu_new - xp_n).abs(), d0, alpha, a_is_1);
        de[p] += (fn_uw - fo_mat[row_a + p]) * wu;
    }

    for pm in m_lo..m_hi {
        let xm_n = x[pm] + mid_shift;
        let wm = w_exp_pos[pm];
        let row_m = pm * m;
        for pl in 0..l_end {
            let (_, fn_ml) = pp_decay((xm_n - x[pl]).abs(), d0, alpha, a_is_1);
            let df = fn_ml - fo_mat[row_m + pl];
            de[pm] += df * w_exp_pos[pl];
            de[pl] += df * wm;
        }
        for pr in r_start..m {
            let (_, fn_mr) = pp_decay((x[pr] - xm_n).abs(), d0, alpha, a_is_1);
            let df = fn_mr - fo_mat[row_m + pr];
            de[pm] += df * w_exp_pos[pr];
            de[pr] += df * wm;
        }
    }

    let mut pen_all = 0.0_f64;
    for p in 0..m {
        let up = pi[p];
        let vi = raw_v[up];
        if vi <= 0.0 {
            continue;
        }
        let eo_i = e_old_u[up];
        let en_i = eo_i + de[p];
        if eo_i > 0.0 && en_i > 0.0 {
            pen_all += vi * (en_i / eo_i).ln();
        }
    }

    let mut sum_dl_all = sum_dl_u;
    let mut eff_all = eff_u;
    let m_cnt = m_hi - m_lo;
    let lr_cnt = l_end + (m - r_start);
    if m_cnt <= lr_cnt {
        for pm in m_lo..m_hi {
            let um = pi[pm];
            let xm_n = x[pm] + mid_shift;
            let row_m = pm * m;
            for &(v, mv) in &raw_inc[um] {
                let pv = pos_of[v];
                if pv < l_end || pv >= r_start {
                    let (lfn, _) = pp_decay((xm_n - x[pv]).abs(), d0, alpha, a_is_1);
                    let dl = lfn - lfo_mat[row_m + pv];
                    sum_dl_all += mv * dl;
                    eff_all += mv * dl.abs();
                }
            }
        }
    } else {
        for pl in 0..l_end {
            let ul = pi[pl];
            let xl = x[pl];
            let row_l = pl * m;
            for &(v, mv) in &raw_inc[ul] {
                let pv = pos_of[v];
                if pv >= m_lo && pv < m_hi {
                    let (lfn, _) = pp_decay(((x[pv] + mid_shift) - xl).abs(), d0, alpha, a_is_1);
                    let dl = lfn - lfo_mat[row_l + pv];
                    sum_dl_all += mv * dl;
                    eff_all += mv * dl.abs();
                }
            }
        }
        for pr in r_start..m {
            let ur = pi[pr];
            let xr = x[pr];
            let row_r = pr * m;
            for &(v, mv) in &raw_inc[ur] {
                let pv = pos_of[v];
                if pv >= m_lo && pv < m_hi {
                    let (lfn, _) = pp_decay((xr - (x[pv] + mid_shift)).abs(), d0, alpha, a_is_1);
                    let dl = lfn - lfo_mat[row_r + pv];
                    sum_dl_all += mv * dl;
                    eff_all += mv * dl.abs();
                }
            }
        }
    }

    let ll_sym = sum_dl_all - 0.5 * pen_all;
    let cons_sym = ll_sym / (eff_all + 1e-9);
    (ll_sym, cons_sym)
}

/// Exposure-normalized Block-Level Profile-Poisson refinement eliminating the two structural biases
/// of unnormalized `eval_order_cost`:
///   1. Gap-tax ejection of low-coverage pericentromeric/IBD blocks to chromosome tips (`0` / `m-1`);
///   2. High-mappability / fragmented-telomere inward-pull causing whole terminal arm reversals.
fn refine_order_profile_poisson(
    task: &ClusterTask,
    prep: &PreparedCluster,
    pi: &mut Vec<usize>,
    ori: &mut Vec<u8>,
) -> bool {
    let m = task.lengths.len();
    if m < 3 || task.raw_edges.is_empty() {
        return false;
    }

    let mut raw_mat = vec![0.0_f64; m * m];
    for &(u, v, w) in &task.raw_edges {
        if u < m && v < m && u != v && w > 0.0 {
            raw_mat[u * m + v] += w;
            raw_mat[v * m + u] += w;
        }
    }
    let mut raw_v = vec![0.0_f64; m];
    let mut raw_inc: Vec<Vec<(usize, f64)>> = vec![Vec::new(); m];
    let mut raw_top: Vec<Vec<usize>> = vec![Vec::new(); m];
    let mut tot_v = 0.0_f64;
    let mut n_active = 0usize;
    for i in 0..m {
        let row = i * m;
        let mut s = 0.0_f64;
        for j in 0..m {
            let w = raw_mat[row + j];
            if w > 0.0 {
                s += w;
                raw_inc[i].push((j, w));
            }
        }
        raw_v[i] = s;
        tot_v += s;
        if s > 0.0 {
            n_active += 1;
            let mut top_row = raw_inc[i].clone();
            top_row.sort_unstable_by(|a, b| b.1.total_cmp(&a.1));
            raw_top[i] = top_row.iter().take(10).map(|&(j, _)| j).collect();
        }
    }
    if n_active < 3 || tot_v < 80.0 {
        return false;
    }

    let d0 = task.d0.max(100_000.0);
    let mut changed = false;

    let build_coords = |pi: &[usize], st: &mut [f64], en: &mut [f64], x: &mut [f64]| -> f64 {
        let mut cur = 0.0_f64;
        for (p, &u) in pi.iter().enumerate() {
            let l = task.lengths[u].max(1.0);
            st[p] = cur;
            x[p] = cur + 0.5 * l;
            cur += l;
            en[p] = cur;
        }
        cur
    };

    let mut st = vec![0.0_f64; m];
    let mut en = vec![0.0_f64; m];
    let mut x = vec![0.0_f64; m];
    let mut w_exp = vec![0.0_f64; m];

    // Stage A: Cyclic rotation [0..k | k..m] -> [k..m | 0..k] via uncapped power-law Profile-Poisson
    let tot_len_a = build_coords(pi, &mut st, &mut en, &mut x);
    if tot_len_a >= 5_000_000.0 {
        compute_geom_exposure(pi, &task.lengths, &x, &raw_v, d0, &mut w_exp);
        let min_arm = (0.08 * tot_len_a).max(2_000_000.0);
        let mut best_rot: Option<usize> = None;
        let mut best_rot_sc = 0.0_f64;
        let mut of_a = vec![0.0_f64; m];
        let mut of_b = vec![0.0_f64; m];
        let mut eo_a = vec![0.0_f64; m];
        let mut en_a = vec![0.0_f64; m];
        let mut eo_b = vec![0.0_f64; m];
        let mut en_b = vec![0.0_f64; m];

        for k in 1..m {
            let sk = st[k];
            if sk < min_arm || (tot_len_a - sk) < min_arm {
                continue;
            }
            of_b[k..m].fill(0.0);
            eo_b[k..m].fill(0.0);
            en_b[k..m].fill(0.0);
            let shift_a = tot_len_a - sk;
            let mut tot_ab = 0.0_f64;
            let mut sum_dl = 0.0_f64;

            for i in 0..k {
                let ui = pi[i];
                let vi = w_exp[ui];
                let xi_o = x[i];
                let xi_n = xi_o + shift_a;
                let row = ui * m;
                let mut oa = 0.0_f64;
                let mut s_eo = 0.0_f64;
                let mut s_en = 0.0_f64;
                for j in k..m {
                    let uj = pi[j];
                    let vj = w_exp[uj];
                    let xj_o = x[j];
                    let xj_n = xj_o - sk;
                    let d_o = (xj_o - xi_o).abs() + d0;
                    let d_n = (xi_n - xj_n).abs() + d0;
                    let fo = 1.0 / d_o;
                    let fnv = 1.0 / d_n;
                    s_eo += fo * vj;
                    s_en += fnv * vj;
                    eo_b[j] += fo * vi;
                    en_b[j] += fnv * vi;
                    let mv = raw_mat[row + uj];
                    if mv > 0.0 {
                        oa += mv;
                        of_b[j] += mv;
                        sum_dl += mv * (d_o / d_n).ln();
                    }
                }
                of_a[i] = oa;
                eo_a[i] = s_eo;
                en_a[i] = s_en;
                tot_ab += oa;
            }
            if tot_ab < 100.0 {
                continue;
            }
            let mut pen_a = 0.0_f64;
            for i in 0..k {
                if of_a[i] > 0.0 && eo_a[i] > 0.0 && en_a[i] > 0.0 {
                    pen_a += of_a[i] * (en_a[i] / eo_a[i]).ln();
                }
            }
            let mut pen_b = 0.0_f64;
            for j in k..m {
                if of_b[j] > 0.0 && eo_b[j] > 0.0 && en_b[j] > 0.0 {
                    pen_b += of_b[j] * (en_b[j] / eo_b[j]).ln();
                }
            }
            let sc = (sum_dl - pen_a).min(sum_dl - pen_b);
            let breaks_gfa = prep.gfa_pairs.contains(&(pi[k - 1], pi[k]));
            let gains_gfa = prep.gfa_pairs.contains(&(pi[m - 1], pi[0]));
            let min_gain = if breaks_gfa && !gains_gfa { 400.0 } else { 150.0 };
            if sc >= min_gain && (sc / tot_ab) >= 0.015 && sc > best_rot_sc {
                let mut best_arm_rev = 0.0_f64;
                for rev_left in [true, false] {
                    en_b[k..m].fill(0.0);
                    let mut r_sum_dl = 0.0_f64;
                    let right_sum = sk + tot_len_a;
                    for i in 0..k {
                        let ui = pi[i];
                        let vi = w_exp[ui];
                        let xi_o = x[i];
                        let xi_n = if rev_left { sk - xi_o } else { xi_o };
                        let row = ui * m;
                        let mut s_en = 0.0_f64;
                        for j in k..m {
                            let uj = pi[j];
                            let vj = w_exp[uj];
                            let xj_o = x[j];
                            let xj_n = if rev_left { xj_o } else { right_sum - xj_o };
                            let d_o = (xj_o - xi_o).abs() + d0;
                            let d_n = (xi_n - xj_n).abs() + d0;
                            let fnv = 1.0 / d_n;
                            s_en += fnv * vj;
                            en_b[j] += fnv * vi;
                            let mv = raw_mat[row + uj];
                            if mv > 0.0 {
                                r_sum_dl += mv * (d_o / d_n).ln();
                            }
                        }
                        en_a[i] = s_en;
                    }
                    let mut r_pa = 0.0_f64;
                    for i in 0..k {
                        if of_a[i] > 0.0 && eo_a[i] > 0.0 && en_a[i] > 0.0 {
                            r_pa += of_a[i] * (en_a[i] / eo_a[i]).ln();
                        }
                    }
                    let mut r_pb = 0.0_f64;
                    for j in k..m {
                        if of_b[j] > 0.0 && eo_b[j] > 0.0 && en_b[j] > 0.0 {
                            r_pb += of_b[j] * (en_b[j] / eo_b[j]).ln();
                        }
                    }
                    let r_sc = (r_sum_dl - r_pa).min(r_sum_dl - r_pb);
                    if r_sc > best_arm_rev {
                        best_arm_rev = r_sc;
                    }
                }
                if sc <= 1.15 * best_arm_rev {
                    continue;
                }
                // 4-corner seam dominance guard: the new seam (A_left, B_right) must dominate all 3 other corners
                let w_end = (0.40 * sk.min(tot_len_a - sk)).min(6_000_000.0);
                let mut al_hi = 0usize;
                while al_hi < k && x[al_hi] <= w_end {
                    al_hi += 1;
                }
                al_hi = al_hi.max(1);
                let mut ar_lo = k;
                while ar_lo > 0 && (sk - x[ar_lo - 1]) <= w_end {
                    ar_lo -= 1;
                }
                if ar_lo >= k {
                    ar_lo = k - 1;
                }
                let mut bl_hi = k;
                while bl_hi < m && (x[bl_hi] - sk) <= w_end {
                    bl_hi += 1;
                }
                bl_hi = bl_hi.max(k + 1);
                let mut br_lo = m;
                while br_lo > k && (tot_len_a - x[br_lo - 1]) <= w_end {
                    br_lo -= 1;
                }
                if br_lo >= m {
                    br_lo = m - 1;
                }
                let c_dens = |i0: usize, i1: usize, j0: usize, j1: usize| -> (f64, f64) {
                    let mut s_m = 0.0_f64;
                    let mut wa = 0.0_f64;
                    let mut wb = 0.0_f64;
                    for ii in i0..i1 {
                        let ui = pi[ii];
                        wa += w_exp[ui];
                        let row = ui * m;
                        for jj in j0..j1 {
                            s_m += raw_mat[row + pi[jj]];
                        }
                    }
                    for jj in j0..j1 {
                        wb += w_exp[pi[jj]];
                    }
                    (s_m, if wa > 0.0 && wb > 0.0 { s_m / (wa * wb) } else { 0.0 })
                };
                let (s_new, d_new) = c_dens(0, al_hi, br_lo, m);
                let (_, d_ll) = c_dens(0, al_hi, k, bl_hi);
                let (_, d_rr) = c_dens(ar_lo, k, br_lo, m);
                let (_, d_rl) = c_dens(ar_lo, k, k, bl_hi);
                if s_new < 15.0 || d_new <= 1.25 * d_ll.max(d_rr).max(d_rl) {
                    continue;
                }
                // Short-range cis baseline guard: seam `(A_left, B_right)` must match adjacent cis scale
                let w_seam = (0.30 * sk.min(tot_len_a - sk)).min(3_000_000.0);
                let mut al_s_hi = 0usize;
                while al_s_hi < k && x[al_s_hi] <= w_seam {
                    al_s_hi += 1;
                }
                al_s_hi = al_s_hi.max(1);
                let mut br_s_lo = m;
                while br_s_lo > k && (tot_len_a - x[br_s_lo - 1]) <= w_seam {
                    br_s_lo -= 1;
                }
                if br_s_lo >= m {
                    br_s_lo = m - 1;
                }
                let (_, d_seam) = c_dens(0, al_s_hi, br_s_lo, m);
                let d_lo = 0.5 * w_seam;
                let d_hi = 1.5 * w_seam;
                let mut cis_m = 0.0_f64;
                let mut cis_den = 0.0_f64;
                for &(arm_lo, arm_hi) in &[(0usize, k), (k, m)] {
                    for ii in arm_lo..arm_hi {
                        let ui = pi[ii];
                        let wi = w_exp[ui];
                        let xi_c = x[ii];
                        let row = ui * m;
                        for jj in (ii + 1)..arm_hi {
                            let dx = x[jj] - xi_c;
                            if dx < d_lo {
                                continue;
                            }
                            if dx > d_hi {
                                break;
                            }
                            let uj = pi[jj];
                            cis_m += raw_mat[row + uj];
                            cis_den += wi * w_exp[uj];
                        }
                    }
                }
                if cis_m >= 15.0 && cis_den > 0.0 && d_seam < 0.35 * (cis_m / cis_den) {
                    continue;
                }
                // Sub-terminal 4-corner dominance guard (immune to <= 2.5 Mb tip debris and finite-arm skew)
                let min_arm_bp = sk.min(tot_len_a - sk);
                let w_in = (0.15 * min_arm_bp).min(2_500_000.0);
                let w_out = (0.45 * min_arm_bp).min(8_500_000.0);
                if w_out > w_in + 500_000.0 {
                    let mut al_s0 = 0usize;
                    while al_s0 < k && x[al_s0] < w_in {
                        al_s0 += 1;
                    }
                    let mut al_s1 = al_s0;
                    while al_s1 < k && x[al_s1] <= w_out {
                        al_s1 += 1;
                    }
                    let mut ar_s0 = 0usize;
                    while ar_s0 < k && (sk - x[ar_s0]) > w_out {
                        ar_s0 += 1;
                    }
                    let mut ar_s1 = ar_s0;
                    while ar_s1 < k && (sk - x[ar_s1]) >= w_in {
                        ar_s1 += 1;
                    }
                    let mut bl_s0 = k;
                    while bl_s0 < m && (x[bl_s0] - sk) < w_in {
                        bl_s0 += 1;
                    }
                    let mut bl_s1 = bl_s0;
                    while bl_s1 < m && (x[bl_s1] - sk) <= w_out {
                        bl_s1 += 1;
                    }
                    let mut br_s0 = k;
                    while br_s0 < m && (tot_len_a - x[br_s0]) > w_out {
                        br_s0 += 1;
                    }
                    let mut br_s1 = br_s0;
                    while br_s1 < m && (tot_len_a - x[br_s1]) >= w_in {
                        br_s1 += 1;
                    }
                    if al_s1 > al_s0 && ar_s1 > ar_s0 && bl_s1 > bl_s0 && br_s1 > br_s0 {
                        let (_, d_sub_nb) = c_dens(al_s0, al_s1, br_s0, br_s1);
                        let (_, d_sub_ll) = c_dens(al_s0, al_s1, bl_s0, bl_s1);
                        let (_, d_sub_rr) = c_dens(ar_s0, ar_s1, br_s0, br_s1);
                        let (_, d_sub_rl) = c_dens(ar_s0, ar_s1, bl_s0, bl_s1);
                        if d_sub_nb <= 1.05 * d_sub_ll.max(d_sub_rr).max(d_sub_rl) {
                            continue;
                        }
                    }
                }
                best_rot_sc = sc;
                best_rot = Some(k);
            }
        }
        if let Some(k_best) = best_rot {
            pi.rotate_left(k_best);
            ori.rotate_left(k_best);
            changed = true;
        }
    }

    // Helper closure for Stage B (2-opt segment reversals under Profile-Poisson)
    let run_stage_b = |pi: &mut Vec<usize>, ori: &mut Vec<u8>, max_iters: usize| -> bool {
        let mut b_changed = false;
        let mut st_b = vec![0.0_f64; m];
        let mut en_b = vec![0.0_f64; m];
        let mut x_b = vec![0.0_f64; m];
        let mut pos_of = vec![0usize; m];
        let mut cand_ab: Vec<(usize, usize)> = Vec::with_capacity(m * 32);
        let s1 = m + 1;
        let mut pf_m = vec![0.0_f64; m * s1];
        let mut pf_eo = vec![0.0_f64; m * s1];
        let mut pf2_m = vec![0.0_f64; s1 * s1];
        let mut logf_old = vec![0.0_f64; m * m];
        let mut e1_new = vec![0.0_f64; m];
        let mut e2_new = vec![0.0_f64; m];
        let mut w_exp_b = vec![0.0_f64; m];
        let mut w_exp_pos = vec![0.0_f64; m];

        for _iter in 0..max_iters {
            let tot_len = build_coords(pi, &mut st_b, &mut en_b, &mut x_b);
            for (p, &u) in pi.iter().enumerate() {
                pos_of[u] = p;
            }
            compute_geom_exposure(pi, &task.lengths, &x_b, &raw_v, d0, &mut w_exp_b);
            for (p, &u) in pi.iter().enumerate() {
                w_exp_pos[p] = w_exp_b[u];
            }
            let alpha = fit_block_decay_alpha(pi, &x_b, tot_len, &raw_mat, &w_exp_b, m, d0);
            let a_is_1 = (alpha - 1.0).abs() < 1e-12;
            let decay_lut = BlockDecayLut::new(d0, alpha, a_is_1, tot_len);

            // Precompute current-order decay, 1D/2D prefix sums
            pf_m.fill(0.0);
            pf_eo.fill(0.0);
            pf2_m.fill(0.0);
            for p in 0..m {
                let up = pi[p];
                let xp = x_b[p];
                let r_off = p * s1;
                let r_m = up * m;
                let r_lf = p * m;
                let mut acc_m = 0.0_f64;
                let mut acc_eo = 0.0_f64;
                for q in 0..m {
                    let uq = pi[q];
                    let (lf, fv) = if p == q {
                        (0.0, 0.0)
                    } else {
                        pp_decay((xp - x_b[q]).abs(), d0, alpha, a_is_1)
                    };
                    logf_old[r_lf + q] = lf;
                    acc_m += raw_mat[r_m + uq];
                    acc_eo += fv * w_exp_b[uq];
                    pf_m[r_off + q + 1] = acc_m;
                    pf_eo[r_off + q + 1] = acc_eo;
                }
            }
            for p in 0..m {
                let dst = (p + 1) * s1;
                let prev = p * s1;
                let src = p * s1;
                for q in 0..=m {
                    pf2_m[dst + q] = pf2_m[prev + q] + pf_m[src + q];
                }
            }

            cand_ab.clear();
            if m <= 64 {
                for a in 0..m {
                    for b in (a + 1)..m {
                        if a == 0 && b + 1 == m {
                            continue;
                        }
                        cand_ab.push((a, b));
                    }
                }
            } else {
                for b in 1..(m - 1) {
                    cand_ab.push((0, b));
                }
                for a in 1..(m - 1) {
                    cand_ab.push((a, m - 1));
                }
                for a in 0..m {
                    let b_hi = (a + 32).min(m);
                    for b in (a + 1)..b_hi {
                        if a == 0 && b + 1 == m {
                            continue;
                        }
                        cand_ab.push((a, b));
                    }
                    for &v in &raw_top[pi[a]] {
                        let pv = pos_of[v];
                        if pv > a + 1 {
                            cand_ab.push((a, pv - 1));
                            cand_ab.push((a + 1, pv));
                        }
                    }
                }
                cand_ab.sort_unstable();
                cand_ab.dedup();
            }

            let mut best_move: Option<(usize, usize)> = None;
            let mut best_sc = 0.0_f64;

            for &(a, b) in &cand_ab {
                let sa = st_b[a];
                let eb = en_b[b];
                if (eb - sa) > 0.55 * tot_len {
                    continue;
                }
                let bp1 = b + 1;
                let tot_in = pf2_m[bp1 * s1 + m] - pf2_m[a * s1 + m];
                let tot_box = pf2_m[bp1 * s1 + bp1] - pf2_m[a * s1 + bp1] - pf2_m[bp1 * s1 + a] + pf2_m[a * s1 + a];
                let tot_o = tot_in - tot_box;
                if tot_o < 40.0 {
                    continue;
                }

                // Stage B fast screening using 512-entry piecewise-linear BlockDecayLut
                e2_new[..a].fill(0.0);
                e2_new[bp1..m].fill(0.0);
                let sum_se = sa + eb;
                let mut sum_dl = 0.0_f64;
                let mut eff = 0.0_f64;

                for p in a..=b {
                    let up = pi[p];
                    let vp = w_exp_pos[p];
                    let xr = sum_se - x_b[p];
                    let mut s_en = 0.0_f64;
                    for q in 0..a {
                        let fnv = decay_lut.eval_f((xr - x_b[q]).abs());
                        s_en += fnv * w_exp_pos[q];
                        e2_new[q] += fnv * vp;
                    }
                    for q in bp1..m {
                        let fnv = decay_lut.eval_f((x_b[q] - xr).abs());
                        s_en += fnv * w_exp_pos[q];
                        e2_new[q] += fnv * vp;
                    }
                    e1_new[p] = s_en;

                    let lf_row = p * m;
                    for &(uq, mv) in &raw_inc[up] {
                        let q = pos_of[uq];
                        if q >= a && q <= b {
                            continue;
                        }
                        let lfn = decay_lut.eval_logf((xr - x_b[q]).abs());
                        let dl = lfn - logf_old[lf_row + q];
                        sum_dl += mv * dl;
                        eff += mv * dl.abs();
                    }
                }

                let mut pen1 = 0.0_f64;
                for p in a..=b {
                    let r = p * s1;
                    let op = pf_m[r + m] - (pf_m[r + bp1] - pf_m[r + a]);
                    if op > 0.0 && e1_new[p] > 0.0 {
                        let eo = pf_eo[r + m] - (pf_eo[r + bp1] - pf_eo[r + a]);
                        if eo > 0.0 {
                            pen1 += op * fast_ln(e1_new[p] / eo);
                        }
                    }
                }
                let mut pen2 = 0.0_f64;
                for q in 0..a {
                    let r = q * s1;
                    let oq = pf_m[r + bp1] - pf_m[r + a];
                    if oq > 0.0 && e2_new[q] > 0.0 {
                        let eo = pf_eo[r + bp1] - pf_eo[r + a];
                        if eo > 0.0 {
                            pen2 += oq * fast_ln(e2_new[q] / eo);
                        }
                    }
                }
                for q in bp1..m {
                    let r = q * s1;
                    let oq = pf_m[r + bp1] - pf_m[r + a];
                    if oq > 0.0 && e2_new[q] > 0.0 {
                        let eo = pf_eo[r + bp1] - pf_eo[r + a];
                        if eo > 0.0 {
                            pen2 += oq * fast_ln(e2_new[q] / eo);
                        }
                    }
                }

                let ll_fast = (sum_dl - pen1).min(sum_dl - pen2);
                if ll_fast <= 0.0 {
                    continue;
                }
                let broken_gfa = usize::from(a > 0 && prep.gfa_pairs.contains(&(pi[a - 1], pi[a])))
                    + usize::from(bp1 < m && prep.gfa_pairs.contains(&(pi[b], pi[bp1])));
                let gained_gfa = usize::from(a > 0 && prep.gfa_pairs.contains(&(pi[a - 1], pi[b])))
                    + usize::from(bp1 < m && prep.gfa_pairs.contains(&(pi[a], pi[bp1])));
                let min_gain = if broken_gfa > gained_gfa {
                    120.0 * (broken_gfa - gained_gfa) as f64
                } else {
                    25.0
                };
                let min_cons = if broken_gfa > gained_gfa { 0.055 } else { 0.030 };
                if ll_fast < min_gain * 0.96
                    || (ll_fast / tot_o) < 0.0038
                    || (ll_fast / (eff + 1e-9)) < min_cons * 0.96
                    || ll_fast <= best_sc * 0.98
                {
                    continue;
                }

                // Exact `pp_decay` verification for candidates passing LUT screening
                e2_new[..a].fill(0.0);
                e2_new[bp1..m].fill(0.0);
                let mut sum_dl_ex = 0.0_f64;
                let mut eff_ex = 0.0_f64;
                for p in a..=b {
                    let up = pi[p];
                    let vp = w_exp_pos[p];
                    let xr = sum_se - x_b[p];
                    let mut s_en = 0.0_f64;
                    for q in 0..a {
                        let (_, fnv) = pp_decay((xr - x_b[q]).abs(), d0, alpha, a_is_1);
                        s_en += fnv * w_exp_pos[q];
                        e2_new[q] += fnv * vp;
                    }
                    for q in bp1..m {
                        let (_, fnv) = pp_decay((x_b[q] - xr).abs(), d0, alpha, a_is_1);
                        s_en += fnv * w_exp_pos[q];
                        e2_new[q] += fnv * vp;
                    }
                    e1_new[p] = s_en;

                    let lf_row = p * m;
                    for &(uq, mv) in &raw_inc[up] {
                        let q = pos_of[uq];
                        if q >= a && q <= b {
                            continue;
                        }
                        let (lfn, _) = pp_decay((xr - x_b[q]).abs(), d0, alpha, a_is_1);
                        let dl = lfn - logf_old[lf_row + q];
                        sum_dl_ex += mv * dl;
                        eff_ex += mv * dl.abs();
                    }
                }
                let mut pen1_ex = 0.0_f64;
                for p in a..=b {
                    let r = p * s1;
                    let op = pf_m[r + m] - (pf_m[r + bp1] - pf_m[r + a]);
                    if op > 0.0 && e1_new[p] > 0.0 {
                        let eo = pf_eo[r + m] - (pf_eo[r + bp1] - pf_eo[r + a]);
                        if eo > 0.0 {
                            pen1_ex += op * (e1_new[p] / eo).ln();
                        }
                    }
                }
                let mut pen2_ex = 0.0_f64;
                for q in 0..a {
                    let r = q * s1;
                    let oq = pf_m[r + bp1] - pf_m[r + a];
                    if oq > 0.0 && e2_new[q] > 0.0 {
                        let eo = pf_eo[r + bp1] - pf_eo[r + a];
                        if eo > 0.0 {
                            pen2_ex += oq * (e2_new[q] / eo).ln();
                        }
                    }
                }
                for q in bp1..m {
                    let r = q * s1;
                    let oq = pf_m[r + bp1] - pf_m[r + a];
                    if oq > 0.0 && e2_new[q] > 0.0 {
                        let eo = pf_eo[r + bp1] - pf_eo[r + a];
                        if eo > 0.0 {
                            pen2_ex += oq * (e2_new[q] / eo).ln();
                        }
                    }
                }
                let ll = (sum_dl_ex - pen1_ex).min(sum_dl_ex - pen2_ex);
                if ll <= 0.0 {
                    continue;
                }
                let lpr = ll / tot_o;
                let cons = ll / (eff_ex + 1e-9);
                if ll >= min_gain && lpr >= 0.004 && cons >= min_cons && ll > best_sc {
                    best_sc = ll;
                    best_move = Some((a, b));
                }
            }

            let Some((a_b, b_b)) = best_move else {
                break;
            };
            pi[a_b..=b_b].reverse();
            ori[a_b..=b_b].reverse();
            for p in a_b..=b_b {
                ori[p] = 1 - ori[p];
            }
            b_changed = true;
        }
        b_changed
    };

    if run_stage_b(pi, ori, 32) {
        changed = true;
    }

    // Stage C: Profile-Poisson Or-opt k=1 anti-ejection relocations (rescues tip-ejected low-q1
    // pericentromeric blocks and misplaced interior blocks without any gap-tax bias)
    let mut c_changed = false;
    let mut pos_of = vec![0usize; m];
    let mut rem_pi: Vec<usize> = Vec::with_capacity(m);
    let mut rem_ori: Vec<u8> = Vec::with_capacity(m);
    let mut rem_st: Vec<f64> = Vec::with_capacity(m);
    let mut rem_x: Vec<f64> = Vec::with_capacity(m);
    let mut cand_qs: Vec<usize> = Vec::with_capacity(48);
    let mut e_old_u = vec![0.0_f64; m];
    let mut w_exp_pos_c = vec![0.0_f64; m];
    let mut w_exp_rem: Vec<f64> = Vec::with_capacity(m);
    let mut fo_mat = vec![0.0_f64; m * m];
    let mut lfo_mat = vec![0.0_f64; m * m];
    let mut de_buf = vec![0.0_f64; m];

    for _iter in 0..48 {
        let tot_len = build_coords(pi, &mut st, &mut en, &mut x);
        for (p, &u) in pi.iter().enumerate() {
            pos_of[u] = p;
        }
        compute_geom_exposure(pi, &task.lengths, &x, &raw_v, d0, &mut w_exp);
        for (p, &u) in pi.iter().enumerate() {
            w_exp_pos_c[p] = w_exp[u];
        }
        let alpha = fit_block_decay_alpha(pi, &x, tot_len, &raw_mat, &w_exp, m, d0);
        let a_is_1 = (alpha - 1.0).abs() < 1e-12;
        let decay_lut_c = BlockDecayLut::new(d0, alpha, a_is_1, tot_len);
        e_old_u.fill(0.0);
        for p in 0..m {
            let up = pi[p];
            let xp = x[p];
            let row = p * m;
            let mut eo = 0.0_f64;
            for r in 0..m {
                if r == p {
                    fo_mat[row + r] = 0.0;
                    lfo_mat[row + r] = 0.0;
                    continue;
                }
                let (lfo, fo) = pp_decay((xp - x[r]).abs(), d0, alpha, a_is_1);
                fo_mat[row + r] = fo;
                lfo_mat[row + r] = lfo;
                eo += fo * w_exp_pos_c[r];
            }
            if raw_v[up] > 0.0 {
                e_old_u[up] = eo;
            }
        }

        let mut best_rel: Option<(usize, usize)> = None;
        let mut best_rel_sc = 0.0_f64;

        for a in 0..m {
            let u = pi[a];
            let vu = raw_v[u];
            if vu < 15.0 {
                continue;
            }
            let has_l = a > 0 && prep.gfa_pairs.contains(&(pi[a - 1], u));
            let has_r = a + 1 < m && prep.gfa_pairs.contains(&(u, pi[a + 1]));
            if has_l && has_r {
                continue;
            }
            let lu = task.lengths[u].max(1.0);
            let is_tip = st[a] < 0.06 * tot_len || en[a] > 0.94 * tot_len;

            // Current-order exposure denominator E_old for block u
            let e_old = e_old_u[u];
            if e_old <= 0.0 {
                continue;
            }

            // Build remaining sequence coordinates once per block a
            rem_pi.clear();
            rem_pi.extend_from_slice(&pi[..a]);
            rem_pi.extend_from_slice(&pi[(a + 1)..]);
            rem_st.clear();
            rem_x.clear();
            w_exp_rem.clear();
            let mut cur_r = 0.0_f64;
            for &w in &rem_pi {
                let lw = task.lengths[w].max(1.0);
                rem_st.push(cur_r);
                rem_x.push(cur_r + 0.5 * lw);
                w_exp_rem.push(w_exp[w]);
                cur_r += lw;
            }
            rem_st.push(cur_r);

            cand_qs.clear();
            let rlen = rem_pi.len();
            for &v in &raw_top[u] {
                let pv = pos_of[v];
                let rv = if pv < a { pv } else { pv - 1 };
                cand_qs.push(rv);
                cand_qs.push(rv + 1);
            }
            if !prep.gfa_pairs.is_empty() {
                for (rv, &w) in rem_pi.iter().enumerate() {
                    if prep.gfa_pairs.contains(&(u, w)) {
                        cand_qs.push(rv);
                        cand_qs.push(rv + 1);
                    }
                }
            }
            let grid_step = (rlen / 16).max(1);
            let mut gq = 0usize;
            while gq <= rlen {
                cand_qs.push(gq);
                gq += grid_step;
            }
            if cand_qs.last() != Some(&rlen) {
                cand_qs.push(rlen);
            }
            cand_qs.sort_unstable();
            cand_qs.dedup();

            let broken_gfa = usize::from(has_l) + usize::from(has_r);
            let row_a = a * m;

            for &q in &cand_qs {
                if q == a || q > rlen {
                    continue;
                }
                let gains_l = q > 0 && prep.gfa_pairs.contains(&(rem_pi[q - 1], u));
                let gains_r = q < rlen && prep.gfa_pairs.contains(&(u, rem_pi[q]));
                let gained_gfa = usize::from(gains_l) + usize::from(gains_r);
                // Never split a GFA-linked pair unless u itself has a GFA link to one of its ends
                if q > 0
                    && q < rlen
                    && gained_gfa == 0
                    && prep.gfa_pairs.contains(&(rem_pi[q - 1], rem_pi[q]))
                {
                    continue;
                }
                let sx = rem_st[q];
                let xu_new = sx + 0.5 * lu;
                let mut e_new_fast = 0.0_f64;
                for rv in 0..rlen {
                    let xw_n = if rv >= q { rem_x[rv] + lu } else { rem_x[rv] };
                    e_new_fast += decay_lut_c.eval_f((xu_new - xw_n).abs()) * w_exp_rem[rv];
                }
                if e_new_fast <= 0.0 {
                    continue;
                }
                let mut sum_dl_fast = 0.0_f64;
                let mut eff_fast = 0.0_f64;
                for &(w, mv) in &raw_inc[u] {
                    let pw = pos_of[w];
                    let rv = if pw < a { pw } else { pw - 1 };
                    let xw_n = if rv >= q { rem_x[rv] + lu } else { rem_x[rv] };
                    let lfn = decay_lut_c.eval_logf((xu_new - xw_n).abs());
                    let dl = lfn - lfo_mat[row_a + pw];
                    sum_dl_fast += mv * dl;
                    eff_fast += mv * dl.abs();
                }
                let ll_u_fast = sum_dl_fast - vu * fast_ln(e_new_fast / e_old);
                let (min_gain, min_lpr, min_cons) = if broken_gfa > gained_gfa {
                    (150.0, 0.03, 0.12)
                } else if is_tip && q > 0 && q < rlen {
                    (12.0, 0.015, 0.08)
                } else {
                    (25.0, 0.02, 0.10)
                };
                if ll_u_fast <= best_rel_sc * 0.98
                    || ll_u_fast < min_gain * 0.96
                    || (ll_u_fast / vu) < min_lpr * 0.96
                    || (ll_u_fast / (eff_fast + 1e-9)) < min_cons * 0.96
                {
                    continue;
                }

                // Exact single-block u evaluation before incremental all-blocks verification
                let mut e_new = 0.0_f64;
                for rv in 0..rlen {
                    let xw_n = if rv >= q { rem_x[rv] + lu } else { rem_x[rv] };
                    let (_, fnv) = pp_decay((xu_new - xw_n).abs(), d0, alpha, a_is_1);
                    e_new += fnv * w_exp_rem[rv];
                }
                if e_new <= 0.0 {
                    continue;
                }
                let mut sum_dl = 0.0_f64;
                let mut eff = 0.0_f64;
                for &(w, mv) in &raw_inc[u] {
                    let pw = pos_of[w];
                    let rv = if pw < a { pw } else { pw - 1 };
                    let xw_n = if rv >= q { rem_x[rv] + lu } else { rem_x[rv] };
                    let (lfn, _) = pp_decay((xu_new - xw_n).abs(), d0, alpha, a_is_1);
                    let dl = lfn - lfo_mat[row_a + pw];
                    sum_dl += mv * dl;
                    eff += mv * dl.abs();
                }
                let ll_u = sum_dl - vu * (e_new / e_old).ln();
                if ll_u <= best_rel_sc {
                    continue;
                }
                let lpr = ll_u / vu;
                let cons = ll_u / (eff + 1e-9);
                if ll_u < min_gain || lpr < min_lpr || cons < min_cons {
                    continue;
                }
                // Exact incremental symmetric all-blocks Profile-Poisson verification
                let (ll_sym, cons_sym) = verify_stage_c_relocate_incremental(
                    pi,
                    &pos_of,
                    &x,
                    a,
                    q,
                    lu,
                    xu_new,
                    e_new,
                    sum_dl,
                    eff,
                    &raw_v,
                    &raw_inc,
                    &w_exp,
                    &w_exp_pos_c,
                    &e_old_u,
                    &fo_mat,
                    &lfo_mat,
                    d0,
                    alpha,
                    a_is_1,
                    &mut de_buf,
                );
                let sc_rel = ll_u.min(ll_sym);
                if ll_sym >= min_gain && cons_sym >= min_cons && sc_rel > best_rel_sc {
                    best_rel_sc = sc_rel;
                    best_rel = Some((a, q));
                }
            }
        }

        let Some((a_b, q_b)) = best_rel else {
            break;
        };
        let u_b = pi[a_b];
        let o_b = ori[a_b];
        rem_pi.clear();
        rem_pi.extend_from_slice(&pi[..a_b]);
        rem_pi.extend_from_slice(&pi[(a_b + 1)..]);
        rem_ori.clear();
        rem_ori.extend_from_slice(&ori[..a_b]);
        rem_ori.extend_from_slice(&ori[(a_b + 1)..]);
        pi.clear();
        pi.extend_from_slice(&rem_pi[..q_b]);
        pi.push(u_b);
        pi.extend_from_slice(&rem_pi[q_b..]);
        ori.clear();
        ori.extend_from_slice(&rem_ori[..q_b]);
        ori.push(o_b);
        ori.extend_from_slice(&rem_ori[q_b..]);
        c_changed = true;
        changed = true;
    }

    // One quick follow-up Stage B pass if tip/stray relocations unlocked a coherent arm reversal
    if c_changed && run_stage_b(pi, ori, 12) {
        changed = true;
    }

    changed
}

fn finish_cluster_orientation(
    task: &ClusterTask,
    prep: &PreparedCluster,
    mut best_pi: Vec<usize>,
    mut best_c: f64,
) -> ClusterSolution {
    let m = task.lengths.len();
    if m == 0 {
        return ClusterSolution {
            name: task.name.clone(),
            order: vec![],
            orient: vec![],
            order_cost: 0.0,
            coupled_inversions: 0,
        };
    }
    if m == 1 {
        return ClusterSolution {
            name: task.name.clone(),
            order: vec![0],
            orient: vec![0],
            order_cost: 0.0,
            coupled_inversions: 0,
        };
    }

    if !task.orient_only && task.x_con.len() == m && m >= 2 {
        let mean_i = (m - 1) as f64 * 0.5;
        let mean_x: f64 = best_pi.iter().map(|&u| task.x_con[u]).sum::<f64>() / (m as f64);
        let cov: f64 = best_pi
            .iter()
            .enumerate()
            .map(|(i, &u)| (i as f64 - mean_i) * (task.x_con[u] - mean_x))
            .sum();
        if cov < 0.0 {
            best_pi.reverse();
        }
    }

    let (t_norm, gfa_ob, total_tnorm_sum) = build_norm_t4(m, &task.lengths, &task.t4_edges);
    let (mut best_ori, _best_ori_sc) =
        orient_viterbi_icm(&best_pi, &task.lengths, &t_norm, m, &prep.gfa_dir, gfa_ob);

    let mut coupled_inversions = 0usize;
    let mut npos = vec![NodePos::default(); m];

    // Joint zero-bias order+orientation refinement minimizing:
    //   J(pi, ori) = order_cost_1d(pi) - lambda_ori * ori_score(pi, ori)
    // Scale-invariant calibration: lambda_ori = 2.0 * (sum W_obj) / (sum t_norm).
    // Preserves 1D gap-zero invariance (zero large-block push-out bias) while resolving
    // unrestricted-span multi-block inversions and left-vs-right giant-backbone placements.
    if !task.t4_edges.is_empty() && total_tnorm_sum > 0.0 {
        let total_wobj: f64 = task.edges.iter().map(|e| e.2).sum();
        let lambda_ori = if total_wobj > 0.0 {
            2.0 * (total_wobj / total_tnorm_sum)
        } else {
            1.0
        };

        if task.orient_only {
            for _pass in 0..15 {
                fill_node_pos(&best_pi, &task.lengths, &mut npos);
                let mut chg = false;
                for a in 0..m {
                    let d_ori = delta_ori_reversal(
                        &best_pi,
                        &best_ori,
                        a,
                        a,
                        &npos,
                        &t_norm,
                        m,
                        &prep.gfa_dir,
                        gfa_ob,
                    );
                    if d_ori > 1e-6 {
                        best_ori[a] = 1 - best_ori[a];
                        chg = true;
                    }
                }
                if !chg {
                    break;
                }
            }
        } else {
            let mut t4_inc: Vec<Vec<(usize, [f64; 4])>> = vec![Vec::new(); m];
            let mut t4_top: Vec<Vec<usize>> = vec![Vec::new(); m];
            for i in 0..m {
                let mut row: Vec<(usize, f64)> = Vec::new();
                for j in 0..m {
                    if i == j {
                        continue;
                    }
                    let t = t_norm[i * m + j];
                    let s = t[0] + t[1] + t[2] + t[3];
                    if s > 0.0 {
                        t4_inc[i].push((j, t));
                        row.push((j, s));
                    }
                }
                row.sort_unstable_by(|a, b| b.1.total_cmp(&a.1));
                t4_top[i] = row.iter().take(8).map(|x| x.0).collect();
            }

            let mut order_changed = false;
            let mut cand_ab: Vec<(usize, usize)> = Vec::with_capacity(m * 32);
            let mut cand_slots: Vec<usize> = Vec::with_capacity(32);
            let mut rem_pi: Vec<usize> = Vec::with_capacity(m);
            let mut rem_ori: Vec<u8> = Vec::with_capacity(m);
            let mut pos_adj = PosAdj::default();
            let mut pos_edges: Vec<PosEdge> = Vec::with_capacity(task.edges.len());
            let mut pos_ori_edges: Vec<PosOriEdge> = Vec::with_capacity(task.t4_edges.len());
            let mut diff_l = vec![0.0_f64; m + 2];
            let mut diff_r = vec![0.0_f64; m + 2];
            let mut g2_buf = vec![0.0_f64; m + 1];
            let mut ori_g2_buf = vec![0.0_f64; m];

            for _pass in 0..25 {
                // 0. Fast single-block flip sweep to exact convergence on ori_score
                for _fpass in 0..10 {
                    fill_node_pos(&best_pi, &task.lengths, &mut npos);
                    let mut f_chg = false;
                    for a in 0..m {
                        let d_ori = delta_ori_reversal(
                            &best_pi,
                            &best_ori,
                            a,
                            a,
                            &npos,
                            &t_norm,
                            m,
                            &prep.gfa_dir,
                            gfa_ob,
                        );
                        if d_ori > 1e-6 {
                            best_ori[a] = 1 - best_ori[a];
                            f_chg = true;
                        }
                    }
                    if !f_chg {
                        break;
                    }
                }

                let mut improved = false;

                // 1. Coupled multi-block 2-opt inversions minimizing J = order_cost - lambda * ori_score
                fill_node_pos(&best_pi, &task.lengths, &mut npos);
                pos_adj.rebuild(&best_pi, &npos, &prep.inc, task.d0);
                cand_ab.clear();
                let local_span = 28usize.min(m);
                for a in 0..m {
                    let b_hi = (a + local_span).min(m);
                    for b in (a + 1)..b_hi {
                        if a == 0 && b + 1 == m {
                            continue;
                        }
                        cand_ab.push((a, b));
                    }
                }
                for b in 1..(m - 1) {
                    cand_ab.push((0, b));
                }
                for a in 1..(m - 1) {
                    cand_ab.push((a, m - 1));
                }
                for a in 0..m {
                    for &v in &t4_top[best_pi[a]] {
                        let pv = npos[v].pos;
                        if pv > a + 1 {
                            cand_ab.push((a, pv - 1));
                            cand_ab.push((a + 1, pv));
                        }
                    }
                }
                cand_ab.sort_unstable();
                cand_ab.dedup();

                let mut best_rev: Option<(usize, usize)> = None;
                let mut best_rev_dj = -1e-6_f64;
                for &(a, b) in &cand_ab {
                    if a >= b || (a == 0 && b + 1 == m) {
                        continue;
                    }
                    let d_ori = delta_ori_reversal(
                        &best_pi,
                        &best_ori,
                        a,
                        b,
                        &npos,
                        &t_norm,
                        m,
                        &prep.gfa_dir,
                        gfa_ob,
                    );
                    let d_oc_fast = delta_2opt_pos::<false>(
                        &best_pi,
                        a,
                        b,
                        &npos,
                        &pos_adj,
                        &prep.gfa_pairs,
                        task.gfa_order_bonus,
                        task.d0,
                    );
                    let dj_fast = d_oc_fast - lambda_ori * d_ori;
                    if dj_fast < best_rev_dj + 1e-3 {
                        let d_oc_exact = delta_2opt_reversal::<true>(
                            &best_pi,
                            a,
                            b,
                            &npos,
                            &prep.inc,
                            &prep.gfa_pairs,
                            task.gfa_order_bonus,
                            task.d0,
                        );
                        let dj_exact = d_oc_exact - lambda_ori * d_ori;
                        if dj_exact < best_rev_dj {
                            best_rev_dj = dj_exact;
                            best_rev = Some((a, b));
                        }
                    }
                }
                if let Some((a, b)) = best_rev {
                    best_pi[a..=b].reverse();
                    best_ori[a..=b].reverse();
                    for p in a..=b {
                        best_ori[p] = 1 - best_ori[p];
                    }
                    coupled_inversions += 1;
                    order_changed = true;
                    improved = true;
                }

                // 2. 4-end Or-opt k=1 relocation minimizing J = order_cost - lambda * ori_score
                if !improved && m >= 3 {
                    fill_node_pos(&best_pi, &task.lengths, &mut npos);
                    build_pos_edges(&task.edges, &npos, task.d0, &mut pos_edges);
                    build_pos_ori_edges(
                        &best_pi,
                        &best_ori,
                        &npos,
                        &task.lengths,
                        &t4_inc,
                        &mut pos_ori_edges,
                    );
                    let mut best_rel: Option<(usize, usize, u8)> = None;
                    let mut best_rel_dj = -1e-6_f64;

                    for a in 0..m {
                        let u = best_pi[a];
                        if t4_top[u].is_empty() {
                            continue;
                        }
                        cand_slots.clear();
                        for d_off in [1usize, 2] {
                            if a >= d_off {
                                cand_slots.push(a - d_off);
                            }
                            if a + d_off < m {
                                cand_slots.push(a + d_off);
                            }
                        }
                        cand_slots.push(0);
                        cand_slots.push(m - 1);
                        for &v in &t4_top[u] {
                            let pv = npos[v].pos;
                            if pv < a {
                                cand_slots.push(pv);
                                cand_slots.push(pv + 1);
                            } else if pv > a {
                                cand_slots.push(pv - 1);
                                cand_slots.push(pv);
                            }
                        }
                        if !prep.gfa_pairs.is_empty() {
                            for (pv, &v) in best_pi.iter().enumerate() {
                                if pv != a && prep.gfa_pairs.contains(&(u, v)) {
                                    if pv < a {
                                        cand_slots.push(pv);
                                        cand_slots.push(pv + 1);
                                    } else {
                                        cand_slots.push(pv - 1);
                                        cand_slots.push(pv);
                                    }
                                }
                            }
                        }
                        cand_slots.sort_unstable();
                        cand_slots.dedup();

                        let lu = task.lengths[u];
                        compute_relocate_g2_sweep::<false>(
                            m,
                            a,
                            1,
                            lu,
                            &pos_edges,
                            task.d0,
                            &mut diff_l,
                            &mut diff_r,
                            &mut g2_buf,
                        );
                        compute_ori_relocate_g2_sweep(
                            m,
                            a,
                            lu,
                            &pos_ori_edges,
                            &mut diff_l,
                            &mut diff_r,
                            &mut ori_g2_buf,
                        );

                        for &q in &cand_slots {
                            if q == a || q >= m {
                                continue;
                            }
                            // O(1) lookup from O(|E|) and O(|E_band|) sweeps!
                            let d_oc_g2 = g2_buf[q];
                            let d_oc_g1 = delta_relocate_g1_gfa::<false>(
                                &best_pi,
                                a,
                                1,
                                q,
                                false,
                                &npos,
                                &prep.inc,
                                &prep.gfa_pairs,
                                task.gfa_order_bonus,
                                task.d0,
                            );
                            let d_oc_fast = d_oc_g1 + d_oc_g2;
                            let d_ori_g2 = ori_g2_buf[q];
                            let mut d_oc_exact_cache: Option<f64> = None;
                            let mut d_ori_g2_exact_cache: Option<f64> = None;
                            for new_ou in [0u8, 1u8] {
                                let d_ori_g1 = delta_ori_relocate_g1_gfa(
                                    &best_pi,
                                    &best_ori,
                                    a,
                                    q,
                                    new_ou,
                                    &npos,
                                    &task.lengths,
                                    &t4_inc,
                                    &prep.gfa_dir,
                                    gfa_ob,
                                );
                                let d_ori_fast = d_ori_g1 + d_ori_g2;
                                let dj_fast = d_oc_fast - lambda_ori * d_ori_fast;
                                if dj_fast < best_rel_dj + 1e-3 {
                                    let d_oc_exact = *d_oc_exact_cache.get_or_insert_with(|| {
                                        delta_relocate_exact(
                                            &best_pi,
                                            a,
                                            1,
                                            q,
                                            false,
                                            &npos,
                                            &prep.inc,
                                            &prep.gfa_pairs,
                                            task.gfa_order_bonus,
                                            task.d0,
                                        )
                                    });
                                    let d_ori_g2_ex =
                                        *d_ori_g2_exact_cache.get_or_insert_with(|| {
                                            delta_ori_relocate_g2(
                                                &best_pi,
                                                &best_ori,
                                                a,
                                                q,
                                                &npos,
                                                &task.lengths,
                                                &t4_inc,
                                            )
                                        });
                                    let dj = d_oc_exact - lambda_ori * (d_ori_g1 + d_ori_g2_ex);
                                    if dj < best_rel_dj {
                                        best_rel_dj = dj;
                                        best_rel = Some((a, q, new_ou));
                                    }
                                }
                            }
                        }
                    }

                    if let Some((a, q, new_ou)) = best_rel {
                        let u = best_pi[a];
                        rem_pi.clear();
                        rem_pi.extend_from_slice(&best_pi[..a]);
                        rem_pi.extend_from_slice(&best_pi[(a + 1)..]);
                        rem_ori.clear();
                        rem_ori.extend_from_slice(&best_ori[..a]);
                        rem_ori.extend_from_slice(&best_ori[(a + 1)..]);

                        best_pi.clear();
                        best_pi.extend_from_slice(&rem_pi[..q]);
                        best_pi.push(u);
                        best_pi.extend_from_slice(&rem_pi[q..]);

                        best_ori.clear();
                        best_ori.extend_from_slice(&rem_ori[..q]);
                        best_ori.push(new_ou);
                        best_ori.extend_from_slice(&rem_ori[q..]);

                        coupled_inversions += 1;
                        order_changed = true;
                        improved = true;
                    }
                }

                if !improved {
                    break;
                }
            }

            if order_changed {
                best_c = eval_order_cost(
                    &best_pi,
                    &task.lengths,
                    &task.edges,
                    &prep.gfa_pairs,
                    task.gfa_order_bonus,
                    task.d0,
                    &mut npos,
                );
            }
        }
    }

    // Exposure-normalized Block-Level Profile-Poisson macro refinement (after coupled_inversions
    // so biased 1D order_cost_1d cannot undo anti-ejection or terminal-arm unflip fixes).
    if !task.orient_only && !task.raw_edges.is_empty() {
        let pp_changed = refine_order_profile_poisson(task, prep, &mut best_pi, &mut best_ori);
        if pp_changed {
            if !task.t4_edges.is_empty() && total_tnorm_sum > 0.0 {
                let (re_ori, _) =
                    orient_viterbi_icm(&best_pi, &task.lengths, &t_norm, m, &prep.gfa_dir, gfa_ob);
                best_ori = re_ori;
                for _pass in 0..15 {
                    fill_node_pos(&best_pi, &task.lengths, &mut npos);
                    let mut chg = false;
                    for a in 0..m {
                        let d_ori = delta_ori_reversal(
                            &best_pi,
                            &best_ori,
                            a,
                            a,
                            &npos,
                            &t_norm,
                            m,
                            &prep.gfa_dir,
                            gfa_ob,
                        );
                        if d_ori > 1e-6 {
                            best_ori[a] = 1 - best_ori[a];
                            chg = true;
                        }
                    }
                    if !chg {
                        break;
                    }
                }
            }
            best_c = eval_order_cost(
                &best_pi,
                &task.lengths,
                &task.edges,
                &prep.gfa_pairs,
                task.gfa_order_bonus,
                task.d0,
                &mut npos,
            );
        }
    }

    ClusterSolution {
        name: task.name.clone(),
        order: best_pi,
        orient: best_ori,
        order_cost: best_c,
        coupled_inversions,
    }
}

pub fn run_scaffold_order(input_path: &Path, output_path: &Path, threads: usize) -> Result<()> {
    let fin = File::open(input_path)
        .with_context(|| format!("cannot open scaffold input {}", input_path.display()))?;
    let batch: ScaffoldBatchInput = serde_json::from_reader(BufReader::new(fin))
        .with_context(|| format!("failed parsing scaffold input {}", input_path.display()))?;

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()
        .context("failed building rayon threadpool")?;

    let n_cl = batch.clusters.len();
    let solutions: Vec<ClusterSolution> = pool.install(|| {
        let prepped: Vec<PreparedCluster> = batch.clusters.par_iter().map(prepare_cluster).collect();

        let mut polish_jobs: Vec<(usize, usize, usize)> = Vec::new();
        for (ci, task) in batch.clusters.iter().enumerate() {
            let m = task.lengths.len();
            if m <= 1 || (task.orient_only && !prepped[ci].inits.is_empty()) {
                continue;
            }
            for ii in 0..prepped[ci].inits.len() {
                polish_jobs.push((ci, ii, m));
            }
        }
        polish_jobs.sort_unstable_by(|a, b| b.2.cmp(&a.2).then_with(|| a.0.cmp(&b.0)).then_with(|| a.1.cmp(&b.1)));

        let polish_results: Vec<(usize, usize, Vec<usize>, f64)> = polish_jobs
            .par_iter()
            .with_max_len(1)
            .map(|&(ci, ii, _)| {
                let task = &batch.clusters[ci];
                let prep = &prepped[ci];
                let (p, c) = polish_single_order(
                    &prep.inits[ii],
                    &task.lengths,
                    &task.edges,
                    &prep.inc,
                    &prep.top_nbrs,
                    &prep.gfa_pairs,
                    task.gfa_order_bonus,
                    task.d0,
                    &prep.by_len_desc,
                );
                (ci, ii, p, c)
            })
            .collect();

        let mut per_cl_res: Vec<Vec<(usize, Vec<usize>, f64)>> = (0..n_cl).map(|_| Vec::new()).collect();
        for (ci, ii, p, c) in polish_results {
            per_cl_res[ci].push((ii, p, c));
        }

        let mut best_orders: Vec<(Vec<usize>, f64)> = Vec::with_capacity(n_cl);
        for ci in 0..n_cl {
            let task = &batch.clusters[ci];
            let prep = &prepped[ci];
            let m = task.lengths.len();
            if m <= 1 {
                best_orders.push(((0..m).collect(), 0.0));
            } else if task.orient_only && !prep.inits.is_empty() {
                let p = prep.inits[0].clone();
                let mut npos = vec![NodePos::default(); m];
                let c = eval_order_cost(
                    &p,
                    &task.lengths,
                    &task.edges,
                    &prep.gfa_pairs,
                    task.gfa_order_bonus,
                    task.d0,
                    &mut npos,
                );
                best_orders.push((p, c));
            } else {
                let res_ci = &mut per_cl_res[ci];
                res_ci.sort_unstable_by_key(|x| x.0);
                let mut bp: Vec<usize> = (0..m).collect();
                let mut bc = f64::INFINITY;
                for (_, p, c) in res_ci.drain(..) {
                    if c < bc {
                        bc = c;
                        bp = p;
                    }
                }
                best_orders.push((bp, bc));
            }
        }

        let mut order_idx: Vec<usize> = (0..n_cl).collect();
        order_idx.sort_unstable_by(|&a, &b| batch.clusters[b].lengths.len().cmp(&batch.clusters[a].lengths.len()));
        let indexed_sols: Vec<(usize, ClusterSolution)> = order_idx
            .par_iter()
            .with_max_len(1)
            .map(|&ci| {
                let (ref bp, bc) = best_orders[ci];
                (ci, finish_cluster_orientation(&batch.clusters[ci], &prepped[ci], bp.clone(), bc))
            })
            .collect();
        let mut out: Vec<Option<ClusterSolution>> = (0..n_cl).map(|_| None).collect();
        for (ci, sol) in indexed_sols {
            out[ci] = Some(sol);
        }
        out.into_iter().map(|s| s.unwrap()).collect()
    });

    let fout = File::create(output_path)
        .with_context(|| format!("cannot create scaffold output {}", output_path.display()))?;
    serde_json::to_writer(BufWriter::new(fout), &ScaffoldBatchOutput { solutions })
        .context("failed writing scaffold output JSON")?;
    Ok(())
}

/// Self-check verifying exact numerical parity of all P1 fast sweeps, position-ordered 2-opt,
/// `BlockDecayLut`, and incremental Stage C verification against their reference implementations.
#[doc(hidden)]
pub fn verify_p1_optimizations_exactness() -> Result<()> {
    use anyhow::ensure;
    let m = 15usize;
    let lengths: Vec<f64> = (0..m)
        .map(|i| 800_000.0 * (1.0 + ((i * 5 + 2) % 9) as f64))
        .collect();
    let mut edges = Vec::new();
    let mut inc = vec![Vec::new(); m];
    let mut raw_mat = vec![0.0_f64; m * m];
    let mut t4_edges = Vec::new();
    for i in 0..m {
        for j in (i + 1)..m {
            if (i * 7 + j * 13) % 3 != 0 || j == i + 1 {
                let w = 0.5 + ((i * 5 + j * 11) % 19) as f64 * 0.25;
                edges.push((i, j, w));
                inc[i].push((j, w));
                inc[j].push((i, w));
                let rw = 20.0 * w;
                raw_mat[i * m + j] = rw;
                raw_mat[j * m + i] = rw;
                t4_edges.push((i, j, rw * 0.6, rw * 1.2, rw * 1.7, rw * 0.4));
            }
        }
    }
    let mut gfa_pairs = HashSet::new();
    for &(u, v) in &[(0usize, 1usize), (2, 3), (6, 7), (10, 11)] {
        gfa_pairs.insert((u, v));
        gfa_pairs.insert((v, u));
    }
    let gfa_bonus = 2.5_f64;
    let d0 = 250_000.0_f64;
    let pi: Vec<usize> = vec![3, 0, 12, 7, 2, 14, 9, 1, 5, 11, 4, 8, 13, 6, 10];
    let ori: Vec<u8> = vec![0, 1, 0, 1, 1, 0, 0, 1, 0, 1, 0, 0, 1, 1, 0];
    let mut npos = vec![NodePos::default(); m];
    fill_node_pos(&pi, &lengths, &mut npos);

    // 1. PosAdj 2-opt exact (< 1e-11) & fast (< 1e-4) vs delta_2opt_reversal::<true>
    let mut pos_adj = PosAdj::default();
    pos_adj.rebuild(&pi, &npos, &inc, d0);
    for a in 0..m {
        for b in (a + 1)..m {
            let ref_d = delta_2opt_reversal::<true>(&pi, a, b, &npos, &inc, &gfa_pairs, gfa_bonus, d0);
            let ex_d = delta_2opt_pos::<true>(&pi, a, b, &npos, &pos_adj, &gfa_pairs, gfa_bonus, d0);
            let fast_d = delta_2opt_pos::<false>(&pi, a, b, &npos, &pos_adj, &gfa_pairs, gfa_bonus, d0);
            ensure!(
                (ref_d - ex_d).abs() < 1e-11,
                "PosAdj 2-opt exact mismatch ({a},{b}): ref={ref_d} ex={ex_d}"
            );
            ensure!(
                (ref_d - fast_d).abs() < 1e-4,
                "PosAdj 2-opt fast mismatch ({a},{b}): ref={ref_d} fast={fast_d}"
            );
        }
    }

    // 2. compute_relocate_g2_sweep::<true> vs delta_relocate_g2::<true> for all (k, a, q)
    let mut pos_edges = Vec::new();
    build_pos_edges(&edges, &npos, d0, &mut pos_edges);
    let mut diff_l = vec![0.0_f64; m + 2];
    let mut diff_r = vec![0.0_f64; m + 2];
    let mut g2_buf = vec![0.0_f64; m + 1];
    for k in 1..=4usize {
        for a in 0..=(m - k) {
            let seg_bp = npos[pi[a + k - 1]].en - npos[pi[a]].st;
            compute_relocate_g2_sweep::<true>(
                m,
                a,
                k,
                seg_bp,
                &pos_edges,
                d0,
                &mut diff_l,
                &mut diff_r,
                &mut g2_buf,
            );
            for q in 0..=(m - k) {
                let ref_d = delta_relocate_g2::<true>(&pi, a, k, q, &npos, &inc, d0);
                ensure!(
                    (ref_d - g2_buf[q]).abs() < 1e-10,
                    "g2 sweep mismatch (k={k}, a={a}, q={q}): ref={ref_d} sweep={}",
                    g2_buf[q]
                );
            }
        }
    }

    // 3. compute_ori_relocate_g2_sweep vs delta_ori_relocate_g2 for all (a, q)
    let (t_norm, _, _) = build_norm_t4(m, &lengths, &t4_edges);
    let mut t4_inc: Vec<Vec<(usize, [f64; 4])>> = vec![Vec::new(); m];
    for i in 0..m {
        for j in 0..m {
            if i == j {
                continue;
            }
            let t = t_norm[i * m + j];
            if t[0] + t[1] + t[2] + t[3] > 0.0 {
                t4_inc[i].push((j, t));
            }
        }
    }
    let mut pos_ori_edges = Vec::new();
    build_pos_ori_edges(&pi, &ori, &npos, &lengths, &t4_inc, &mut pos_ori_edges);
    let mut ori_g2_buf = vec![0.0_f64; m];
    for a in 0..m {
        let lu = lengths[pi[a]];
        compute_ori_relocate_g2_sweep(
            m,
            a,
            lu,
            &pos_ori_edges,
            &mut diff_l,
            &mut diff_r,
            &mut ori_g2_buf,
        );
        for q in 0..m {
            let ref_d = delta_ori_relocate_g2(&pi, &ori, a, q, &npos, &lengths, &t4_inc);
            ensure!(
                (ref_d - ori_g2_buf[q]).abs() < 1e-10,
                "ori g2 sweep mismatch (a={a}, q={q}): ref={ref_d} sweep={}",
                ori_g2_buf[q]
            );
        }
    }

    // 4. BlockDecayLut accuracy (< 1e-4 relative error on f, < 2e-6 abs error on logf)
    let tot_len: f64 = lengths.iter().sum();
    for &alpha in &[0.65_f64, 1.0, 1.18] {
        let a1 = (alpha - 1.0).abs() < 1e-12;
        let lut = BlockDecayLut::new(d0, alpha, a1, tot_len);
        for step in 0..=200 {
            let d = tot_len * (step as f64 / 200.0);
            let (lf_ref, f_ref) = pp_decay(d, d0, alpha, a1);
            let f_lut = lut.eval_f(d);
            let lf_lut = lut.eval_logf(d);
            let rel_f = (f_lut - f_ref).abs() / f_ref.max(1e-30);
            ensure!(rel_f < 1e-4, "LUT f rel err {rel_f} at alpha={alpha} d={d}");
            ensure!(
                (lf_lut - lf_ref).abs() < 3e-6,
                "LUT logf err {} at alpha={alpha} d={d}",
                (lf_lut - lf_ref).abs()
            );
        }
    }

    // 5. Incremental Stage C verification vs full O(m^2) reference for all (a, q)
    let mut x = vec![0.0_f64; m];
    let mut pos_of = vec![0usize; m];
    let mut cur = 0.0_f64;
    for (p, &u) in pi.iter().enumerate() {
        pos_of[u] = p;
        x[p] = cur + 0.5 * lengths[u];
        cur += lengths[u];
    }
    let mut raw_v = vec![0.0_f64; m];
    let mut raw_inc: Vec<Vec<(usize, f64)>> = vec![Vec::new(); m];
    for i in 0..m {
        for j in 0..m {
            let w = raw_mat[i * m + j];
            if w > 0.0 {
                raw_v[i] += w;
                raw_inc[i].push((j, w));
            }
        }
    }
    let mut w_exp = vec![0.0_f64; m];
    compute_geom_exposure(&pi, &lengths, &x, &raw_v, d0, &mut w_exp);
    let w_exp_pos: Vec<f64> = pi.iter().map(|&u| w_exp[u]).collect();
    let alpha = 0.87_f64;
    let a_is_1 = false;
    let mut fo_mat = vec![0.0_f64; m * m];
    let mut lfo_mat = vec![0.0_f64; m * m];
    let mut e_old_u = vec![0.0_f64; m];
    let mut x_old_u = vec![0.0_f64; m];
    for p in 0..m {
        let up = pi[p];
        x_old_u[up] = x[p];
        let mut eo = 0.0_f64;
        for r in 0..m {
            if r == p {
                continue;
            }
            let (lfo, fo) = pp_decay((x[p] - x[r]).abs(), d0, alpha, a_is_1);
            fo_mat[p * m + r] = fo;
            lfo_mat[p * m + r] = lfo;
            eo += fo * w_exp_pos[r];
        }
        e_old_u[up] = eo;
    }
    let mut de_buf = vec![0.0_f64; m];
    let mut x_new_u = vec![0.0_f64; m];
    for a in 0..m {
        let u = pi[a];
        let lu = lengths[u];
        let mut rem_pi = Vec::with_capacity(m - 1);
        rem_pi.extend_from_slice(&pi[..a]);
        rem_pi.extend_from_slice(&pi[(a + 1)..]);
        let mut rem_st = Vec::with_capacity(m);
        let mut rem_x = Vec::with_capacity(m - 1);
        let mut cr = 0.0_f64;
        for &w in &rem_pi {
            rem_st.push(cr);
            rem_x.push(cr + 0.5 * lengths[w]);
            cr += lengths[w];
        }
        rem_st.push(cr);
        for q in 0..m {
            if q == a {
                continue;
            }
            let xu_new = rem_st[q] + 0.5 * lu;
            let mut e_new_u = 0.0_f64;
            for rv in 0..(m - 1) {
                let xw_n = if rv >= q { rem_x[rv] + lu } else { rem_x[rv] };
                let (_, fnv) = pp_decay((xu_new - xw_n).abs(), d0, alpha, a_is_1);
                e_new_u += fnv * w_exp[rem_pi[rv]];
            }
            let mut sum_dl_u = 0.0_f64;
            let mut eff_u = 0.0_f64;
            for &(w, mv) in &raw_inc[u] {
                let pw = pos_of[w];
                let rv = if pw < a { pw } else { pw - 1 };
                let xw_n = if rv >= q { rem_x[rv] + lu } else { rem_x[rv] };
                let (lfn, _) = pp_decay((xu_new - xw_n).abs(), d0, alpha, a_is_1);
                let dl = lfn - lfo_mat[a * m + pw];
                sum_dl_u += mv * dl;
                eff_u += mv * dl.abs();
            }
            let (ll_inc, cons_inc) = verify_stage_c_relocate_incremental(
                &pi,
                &pos_of,
                &x,
                a,
                q,
                lu,
                xu_new,
                e_new_u,
                sum_dl_u,
                eff_u,
                &raw_v,
                &raw_inc,
                &w_exp,
                &w_exp_pos,
                &e_old_u,
                &fo_mat,
                &lfo_mat,
                d0,
                alpha,
                a_is_1,
                &mut de_buf,
            );
            // Full O(m^2) reference
            x_new_u[u] = xu_new;
            for rv in 0..(m - 1) {
                x_new_u[rem_pi[rv]] = if rv >= q { rem_x[rv] + lu } else { rem_x[rv] };
            }
            let mut sum_dl_ref = 0.0_f64;
            let mut eff_ref = 0.0_f64;
            let mut pen_ref = 0.0_f64;
            for i in 0..m {
                let vi = raw_v[i];
                if vi <= 0.0 {
                    continue;
                }
                let mut en_i = 0.0_f64;
                for j in 0..m {
                    if j == i {
                        continue;
                    }
                    let (_, fnv) = pp_decay((x_new_u[i] - x_new_u[j]).abs(), d0, alpha, a_is_1);
                    en_i += fnv * w_exp[j];
                }
                pen_ref += vi * (en_i / e_old_u[i]).ln();
                for &(j, mv) in &raw_inc[i] {
                    if j <= i {
                        continue;
                    }
                    let (lfo, _) = pp_decay((x_old_u[i] - x_old_u[j]).abs(), d0, alpha, a_is_1);
                    let (lfn, _) = pp_decay((x_new_u[i] - x_new_u[j]).abs(), d0, alpha, a_is_1);
                    let dl = lfn - lfo;
                    sum_dl_ref += mv * dl;
                    eff_ref += mv * dl.abs();
                }
            }
            let ll_ref = sum_dl_ref - 0.5 * pen_ref;
            let cons_ref = ll_ref / (eff_ref + 1e-9);
            ensure!(
                (ll_inc - ll_ref).abs() < 1e-9 && (cons_inc - cons_ref).abs() < 1e-9,
                "Stage C inc mismatch (a={a}, q={q}): inc=({ll_inc},{cons_inc}) ref=({ll_ref},{cons_ref})"
            );
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fast_ln_accuracy_across_orders_of_magnitude() {
        for exp in -20..=35 {
            let base = 2.0_f64.powi(exp);
            for step in 0..100 {
                let x = base * (1.0 + step as f64 / 100.0);
                let err = (fast_ln(x) - x.ln()).abs();
                assert!(err < 1.2e-6, "fast_ln({x}) err={err}");
            }
        }
    }

    #[test]
    fn incremental_deltas_match_full_eval_exactly() {
        let m = 11usize;
        let lengths: Vec<f64> = (0..m).map(|i| 1_000_000.0 * (1.0 + (i * 3 % 7) as f64)).collect();
        let mut edges = Vec::new();
        let mut inc = vec![Vec::new(); m];
        for i in 0..m {
            for j in (i + 1)..m {
                if (i * 7 + j * 13) % 3 != 0 {
                    let w = 0.25 + ((i * 5 + j * 11) % 17) as f64 * 0.1;
                    edges.push((i, j, w));
                    inc[i].push((j, w));
                    inc[j].push((i, w));
                }
            }
        }
        let mut gfa_pairs = HashSet::new();
        for &(u, v) in &[(0usize, 1usize), (2, 3), (4, 5), (7, 8), (1, 6), (3, 9)] {
            gfa_pairs.insert((u, v));
            gfa_pairs.insert((v, u));
        }
        let gfa_bonus = 2.5_f64;
        let d0 = 200_000.0_f64;
        let pi: Vec<usize> = vec![3, 0, 7, 2, 9, 1, 5, 4, 8, 6, 10];
        let mut npos = vec![NodePos::default(); m];
        let base_c = eval_order_cost(&pi, &lengths, &edges, &gfa_pairs, gfa_bonus, d0, &mut npos);
        let mut npos2 = vec![NodePos::default(); m];

        for a in 0..m {
            for b in (a + 1)..m {
                let mut cand = pi.clone();
                cand[a..=b].reverse();
                let full_c = eval_order_cost(&cand, &lengths, &edges, &gfa_pairs, gfa_bonus, d0, &mut npos2);
                let d = delta_2opt_reversal::<true>(&pi, a, b, &npos, &inc, &gfa_pairs, gfa_bonus, d0);
                assert!(((base_c + d) - full_c).abs() < 1e-9, "2-opt mismatch ({a},{b})");
            }
        }

        for k in 1..=4usize {
            for a in 0..=(m - k) {
                let mut rem = Vec::with_capacity(m - k);
                rem.extend_from_slice(&pi[..a]);
                rem.extend_from_slice(&pi[(a + k)..]);
                let seg = &pi[a..(a + k)];
                for q in 0..=(m - k) {
                    for rev in [false, true] {
                        let mut cand = Vec::with_capacity(m);
                        cand.extend_from_slice(&rem[..q]);
                        if rev {
                            for &x in seg.iter().rev() {
                                cand.push(x);
                            }
                        } else {
                            cand.extend_from_slice(seg);
                        }
                        cand.extend_from_slice(&rem[q..]);
                        let full_c = eval_order_cost(&cand, &lengths, &edges, &gfa_pairs, gfa_bonus, d0, &mut npos2);
                        let d = delta_relocate_exact(&pi, a, k, q, rev, &npos, &inc, &gfa_pairs, gfa_bonus, d0);
                        assert!(((base_c + d) - full_c).abs() < 1e-9, "Or-opt mismatch (k={k}, a={a}, q={q}, rev={rev})");
                    }
                }
            }
        }
    }

    #[test]
    fn incremental_ori_deltas_match_full_eval_exactly() {
        let m = 9usize;
        let lengths: Vec<f64> = vec![
            1_200_000.0, 4_500_000.0, 800_000.0, 9_000_000.0, 1_500_000.0,
            6_000_000.0, 500_000.0, 3_200_000.0, 2_100_000.0,
        ];
        let mut t4_edges = Vec::new();
        for i in 0..m {
            for j in (i + 1)..m {
                if (i + j) % 2 == 0 || j == i + 1 {
                    let b = 20.0 + ((i * 7 + j * 11) % 30) as f64;
                    t4_edges.push((i, j, b * 0.7, b * 1.1, b * 1.9, b * 0.5));
                }
            }
        }
        let (t_norm, gfa_ob, _) = build_norm_t4(m, &lengths, &t4_edges);
        let mut t4_inc: Vec<Vec<(usize, [f64; 4])>> = vec![Vec::new(); m];
        for i in 0..m {
            for j in 0..m {
                if i == j {
                    continue;
                }
                let t = t_norm[i * m + j];
                if t[0] + t[1] + t[2] + t[3] > 0.0 {
                    t4_inc[i].push((j, t));
                }
            }
        }
        let mut gfa_dir: HashMap<(usize, usize), Vec<(u8, u8)>> = HashMap::new();
        for &(u, eu, v, ev) in &[(0usize, 1u8, 3usize, 0u8), (3, 1, 2, 1), (5, 0, 7, 0), (1, 1, 4, 0)] {
            gfa_dir.entry((u, v)).or_default().push((eu, ev));
            gfa_dir.entry((v, u)).or_default().push((ev, eu));
        }

        let pi: Vec<usize> = vec![0, 3, 2, 5, 7, 1, 4, 8, 6];
        let ori: Vec<u8> = vec![0, 0, 1, 1, 0, 0, 0, 1, 0];
        let mut npos = vec![NodePos::default(); m];
        fill_node_pos(&pi, &lengths, &mut npos);
        let base_sc = eval_total_ori_score(&pi, &ori, &lengths, &t_norm, m, &gfa_dir, gfa_ob);

        for a in 0..m {
            for b in a..m {
                if a == 0 && b + 1 == m {
                    continue;
                }
                let mut cp = pi.clone();
                let mut co = ori.clone();
                cp[a..=b].reverse();
                co[a..=b].reverse();
                for p in a..=b {
                    co[p] = 1 - co[p];
                }
                let full_sc = eval_total_ori_score(&cp, &co, &lengths, &t_norm, m, &gfa_dir, gfa_ob);
                let d = delta_ori_reversal(&pi, &ori, a, b, &npos, &t_norm, m, &gfa_dir, gfa_ob);
                assert!(
                    ((base_sc + d) - full_sc).abs() < 1e-9,
                    "ori reversal mismatch ({a},{b}): base+d={} vs full={}",
                    base_sc + d,
                    full_sc
                );
            }
        }

        for a in 0..m {
            let mut rem_p = Vec::with_capacity(m - 1);
            let mut rem_o = Vec::with_capacity(m - 1);
            rem_p.extend_from_slice(&pi[..a]);
            rem_p.extend_from_slice(&pi[(a + 1)..]);
            rem_o.extend_from_slice(&ori[..a]);
            rem_o.extend_from_slice(&ori[(a + 1)..]);
            for q in 0..m {
                if q == a {
                    continue;
                }
                let d2 = delta_ori_relocate_g2(&pi, &ori, a, q, &npos, &lengths, &t4_inc);
                for new_ou in [0u8, 1u8] {
                    let mut cp = Vec::with_capacity(m);
                    let mut co = Vec::with_capacity(m);
                    cp.extend_from_slice(&rem_p[..q]);
                    cp.push(pi[a]);
                    cp.extend_from_slice(&rem_p[q..]);
                    co.extend_from_slice(&rem_o[..q]);
                    co.push(new_ou);
                    co.extend_from_slice(&rem_o[q..]);
                    let full_sc =
                        eval_total_ori_score(&cp, &co, &lengths, &t_norm, m, &gfa_dir, gfa_ob);
                    let d1 = delta_ori_relocate_g1_gfa(
                        &pi, &ori, a, q, new_ou, &npos, &lengths, &t4_inc, &gfa_dir, gfa_ob,
                    );
                    assert!(
                        ((base_sc + d1 + d2) - full_sc).abs() < 1e-9,
                        "ori relocate mismatch (a={a}, q={q}, ou={new_ou}): base+d={} vs full={}",
                        base_sc + d1 + d2,
                        full_sc
                    );
                }
            }
        }
    }

    #[test]
    fn tiny_flanking_block_cannot_flip_giant_backbone() {
        let lengths = vec![70_000.0, 60_000_000.0, 15_000_000.0];
        let t4_edges = vec![
            (0usize, 1usize, 1.0, 18.0, 1.0, 15.0),
            (1usize, 2usize, 150.0, 100.0, 1200.0, 180.0),
            (0usize, 2usize, 1.0, 1.0, 1.0, 1.0),
        ];
        let (t_norm, gfa_ob, _) = build_norm_t4(3, &lengths, &t4_edges);
        let pi = vec![0usize, 1, 2];
        let gfa_dir = HashMap::new();
        let (ori, _) = orient_viterbi_icm(&pi, &lengths, &t_norm, 3, &gfa_dir, gfa_ob);
        assert_eq!(ori[1], 0, "tiny block falsely flipped giant 60Mb backbone: {ori:?}");
        assert_eq!(ori[2], 0, "large neighbor orientation wrong: {ori:?}");
    }

    #[test]
    fn joint_objective_rescues_six_block_coupled_inversion() {
        let m = 10usize;
        let lengths = vec![2_000_000.0; m];
        let mut edges = Vec::new();
        let mut t4_edges = Vec::new();
        for i in 0..m {
            for j in (i + 1)..m {
                let d = (j - i) as f64;
                let base_w = 100.0 / (1.0 + d * 1.5);
                edges.push((i, j, base_w * 0.05));
                let decay = 1000.0 / (1.0 + (d - 1.0) * 3.0);
                t4_edges.push((i, j, decay * 0.25, decay * 0.08, decay * 1.0, decay * 0.25));
            }
        }
        let inv_pi = vec![0, 1, 7, 6, 5, 4, 3, 2, 8, 9];
        let task = ClusterTask {
            name: "Chr01g1".to_string(),
            lengths: lengths.clone(),
            x_con: (0..m).map(|i| i as f64 / m as f64).collect(),
            edges,
            raw_edges: vec![],
            t4_edges,
            gfa_links: vec![],
            inits: vec![inv_pi.clone()],
            gfa_order_bonus: 1.0,
            d0: 200_000.0,
            orient_only: false,
        };
        let prep = prepare_cluster(&task);
        let mut npos = vec![NodePos::default(); m];
        let init_c = eval_order_cost(&inv_pi, &task.lengths, &task.edges, &prep.gfa_pairs, task.gfa_order_bonus, task.d0, &mut npos);
        let sol = finish_cluster_orientation(&task, &prep, inv_pi, init_c);
        assert_eq!(sol.order, (0..m).collect::<Vec<_>>(), "failed to rescue 6-block inversion: {:?}", sol.order);
        assert_eq!(sol.orient, vec![0u8; m], "orientations wrong after rescue: {:?}", sol.orient);
        assert!(sol.coupled_inversions >= 1);
    }

    #[test]
    fn profile_poisson_rescues_tip_ejected_low_coverage_pericentromere() {
        // 12 blocks of 2 Mb each; block 6 is a 10x lower-coverage pericentromeric block initially
        // ejected to tip index 0 by gap-tax bias. Profile-Poisson must re-insert it into the middle.
        let m = 12usize;
        let lengths = vec![2_000_000.0; m];
        let mut cov = vec![1.0_f64; m];
        cov[6] = 0.10;
        let mut raw_edges = Vec::new();
        let mut edges = Vec::new();
        for i in 0..m {
            for j in (i + 1)..m {
                let d = ((j - i) as f64) * 2_000_000.0 + 200_000.0;
                let w = 2e9 * cov[i] * cov[j] / d;
                raw_edges.push((i, j, w));
                edges.push((i, j, w * 1e-4));
            }
        }
        let mut ejected_pi = vec![6usize];
        for i in 0..m {
            if i != 6 {
                ejected_pi.push(i);
            }
        }
        let task = ClusterTask {
            name: "ChrTip".to_string(),
            lengths,
            x_con: (0..m).map(|i| i as f64 / m as f64).collect(),
            edges,
            raw_edges,
            t4_edges: vec![],
            gfa_links: vec![],
            inits: vec![ejected_pi.clone()],
            gfa_order_bonus: 1.0,
            d0: 200_000.0,
            orient_only: false,
        };
        let prep = prepare_cluster(&task);
        let mut ori = vec![0u8; m];
        let mut pi = ejected_pi;
        let changed = refine_order_profile_poisson(&task, &prep, &mut pi, &mut ori);
        assert!(changed, "expected Profile-Poisson to rescue tip-ejected block 6");
        let pos6 = pi.iter().position(|&u| u == 6).unwrap();
        assert!((5..=7).contains(&pos6), "block 6 should return near center (5..=7), got pos={pos6}, pi={pi:?}");
    }

    #[test]
    fn profile_poisson_rescues_high_coverage_fragmented_reversed_terminal_arm() {
        // Reproduces Chr01g4: main body [0..8] (4 Mb each) + right arm:
        // blocks 8, 9 (2.5 Mb each, low coverage 0.25x = IBD desert) + blocks 10..16 (0.5 Mb each,
        // high coverage 1.5x = fragmented telomere). Arm [8..16] starts reversed -> Profile-Poisson
        // must flip the entire arm back despite the 6x coverage + 5x fragmentation asymmetry.
        let mut lengths = vec![4_000_000.0; 8];
        lengths.extend_from_slice(&[2_500_000.0, 2_500_000.0]);
        lengths.extend_from_slice(&[500_000.0; 6]);
        let m = lengths.len();
        let mut x_true = vec![0.0_f64; m];
        let mut cur = 0.0;
        for i in 0..m {
            x_true[i] = cur + 0.5 * lengths[i];
            cur += lengths[i];
        }
        let mut cov = vec![1.0_f64; m];
        cov[8] = 0.25;
        cov[9] = 0.25;
        for i in 10..m {
            cov[i] = 1.5;
        }
        let mut raw_edges = Vec::new();
        let mut edges = Vec::new();
        for i in 0..m {
            for j in (i + 1)..m {
                let d = (x_true[i] - x_true[j]).abs() + 200_000.0;
                let w = 8e8 * (lengths[i] / 1e6) * (lengths[j] / 1e6) * cov[i] * cov[j] / d;
                raw_edges.push((i, j, w));
                edges.push((i, j, w * 1e-4));
            }
        }
        let mut rev_arm_pi: Vec<usize> = (0..m).collect();
        rev_arm_pi[8..m].reverse();
        let task = ClusterTask {
            name: "ChrArm".to_string(),
            lengths,
            x_con: (0..m).map(|i| i as f64 / m as f64).collect(),
            edges,
            raw_edges,
            t4_edges: vec![],
            gfa_links: vec![],
            inits: vec![rev_arm_pi.clone()],
            gfa_order_bonus: 1.0,
            d0: 200_000.0,
            orient_only: false,
        };
        let prep = prepare_cluster(&task);
        let mut pi = rev_arm_pi;
        let mut ori = vec![0u8; m];
        let changed = refine_order_profile_poisson(&task, &prep, &mut pi, &mut ori);
        assert!(changed, "expected Profile-Poisson to unflip reversed terminal arm");
        assert_eq!(pi, (0..m).collect::<Vec<_>>(), "failed to restore true arm order: {pi:?}");
    }
}

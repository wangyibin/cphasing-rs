use anyhow::{Context, Result, ensure};
use flate2::read::MultiGzDecoder;
use hashbrown::{HashMap, HashSet};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom};
use std::path::Path;

#[derive(Debug, Deserialize)]
struct SegSpec(String, usize, usize, String);

#[derive(Debug, Deserialize)]
struct AnchorSpec {
    hap: String,
    dir: i8,
    u0: f64,
    u1: f64,
    segs: Vec<SegSpec>,
}

#[derive(Debug, Deserialize)]
struct QuerySpec {
    id: String,
    hap: String,
    dir: i8,
    u0: f64,
    u1: f64,
    segs: Vec<SegSpec>,
}

#[derive(Debug, Deserialize)]
struct FamilySpec {
    anchors: Vec<AnchorSpec>,
    queries: Vec<QuerySpec>,
}

#[derive(Debug, Deserialize)]
struct StrandVoteInput {
    #[serde(default = "default_k")]
    k: usize,
    #[serde(default = "default_mask")]
    mask: u64,
    #[serde(default = "default_max_freq")]
    max_anchor_kmer_freq: u8,
    #[serde(default = "default_window_u")]
    window_u: f64,
    families: Vec<FamilySpec>,
}

fn default_k() -> usize {
    21
}

fn default_mask() -> u64 {
    127
}

fn default_max_freq() -> u8 {
    2
}

fn default_window_u() -> f64 {
    0.08
}

#[derive(Debug, Serialize)]
struct StrandVoteOutput {
    has_seq: bool,
    votes: std::collections::BTreeMap<String, [u64; 2]>,
    pos_hints: std::collections::BTreeMap<String, [f64; 4]>,
}

#[derive(Default)]
struct UtgKmers {
    canons: Vec<u64>,
    /// Packed `(pos_1based << 1) | is_rc_u32`
    pos_rc: Vec<u32>,
}

#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

fn extract_fracminhash_kmers(seq: &[u8], k: usize, mask: u64) -> UtgKmers {
    let mut out = UtgKmers::default();
    if seq.len() < k || k == 0 || k > 31 {
        return out;
    }
    let k_mask: u64 = (1u64 << (2 * k)) - 1;
    let rc_shift: usize = 2 * (k - 1);
    let mut fwd: u64 = 0;
    let mut rc: u64 = 0;
    let mut valid: usize = 0;

    let est_cap = (seq.len() / (mask as usize).saturating_add(1).max(1)).saturating_add(16);
    out.canons.reserve(est_cap);
    out.pos_rc.reserve(est_cap);

    for (idx, &b) in seq.iter().enumerate() {
        let code: u64 = match b {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => {
                valid = 0;
                fwd = 0;
                rc = 0;
                continue;
            }
        };
        fwd = ((fwd << 2) | code) & k_mask;
        rc = (rc >> 2) | ((3 - code) << rc_shift);
        valid += 1;
        if valid >= k {
            let p1 = idx + 2 - k;
            if p1 < (1usize << 31) {
                let (canon, is_rc) = if rc < fwd { (rc, true) } else { (fwd, false) };
                if (splitmix64(canon) & mask) == 0 {
                    out.canons.push(canon);
                    out.pos_rc.push(((p1 as u32) << 1) | u32::from(is_rc));
                }
            }
        }
    }
    out
}

fn open_maybe_gz(path: &Path) -> Result<Box<dyn BufRead>> {
    let mut f = File::open(path).with_context(|| format!("failed to open GFA {}", path.display()))?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    f.seek(SeekFrom::Start(0))?;
    if n == 2 && magic == [0x1f, 0x8b] {
        let gz = MultiGzDecoder::new(BufReader::with_capacity(256 * 1024, f));
        Ok(Box::new(BufReader::with_capacity(256 * 1024, gz)))
    } else {
        Ok(Box::new(BufReader::with_capacity(256 * 1024, f)))
    }
}

fn stream_gfa_kmers(
    gfa_path: &Path,
    needed_map: &HashMap<String, usize>,
    k: usize,
    mask: u64,
    pool: &rayon::ThreadPool,
) -> Result<(bool, Vec<UtgKmers>)> {
    let n_needed = needed_map.len();
    let mut kmers_by_uid: Vec<UtgKmers> = (0..n_needed).map(|_| UtgKmers::default()).collect();
    if n_needed == 0 {
        return Ok((true, kmers_by_uid));
    }

    let mut reader = open_maybe_gz(gfa_path)?;
    let mut line_buf: Vec<u8> = Vec::with_capacity(65536);
    let mut s_seen: usize = 0;
    let mut s_noseq: usize = 0;
    let mut found_needed: usize = 0;
    let mut seen_uid: Vec<bool> = vec![false; n_needed];

    let mut batch: Vec<(usize, Vec<u8>)> = Vec::with_capacity(512);
    let mut batch_bytes: usize = 0;
    const BATCH_MAX_BYTES: usize = 64 * 1024 * 1024;
    const BATCH_MAX_RECS: usize = 512;

    let flush_batch = |batch: &mut Vec<(usize, Vec<u8>)>,
                       batch_bytes: &mut usize,
                       kmers_by_uid: &mut [UtgKmers]| {
        if batch.is_empty() {
            return;
        }
        let extracted: Vec<(usize, UtgKmers)> = pool.install(|| {
            batch
                .par_iter()
                .map(|(uid, seq)| (*uid, extract_fracminhash_kmers(seq, k, mask)))
                .collect()
        });
        for (uid, km) in extracted {
            kmers_by_uid[uid] = km;
        }
        batch.clear();
        *batch_bytes = 0;
    };

    loop {
        line_buf.clear();
        let n_read = reader.read_until(b'\n', &mut line_buf)?;
        if n_read == 0 {
            break;
        }
        if line_buf.len() < 4 || line_buf[0] != b'S' || line_buf[1] != b'\t' {
            continue;
        }
        while matches!(line_buf.last(), Some(b'\n' | b'\r')) {
            line_buf.pop();
        }
        let rest = &line_buf[2..];
        let Some(t1) = rest.iter().position(|&c| c == b'\t') else {
            continue;
        };
        let name_bytes = &rest[..t1];
        let after_name = &rest[t1 + 1..];
        let seq_bytes = match after_name.iter().position(|&c| c == b'\t') {
            Some(t2) => &after_name[..t2],
            None => after_name,
        };

        s_seen += 1;
        let is_noseq = seq_bytes.is_empty() || seq_bytes == b"*";
        if is_noseq {
            s_noseq += 1;
            if s_seen >= 10 && s_noseq == s_seen {
                return Ok((false, Vec::new()));
            }
            continue;
        }
        if seq_bytes.len() < k {
            continue;
        }

        if let Ok(name_str) = std::str::from_utf8(name_bytes) {
            if let Some(&uid) = needed_map.get(name_str) {
                if !seen_uid[uid] {
                    seen_uid[uid] = true;
                    found_needed += 1;
                    batch_bytes += seq_bytes.len();
                    batch.push((uid, seq_bytes.to_vec()));
                    if batch_bytes >= BATCH_MAX_BYTES || batch.len() >= BATCH_MAX_RECS {
                        flush_batch(&mut batch, &mut batch_bytes, &mut kmers_by_uid);
                    }
                    if found_needed == n_needed {
                        break;
                    }
                }
            }
        }
    }

    if s_seen > 0 && s_noseq == s_seen {
        return Ok((false, Vec::new()));
    }
    flush_batch(&mut batch, &mut batch_bytes, &mut kmers_by_uid);
    Ok((true, kmers_by_uid))
}

#[inline]
fn contig_total_len(segs: &[SegSpec]) -> f64 {
    let mut tot: usize = 0;
    for s in segs {
        if s.2 >= s.1 {
            tot += s.2 - s.1 + 1;
        }
    }
    tot.max(1) as f64
}

/// Emit `(canon, u_kmer, strand_fam)` for every sampled k-mer strictly contained in `segs`.
fn iter_contig_kmers<F>(
    segs: &[SegSpec],
    u0: f64,
    u1: f64,
    dir: i8,
    k: usize,
    needed_map: &HashMap<String, usize>,
    kmers_by_uid: &[UtgKmers],
    mut f: F,
) where
    F: FnMut(u64, f32, bool),
{
    let tot_len = contig_total_len(segs);
    let du = u1 - u0;
    let dir_flip = dir < 0;
    let half_k = 0.5 * (k as f64);
    let mut off_bp: usize = 0;

    for s in segs {
        if s.2 < s.1 {
            continue;
        }
        let seg_len = s.2 - s.1 + 1;
        if let Some(&uid) = needed_map.get(&s.0) {
            let km = &kmers_by_uid[uid];
            if !km.canons.is_empty() {
                let cs = s.1;
                let ce = s.2;
                let ori_neg = s.3 == "-";
                let xor_flip = ori_neg ^ dir_flip;
                for (&canon, &prc) in km.canons.iter().zip(km.pos_rc.iter()) {
                    let p1 = (prc >> 1) as usize;
                    if p1 < cs || (p1 + k - 1) > ce {
                        continue;
                    }
                    let is_rc = (prc & 1) != 0;
                    let strand_fam = is_rc ^ xor_flip;
                    let seg_mid = if ori_neg {
                        (ce - (p1 + k - 1)) as f64 + half_k
                    } else {
                        (p1 - cs) as f64 + half_k
                    };
                    let frac = ((off_bp as f64) + seg_mid) / tot_len;
                    let u_k = (u0 + frac * du) as f32;
                    f(canon, u_k, strand_fam);
                }
            }
        }
        off_bp += seg_len;
    }
}

fn vote_family(
    fam: &FamilySpec,
    k: usize,
    max_freq: u8,
    window_u: f32,
    needed_map: &HashMap<String, usize>,
    kmers_by_uid: &[UtgKmers],
) -> Vec<(String, [u64; 2], Option<[f64; 4]>)> {
    if fam.anchors.is_empty() || fam.queries.is_empty() {
        return Vec::new();
    }
    let mut hap_to_id: HashMap<&str, u16> = HashMap::new();
    for anc in &fam.anchors {
        let next_id = hap_to_id.len() as u16;
        hap_to_id.entry(anc.hap.as_str()).or_insert(next_id);
    }
    let n_haps = hap_to_id.len();
    let mut hap_counts: Vec<HashMap<u64, u8>> = (0..n_haps).map(|_| HashMap::new()).collect();

    // Pass 1: count sampled k-mer frequency within each anchor haplotype (capped at max_freq + 1)
    let cap = max_freq.saturating_add(1);
    for anc in &fam.anchors {
        let hid = hap_to_id[anc.hap.as_str()] as usize;
        let cmap = &mut hap_counts[hid];
        iter_contig_kmers(
            &anc.segs,
            anc.u0,
            anc.u1,
            anc.dir,
            k,
            needed_map,
            kmers_by_uid,
            |canon, _, _| {
                let e = cmap.entry(canon).or_insert(0);
                if *e < cap {
                    *e += 1;
                }
            },
        );
    }

    // Pass 2: index low-copy (freq <= max_freq) anchor k-mers into family lookup table
    // Entry: `(u_kmer, hap_id, strand_fam)`
    let est_keys: usize = hap_counts.iter().map(HashMap::len).max().unwrap_or(64);
    let mut fam_index: HashMap<u64, Vec<(f32, u16, bool)>> = HashMap::with_capacity(est_keys);
    for anc in &fam.anchors {
        let hid = hap_to_id[anc.hap.as_str()];
        let cmap = &hap_counts[hid as usize];
        iter_contig_kmers(
            &anc.segs,
            anc.u0,
            anc.u1,
            anc.dir,
            k,
            needed_map,
            kmers_by_uid,
            |canon, u_k, strand_fam| {
                if cmap.get(&canon).copied().unwrap_or(cap) <= max_freq {
                    fam_index.entry(canon).or_default().push((u_k, hid, strand_fam));
                }
            },
        );
    }
    drop(hap_counts);

    const N_POS_BINS: usize = 100;
    let mut out = Vec::with_capacity(fam.queries.len());
    let mut q_cnt: HashMap<u64, u8> = HashMap::new();
    let mut q_hits: Vec<(u64, f32, bool)> = Vec::new();
    let mut sib_hits: Vec<(f32, bool)> = Vec::new();
    let mut peak_us: Vec<f32> = Vec::new();
    for q in &fam.queries {
        let q_hid = hap_to_id.get(q.hap.as_str()).copied().unwrap_or(u16::MAX);
        q_cnt.clear();
        q_hits.clear();
        sib_hits.clear();
        iter_contig_kmers(
            &q.segs,
            q.u0,
            q.u1,
            q.dir,
            k,
            needed_map,
            kmers_by_uid,
            |canon, u_q, strand_q| {
                if fam_index.contains_key(&canon) {
                    let e = q_cnt.entry(canon).or_insert(0);
                    if *e < cap {
                        *e += 1;
                    }
                    q_hits.push((canon, u_q, strand_q));
                }
            },
        );
        let mut n_keep: u64 = 0;
        let mut n_flip: u64 = 0;
        let mut bin_tot = [0u64; N_POS_BINS];
        for &(canon, u_q, strand_q) in &q_hits {
            if q_cnt.get(&canon).copied().unwrap_or(cap) > max_freq {
                continue;
            }
            if let Some(entries) = fam_index.get(&canon) {
                for &(u_a, h_a, strand_a) in entries {
                    if h_a == q_hid {
                        continue;
                    }
                    let same_s = strand_q == strand_a;
                    let bi = ((u_a.clamp(0.0, 1.0) * (N_POS_BINS as f32 - 1e-4)) as usize).min(N_POS_BINS - 1);
                    bin_tot[bi] += 1;
                    sib_hits.push((u_a, same_s));
                    if (u_a - u_q).abs() <= window_u {
                        if same_s {
                            n_keep += 1;
                        } else {
                            n_flip += 1;
                        }
                    }
                }
            }
        }
        let pos_hint = if !sib_hits.is_empty() {
            let mut best_b: usize = 0;
            let mut best_w: u64 = 0;
            for b in 0..N_POS_BINS {
                let mut w = bin_tot[b];
                if b > 0 {
                    w += bin_tot[b - 1];
                }
                if b + 1 < N_POS_BINS {
                    w += bin_tot[b + 1];
                }
                if w > best_w {
                    best_w = w;
                    best_b = b;
                }
            }
            let u_center = ((best_b as f32) + 0.5) / (N_POS_BINS as f32);
            let mut pk_keep: u64 = 0;
            let mut pk_flip: u64 = 0;
            peak_us.clear();
            for &(u_a, same_s) in &sib_hits {
                if (u_a - u_center).abs() <= 0.04 {
                    peak_us.push(u_a);
                    if same_s {
                        pk_keep += 1;
                    } else {
                        pk_flip += 1;
                    }
                }
            }
            if !peak_us.is_empty() {
                peak_us.sort_unstable_by(|a, b| a.total_cmp(b));
                let u_best = peak_us[peak_us.len() / 2] as f64;
                Some([u_best, pk_keep as f64, pk_flip as f64, sib_hits.len() as f64])
            } else {
                None
            }
        } else {
            None
        };
        out.push((q.id.clone(), [n_keep, n_flip], pos_hint));
    }
    out
}

pub fn run_strand_vote(
    gfa_path: &Path,
    input_json: &Path,
    output_json: &Path,
    threads: usize,
) -> Result<()> {
    let inp_file = File::open(input_json)
        .with_context(|| format!("failed to open strand-vote input {}", input_json.display()))?;
    let spec: StrandVoteInput = serde_json::from_reader(BufReader::new(inp_file))
        .with_context(|| format!("failed to parse strand-vote JSON {}", input_json.display()))?;

    ensure!(
        spec.k >= 11 && spec.k <= 31 && spec.k % 2 == 1,
        "strand-vote k must be an odd integer in 11..=31, got {}",
        spec.k
    );
    ensure!(
        spec.max_anchor_kmer_freq >= 1,
        "strand-vote max_anchor_kmer_freq must be >= 1"
    );

    let mut needed_set: HashSet<String> = HashSet::new();
    for fam in &spec.families {
        if fam.anchors.is_empty() || fam.queries.is_empty() {
            continue;
        }
        for anc in &fam.anchors {
            for s in &anc.segs {
                needed_set.insert(s.0.clone());
            }
        }
        for q in &fam.queries {
            for s in &q.segs {
                needed_set.insert(s.0.clone());
            }
        }
    }
    let mut needed_vec: Vec<String> = needed_set.into_iter().collect();
    needed_vec.sort();
    let needed_map: HashMap<String, usize> = needed_vec
        .into_iter()
        .enumerate()
        .map(|(i, name)| (name, i))
        .collect();

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()
        .context("failed to build strand-vote rayon pool")?;

    let (has_seq, kmers_by_uid) =
        stream_gfa_kmers(gfa_path, &needed_map, spec.k, spec.mask, &pool)?;

    let mut votes = std::collections::BTreeMap::new();
    let mut pos_hints = std::collections::BTreeMap::new();
    if has_seq && !needed_map.is_empty() {
        let win_u = spec.window_u.max(0.0) as f32;
        let fam_results: Vec<Vec<(String, [u64; 2], Option<[f64; 4]>)>> = pool.install(|| {
            spec.families
                .par_iter()
                .map(|fam| {
                    vote_family(
                        fam,
                        spec.k,
                        spec.max_anchor_kmer_freq,
                        win_u,
                        &needed_map,
                        &kmers_by_uid,
                    )
                })
                .collect()
        });
        for fres in fam_results {
            for (qid, counts, hint) in fres {
                if let Some(h_arr) = hint {
                    pos_hints.insert(qid.clone(), h_arr);
                }
                votes.insert(qid, counts);
            }
        }
    }

    let out = StrandVoteOutput { has_seq, votes, pos_hints };
    let out_file = File::create(output_json)
        .with_context(|| format!("failed to create strand-vote output {}", output_json.display()))?;
    serde_json::to_writer(BufWriter::new(out_file), &out)
        .with_context(|| format!("failed to write strand-vote JSON {}", output_json.display()))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use std::path::PathBuf;

    fn make_seq(seed: u64, len: usize) -> Vec<u8> {
        let bases = [b'A', b'C', b'G', b'T'];
        let mut s = seed;
        let mut out = Vec::with_capacity(len);
        for _ in 0..len {
            s = splitmix64(s);
            out.push(bases[(s & 3) as usize]);
        }
        out
    }

    fn revcomp(seq: &[u8]) -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                other => other,
            })
            .collect()
    }

    fn mutate_with_indels(seq: &[u8], seed: u64) -> Vec<u8> {
        let bases = [b'A', b'C', b'G', b'T'];
        let mut s = seed;
        let mut out = Vec::with_capacity(seq.len() + 64);
        for (i, &b) in seq.iter().enumerate() {
            if i > 0 && i % 400 == 0 {
                // 1 bp insertion to break any fixed-stride k-mer sampler
                s = splitmix64(s);
                out.push(bases[(s & 3) as usize]);
            }
            if i > 0 && i % 750 == 0 {
                // 1 bp deletion
                continue;
            }
            if i % 97 == 0 {
                // ~1% SNP divergence
                s = splitmix64(s);
                out.push(bases[(s & 3) as usize]);
            } else {
                out.push(b);
            }
        }
        out
    }

    fn test_work_dir(tag: &str) -> PathBuf {
        let d = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("target")
            .join("test_tmp")
            .join(format!("strand_vote_{}_{}", tag, std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).expect("create test_tmp");
        d
    }

    #[test]
    fn strand_vote_recovers_homolog_strand_across_snps_indels_and_antiparallel_hap() {
        let dir = test_work_dir("indels");
        let gfa_path = dir.join("test.gfa");
        let in_path = dir.join("in.json");
        let out_path = dir.join("out.json");

        // Build 60 kb anchor sequence + 20 kb tandem repeat block (20x copy)
        let mut anc_seq = make_seq(42, 60_000);
        let rep_unit = make_seq(999, 1_000);
        for _ in 0..20 {
            anc_seq.extend_from_slice(&rep_unit);
        }
        // Query 1: homologous to anc[10_000..30_000], SNP+indel mutated, stored on opposite strand
        let q1_raw = revcomp(&mutate_with_indels(&anc_seq[10_000..30_000], 101));
        // Query 2: homologous to anc[30_000..50_000], SNP+indel mutated, stored on forward strand
        let q2_raw = mutate_with_indels(&anc_seq[30_000..50_000], 202);
        // Query 3: pure tandem repeat (should yield ZERO votes because freq > 2 on anchor!)
        let mut q3_raw = Vec::new();
        for _ in 0..10 {
            q3_raw.extend_from_slice(&revcomp(&rep_unit));
        }

        {
            let mut f = File::create(&gfa_path).unwrap();
            writeln!(f, "S\tanc1\t{}\tLN:i:{}", std::str::from_utf8(&anc_seq).unwrap(), anc_seq.len()).unwrap();
            writeln!(f, "S\tq1\t{}\tLN:i:{}", std::str::from_utf8(&q1_raw).unwrap(), q1_raw.len()).unwrap();
            writeln!(f, "S\tq2\t{}\tLN:i:{}", std::str::from_utf8(&q2_raw).unwrap(), q2_raw.len()).unwrap();
            writeln!(f, "S\tq3_rep\t{}\tLN:i:{}", std::str::from_utf8(&q3_raw).unwrap(), q3_raw.len()).unwrap();
        }

        let input_val = serde_json::json!({
            "k": 21,
            "mask": 31,
            "max_anchor_kmer_freq": 2,
            "window_u": 0.15,
            "families": [{
                "anchors": [{
                    "hap": "Chr01g1",
                    "dir": 1,
                    "u0": 0.0,
                    "u1": 1.0,
                    "segs": [["anc1", 1, anc_seq.len(), "+"]]
                }],
                "queries": [
                    // q1 is revcomp(anc), placed as "+" on parallel hap -> WRONG strand -> must vote FLIP
                    {"id": "q1_wrong", "hap": "Chr01g2", "dir": 1, "u0": 0.12, "u1": 0.37, "segs": [["q1", 1, q1_raw.len(), "+"]]},
                    // q1 placed as "-" on parallel hap -> CORRECT strand -> must vote KEEP
                    {"id": "q1_right", "hap": "Chr01g2", "dir": 1, "u0": 0.12, "u1": 0.37, "segs": [["q1", 1, q1_raw.len(), "-"]]},
                    // q2 is forward(anc), placed as "+" on ANTI-PARALLEL hap (dir=-1) -> WRONG strand -> must vote FLIP
                    {"id": "q2_antipar_wrong", "hap": "Chr01g3", "dir": -1, "u0": 0.62, "u1": 0.37, "segs": [["q2", 1, q2_raw.len(), "+"]]},
                    // q2 placed as "-" on ANTI-PARALLEL hap (dir=-1) -> CORRECT strand -> must vote KEEP
                    {"id": "q2_antipar_right", "hap": "Chr01g3", "dir": -1, "u0": 0.62, "u1": 0.37, "segs": [["q2", 1, q2_raw.len(), "-"]]},
                    // q3_rep is 20x repeat on anchor -> filtered out -> 0 votes!
                    {"id": "q3_repeat", "hap": "Chr01g2", "dir": 1, "u0": 0.75, "u1": 0.95, "segs": [["q3_rep", 1, q3_raw.len(), "+"]]},
                    // q1 outside homologous window (u=0.90 vs anchor slice 0.12..0.37) -> 0 votes!
                    {"id": "q1_far", "hap": "Chr01g2", "dir": 1, "u0": 0.85, "u1": 0.95, "segs": [["q1", 1, q1_raw.len(), "+"]]}
                ]
            }]
        });
        std::fs::write(&in_path, serde_json::to_vec(&input_val).unwrap()).unwrap();

        run_strand_vote(&gfa_path, &in_path, &out_path, 2).unwrap();
        let res: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&out_path).unwrap()).unwrap();
        assert_eq!(res["has_seq"], true);
        let votes = res["votes"].as_object().unwrap();

        let v1w = &votes["q1_wrong"];
        assert!(v1w[1].as_u64().unwrap() >= 80 && v1w[0].as_u64().unwrap() == 0, "q1_wrong={v1w}");
        let v1r = &votes["q1_right"];
        assert!(v1r[0].as_u64().unwrap() >= 80 && v1r[1].as_u64().unwrap() == 0, "q1_right={v1r}");
        let v2w = &votes["q2_antipar_wrong"];
        assert!(v2w[1].as_u64().unwrap() >= 80 && v2w[0].as_u64().unwrap() == 0, "q2_antipar_wrong={v2w}");
        let v2r = &votes["q2_antipar_right"];
        assert!(v2r[0].as_u64().unwrap() >= 80 && v2r[1].as_u64().unwrap() == 0, "q2_antipar_right={v2r}");
        let v3 = &votes["q3_repeat"];
        assert_eq!((v3[0].as_u64().unwrap(), v3[1].as_u64().unwrap()), (0, 0), "q3_repeat={v3}");
        let vfar = &votes["q1_far"];
        assert_eq!((vfar[0].as_u64().unwrap(), vfar[1].as_u64().unwrap()), (0, 0), "q1_far={vfar}");

        // pos_hints must pinpoint q1_far's true homologous coordinate (~0.25) & FLIP orientation
        // even though local votes within window_u around u=0.90 are zero!
        let ph = res["pos_hints"].as_object().unwrap();
        let ph_far = ph["q1_far"].as_array().unwrap();
        let u_best = ph_far[0].as_f64().unwrap();
        let pk_keep = ph_far[1].as_f64().unwrap();
        let pk_flip = ph_far[2].as_f64().unwrap();
        let tot_fam = ph_far[3].as_f64().unwrap();
        assert!(
            (u_best - 0.25).abs() <= 0.05,
            "expected q1_far u_best near 0.25, got {u_best}"
        );
        assert!(pk_flip >= 80.0 && pk_keep == 0.0, "q1_far peak votes=({pk_keep}, {pk_flip})");
        // q1 spans 25% of the 80 kb synthetic anchor, so the +-0.04 (8% wide) peak window
        // captures ~8/25 = 32% of its hits with 100% FLIP consensus.
        assert!(pk_flip / tot_fam.max(1.0) >= 0.25, "expected >=25% of 0.25-span hits in +-0.04 window, got {pk_flip}/{tot_fam}");
        assert!(!ph.contains_key("q3_repeat"), "20x repeat must not emit a pos_hint");

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn strand_vote_fast_exits_on_noseq_gfa() {
        let dir = test_work_dir("noseq");
        let gfa_path = dir.join("noseq.gfa");
        let in_path = dir.join("in.json");
        let out_path = dir.join("out.json");
        {
            let mut f = File::create(&gfa_path).unwrap();
            for i in 0..15 {
                writeln!(f, "S\tu{i}\t*\tLN:i:50000").unwrap();
            }
        }
        let input_val = serde_json::json!({
            "families": [{
                "anchors": [{"hap": "H1", "dir": 1, "u0": 0.0, "u1": 1.0, "segs": [["u0", 1, 50000, "+"]]}],
                "queries": [{"id": "q0", "hap": "H2", "dir": 1, "u0": 0.0, "u1": 1.0, "segs": [["u1", 1, 50000, "+"]]}]
            }]
        });
        std::fs::write(&in_path, serde_json::to_vec(&input_val).unwrap()).unwrap();
        run_strand_vote(&gfa_path, &in_path, &out_path, 2).unwrap();
        let res: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&out_path).unwrap()).unwrap();
        assert_eq!(res["has_seq"], false);
        assert!(res["votes"].as_object().unwrap().is_empty());

        let _ = std::fs::remove_dir_all(&dir);
    }
}

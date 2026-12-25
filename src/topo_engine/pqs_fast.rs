//! Fast per-row-group Parquet metadata pruning and two-stage column reader for PQS shards.
//!
//! Avoids two major bottlenecks when scanning multi-thousand-shard `pairs.pqs` (`q0`/`q1`) directories:
//! 1. Multi-row-group `set_rechunk(true)` on local `Categorical` (`RLE_DICTIONARY`) columns forces Polars
//!    to unify separate per-RG dictionaries by decoding and re-interning billions of strings. Reading
//!    one row group at a time via `ParquetReader::set_metadata` yields a single contiguous chunk per RG
//!    with zero rechunking and zero `mmap`/`munmap` TLB shootdowns.
//! 2. Inspecting Parquet row-group `min..max` statistics on `chrom1`/`chrom2` prunes non-matching
//!    row groups before decompressing any data pages; surviving row groups then read only
//!    `(chrom1, chrom2)` in Stage 1 and skip `(pos1, pos2, mapq)` whenever no dictionary pair matches.

use anyhow::{Context, Result};
use hashbrown::HashMap;
use polars::prelude::{
    ArrowDataType, ArrowSchema, DataFrame, FileMetadata, ParallelStrategy, ParquetReader,
    SerReader, UInt64Chunked,
};
use std::fs::File;
use std::path::Path;
use std::sync::Arc;

#[inline]
fn is_utf8_arrow_dtype(dt: &ArrowDataType) -> bool {
    match dt {
        ArrowDataType::Utf8 | ArrowDataType::LargeUtf8 | ArrowDataType::Utf8View => true,
        ArrowDataType::Dictionary(_, inner, _) => matches!(
            inner.as_ref(),
            ArrowDataType::Utf8 | ArrowDataType::LargeUtf8 | ArrowDataType::Utf8View
        ),
        _ => false,
    }
}

#[inline]
pub fn is_numeric_ridx_arrow_dtype(dt: &ArrowDataType) -> bool {
    matches!(
        dt,
        ArrowDataType::UInt64
            | ArrowDataType::Int64
            | ArrowDataType::UInt32
            | ArrowDataType::Int32
    )
}

/// Opened Parquet shard footer metadata + Arrow schema (no data pages read).
pub struct ShardFooter {
    pub schema: Arc<ArrowSchema>,
    pub metadata: Arc<FileMetadata>,
    template: FileMetadata,
}

impl ShardFooter {
    /// Read only the Parquet footer metadata and Arrow schema of a shard (closing the FD immediately).
    pub fn open(shard: &Path) -> Result<Self> {
        let f = File::open(shard).with_context(|| format!("cannot open {}", shard.display()))?;
        let mut reader = ParquetReader::new(f);
        let schema = reader.schema()?.clone();
        let metadata = reader
            .get_metadata()
            .with_context(|| format!("cannot read parquet metadata {}", shard.display()))?
            .clone();
        let mut template = (*metadata).clone();
        template.row_groups.clear();
        Ok(Self {
            schema,
            metadata,
            template,
        })
    }

    #[inline]
    pub fn num_row_groups(&self) -> usize {
        self.metadata.row_groups.len()
    }

    #[inline]
    pub fn rg_num_rows(&self, rg_idx: usize) -> usize {
        self.metadata.row_groups[rg_idx].num_rows()
    }

    /// Find the leaf column index in a row group matching `col_name`.
    #[inline]
    pub fn find_rg_col_idx(&self, col_name: &str) -> Option<usize> {
        let rg = self.metadata.row_groups.first()?;
        rg.parquet_columns().iter().position(|c| {
            let p = &c.descriptor().path_in_schema;
            p.len() == 1 && p[0].as_str() == col_name
        })
    }

    /// Extract exact PARQUET-1222 unsigned UTF-8 `(min, max)` byte bounds from Parquet column-chunk
    /// statistics for a row group.
    ///
    /// Returns `None` if the column is not UTF-8/Dictionary<UTF-8>, if `min_value`/`max_value`
    /// statistics are missing/all-null, or if `min > max`, in which case callers conservatively
    /// keep the row group. Deprecated `stats.min`/`stats.max` are intentionally ignored.
    #[inline]
    pub fn rg_str_bounds(&self, rg_idx: usize, col_idx: usize) -> Option<(&[u8], &[u8])> {
        let rg = self.metadata.row_groups.get(rg_idx)?;
        let col = rg.parquet_columns().get(col_idx)?;
        let col_name = col.descriptor().path_in_schema.first()?;
        if !self
            .schema
            .get(col_name.as_str())
            .is_some_and(|f| is_utf8_arrow_dtype(&f.dtype))
        {
            return None;
        }
        let stats = col.metadata().statistics.as_ref()?;
        let (Some(a), Some(b)) = (&stats.min_value, &stats.max_value) else {
            return None;
        };
        let (lo, hi) = (a.as_slice(), b.as_slice());
        if lo > hi {
            return None;
        }
        Some((lo, hi))
    }

    /// Extract exact PARQUET-1222 non-negative integer `(min, max)` bounds as `u64` from Parquet
    /// column-chunk statistics for a row group.
    ///
    /// Supports `UInt64`, `UInt32`, `Int64`, `Int32`. Returns `None` if statistics are missing,
    /// signed bounds are negative, byte lengths do not match, or `min > max`.
    #[inline]
    pub fn rg_u64_bounds(&self, rg_idx: usize, col_idx: usize) -> Option<(u64, u64)> {
        let rg = self.metadata.row_groups.get(rg_idx)?;
        let col = rg.parquet_columns().get(col_idx)?;
        let col_name = col.descriptor().path_in_schema.first()?;
        let field = self.schema.get(col_name.as_str())?;
        let stats = col.metadata().statistics.as_ref()?;
        let (Some(a), Some(b)) = (&stats.min_value, &stats.max_value) else {
            return None;
        };
        let (lo, hi) = match &field.dtype {
            ArrowDataType::UInt64 => {
                let lo = u64::from_le_bytes(a.as_slice().try_into().ok()?);
                let hi = u64::from_le_bytes(b.as_slice().try_into().ok()?);
                (lo, hi)
            }
            ArrowDataType::UInt32 => {
                let lo = u64::from(u32::from_le_bytes(a.as_slice().try_into().ok()?));
                let hi = u64::from(u32::from_le_bytes(b.as_slice().try_into().ok()?));
                (lo, hi)
            }
            ArrowDataType::Int64 => {
                let lo = i64::from_le_bytes(a.as_slice().try_into().ok()?);
                let hi = i64::from_le_bytes(b.as_slice().try_into().ok()?);
                if lo < 0 || hi < 0 || lo > hi {
                    return None;
                }
                (lo as u64, hi as u64)
            }
            ArrowDataType::Int32 => {
                let lo = i32::from_le_bytes(a.as_slice().try_into().ok()?);
                let hi = i32::from_le_bytes(b.as_slice().try_into().ok()?);
                if lo < 0 || hi < 0 || lo > hi {
                    return None;
                }
                (lo as u64, hi as u64)
            }
            _ => return None,
        };
        if lo > hi {
            return None;
        }
        Some((lo, hi))
    }

    /// Check whether all non-empty row groups in this shard have valid non-negative integer
    /// `(min, max)` bounds for `col_idx` satisfying `prev_max <= next_min`.
    ///
    /// Returns `Some(bounds_per_rg)` (with `(0, 0)` for zero-row RGs) when streaming across RGs
    /// is provably free of non-adjacent read splits; returns `None` otherwise.
    pub fn rgs_non_decreasing_u64(&self, col_idx: usize) -> Option<Vec<(u64, u64)>> {
        let n = self.num_row_groups();
        let mut bounds = Vec::with_capacity(n);
        let mut prev_max: Option<u64> = None;
        for rg_idx in 0..n {
            if self.rg_num_rows(rg_idx) == 0 {
                bounds.push((0, 0));
                continue;
            }
            let (lo, hi) = self.rg_u64_bounds(rg_idx, col_idx)?;
            if let Some(pm) = prev_max {
                if pm > lo {
                    return None;
                }
            }
            prev_max = Some(hi);
            bounds.push((lo, hi));
        }
        Some(bounds)
    }

    /// Read a single row group `rg_idx` with column projection `cols` and zero cross-RG rechunking.
    pub fn read_single_rg(
        &self,
        shard: &Path,
        rg_idx: usize,
        cols: Vec<String>,
    ) -> Result<DataFrame> {
        let group = &self.metadata.row_groups[rg_idx];
        let mut one = self.template.clone();
        one.num_rows = group.num_rows();
        one.row_groups = vec![group.clone()];
        let f = File::open(shard).with_context(|| format!("cannot open {}", shard.display()))?;
        let mut reader = ParquetReader::new(f)
            .with_columns(Some(cols))
            .read_parallel(ParallelStrategy::None);
        reader.set_metadata(Arc::new(one));
        reader
            .finish()
            .with_context(|| format!("failed reading row group {} of {}", rg_idx, shard.display()))
    }
}

/// Return `true` iff sorted lexicographical byte-order slice `sorted_names` contains any element
/// `s` with `lo <= s.as_bytes() <= hi`.
#[inline]
pub fn range_has_any(sorted_names: &[String], lo: &[u8], hi: &[u8]) -> bool {
    if sorted_names.is_empty() || lo > hi {
        return false;
    }
    let idx = sorted_names.partition_point(|s| s.as_bytes() < lo);
    idx < sorted_names.len() && sorted_names[idx].as_bytes() <= hi
}

/// Check whether non-null values in a single row group's `UInt64Chunked` are monotonically
/// non-decreasing.
#[inline]
pub fn is_u64_col_non_decreasing(ca: &UInt64Chunked, sl: Option<&[u64]>) -> bool {
    if let Some(s) = sl {
        return s.windows(2).all(|w| w[0] <= w[1]);
    }
    let mut prev: Option<u64> = None;
    for v in ca.into_iter().flatten() {
        if let Some(p) = prev {
            if v < p {
                return false;
            }
        }
        prev = Some(v);
    }
    true
}

/// Valid packed `(start << 32) | len` spans always have `len >= 1`, so `0` is reserved as the
/// sentinel indicating that a `read_idx` appeared in multiple non-adjacent runs (`fb_multi`).
const MULTI_SPAN_SENTINEL: u64 = 0;

/// Cross-row-group grouper for numeric `read_idx` in `concat.pqs` shards.
///
/// - When `rg_bounds` is `Some` (`prev_rg.max <= next_rg.min` across all non-empty RGs) and a
///   surviving RG is locally non-decreasing, hits stream directly with zero `HashMap` allocation
///   while preserving cross-RG reads (even across pruned intervening zero-hit RGs).
/// - Otherwise (internally non-monotonic RG, missing stats, or overlapping RG ranges such as
///   multi-threaded `concat2pqs` shards whose reads are grouped into contiguous runs but not
///   globally monotonic), filtered hits are stored in a flat contiguous buffer (`fb_hits`) indexed
///   by packed `(start, len)` run spans (`HashMap<u64, u64>`), coalescing consecutive rows with
///   the same `read_idx` with zero per-row hashing and zero per-read heap `Vec` allocations.
pub struct ConcatU64Grouper<H: Copy> {
    rg_bounds: Option<Vec<(u64, u64)>>,
    cur_rid: u64,
    has_cur: bool,
    cur_hits: Vec<H>,
    fb_hits: Vec<H>,
    fb_spans: HashMap<u64, u64>,
    fb_runs: Vec<(u64, u32, u32)>,
    fb_multi: HashMap<u64, Vec<(u32, u32)>>,
    fb_run_rid: u64,
    fb_run_start: u32,
    fb_run_len: u32,
    fb_has_run: bool,
    scratch: Vec<H>,
}

impl<H: Copy> ConcatU64Grouper<H> {
    pub fn new(rg_bounds: Option<Vec<(u64, u64)>>) -> Self {
        Self {
            rg_bounds,
            cur_rid: 0,
            has_cur: false,
            cur_hits: Vec::with_capacity(32),
            fb_hits: Vec::new(),
            fb_spans: HashMap::new(),
            fb_runs: Vec::new(),
            fb_multi: HashMap::new(),
            fb_run_rid: 0,
            fb_run_start: 0,
            fb_run_len: 0,
            fb_has_run: false,
            scratch: Vec::with_capacity(32),
        }
    }

    /// Reset all per-shard state while retaining allocated buffer capacities across shards
    /// processed sequentially on the same worker thread (avoids per-shard mmap/munmap churn).
    pub fn reset(&mut self, rg_bounds: Option<Vec<(u64, u64)>>) {
        self.rg_bounds = rg_bounds;
        self.cur_rid = 0;
        self.has_cur = false;
        self.cur_hits.clear();
        self.fb_hits.clear();
        self.fb_spans.clear();
        self.fb_runs.clear();
        self.fb_multi.clear();
        self.fb_run_rid = 0;
        self.fb_run_start = 0;
        self.fb_run_len = 0;
        self.fb_has_run = false;
        self.scratch.clear();
    }

    #[inline]
    pub fn can_stream_rg(&self, rg_non_decreasing: bool) -> bool {
        self.rg_bounds.is_some() && rg_non_decreasing
    }

    #[inline]
    pub fn push_stream(&mut self, rv: u64, hit: H, mut flush: impl FnMut(u64, &mut Vec<H>)) {
        if self.has_cur && rv != self.cur_rid {
            flush(self.cur_rid, &mut self.cur_hits);
            self.cur_hits.clear();
        }
        self.cur_rid = rv;
        self.has_cur = true;
        self.cur_hits.push(hit);
    }

    #[inline]
    fn record_span(&mut self, rid: u64, start: u32, len: u32) {
        let packed = ((start as u64) << 32) | (len as u64);
        match self.fb_spans.entry(rid) {
            hashbrown::hash_map::Entry::Vacant(e) => {
                e.insert(packed);
                self.fb_runs.push((rid, start, len));
            }
            hashbrown::hash_map::Entry::Occupied(mut e) => {
                let prev = *e.get();
                if prev != MULTI_SPAN_SENTINEL {
                    let p_start = (prev >> 32) as u32;
                    let p_len = prev as u32;
                    self.fb_multi
                        .insert(rid, vec![(p_start, p_len), (start, len)]);
                    *e.get_mut() = MULTI_SPAN_SENTINEL;
                } else {
                    self.fb_multi
                        .get_mut(&rid)
                        .expect("multi-span entry missing")
                        .push((start, len));
                }
            }
        }
    }

    #[inline]
    fn commit_fb_run(&mut self) {
        if self.fb_has_run {
            let rid = self.fb_run_rid;
            let start = self.fb_run_start;
            let len = self.fb_run_len;
            self.fb_has_run = false;
            self.record_span(rid, start, len);
        }
    }

    #[inline]
    fn gather_hits(
        fb_hits: &[H],
        fb_multi: &mut HashMap<u64, Vec<(u32, u32)>>,
        rid: u64,
        packed: u64,
        dst: &mut Vec<H>,
    ) {
        dst.clear();
        if packed != MULTI_SPAN_SENTINEL {
            let start = (packed >> 32) as usize;
            let len = (packed as u32) as usize;
            dst.extend_from_slice(&fb_hits[start..start + len]);
        } else if let Some(ranges) = fb_multi.remove(&rid) {
            for (start, len) in ranges {
                let s = start as usize;
                let l = len as usize;
                dst.extend_from_slice(&fb_hits[s..s + l]);
            }
        }
    }

    pub fn prepare_non_streaming_rg(
        &mut self,
        rg_idx: usize,
        mut flush: impl FnMut(u64, &mut Vec<H>),
    ) {
        if let Some(ref bounds) = self.rg_bounds {
            let (rg_min, _) = bounds[rg_idx];
            if self.has_cur {
                if self.cur_rid < rg_min {
                    flush(self.cur_rid, &mut self.cur_hits);
                    self.cur_hits.clear();
                } else if !self.cur_hits.is_empty() {
                    let start = self.fb_hits.len() as u32;
                    let len = self.cur_hits.len() as u32;
                    self.fb_hits.extend_from_slice(&self.cur_hits);
                    self.cur_hits.clear();
                    let rid = self.cur_rid;
                    self.record_span(rid, start, len);
                }
                self.has_cur = false;
            }
        }
    }

    #[inline]
    pub fn push_non_streaming(&mut self, rv: u64, hit: H) {
        if self.fb_has_run && rv == self.fb_run_rid {
            self.fb_hits.push(hit);
            self.fb_run_len += 1;
            return;
        }
        self.commit_fb_run();
        self.fb_run_rid = rv;
        self.fb_run_start = self.fb_hits.len() as u32;
        self.fb_run_len = 1;
        self.fb_has_run = true;
        self.fb_hits.push(hit);
    }

    pub fn finish_non_streaming_rg(
        &mut self,
        rg_idx: usize,
        mut flush: impl FnMut(u64, &mut Vec<H>),
    ) {
        self.commit_fb_run();
        if let Some(ref bounds) = self.rg_bounds {
            let (_, rg_max) = bounds[rg_idx];
            if let Some(packed) = self.fb_spans.remove(&rg_max) {
                Self::gather_hits(
                    &self.fb_hits,
                    &mut self.fb_multi,
                    rg_max,
                    packed,
                    &mut self.cur_hits,
                );
                self.cur_rid = rg_max;
                self.has_cur = true;
            }
            for (rid, packed) in self.fb_spans.drain() {
                Self::gather_hits(
                    &self.fb_hits,
                    &mut self.fb_multi,
                    rid,
                    packed,
                    &mut self.scratch,
                );
                flush(rid, &mut self.scratch);
            }
            self.fb_hits.clear();
            self.fb_runs.clear();
            self.fb_multi.clear();
        }
    }

    /// Flush all buffered reads while retaining internal allocations for reuse on the next shard.
    /// When no `read_idx` appeared in multiple non-adjacent runs (`fb_multi.is_empty()`), iterates
    /// `fb_runs` sequentially in linear `fb_hits` order for L1/L2 prefetching and skips runs with
    /// fewer than `min_len` hits.
    pub fn finish_reuse_min(&mut self, min_len: usize, mut flush: impl FnMut(u64, &mut Vec<H>)) {
        self.commit_fb_run();
        if self.has_cur && self.cur_hits.len() >= min_len {
            flush(self.cur_rid, &mut self.cur_hits);
        }
        self.cur_hits.clear();
        self.has_cur = false;

        if self.fb_multi.is_empty() {
            for &(rid, start, len) in &self.fb_runs {
                let l = len as usize;
                if l < min_len {
                    continue;
                }
                let s = start as usize;
                self.scratch.clear();
                self.scratch.extend_from_slice(&self.fb_hits[s..s + l]);
                flush(rid, &mut self.scratch);
            }
            self.fb_spans.clear();
        } else {
            for (rid, packed) in self.fb_spans.drain() {
                if packed != MULTI_SPAN_SENTINEL && ((packed as u32) as usize) < min_len {
                    continue;
                }
                Self::gather_hits(
                    &self.fb_hits,
                    &mut self.fb_multi,
                    rid,
                    packed,
                    &mut self.scratch,
                );
                if self.scratch.len() >= min_len {
                    flush(rid, &mut self.scratch);
                }
            }
            self.fb_multi.clear();
        }
        self.fb_hits.clear();
        self.fb_runs.clear();
    }

    pub fn finish(mut self, flush: impl FnMut(u64, &mut Vec<H>)) {
        self.finish_reuse_min(1, flush);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use polars::prelude::*;

    fn test_tempdir() -> tempfile::TempDir {
        let base = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("target")
            .join("test_tmp");
        std::fs::create_dir_all(&base).expect("create target/test_tmp");
        tempfile::tempdir_in(&base).expect("create temp dir under target/test_tmp")
    }

    #[test]
    fn range_has_any_exact_boundaries() {
        let names: Vec<String> = vec!["utg001", "utg005", "utg010", "utg020"]
            .into_iter()
            .map(String::from)
            .collect();
        assert!(range_has_any(&names, b"utg000", b"utg001"));
        assert!(range_has_any(&names, b"utg005", b"utg005"));
        assert!(range_has_any(&names, b"utg002", b"utg009"));
        assert!(!range_has_any(&names, b"utg002", b"utg004"));
        assert!(!range_has_any(&names, b"utg021", b"utg099"));
        assert!(!range_has_any(&names, b"utg000", b"utg000"));
        assert!(!range_has_any(&names, b"utg010", b"utg005"));
        assert!(!range_has_any(&[], b"a", b"z"));
    }

    #[test]
    fn rg_u64_bounds_handles_types_signed_negatives_and_overlap() {
        let dir = test_tempdir();

        // 1. Non-decreasing UInt64/UInt32/Int64/Int32 across 3 row groups
        let p_ok = dir.path().join("ok.parquet");
        let mut df_ok = df!(
            "u64_col" => &[1u64, 2, 2, 5, 5, 9],
            "u32_col" => &[10u32, 20, 20, 30, 30, 40],
            "i64_col" => &[0i64, 1, 1, 2, 2, 3],
            "i32_col" => &[7i32, 8, 8, 9, 9, 10],
            "neg_i64" => &[-5i64, -1, 0, 1, 2, 3],
            "overlap_u64" => &[1u64, 10, 5, 12, 12, 20],
        )
        .unwrap();
        ParquetWriter::new(File::create(&p_ok).unwrap())
            .with_row_group_size(Some(2))
            .with_statistics(StatisticsOptions::full())
            .finish(&mut df_ok)
            .unwrap();

        let footer = ShardFooter::open(&p_ok).unwrap();
        assert_eq!(footer.num_row_groups(), 3);

        let u64_idx = footer.find_rg_col_idx("u64_col").unwrap();
        assert_eq!(footer.rg_u64_bounds(0, u64_idx), Some((1, 2)));
        assert_eq!(footer.rg_u64_bounds(1, u64_idx), Some((2, 5)));
        assert_eq!(footer.rg_u64_bounds(2, u64_idx), Some((5, 9)));
        assert_eq!(
            footer.rgs_non_decreasing_u64(u64_idx),
            Some(vec![(1, 2), (2, 5), (5, 9)])
        );

        let u32_idx = footer.find_rg_col_idx("u32_col").unwrap();
        assert_eq!(
            footer.rgs_non_decreasing_u64(u32_idx),
            Some(vec![(10, 20), (20, 30), (30, 40)])
        );

        let i64_idx = footer.find_rg_col_idx("i64_col").unwrap();
        assert_eq!(
            footer.rgs_non_decreasing_u64(i64_idx),
            Some(vec![(0, 1), (1, 2), (2, 3)])
        );

        let i32_idx = footer.find_rg_col_idx("i32_col").unwrap();
        assert_eq!(
            footer.rgs_non_decreasing_u64(i32_idx),
            Some(vec![(7, 8), (8, 9), (9, 10)])
        );

        let neg_idx = footer.find_rg_col_idx("neg_i64").unwrap();
        assert_eq!(footer.rg_u64_bounds(0, neg_idx), None);
        assert_eq!(footer.rgs_non_decreasing_u64(neg_idx), None);

        let ov_idx = footer.find_rg_col_idx("overlap_u64").unwrap();
        assert_eq!(footer.rg_u64_bounds(0, ov_idx), Some((1, 10)));
        assert_eq!(footer.rg_u64_bounds(1, ov_idx), Some((5, 12)));
        assert_eq!(footer.rgs_non_decreasing_u64(ov_idx), None);
    }

    #[test]
    fn concat_u64_grouper_streaming_mixed_non_mono_and_fallback() {
        // Case A: Globally non-overlapping RGs:
        // RG0 [1, 10] monotonic -> leaves 10 open
        // RG1 [10, 10] pruned (never fed)
        // RG2 [10, 20] internally non-monotonic (10, 15, 12, 20) -> merges 10, flushes <20, carries 20
        // RG3 [20, u64::MAX] monotonic -> merges 20, handles u64::MAX without sentinel collision
        let mut g = ConcatU64Grouper::<u32>::new(Some(vec![
            (1, 10),
            (10, 10),
            (10, 20),
            (20, u64::MAX),
        ]));
        let mut flushed: HashMap<u64, Vec<u32>> = HashMap::new();
        let mut record = |rid: u64, hits: &mut Vec<u32>| {
            assert!(
                !flushed.contains_key(&rid),
                "read_idx {rid} must never be flushed twice"
            );
            flushed.insert(rid, std::mem::take(hits));
        };

        // RG0 monotonic
        assert!(g.can_stream_rg(true));
        g.push_stream(1, 101, &mut record);
        g.push_stream(1, 102, &mut record);
        g.push_stream(10, 201, &mut record);

        // RG1 pruned

        // RG2 internally non-monotonic
        assert!(!g.can_stream_rg(false));
        g.prepare_non_streaming_rg(2, &mut record);
        g.push_non_streaming(10, 202);
        g.push_non_streaming(15, 301);
        g.push_non_streaming(12, 401);
        g.push_non_streaming(20, 501);
        g.finish_non_streaming_rg(2, &mut record);

        // RG3 monotonic including u64::MAX
        assert!(g.can_stream_rg(true));
        g.push_stream(20, 502, &mut record);
        g.push_stream(u64::MAX, 901, &mut record);
        g.push_stream(u64::MAX, 902, &mut record);
        g.finish(&mut record);

        assert_eq!(flushed.get(&1), Some(&vec![101, 102]));
        assert_eq!(flushed.get(&10), Some(&vec![201, 202]));
        assert_eq!(flushed.get(&12), Some(&vec![401]));
        assert_eq!(flushed.get(&15), Some(&vec![301]));
        assert_eq!(flushed.get(&20), Some(&vec![501, 502]));
        assert_eq!(flushed.get(&u64::MAX), Some(&vec![901, 902]));

        // Case B: Fallback (rg_bounds = None) merges across overlapping RGs
        let mut fb = ConcatU64Grouper::<u32>::new(None);
        let mut fb_out: HashMap<u64, Vec<u32>> = HashMap::new();
        let mut fb_rec = |rid: u64, hits: &mut Vec<u32>| {
            fb_out.insert(rid, std::mem::take(hits));
        };
        assert!(!fb.can_stream_rg(true));
        fb.prepare_non_streaming_rg(0, &mut fb_rec);
        fb.push_non_streaming(7, 1);
        fb.push_non_streaming(3, 2);
        fb.finish_non_streaming_rg(0, &mut fb_rec);
        fb.prepare_non_streaming_rg(1, &mut fb_rec);
        fb.push_non_streaming(7, 3);
        fb.finish_non_streaming_rg(1, &mut fb_rec);
        fb.finish(&mut fb_rec);
        assert_eq!(fb_out.get(&7), Some(&vec![1, 3]));
        assert_eq!(fb_out.get(&3), Some(&vec![2]));
    }
}

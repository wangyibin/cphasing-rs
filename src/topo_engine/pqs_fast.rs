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
use polars::prelude::{
    ArrowDataType, ArrowSchema, DataFrame, FileMetadata, ParallelStrategy, ParquetReader, SerReader,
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

#[cfg(test)]
mod tests {
    use super::*;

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
}

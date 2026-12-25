//! Native Rust PQS contact preparation for inversion refinement.
//!
//! Replaces the multi-process PyArrow/C `fast_input.py` + single-threaded
//! `_count_molecules` + per-group `np.searchsorted` pipeline with a single
//! zero-Python-ABI pass:
//! 1. Dynamic work-stealing single-RowGroup Parquet decoding (`ParallelStrategy::None`,
//!    no global Polars string cache).
//! 2. Exact RFC 7693 BLAKE2b(digest_size=8) molecule hashing with prefix template
//!    and consecutive-duplicate caching.
//! 3. In-memory 64-bucket parallel LSD radix counting (zero `molecules.bin` disk I/O
//!    and zero single-threaded fallback on Pore-C / non-uniform molecules).
//! 4. Exact source-shard-order per-group `.wbin` emission with pre-computed `weight`
//!    (eliminating 17K+ shard-group fragment files, `molecule_ids.npy`, and `np.searchsorted`).

use anyhow::{Context, Result, anyhow, bail};
use blake2b_simd::Params as Blake2bParams;
use blake2b_simd::many::{HashManyJob, hash_many};
use hashbrown::HashMap;
use polars::prelude::{
    ArrowDataType, CategoricalChunked, ChunkAgg, Column, DataType, ParallelStrategy,
    ParquetReader, SerReader,
};
use serde::Serialize;
use std::collections::{BTreeMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Cursor, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::thread;
use std::time::Instant;

const BUCKET_BITS: u32 = 6;
const NUM_BUCKETS: usize = 1 << BUCKET_BITS;
const WRITE_BUF_BYTES: usize = 256 * 1024;
const WHOLE_FILE_READ_LIMIT: u64 = 128 * 1024 * 1024;
const ROW_CHUNK_SIZE: usize = 256;
const HASH_BATCH_SIZE: usize = 32;
const BUCKET_STAGE_LEN: usize = 32;
const ID_COLUMNS: [&str; 3] = ["read_idx", "read_id", "readID"];
const COORD_COLUMNS: [&str; 4] = ["chrom1", "pos1", "chrom2", "pos2"];
const QUALITY_COLUMNS: [&str; 3] = ["mapq", "mapq1", "mapq2"];

// ============================================================================
// Exact RFC 7693 BLAKE2b with digest_size = 8 via blake2b_simd (4-way AVX2 SIMD)
// ============================================================================

#[inline]
fn blake2b_params_8() -> Blake2bParams {
    let mut params = Blake2bParams::new();
    params.hash_length(8);
    params
}

#[inline]
fn blake2b_64_prefixed_single(params: &Blake2bParams, prefix: &[u8], value: &[u8]) -> u64 {
    let mut state = params.to_state();
    state.update(prefix);
    state.update(value);
    let digest = state.finalize();
    u64::from_le_bytes(digest.as_bytes()[..8].try_into().unwrap())
}

/// Batched 4-way SIMD (AVX2 / SSE4.1 / NEON) BLAKE2b-64 hasher for `prefix || value`.
/// Pre-fills `prefix` once per shard in 16 stack-allocated 128-byte slots so the
/// common `prefix.len() + value.len() <= 128` path avoids heap allocation and runs
/// 4 independent BLAKE2b compressions per SIMD instruction stream.
struct SimdBatchHasher<'a> {
    params: Blake2bParams,
    prefix: &'a [u8],
    prefix_fits: bool,
    slots: [[u8; 128]; HASH_BATCH_SIZE],
    lens: [usize; HASH_BATCH_SIZE],
    out_indices: [usize; HASH_BATCH_SIZE],
    pending: usize,
}

impl<'a> SimdBatchHasher<'a> {
    fn new(prefix: &'a [u8]) -> Self {
        let mut slots = [[0u8; 128]; HASH_BATCH_SIZE];
        let prefix_fits = prefix.len() <= 128;
        if prefix_fits {
            for slot in &mut slots {
                slot[..prefix.len()].copy_from_slice(prefix);
            }
        }
        Self {
            params: blake2b_params_8(),
            prefix,
            prefix_fits,
            slots,
            lens: [0; HASH_BATCH_SIZE],
            out_indices: [0; HASH_BATCH_SIZE],
            pending: 0,
        }
    }

    #[inline(always)]
    fn push(&mut self, value: &[u8], out_idx: usize, hashes: &mut [u64; ROW_CHUNK_SIZE]) {
        let plen = self.prefix.len();
        let total = plen + value.len();
        if self.prefix_fits && total <= 128 {
            let k = self.pending;
            self.slots[k][plen..total].copy_from_slice(value);
            self.lens[k] = total;
            self.out_indices[k] = out_idx;
            self.pending = k + 1;
            if self.pending == HASH_BATCH_SIZE {
                self.flush(hashes);
            }
        } else {
            hashes[out_idx] = blake2b_64_prefixed_single(&self.params, self.prefix, value);
        }
    }

    #[inline(never)]
    fn flush(&mut self, hashes: &mut [u64; ROW_CHUNK_SIZE]) {
        let n = self.pending;
        if n == 0 {
            return;
        }
        let mut jobs: [HashManyJob<'_>; HASH_BATCH_SIZE] = std::array::from_fn(|i| {
            let len = if i < n { self.lens[i] } else { 0 };
            HashManyJob::new(&self.params, &self.slots[i][..len])
        });
        hash_many(&mut jobs[..n]);
        for i in 0..n {
            let h = jobs[i].to_hash();
            hashes[self.out_indices[i]] = u64::from_le_bytes(h.as_bytes()[..8].try_into().unwrap());
        }
        self.pending = 0;
    }
}

/// L1-cache-resident staging buffer to turn random 8-byte writes across 64 buckets
/// into sequential 256-byte bursts into `local_buckets[b]`.
struct BucketStager {
    buf: [[u64; BUCKET_STAGE_LEN]; NUM_BUCKETS],
    lens: [u8; NUM_BUCKETS],
}

impl BucketStager {
    fn new() -> Self {
        Self {
            buf: [[0u64; BUCKET_STAGE_LEN]; NUM_BUCKETS],
            lens: [0u8; NUM_BUCKETS],
        }
    }

    #[inline(always)]
    fn push(&mut self, hash: u64, local_buckets: &mut [Vec<u64>]) {
        let b = (hash >> (64 - BUCKET_BITS)) as usize;
        let l = self.lens[b] as usize;
        self.buf[b][l] = hash;
        let next = l + 1;
        if next == BUCKET_STAGE_LEN {
            local_buckets[b].extend_from_slice(&self.buf[b]);
            self.lens[b] = 0;
        } else {
            self.lens[b] = next as u8;
        }
    }

    fn flush(&mut self, local_buckets: &mut [Vec<u64>]) {
        for b in 0..NUM_BUCKETS {
            let l = self.lens[b] as usize;
            if l > 0 {
                local_buckets[b].extend_from_slice(&self.buf[b][..l]);
                self.lens[b] = 0;
            }
        }
    }
}

#[inline(always)]
fn validate_molecule_bytes(s: &[u8]) -> Result<()> {
    if s.is_empty()
        || (s.len() == 1 && (s[0] == b'.' || s[0] == b'*'))
        || (s.len() == 3 && s == b"nan")
    {
        bail!("Inversion refinement requires nonempty, stable molecule/read IDs.");
    }
    Ok(())
}

#[inline(always)]
fn bytes_eq_tail_first(a: &[u8], b: &[u8]) -> bool {
    let len = a.len();
    if len != b.len() {
        return false;
    }
    if len == 0 {
        return true;
    }
    // Hi-C Illumina read IDs share ~23-byte flowcell prefixes; checking the last byte
    // rejects >90% of mismatches in 1 cycle without invoking memcmp.
    if a[len - 1] != b[len - 1] {
        return false;
    }
    a == b
}

// ============================================================================
// Sweep-line PlacementIndex (exact match to fast_input.PlacementIndex)
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct Segment {
    low: i64,
    high: i64,
    start: i64,
    end: i64,
    offset: i64,
    length: i64,
    orientation: i32,
    sign: i32,
    group: i32,
    node: i32,
}

struct PlacementIndex {
    chrom_ranges: HashMap<String, (usize, usize)>,
    segments: Vec<Segment>,
}

impl PlacementIndex {
    fn from_tsv(path: &Path, num_groups: usize) -> Result<Self> {
        let file = File::open(path)
            .with_context(|| format!("failed to open placements file {}", path.display()))?;
        let reader = BufReader::new(file);
        let mut per_chrom: HashMap<String, Vec<(i64, i64, i64, i32, i32, i32, i64, i32)>> =
            HashMap::new();
        for (line_no, line) in reader.lines().enumerate() {
            let line = line?;
            if line.is_empty() {
                continue;
            }
            let fields: Vec<&str> = line.split('\t').collect();
            if fields.len() < 9 {
                bail!(
                    "malformed placements TSV line {}: expected 9 columns, got {}",
                    line_no + 1,
                    fields.len()
                );
            }
            let chrom = fields[0].to_string();
            let start: i64 = fields[1].parse()?;
            let end: i64 = fields[2].parse()?;
            let offset: i64 = fields[3].parse()?;
            let orientation: i32 = match fields[4] {
                "+" | "1" => 1,
                "-" | "-1" => -1,
                other => bail!("invalid orientation {other:?} on line {}", line_no + 1),
            };
            let group: i32 = fields[5].parse()?;
            if group < 0 || (group as usize) >= num_groups {
                bail!(
                    "placement group {group} out of range 0..{num_groups} on line {}",
                    line_no + 1
                );
            }
            let node: i32 = fields[6].parse()?;
            let length: i64 = fields[7].parse()?;
            let sign: i32 = fields[8].parse()?;
            per_chrom
                .entry(chrom)
                .or_default()
                .push((start, end, offset, orientation, group, node, length, sign));
        }

        let mut chrom_ranges = HashMap::with_capacity(per_chrom.len());
        let mut segments = Vec::new();
        for (chrom, rows) in per_chrom {
            let first = segments.len();
            let mut events: BTreeMap<i64, (Vec<usize>, Vec<usize>)> = BTreeMap::new();
            for (i, row) in rows.iter().enumerate() {
                if row.1 <= row.0 {
                    continue;
                }
                events.entry(row.0).or_default().0.push(i);
                events.entry(row.1).or_default().1.push(i);
            }
            let points: Vec<i64> = events.keys().copied().collect();
            let mut active: HashSet<usize> = HashSet::new();
            for pair in points.windows(2) {
                let (low, high) = (pair[0], pair[1]);
                if let Some((adds, removes)) = events.get(&low) {
                    for r in removes {
                        active.remove(r);
                    }
                    for a in adds {
                        active.insert(*a);
                    }
                }
                if active.is_empty() {
                    continue;
                }
                if active.len() > 1 {
                    segments.push(Segment {
                        low,
                        high,
                        start: 0,
                        end: 0,
                        offset: 0,
                        length: 0,
                        orientation: 1,
                        sign: 1,
                        group: -2,
                        node: -1,
                    });
                } else {
                    let row = rows[*active.iter().next().unwrap()];
                    segments.push(Segment {
                        low,
                        high,
                        start: row.0,
                        end: row.1,
                        offset: row.2,
                        length: row.6,
                        orientation: row.3,
                        sign: row.7,
                        group: row.4,
                        node: row.5,
                    });
                }
            }
            chrom_ranges.insert(chrom, (first, segments.len()));
        }

        Ok(Self {
            chrom_ranges,
            segments,
        })
    }

    #[inline(always)]
    fn coord_from_seg(s: &Segment, position: i64) -> f64 {
        let point = (position as f64) - 0.5;
        let local = (s.offset as f64)
            + if s.orientation > 0 {
                point - (s.start as f64)
            } else {
                (s.end as f64) - point
            };
        if s.sign > 0 {
            local
        } else {
            (s.length as f64) - local
        }
    }

    /// Locate the segment containing `position`, returning `(group, Some(&Segment))`
    /// without performing any floating-point coordinate math (deferred until cis match).
    #[inline(always)]
    fn locate_seg(&self, range: (usize, usize), position: i64) -> (i32, Option<&Segment>) {
        let (mut lo, end) = range;
        if lo == end {
            return (-1, None);
        }
        let segs = &self.segments;
        let s = if lo + 1 == end {
            let seg = &segs[lo];
            if position <= seg.low || position > seg.high {
                return (-1, None);
            }
            seg
        } else {
            let mut hi = end;
            while lo < hi {
                let mid = lo + (hi - lo) / 2;
                if segs[mid].high < position {
                    lo = mid + 1;
                } else {
                    hi = mid;
                }
            }
            if lo == end || position <= segs[lo].low {
                return (-1, None);
            }
            &segs[lo]
        };
        if s.group < 0 {
            (s.group, None)
        } else {
            (s.group, Some(s))
        }
    }
}

// ============================================================================
// Binary output structs (exact NumPy structured dtype layout)
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct CisContact {
    u: i32,
    v: i32,
    x: f64,
    y: f64,
    read_id: u64,
}

#[repr(C)]
#[derive(Clone, Copy, Debug)]
struct WeightedCisContact {
    u: i32,
    v: i32,
    x: f64,
    y: f64,
    read_id: u64,
    weight: f64,
}

const _: () = assert!(std::mem::size_of::<WeightedCisContact>() == 40);

// ============================================================================
// PQS metadata parsing (matches contacts._pqs_sources)
// ============================================================================

struct PqsMetadata {
    format: String,
    is_with_mapq: bool,
    read_idx_scope: String,
}

fn parse_pqs_metadata(pqs_dir: &Path) -> Result<PqsMetadata> {
    let meta_path = pqs_dir.join("_metadata");
    let text = std::fs::read_to_string(&meta_path)
        .with_context(|| format!("Cannot read pairs PQS metadata: {}", meta_path.display()))?;

    let extract_str = |key: &str| -> Option<String> {
        for q in ['\'', '"'] {
            let needle = format!("{q}{key}{q}");
            if let Some(pos) = text.find(&needle) {
                let after = text[pos + needle.len()..].trim_start();
                if let Some(after_colon) = after.strip_prefix(':') {
                    let val = after_colon.trim_start();
                    for vq in ['\'', '"'] {
                        if let Some(rest) = val.strip_prefix(vq) {
                            if let Some(end) = rest.find(vq) {
                                return Some(rest[..end].to_string());
                            }
                        }
                    }
                }
            }
        }
        None
    };

    let extract_bool = |key: &str| -> Option<bool> {
        for q in ['\'', '"'] {
            let needle = format!("{q}{key}{q}");
            if let Some(pos) = text.find(&needle) {
                let after = text[pos + needle.len()..].trim_start();
                if let Some(after_colon) = after.strip_prefix(':') {
                    let val = after_colon.trim_start();
                    if val.starts_with("True") || val.starts_with("true") {
                        return Some(true);
                    }
                    if val.starts_with("False") || val.starts_with("false") {
                        return Some(false);
                    }
                }
            }
        }
        None
    };

    let format = extract_str("format")
        .ok_or_else(|| anyhow!("Cannot read format from pairs PQS metadata: {}", meta_path.display()))?;
    if format != "pairs" {
        bail!("--inversion-contacts requires pairs PQS; convert concat/Pore-C to pairs first.");
    }
    let is_with_mapq = extract_bool("is_with_mapq").unwrap_or(false);
    let read_idx_scope = extract_str("read_idx_scope").unwrap_or_else(|| "global".to_string());
    if read_idx_scope != "global" && read_idx_scope != "shard" {
        bail!("Unsupported PQS read_idx_scope: {read_idx_scope:?}");
    }
    Ok(PqsMetadata {
        format,
        is_with_mapq,
        read_idx_scope,
    })
}

fn load_sources_tsv(path: &Path) -> Result<Vec<(String, PathBuf)>> {
    let file = File::open(path)
        .with_context(|| format!("failed to open sources file {}", path.display()))?;
    let mut sources = Vec::new();
    for (line_no, line) in BufReader::new(file).lines().enumerate() {
        let line = line?;
        if line.is_empty() {
            continue;
        }
        let Some((scope, shard)) = line.split_once('\t') else {
            bail!("malformed sources TSV line {}", line_no + 1);
        };
        sources.push((scope.to_string(), PathBuf::from(shard)));
    }
    if sources.is_empty() {
        bail!("No Parquet contact shards listed in {}", path.display());
    }
    Ok(sources)
}

fn collect_pqs_sources(pqs_dir: &Path, min_mapq: i64) -> Result<Vec<(String, PathBuf)>> {
    let meta = parse_pqs_metadata(pqs_dir)?;
    let _ = &meta.format;
    let quality = if meta.is_with_mapq && min_mapq > 0 {
        "q1"
    } else {
        "q0"
    };
    let quality_dir = pqs_dir.join(quality);
    let mut shards = Vec::new();
    for entry in std::fs::read_dir(&quality_dir)
        .with_context(|| format!("No Parquet contact shards in {}", quality_dir.display()))?
    {
        let p = entry?.path();
        if p.extension().and_then(|s| s.to_str()) == Some("parquet") {
            shards.push(p);
        }
    }
    shards.sort();
    if shards.is_empty() {
        bail!("No Parquet contact shards in {}", quality_dir.display());
    }
    let use_shard_scope = meta.read_idx_scope == "shard";
    Ok(shards
        .into_iter()
        .map(|p| {
            let scope = if use_shard_scope {
                p.file_name()
                    .map(|n| n.to_string_lossy().into_owned())
                    .unwrap_or_default()
            } else {
                String::new()
            };
            (scope, p)
        })
        .collect())
}

// ============================================================================
// Column value readers (zero-copy fast paths + full type compatibility)
// ============================================================================

enum PosColumn<'a> {
    Null,
    U32Slice(&'a [u32]),
    U32Any(&'a polars::prelude::UInt32Chunked),
    I64Slice(&'a [i64]),
    I64Any(&'a polars::prelude::Int64Chunked),
    U64Any(&'a polars::prelude::UInt64Chunked),
    I32Any(&'a polars::prelude::Int32Chunked),
    OwnedI64(Vec<Option<i64>>),
}

impl<'a> PosColumn<'a> {
    fn from_col(col: &'a Column) -> Result<Self> {
        let s = col.as_materialized_series();
        match s.dtype() {
            DataType::Null => Ok(Self::Null),
            DataType::UInt32 => {
                let ca = s.u32()?;
                if ca.null_count() == 0 && ca.chunks().len() == 1 {
                    Ok(Self::U32Slice(ca.cont_slice()?))
                } else {
                    Ok(Self::U32Any(ca))
                }
            }
            DataType::Int64 => {
                let ca = s.i64()?;
                if ca.null_count() == 0 && ca.chunks().len() == 1 {
                    Ok(Self::I64Slice(ca.cont_slice()?))
                } else {
                    Ok(Self::I64Any(ca))
                }
            }
            DataType::UInt64 => Ok(Self::U64Any(s.u64()?)),
            DataType::Int32 => Ok(Self::I32Any(s.i32()?)),
            DataType::Int8 | DataType::Int16 | DataType::UInt8 | DataType::UInt16 => {
                let cast = s.strict_cast(&DataType::Int64)?;
                Ok(Self::OwnedI64(cast.i64()?.into_iter().collect()))
            }
            other => bail!("unsupported coordinate column dtype: {other}"),
        }
    }

    #[inline(always)]
    fn get_i64(&self, row: usize) -> Result<i64> {
        let opt = match self {
            Self::Null => None,
            Self::U32Slice(sl) => Some(i64::from(sl[row])),
            Self::U32Any(ca) => ca.get(row).map(i64::from),
            Self::I64Slice(sl) => Some(sl[row]),
            Self::I64Any(ca) => ca.get(row),
            Self::U64Any(ca) => match ca.get(row) {
                Some(v) => Some(
                    i64::try_from(v)
                        .map_err(|_| anyhow!("coordinate value {v} overflows Int64"))?,
                ),
                None => None,
            },
            Self::I32Any(ca) => ca.get(row).map(i64::from),
            Self::OwnedI64(v) => v[row],
        };
        opt.ok_or_else(|| anyhow!("Inversion contacts contain missing endpoint coordinates."))
    }
}

enum QualityColumn<'a> {
    U8Slice(&'a [u8]),
    I64Owned(Vec<i64>),
}

impl<'a> QualityColumn<'a> {
    fn from_col(col: &'a Column) -> Result<Self> {
        let s = col.as_materialized_series();
        if s.null_count() != 0 {
            bail!("Inversion contacts contain missing mapping qualities.");
        }
        if s.dtype() == &DataType::UInt8 {
            let ca = s.u8()?;
            if ca.chunks().len() == 1 {
                return Ok(Self::U8Slice(ca.cont_slice()?));
            }
        }
        let cast = s.strict_cast(&DataType::Int64)?;
        let ca = cast.i64()?;
        Ok(Self::I64Owned(ca.into_no_null_iter().collect()))
    }

    #[inline(always)]
    fn passes(&self, row: usize, min_mapq: i64) -> bool {
        match self {
            Self::U8Slice(sl) => i64::from(sl[row]) >= min_mapq,
            Self::I64Owned(v) => v[row] >= min_mapq,
        }
    }
}

enum ChromLookup<'a> {
    Null,
    CatSlice {
        codes: &'a [u32],
        ranges: Vec<(usize, usize)>,
    },
    CatNullable {
        ca: &'a polars::prelude::UInt32Chunked,
        ranges: Vec<(usize, usize)>,
    },
    Str {
        ca: &'a polars::prelude::StringChunked,
    },
}

impl<'a> ChromLookup<'a> {
    fn from_col(col: &'a Column, index: &PlacementIndex) -> Result<Self> {
        let s = col.as_materialized_series();
        if s.dtype() == &DataType::Null {
            Ok(Self::Null)
        } else if let Some(cat) = s.try_categorical() {
            let ranges = build_cat_ranges(cat, index);
            let phys = cat.physical();
            if phys.null_count() == 0 && phys.chunks().len() == 1 {
                Ok(Self::CatSlice {
                    codes: phys.cont_slice()?,
                    ranges,
                })
            } else {
                Ok(Self::CatNullable { ca: phys, ranges })
            }
        } else if s.dtype() == &DataType::String {
            Ok(Self::Str { ca: s.str()? })
        } else {
            bail!("unsupported chromosome column dtype: {}", s.dtype());
        }
    }

    #[inline(always)]
    fn range_at(&self, row: usize, index: &PlacementIndex) -> (usize, usize) {
        match self {
            Self::Null => (0, 0),
            Self::CatSlice { codes, ranges } => {
                let c = codes[row] as usize;
                ranges.get(c).copied().unwrap_or((0, 0))
            }
            Self::CatNullable { ca, ranges } => ca
                .get(row)
                .and_then(|c| ranges.get(c as usize).copied())
                .unwrap_or((0, 0)),
            Self::Str { ca } => ca
                .get(row)
                .and_then(|name| index.chrom_ranges.get(name).copied())
                .unwrap_or((0, 0)),
        }
    }
}

fn build_cat_ranges(cat: &CategoricalChunked, index: &PlacementIndex) -> Vec<(usize, usize)> {
    let rev = cat.get_rev_map();
    let max_id = cat.physical().max().unwrap_or(0) as usize;
    let mut ranges = vec![(0usize, 0usize); max_id + 1];
    for code in 0..=max_id {
        if let Some(name) = rev.get_optional(code as u32) {
            if let Some(&r) = index.chrom_ranges.get(name) {
                ranges[code] = r;
            }
        }
    }
    ranges
}

enum RidColumn<'a> {
    Null,
    Str(&'a polars::prelude::StringChunked),
    Cat(&'a CategoricalChunked),
    U64NoNull(&'a [u64]),
    U64(&'a polars::prelude::UInt64Chunked),
    I64NoNull(&'a [i64]),
    I64(&'a polars::prelude::Int64Chunked),
    U32NoNull(&'a [u32]),
    U32(&'a polars::prelude::UInt32Chunked),
    I32(&'a polars::prelude::Int32Chunked),
    OwnedI64(Vec<Option<i64>>),
}

impl<'a> RidColumn<'a> {
    fn from_col(col: &'a Column) -> Result<Self> {
        let s = col.as_materialized_series();
        if s.dtype() == &DataType::Null {
            return Ok(Self::Null);
        }
        if let Some(cat) = s.try_categorical() {
            return Ok(Self::Cat(cat));
        }
        match s.dtype() {
            DataType::String => Ok(Self::Str(s.str()?)),
            DataType::UInt64 => {
                let ca = s.u64()?;
                if ca.null_count() == 0 && ca.chunks().len() == 1 {
                    Ok(Self::U64NoNull(ca.cont_slice()?))
                } else {
                    Ok(Self::U64(ca))
                }
            }
            DataType::Int64 => {
                let ca = s.i64()?;
                if ca.null_count() == 0 && ca.chunks().len() == 1 {
                    Ok(Self::I64NoNull(ca.cont_slice()?))
                } else {
                    Ok(Self::I64(ca))
                }
            }
            DataType::UInt32 => {
                let ca = s.u32()?;
                if ca.null_count() == 0 && ca.chunks().len() == 1 {
                    Ok(Self::U32NoNull(ca.cont_slice()?))
                } else {
                    Ok(Self::U32(ca))
                }
            }
            DataType::Int32 => Ok(Self::I32(s.i32()?)),
            DataType::Int8 | DataType::Int16 | DataType::UInt8 | DataType::UInt16 => {
                let cast = s.strict_cast(&DataType::Int64)?;
                Ok(Self::OwnedI64(cast.i64()?.into_iter().collect()))
            }
            other => bail!("unsupported molecule ID dtype: {other}"),
        }
    }
}

// ============================================================================
// 2-Level Cache-Resident MSD Radix Sort + Sparse Multiplicity Counting
// ============================================================================

struct BucketCounts {
    /// Sorted molecule IDs with multiplicity > 1 (empty when all molecules are unique!).
    multi_ids: Vec<u64>,
    multi_counts: Vec<u64>,
    molecules: u64,
    min_mult: u64,
    max_mult: u64,
    pool_counts: [u64; 4],
}

#[inline(always)]
fn scan_sorted_runs(
    sorted: &[u64],
    multi_ids: &mut Vec<u64>,
    multi_counts: &mut Vec<u64>,
    molecules: &mut u64,
    min_mult: &mut u64,
    max_mult: &mut u64,
    pool_counts: &mut [u64; 4],
) {
    let n = sorted.len();
    let mut i = 0usize;
    while i < n {
        let val = sorted[i];
        let mut j = i + 1;
        while j < n && sorted[j] == val {
            j += 1;
        }
        let c = (j - i) as u64;
        *molecules += 1;
        if c < *min_mult {
            *min_mult = c;
        }
        if c > *max_mult {
            *max_mult = c;
        }
        pool_counts[(val & 3) as usize] += 1;
        if c > 1 {
            multi_ids.push(val);
            multi_counts.push(c);
        }
        i = j;
    }
}

/// Cache-friendly 1-pass DRAM MSD scatter (11 bits -> 2048 L2-resident sub-buckets)
/// directly from per-worker `parts` (zero intermediate merge copy, zero zero-fill),
/// followed by L2-resident 10-bit MSD + `sort_unstable` in L1 cache.
/// Stores `(id, count)` ONLY for molecules with `count > 1` (0 bytes for Hi-C!).
fn count_bucket_from_parts(parts: Vec<Vec<u64>>, scratch: &mut Vec<u64>) -> BucketCounts {
    let n: usize = parts.iter().map(Vec::len).sum();
    if n == 0 {
        return BucketCounts {
            multi_ids: Vec::new(),
            multi_counts: Vec::new(),
            molecules: 0,
            min_mult: u64::MAX,
            max_mult: 0,
            pool_counts: [0; 4],
        };
    }

    let mut multi_ids = Vec::new();
    let mut multi_counts = Vec::new();
    let mut molecules = 0u64;
    let mut min_mult = u64::MAX;
    let mut max_mult = 0u64;
    let mut pool_counts = [0u64; 4];

    if n <= 4096 {
        let mut merged = Vec::with_capacity(n);
        for p in parts {
            merged.extend_from_slice(&p);
        }
        merged.sort_unstable();
        scan_sorted_runs(
            &merged,
            &mut multi_ids,
            &mut multi_counts,
            &mut molecules,
            &mut min_mult,
            &mut max_mult,
            &mut pool_counts,
        );
        return BucketCounts {
            multi_ids,
            multi_counts,
            molecules,
            min_mult,
            max_mult,
            pool_counts,
        };
    }

    // Level 1: 10-bit MSD scatter on bits 48..58 (1024 sub-buckets -> stays within
    // Zen 3's 2048-entry L2 DTLB and ~296 KB/sub-bucket inside 512 KB L2 cache).
    const L1_BITS: u32 = 10;
    const L1_BINS: usize = 1 << L1_BITS;
    const L1_SHIFT: u32 = 64 - BUCKET_BITS - L1_BITS; // 48
    const L1_MASK: usize = L1_BINS - 1;

    let mut counts = vec![0usize; L1_BINS];
    for p in &parts {
        for &v in p {
            counts[((v >> L1_SHIFT) as usize) & L1_MASK] += 1;
        }
    }
    let mut starts = vec![0usize; L1_BINS + 1];
    let mut sum = 0usize;
    for k in 0..L1_BINS {
        starts[k] = sum;
        sum += counts[k];
    }
    starts[L1_BINS] = sum;
    debug_assert_eq!(sum, n);

    // Single uninitialized allocation; every index 0..n is written exactly once below.
    let mut buf: Vec<u64> = Vec::with_capacity(n);
    let mut cursor = starts[..L1_BINS].to_vec();
    {
        let spare = buf.spare_capacity_mut();
        for p in &parts {
            for &v in p {
                let k = ((v >> L1_SHIFT) as usize) & L1_MASK;
                let dst = cursor[k];
                // SAFETY: `dst` ranges strictly over `starts[k]..starts[k+1] <= n`.
                unsafe {
                    spare.get_unchecked_mut(dst).write(v);
                }
                cursor[k] = dst + 1;
            }
        }
    }
    debug_assert!(cursor.iter().enumerate().all(|(k, &c)| c == starts[k + 1]));
    // SAFETY: All `n` elements in `0..n` were initialized above.
    unsafe {
        buf.set_len(n);
    }
    // Free per-worker input chunks immediately to keep peak RSS low.
    drop(parts);

    // Level 2: L2-resident 10-bit MSD (bits 37..47, 1024 leaves -> ~18 items/leaf) + L1 sort.
    const L2_BITS: u32 = 10;
    const L2_BINS: usize = 1 << L2_BITS;
    const L2_SHIFT: u32 = L1_SHIFT - L2_BITS; // 37
    const L2_MASK: usize = L2_BINS - 1;
    let mut l2_counts = [0usize; L2_BINS];
    let mut l2_starts = [0usize; L2_BINS + 1];
    let mut l2_cursor = [0usize; L2_BINS];

    for k in 0..L1_BINS {
        let s0 = starts[k];
        let s1 = starts[k + 1];
        let sub_len = s1 - s0;
        if sub_len == 0 {
            continue;
        }
        let sub = &mut buf[s0..s1];
        if sub_len <= 256 {
            if sub_len > 1 {
                sub.sort_unstable();
            }
            scan_sorted_runs(
                sub,
                &mut multi_ids,
                &mut multi_counts,
                &mut molecules,
                &mut min_mult,
                &mut max_mult,
                &mut pool_counts,
            );
            continue;
        }

        l2_counts.fill(0);
        for &v in sub.iter() {
            l2_counts[((v >> L2_SHIFT) as usize) & L2_MASK] += 1;
        }
        let mut l2_sum = 0usize;
        for b in 0..L2_BINS {
            l2_starts[b] = l2_sum;
            l2_cursor[b] = l2_sum;
            l2_sum += l2_counts[b];
        }
        l2_starts[L2_BINS] = l2_sum;

        if scratch.len() < sub_len {
            scratch.resize(sub_len, 0);
        }
        let dst_slice = &mut scratch[..sub_len];
        for &v in sub.iter() {
            let b = ((v >> L2_SHIFT) as usize) & L2_MASK;
            let pos = l2_cursor[b];
            // SAFETY: `pos < sub_len` by exact prefix sum construction.
            unsafe {
                *dst_slice.get_unchecked_mut(pos) = v;
            }
            l2_cursor[b] = pos + 1;
        }

        for b in 0..L2_BINS {
            let a = l2_starts[b];
            let z = l2_starts[b + 1];
            if z > a {
                let leaf = &mut dst_slice[a..z];
                if z - a > 1 {
                    leaf.sort_unstable();
                }
                scan_sorted_runs(
                    leaf,
                    &mut multi_ids,
                    &mut multi_counts,
                    &mut molecules,
                    &mut min_mult,
                    &mut max_mult,
                    &mut pool_counts,
                );
            }
        }
    }

    BucketCounts {
        multi_ids,
        multi_counts,
        molecules,
        min_mult,
        max_mult,
        pool_counts,
    }
}

#[inline(always)]
fn lookup_molecule_count(buckets: &[BucketCounts], read_id: u64) -> u64 {
    let b = (read_id >> (64 - BUCKET_BITS)) as usize;
    let bucket = &buckets[b];
    match bucket.multi_ids.binary_search(&read_id) {
        Ok(idx) => bucket.multi_counts[idx],
        Err(_) => 1,
    }
}

// ============================================================================
// Per-shard stats & JSON summary output
// ============================================================================

#[derive(Default, Clone, Copy)]
struct ShardStats {
    input_pairs: u64,
    low_mapq_pairs: u64,
    ambiguous_pairs: u64,
    unplaced_or_outside_pairs: u64,
    trans_pairs: u64,
    cis_pairs: u64,
}

impl ShardStats {
    fn add_assign(&mut self, other: &Self) {
        self.input_pairs += other.input_pairs;
        self.low_mapq_pairs += other.low_mapq_pairs;
        self.ambiguous_pairs += other.ambiguous_pairs;
        self.unplaced_or_outside_pairs += other.unplaced_or_outside_pairs;
        self.trans_pairs += other.trans_pairs;
        self.cis_pairs += other.cis_pairs;
    }
}

#[derive(Serialize)]
struct PoolMoleculesJson {
    training: u64,
    validation: u64,
    confirmation: u64,
}

#[derive(Serialize)]
struct PreparationJson {
    backend: &'static str,
    workers: usize,
    sources: usize,
    scan_seconds: f64,
    count_seconds: f64,
    write_seconds: f64,
    cache_files: usize,
    uniform_index_elided: bool,
    molecule_buckets: usize,
}

#[derive(Serialize)]
struct OutputSummaryJson {
    input_pairs: u64,
    low_mapq_pairs: u64,
    ambiguous_pairs: u64,
    unplaced_or_outside_pairs: u64,
    trans_pairs: u64,
    cis_pairs: u64,
    molecules: u64,
    pool_molecules: PoolMoleculesJson,
    preparation: PreparationJson,
    group_files: Vec<Option<String>>,
}

// ============================================================================
// Main entry point
// ============================================================================

pub fn run_inversion_prepare(
    pqs_dir: &Path,
    placements_tsv: &Path,
    sources_tsv: Option<&Path>,
    num_groups: usize,
    output_dir: &Path,
    min_mapq: i64,
    seed: &str,
    threads: usize,
) -> Result<()> {
    if threads == 0 {
        bail!("Contact preparation requires --threads >= 1.");
    }
    let started = Instant::now();
    std::fs::create_dir_all(output_dir)?;

    let index = PlacementIndex::from_tsv(placements_tsv, num_groups)?;
    let sources = match sources_tsv {
        Some(path) => load_sources_tsv(path)?,
        None => collect_pqs_sources(pqs_dir, min_mapq)?,
    };
    let num_sources = sources.len();
    let worker_count = threads.min(num_sources).max(1);

    log::info!(
        "Inversion prepare (Rust PQS): {} shards, {} groups, {} workers",
        num_sources,
        num_groups,
        worker_count
    );

    // Phase 1: parallel single-RG Parquet scan, BLAKE2b hashing, endpoint mapping
    let scan_start = Instant::now();
    let next_source = AtomicUsize::new(0);
    let aborted = AtomicBool::new(false);
    let first_error: Mutex<Option<anyhow::Error>> = Mutex::new(None);
    let shard_cis_slots: Vec<Mutex<Vec<(u32, Vec<CisContact>)>>> =
        (0..num_sources).map(|_| Mutex::new(Vec::new())).collect();

    let worker_outputs: Vec<(ShardStats, Vec<Vec<u64>>)> = thread::scope(|scope| {
        let handles: Vec<_> = (0..worker_count)
            .map(|_| {
                scope.spawn(|| {
                    let mut stats = ShardStats::default();
                    let mut local_buckets: Vec<Vec<u64>> =
                        (0..NUM_BUCKETS).map(|_| Vec::new()).collect();
                    let mut stager = BucketStager::new();
                    let mut group_vecs: Vec<Vec<CisContact>> =
                        (0..num_groups).map(|_| Vec::new()).collect();
                    let mut touched_groups: Vec<usize> = Vec::new();
                    let mut ibuf = itoa::Buffer::new();
                    let mut file_buf: Vec<u8> = Vec::new();

                    loop {
                        if aborted.load(Ordering::Relaxed) {
                            break;
                        }
                        let source_idx = next_source.fetch_add(1, Ordering::Relaxed);
                        if source_idx >= num_sources {
                            break;
                        }
                        let (ref scope_str, ref path) = sources[source_idx];
                        let prefix_str = format!("{seed}\0{scope_str}\0");
                        let prefix = prefix_str.as_bytes();

                        let step = (|| -> Result<()> {
                            let mut file = File::open(path)?;
                            let file_len = file.metadata().map(|m| m.len()).unwrap_or(0);
                            let use_mem_buf = file_len > 0 && file_len <= WHOLE_FILE_READ_LIMIT;
                            let (schema, metadata, kept_file) = if use_mem_buf {
                                // `inversion-prepare` reads read_idx + chrom + pos (>95% of each
                                // shard). One sequential read into a reusable worker buffer
                                // preserves Linux readahead on cold HDDs and eliminates repeated
                                // `File::open`, `pread`, and `mmap`/`munmap` syscalls per RG.
                                crate::pqs::fadvise_sequential(&file);
                                file_buf.clear();
                                file_buf.reserve(file_len as usize);
                                file.read_to_end(&mut file_buf)?;
                                drop(file);
                                let mut probe = ParquetReader::new(Cursor::new(file_buf.as_slice()))
                                    .read_parallel(ParallelStrategy::None);
                                let schema = probe.schema()?.clone();
                                let metadata = probe.get_metadata()?.clone();
                                (schema, metadata, None)
                            } else {
                                let mut probe = ParquetReader::new(file.try_clone()?)
                                    .read_parallel(ParallelStrategy::None);
                                let schema = probe.schema()?.clone();
                                let metadata = probe.get_metadata()?.clone();
                                (schema, metadata, Some(file))
                            };
                            let rid_name = ID_COLUMNS
                                .iter()
                                .copied()
                                .find(|&c| schema.contains(c))
                                .ok_or_else(|| {
                                    anyhow!(
                                        "{}: inversion refinement needs read_id/read_idx and both contact coordinates.",
                                        path.display()
                                    )
                                })?;
                            for &c in &COORD_COLUMNS {
                                if !schema.contains(c) {
                                    bail!(
                                        "{}: inversion refinement needs read_id/read_idx and both contact coordinates.",
                                        path.display()
                                    );
                                }
                            }
                            let num_rgs = metadata.row_groups.len();
                            if num_rgs == 0 {
                                return Ok(());
                            }
                            let mut selected = vec![
                                rid_name.to_string(),
                                "chrom1".to_string(),
                                "pos1".to_string(),
                                "chrom2".to_string(),
                                "pos2".to_string(),
                            ];
                            let mut quality_names: Vec<&str> = Vec::new();
                            for &q in &QUALITY_COLUMNS {
                                if !schema.contains(q) {
                                    continue;
                                }
                                // When min_mapq <= 0 and the quality column is unsigned with
                                // proven null_count == 0 in every row group's Parquet stats,
                                // every value is guaranteed non-null and >= 0 >= min_mapq.
                                let can_skip = min_mapq <= 0
                                    && schema.get(q).is_some_and(|f| {
                                        matches!(
                                            f.dtype,
                                            ArrowDataType::UInt8
                                                | ArrowDataType::UInt16
                                                | ArrowDataType::UInt32
                                                | ArrowDataType::UInt64
                                        )
                                    })
                                    && metadata.row_groups.iter().all(|rg| {
                                        rg.parquet_columns()
                                            .iter()
                                            .find(|c| {
                                                let p = &c.descriptor().path_in_schema;
                                                p.len() == 1 && p[0].as_str() == q
                                            })
                                            .and_then(|c| c.metadata().statistics.as_ref())
                                            .and_then(|st| st.null_count)
                                            == Some(0)
                                    });
                                if !can_skip {
                                    selected.push(q.to_string());
                                    quality_names.push(q);
                                }
                            }
                            let mut template = (*metadata).clone();
                            template.row_groups.clear();
                            let mut hasher = SimdBatchHasher::new(prefix);

                            let mut process_rg = |mut df: polars::prelude::DataFrame| -> Result<()> {
                                let nrows = df.height();
                                if nrows == 0 {
                                    return Ok(());
                                }
                                df.as_single_chunk();
                                stats.input_pairs += nrows as u64;

                                let q_cols: Vec<QualityColumn<'_>> = quality_names
                                    .iter()
                                    .map(|&name| QualityColumn::from_col(df.column(name)?))
                                    .collect::<Result<_>>()?;
                                let rid_col = RidColumn::from_col(df.column(rid_name)?)?;
                                let c1_col = ChromLookup::from_col(df.column("chrom1")?, &index)?;
                                let c2_col = ChromLookup::from_col(df.column("chrom2")?, &index)?;
                                let p1_col = PosColumn::from_col(df.column("pos1")?)?;
                                let p2_col = PosColumn::from_col(df.column("pos2")?)?;

                                let min_mq_i64 = min_mapq;
                                let q0_only = if q_cols.len() == 1 {
                                    Some(&q_cols[0])
                                } else {
                                    None
                                };
                                let no_q_filter = q_cols.is_empty();

                                let mut pass_rows = [0usize; ROW_CHUNK_SIZE];
                                let mut hashes = [0u64; ROW_CHUNK_SIZE];
                                let mut dup_of = [u16::MAX; ROW_CHUNK_SIZE];

                                let mut row_start = 0usize;
                                while row_start < nrows {
                                    let row_end = (row_start + ROW_CHUNK_SIZE).min(nrows);
                                    let n_pass = if no_q_filter {
                                        let len = row_end - row_start;
                                        for i in 0..len {
                                            pass_rows[i] = row_start + i;
                                        }
                                        len
                                    } else {
                                        let mut np = 0usize;
                                        for row in row_start..row_end {
                                            let pass = if let Some(qc) = q0_only {
                                                qc.passes(row, min_mq_i64)
                                            } else {
                                                q_cols.iter().all(|qc| qc.passes(row, min_mq_i64))
                                            };
                                            if pass {
                                                pass_rows[np] = row;
                                                np += 1;
                                            } else {
                                                stats.low_mapq_pairs += 1;
                                            }
                                        }
                                        np
                                    };
                                    row_start = row_end;
                                    if n_pass == 0 {
                                        continue;
                                    }

                                    // Phase 1b: 4-way SIMD BLAKE2b-64 hashing across passing rows
                                    match &rid_col {
                                        RidColumn::Null => {
                                            bail!("Inversion refinement requires nonempty, stable molecule/read IDs.");
                                        }
                                        RidColumn::Str(ca) => {
                                            let mut prev_bytes: Option<&[u8]> = None;
                                            let mut prev_idx: u16 = u16::MAX;
                                            if ca.null_count() == 0 && ca.chunks().len() == 1 {
                                                let arr = ca.downcast_iter().next().unwrap();
                                                for i in 0..n_pass {
                                                    let row = pass_rows[i];
                                                    // SAFETY: `row < nrows == arr.len()` and `null_count == 0`.
                                                    let sb = unsafe { arr.value_unchecked(row) }.as_bytes();
                                                    if let Some(prev) = prev_bytes {
                                                        if bytes_eq_tail_first(sb, prev) {
                                                            dup_of[i] = prev_idx;
                                                            continue;
                                                        }
                                                    }
                                                    validate_molecule_bytes(sb)?;
                                                    dup_of[i] = u16::MAX;
                                                    hasher.push(sb, i, &mut hashes);
                                                    prev_bytes = Some(sb);
                                                    prev_idx = i as u16;
                                                }
                                            } else {
                                                for i in 0..n_pass {
                                                    let row = pass_rows[i];
                                                    let s = ca.get(row).ok_or_else(|| {
                                                        anyhow!("Inversion refinement requires nonempty, stable molecule/read IDs.")
                                                    })?;
                                                    let sb = s.as_bytes();
                                                    if let Some(prev) = prev_bytes {
                                                        if bytes_eq_tail_first(sb, prev) {
                                                            dup_of[i] = prev_idx;
                                                            continue;
                                                        }
                                                    }
                                                    validate_molecule_bytes(sb)?;
                                                    dup_of[i] = u16::MAX;
                                                    hasher.push(sb, i, &mut hashes);
                                                    prev_bytes = Some(sb);
                                                    prev_idx = i as u16;
                                                }
                                            }
                                            hasher.flush(&mut hashes);
                                            for i in 0..n_pass {
                                                let d = dup_of[i];
                                                if d != u16::MAX {
                                                    hashes[i] = hashes[d as usize];
                                                }
                                            }
                                        }
                                        RidColumn::Cat(cat) => {
                                            let rev = cat.get_rev_map();
                                            let phys = cat.physical();
                                            let mut prev_code: Option<u32> = None;
                                            let mut prev_idx: u16 = u16::MAX;
                                            for i in 0..n_pass {
                                                let row = pass_rows[i];
                                                let code = phys.get(row).ok_or_else(|| {
                                                    anyhow!("Inversion refinement requires nonempty, stable molecule/read IDs.")
                                                })?;
                                                if prev_code == Some(code) {
                                                    dup_of[i] = prev_idx;
                                                    continue;
                                                }
                                                let sb = rev.get(code).as_bytes();
                                                validate_molecule_bytes(sb)?;
                                                dup_of[i] = u16::MAX;
                                                hasher.push(sb, i, &mut hashes);
                                                prev_code = Some(code);
                                                prev_idx = i as u16;
                                            }
                                            hasher.flush(&mut hashes);
                                            for i in 0..n_pass {
                                                let d = dup_of[i];
                                                if d != u16::MAX {
                                                    hashes[i] = hashes[d as usize];
                                                }
                                            }
                                        }
                                        RidColumn::U64NoNull(sl) => {
                                            let mut prev_val: Option<u64> = None;
                                            let mut prev_idx: u16 = u16::MAX;
                                            for i in 0..n_pass {
                                                let v = sl[pass_rows[i]];
                                                if prev_val == Some(v) {
                                                    dup_of[i] = prev_idx;
                                                    continue;
                                                }
                                                dup_of[i] = u16::MAX;
                                                hasher.push(ibuf.format(v).as_bytes(), i, &mut hashes);
                                                prev_val = Some(v);
                                                prev_idx = i as u16;
                                            }
                                            hasher.flush(&mut hashes);
                                            for i in 0..n_pass {
                                                let d = dup_of[i];
                                                if d != u16::MAX {
                                                    hashes[i] = hashes[d as usize];
                                                }
                                            }
                                        }
                                        RidColumn::U64(ca) => {
                                            let mut prev_val: Option<u64> = None;
                                            let mut prev_idx: u16 = u16::MAX;
                                            for i in 0..n_pass {
                                                let v = ca.get(pass_rows[i]).ok_or_else(|| {
                                                    anyhow!("Inversion refinement requires nonempty, stable molecule/read IDs.")
                                                })?;
                                                if prev_val == Some(v) {
                                                    dup_of[i] = prev_idx;
                                                    continue;
                                                }
                                                dup_of[i] = u16::MAX;
                                                hasher.push(ibuf.format(v).as_bytes(), i, &mut hashes);
                                                prev_val = Some(v);
                                                prev_idx = i as u16;
                                            }
                                            hasher.flush(&mut hashes);
                                            for i in 0..n_pass {
                                                let d = dup_of[i];
                                                if d != u16::MAX {
                                                    hashes[i] = hashes[d as usize];
                                                }
                                            }
                                        }
                                        RidColumn::I64NoNull(sl) => {
                                            let mut prev_val: Option<i64> = None;
                                            let mut prev_idx: u16 = u16::MAX;
                                            for i in 0..n_pass {
                                                let v = sl[pass_rows[i]];
                                                if prev_val == Some(v) {
                                                    dup_of[i] = prev_idx;
                                                    continue;
                                                }
                                                dup_of[i] = u16::MAX;
                                                hasher.push(ibuf.format(v).as_bytes(), i, &mut hashes);
                                                prev_val = Some(v);
                                                prev_idx = i as u16;
                                            }
                                            hasher.flush(&mut hashes);
                                            for i in 0..n_pass {
                                                let d = dup_of[i];
                                                if d != u16::MAX {
                                                    hashes[i] = hashes[d as usize];
                                                }
                                            }
                                        }
                                        RidColumn::I64(ca) => {
                                            for i in 0..n_pass {
                                                let v = ca.get(pass_rows[i]).ok_or_else(|| {
                                                    anyhow!("Inversion refinement requires nonempty, stable molecule/read IDs.")
                                                })?;
                                                hasher.push(ibuf.format(v).as_bytes(), i, &mut hashes);
                                            }
                                            hasher.flush(&mut hashes);
                                        }
                                        RidColumn::U32NoNull(sl) => {
                                            let mut prev_val: Option<u32> = None;
                                            let mut prev_idx: u16 = u16::MAX;
                                            for i in 0..n_pass {
                                                let v = sl[pass_rows[i]];
                                                if prev_val == Some(v) {
                                                    dup_of[i] = prev_idx;
                                                    continue;
                                                }
                                                dup_of[i] = u16::MAX;
                                                hasher.push(ibuf.format(v).as_bytes(), i, &mut hashes);
                                                prev_val = Some(v);
                                                prev_idx = i as u16;
                                            }
                                            hasher.flush(&mut hashes);
                                            for i in 0..n_pass {
                                                let d = dup_of[i];
                                                if d != u16::MAX {
                                                    hashes[i] = hashes[d as usize];
                                                }
                                            }
                                        }
                                        RidColumn::U32(ca) => {
                                            let mut prev_val: Option<u32> = None;
                                            let mut prev_idx: u16 = u16::MAX;
                                            for i in 0..n_pass {
                                                let v = ca.get(pass_rows[i]).ok_or_else(|| {
                                                    anyhow!("Inversion refinement requires nonempty, stable molecule/read IDs.")
                                                })?;
                                                if prev_val == Some(v) {
                                                    dup_of[i] = prev_idx;
                                                    continue;
                                                }
                                                dup_of[i] = u16::MAX;
                                                hasher.push(ibuf.format(v).as_bytes(), i, &mut hashes);
                                                prev_val = Some(v);
                                                prev_idx = i as u16;
                                            }
                                            hasher.flush(&mut hashes);
                                            for i in 0..n_pass {
                                                let d = dup_of[i];
                                                if d != u16::MAX {
                                                    hashes[i] = hashes[d as usize];
                                                }
                                            }
                                        }
                                        RidColumn::I32(ca) => {
                                            for i in 0..n_pass {
                                                let v = ca.get(pass_rows[i]).ok_or_else(|| {
                                                    anyhow!("Inversion refinement requires nonempty, stable molecule/read IDs.")
                                                })?;
                                                hasher.push(ibuf.format(v).as_bytes(), i, &mut hashes);
                                            }
                                            hasher.flush(&mut hashes);
                                        }
                                        RidColumn::OwnedI64(vec) => {
                                            for i in 0..n_pass {
                                                let v = vec[pass_rows[i]].ok_or_else(|| {
                                                    anyhow!("Inversion refinement requires nonempty, stable molecule/read IDs.")
                                                })?;
                                                hasher.push(ibuf.format(v).as_bytes(), i, &mut hashes);
                                            }
                                            hasher.flush(&mut hashes);
                                        }
                                    }

                                    // Phase 1c: L1-staged bucket push + deferred-f64 endpoint mapping
                                    if let (
                                        ChromLookup::CatSlice {
                                            codes: c1_codes,
                                            ranges: c1_ranges,
                                        },
                                        ChromLookup::CatSlice {
                                            codes: c2_codes,
                                            ranges: c2_ranges,
                                        },
                                        PosColumn::U32Slice(p1_sl),
                                        PosColumn::U32Slice(p2_sl),
                                    ) = (&c1_col, &c2_col, &p1_col, &p2_col)
                                    {
                                        // Zero-enum-dispatch PQS fast path (Hi-C & Pore-C standard schema):
                                        // defer f64 coordinate calculation until cis match (~20% of rows).
                                        let c1_len = c1_ranges.len();
                                        let c2_len = c2_ranges.len();
                                        for i in 0..n_pass {
                                            let row = pass_rows[i];
                                            let rid_hash = hashes[i];
                                            stager.push(rid_hash, &mut local_buckets);

                                            let k1 = c1_codes[row] as usize;
                                            let r1 = if k1 < c1_len {
                                                // SAFETY: `k1 < c1_ranges.len()`.
                                                unsafe { *c1_ranges.get_unchecked(k1) }
                                            } else {
                                                (0, 0)
                                            };
                                            let k2 = c2_codes[row] as usize;
                                            let r2 = if k2 < c2_len {
                                                // SAFETY: `k2 < c2_ranges.len()`.
                                                unsafe { *c2_ranges.get_unchecked(k2) }
                                            } else {
                                                (0, 0)
                                            };
                                            let pos1 = i64::from(p1_sl[row]);
                                            let pos2 = i64::from(p2_sl[row]);
                                            let (g1, s1) = index.locate_seg(r1, pos1);
                                            let (g2, s2) = index.locate_seg(r2, pos2);

                                            if g1 == -2 || g2 == -2 {
                                                stats.ambiguous_pairs += 1;
                                            } else if g1 < 0 || g2 < 0 {
                                                stats.unplaced_or_outside_pairs += 1;
                                            } else if g1 != g2 {
                                                stats.trans_pairs += 1;
                                            } else {
                                                stats.cis_pairs += 1;
                                                let seg1 = s1.unwrap();
                                                let seg2 = s2.unwrap();
                                                let g = g1 as usize;
                                                if group_vecs[g].is_empty() {
                                                    touched_groups.push(g);
                                                }
                                                group_vecs[g].push(CisContact {
                                                    u: seg1.node,
                                                    v: seg2.node,
                                                    x: PlacementIndex::coord_from_seg(seg1, pos1),
                                                    y: PlacementIndex::coord_from_seg(seg2, pos2),
                                                    read_id: rid_hash,
                                                });
                                            }
                                        }
                                    } else {
                                        for i in 0..n_pass {
                                            let row = pass_rows[i];
                                            let rid_hash = hashes[i];
                                            stager.push(rid_hash, &mut local_buckets);

                                            let pos1 = p1_col.get_i64(row)?;
                                            let pos2 = p2_col.get_i64(row)?;
                                            let r1 = c1_col.range_at(row, &index);
                                            let r2 = c2_col.range_at(row, &index);
                                            let (g1, s1) = index.locate_seg(r1, pos1);
                                            let (g2, s2) = index.locate_seg(r2, pos2);

                                            if g1 == -2 || g2 == -2 {
                                                stats.ambiguous_pairs += 1;
                                            } else if g1 < 0 || g2 < 0 {
                                                stats.unplaced_or_outside_pairs += 1;
                                            } else if g1 != g2 {
                                                stats.trans_pairs += 1;
                                            } else {
                                                stats.cis_pairs += 1;
                                                let seg1 = s1.unwrap();
                                                let seg2 = s2.unwrap();
                                                let g = g1 as usize;
                                                if group_vecs[g].is_empty() {
                                                    touched_groups.push(g);
                                                }
                                                group_vecs[g].push(CisContact {
                                                    u: seg1.node,
                                                    v: seg2.node,
                                                    x: PlacementIndex::coord_from_seg(seg1, pos1),
                                                    y: PlacementIndex::coord_from_seg(seg2, pos2),
                                                    read_id: rid_hash,
                                                });
                                            }
                                        }
                                    }
                                }
                                Ok(())
                            };

                            if use_mem_buf {
                                if num_rgs == 1 {
                                    let mut reader =
                                        ParquetReader::new(Cursor::new(file_buf.as_slice()))
                                            .with_columns(Some(selected))
                                            .read_parallel(ParallelStrategy::None);
                                    reader.set_metadata(metadata);
                                    let df = reader.finish()?;
                                    process_rg(df)?;
                                } else {
                                    for rg in &metadata.row_groups {
                                        if rg.num_rows() == 0 {
                                            continue;
                                        }
                                        let mut one = template.clone();
                                        one.num_rows = rg.num_rows();
                                        one.row_groups = vec![rg.clone()];
                                        let mut reader =
                                            ParquetReader::new(Cursor::new(file_buf.as_slice()))
                                                .with_columns(Some(selected.clone()))
                                                .read_parallel(ParallelStrategy::None);
                                        reader.set_metadata(std::sync::Arc::new(one));
                                        let df = reader.finish()?;
                                        process_rg(df)?;
                                    }
                                }
                            } else {
                                let file = kept_file.unwrap();
                                crate::pqs::fadvise_parquet_columns(&file, &metadata, &selected);
                                if num_rgs == 1 {
                                    let mut f = file.try_clone()?;
                                    f.seek(SeekFrom::Start(0))?;
                                    let mut reader = ParquetReader::new(f)
                                        .with_columns(Some(selected))
                                        .read_parallel(ParallelStrategy::None);
                                    reader.set_metadata(metadata);
                                    let df = reader.finish()?;
                                    process_rg(df)?;
                                } else {
                                    for rg in &metadata.row_groups {
                                        if rg.num_rows() == 0 {
                                            continue;
                                        }
                                        let mut one = template.clone();
                                        one.num_rows = rg.num_rows();
                                        one.row_groups = vec![rg.clone()];
                                        let mut f = file.try_clone()?;
                                        f.seek(SeekFrom::Start(0))?;
                                        let mut reader = ParquetReader::new(f)
                                            .with_columns(Some(selected.clone()))
                                            .read_parallel(ParallelStrategy::None);
                                        reader.set_metadata(std::sync::Arc::new(one));
                                        let df = reader.finish()?;
                                        process_rg(df)?;
                                    }
                                }
                            }

                            if !touched_groups.is_empty() {
                                let mut compact = Vec::with_capacity(touched_groups.len());
                                for g in touched_groups.drain(..) {
                                    let vec = std::mem::take(&mut group_vecs[g]);
                                    compact.push((g as u32, vec));
                                }
                                *shard_cis_slots[source_idx].lock().unwrap() = compact;
                            }
                            Ok(())
                        })();

                        if let Err(err) = step {
                            aborted.store(true, Ordering::Relaxed);
                            let mut guard = first_error.lock().unwrap();
                            if guard.is_none() {
                                *guard = Some(err);
                            }
                            break;
                        }
                    }

                    stager.flush(&mut local_buckets);
                    (stats, local_buckets)
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    if let Some(err) = first_error.into_inner().unwrap() {
        return Err(err);
    }
    let scan_seconds = scan_start.elapsed().as_secs_f64();

    let mut total_stats = ShardStats::default();
    let mut bucket_parts: Vec<Vec<Vec<u64>>> = (0..NUM_BUCKETS)
        .map(|_| Vec::with_capacity(worker_outputs.len()))
        .collect();
    for (st, mut w_buckets) in worker_outputs {
        total_stats.add_assign(&st);
        for (b, part) in w_buckets.drain(..).enumerate() {
            if !part.is_empty() {
                bucket_parts[b].push(part);
            }
        }
    }

    // Phase 2: Parallel 64-bucket 2-level cache-resident MSD radix counting
    let count_start = Instant::now();
    let bucket_count_slots: Vec<Mutex<Option<BucketCounts>>> =
        (0..NUM_BUCKETS).map(|_| Mutex::new(None)).collect();
    let bucket_parts_slots: Vec<Mutex<Vec<Vec<u64>>>> =
        bucket_parts.into_iter().map(Mutex::new).collect();
    let next_bucket = AtomicUsize::new(0);
    let count_workers = threads.min(NUM_BUCKETS).max(1);
    thread::scope(|scope| {
        for _ in 0..count_workers {
            scope.spawn(|| {
                let mut scratch: Vec<u64> = Vec::new();
                loop {
                    let b = next_bucket.fetch_add(1, Ordering::Relaxed);
                    if b >= NUM_BUCKETS {
                        break;
                    }
                    let parts = std::mem::take(&mut *bucket_parts_slots[b].lock().unwrap());
                    let bc = count_bucket_from_parts(parts, &mut scratch);
                    *bucket_count_slots[b].lock().unwrap() = Some(bc);
                }
            });
        }
    });
    drop(bucket_parts_slots);
    let mut buckets: Vec<BucketCounts> = bucket_count_slots
        .into_iter()
        .map(|m| m.into_inner().unwrap().unwrap())
        .collect();

    let total_molecules: u64 = buckets.iter().map(|b| b.molecules).sum();
    let mut min_mult = u64::MAX;
    let mut max_mult = 0u64;
    let mut pool_counts = [0u64; 4];
    for b in &buckets {
        if b.molecules > 0 {
            min_mult = min_mult.min(b.min_mult);
            max_mult = max_mult.max(b.max_mult);
            for k in 0..4 {
                pool_counts[k] += b.pool_counts[k];
            }
        }
    }
    let uniform = total_molecules > 0 && min_mult == max_mult;
    let inv_uniform = if uniform {
        for b in &mut buckets {
            b.multi_ids = Vec::new();
            b.multi_counts = Vec::new();
        }
        1.0 / (min_mult as f64)
    } else {
        0.0
    };
    let count_seconds = count_start.elapsed().as_secs_f64();

    // Phase 3: Group cis contacts in exact source-shard order and write pre-weighted .wbin files
    let write_start = Instant::now();
    // Transpose shard_cis_slots into per_group_chunks[g] preserving exact ascending shard_idx order!
    let mut per_group_chunks: Vec<Vec<Vec<CisContact>>> =
        (0..num_groups).map(|_| Vec::new()).collect();
    for slot in shard_cis_slots {
        let compact = slot.into_inner().unwrap();
        for (g, vec) in compact {
            per_group_chunks[g as usize].push(vec);
        }
    }

    let non_empty_groups: Vec<usize> = per_group_chunks
        .iter()
        .enumerate()
        .filter_map(|(g, chunks)| (!chunks.is_empty()).then_some(g))
        .collect();
    let group_slots: Vec<Mutex<Vec<Vec<CisContact>>>> =
        per_group_chunks.into_iter().map(Mutex::new).collect();
    let group_file_slots: Vec<Mutex<Option<String>>> =
        (0..num_groups).map(|_| Mutex::new(None)).collect();

    let next_group_idx = AtomicUsize::new(0);
    let write_aborted = AtomicBool::new(false);
    let write_error: Mutex<Option<anyhow::Error>> = Mutex::new(None);
    let write_workers = threads.min(non_empty_groups.len().max(1)).max(1);

    if !non_empty_groups.is_empty() {
        thread::scope(|scope| {
            for _ in 0..write_workers {
                scope.spawn(|| {
                    let mut out_buf: Vec<WeightedCisContact> = Vec::new();
                    loop {
                        if write_aborted.load(Ordering::Relaxed) {
                            break;
                        }
                        let pos = next_group_idx.fetch_add(1, Ordering::Relaxed);
                        if pos >= non_empty_groups.len() {
                            break;
                        }
                        let g = non_empty_groups[pos];
                        let chunks = std::mem::take(&mut *group_slots[g].lock().unwrap());
                        let step = (|| -> Result<()> {
                            let path = output_dir.join(format!("group-{g:06}.wbin"));
                            let mut writer =
                                BufWriter::with_capacity(WRITE_BUF_BYTES, File::create(&path)?);
                            for chunk in chunks {
                                out_buf.clear();
                                out_buf.reserve(chunk.len());
                                if uniform {
                                    for c in chunk {
                                        out_buf.push(WeightedCisContact {
                                            u: c.u,
                                            v: c.v,
                                            x: c.x,
                                            y: c.y,
                                            read_id: c.read_id,
                                            weight: inv_uniform,
                                        });
                                    }
                                } else {
                                    for c in chunk {
                                        let mult = lookup_molecule_count(&buckets, c.read_id);
                                        out_buf.push(WeightedCisContact {
                                            u: c.u,
                                            v: c.v,
                                            x: c.x,
                                            y: c.y,
                                            read_id: c.read_id,
                                            weight: 1.0 / (mult as f64),
                                        });
                                    }
                                }
                                #[cfg(target_endian = "little")]
                                {
                                    let bytes = unsafe {
                                        std::slice::from_raw_parts(
                                            out_buf.as_ptr().cast::<u8>(),
                                            out_buf.len() * std::mem::size_of::<WeightedCisContact>(),
                                        )
                                    };
                                    writer.write_all(bytes)?;
                                }
                                #[cfg(not(target_endian = "little"))]
                                {
                                    for rec in &out_buf {
                                        writer.write_all(&rec.u.to_le_bytes())?;
                                        writer.write_all(&rec.v.to_le_bytes())?;
                                        writer.write_all(&rec.x.to_le_bytes())?;
                                        writer.write_all(&rec.y.to_le_bytes())?;
                                        writer.write_all(&rec.read_id.to_le_bytes())?;
                                        writer.write_all(&rec.weight.to_le_bytes())?;
                                    }
                                }
                            }
                            writer.flush()?;
                            *group_file_slots[g].lock().unwrap() =
                                Some(path.to_string_lossy().into_owned());
                            Ok(())
                        })();
                        if let Err(err) = step {
                            write_aborted.store(true, Ordering::Relaxed);
                            let mut guard = write_error.lock().unwrap();
                            if guard.is_none() {
                                *guard = Some(err);
                            }
                            break;
                        }
                    }
                });
            }
        });
    }
    if let Some(err) = write_error.into_inner().unwrap() {
        return Err(err);
    }
    let write_seconds = write_start.elapsed().as_secs_f64();

    let group_files: Vec<Option<String>> = group_file_slots
        .into_iter()
        .map(|m| m.into_inner().unwrap())
        .collect();
    let cache_files = group_files.iter().filter(|f| f.is_some()).count();

    let summary = OutputSummaryJson {
        input_pairs: total_stats.input_pairs,
        low_mapq_pairs: total_stats.low_mapq_pairs,
        ambiguous_pairs: total_stats.ambiguous_pairs,
        unplaced_or_outside_pairs: total_stats.unplaced_or_outside_pairs,
        trans_pairs: total_stats.trans_pairs,
        cis_pairs: total_stats.cis_pairs,
        molecules: total_molecules,
        pool_molecules: PoolMoleculesJson {
            training: pool_counts[0] + pool_counts[1],
            validation: pool_counts[2],
            confirmation: pool_counts[3],
        },
        preparation: PreparationJson {
            backend: "rust-pqs",
            workers: worker_count,
            sources: num_sources,
            scan_seconds,
            count_seconds,
            write_seconds,
            cache_files,
            uniform_index_elided: uniform,
            molecule_buckets: NUM_BUCKETS,
        },
        group_files,
    };

    let stats_path = output_dir.join("stats.json");
    let stats_file = File::create(&stats_path)?;
    serde_json::to_writer_pretty(BufWriter::new(stats_file), &summary)?;

    log::info!(
        "Inversion prepare (Rust PQS) done in {:.2}s (scan={:.2}s, count={:.2}s, write={:.2}s): {} cis pairs, {} molecules, {} files",
        started.elapsed().as_secs_f64(),
        scan_seconds,
        count_seconds,
        write_seconds,
        total_stats.cis_pairs,
        total_molecules,
        cache_files
    );
    Ok(())
}

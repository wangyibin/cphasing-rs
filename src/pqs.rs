#![allow(unused)]
#![allow(dead_code)]
use anyhow::{Context, Result as anyResult, bail};

use crossbeam_channel::{Receiver, Sender, bounded, unbounded};
use log::LevelFilter;
use polars::enable_string_cache;
use polars::prelude::*;
use rand::Rng;
use rand::prelude::*;
use rayon::prelude::*;
use rust_lapper::{Interval, Lapper};
use smallvec::{SmallVec, smallvec};
use std::borrow::Cow;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{File, OpenOptions};
use std::hash::{BuildHasherDefault, Hash, Hasher};
use std::io::{BufRead, BufReader, BufWriter, Cursor, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU32, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::Instant;
use twox_hash::XxHash64;
use walkdir::WalkDir;

use crate::bed::{Bed3, Bed4};
use crate::clm::{CLMB_DEFAULT_BLOCK_SIZE, ClmbBatchWriter, ClmbWriter, encode_endpoint};
use crate::contacts::{ContactRecord, Contacts};
use crate::core::{BaseTable, ChromSize, ChromSizeRecord, ContigPair, ContigPair2, binify};
use crate::core::{common_reader, common_writer};

#[derive(Copy, Clone, Eq, PartialEq, Ord, PartialOrd, Debug)]
struct Contact {
    c1: u32,
    c2: u32,
    p1: u64,
    p2: u64,
}

#[derive(Copy, Clone, Eq, PartialEq, Debug)]
struct Contact32 {
    c1: u32,
    c2: u32,
    p1: u32,
    p2: u32,
}

#[derive(Copy, Clone, Debug)]
struct FastDivU32 {
    mult: u64,
    shift: u32,
}

impl FastDivU32 {
    fn new(divisor: u32) -> Self {
        assert!(divisor > 0, "divisor must be non-zero");
        if divisor.is_power_of_two() {
            Self {
                mult: 1,
                shift: divisor.trailing_zeros(),
            }
        } else {
            let shift = 32 + divisor.ilog2() + 1;
            let mult =
                (((1u128 << shift) + u128::from(divisor) - 1) / u128::from(divisor)) as u64;
            Self { mult, shift }
        }
    }

    #[inline(always)]
    fn div(self, n: u32) -> u32 {
        ((u128::from(n) * u128::from(self.mult)) >> self.shift) as u32
    }
}

#[inline(always)]
fn fast_pair_shard(c1: u32, c2: u32, num_shards: usize) -> usize {
    debug_assert!(num_shards.is_power_of_two());
    let h = (u64::from(c1).wrapping_mul(0x9E37_79B9_7F4A_7C15)
        ^ u64::from(c2).wrapping_mul(0xBF58_476D_1CE4_E5B9))
        .wrapping_mul(0x94D0_49BB_1331_11EB);
    ((h >> 32) as usize) & (num_shards - 1)
}

#[inline]
fn append_depth_line(
    buf: &mut Vec<u8>,
    itoa_buf: &mut itoa::Buffer,
    contig: &str,
    bin_start: usize,
    bin_end: usize,
    count: usize,
) {
    buf.extend_from_slice(contig.as_bytes());
    buf.push(b'\t');
    buf.extend_from_slice(itoa_buf.format(bin_start).as_bytes());
    buf.push(b'\t');
    buf.extend_from_slice(itoa_buf.format(bin_end).as_bytes());
    buf.push(b'\t');
    buf.extend_from_slice(itoa_buf.format(count).as_bytes());
    buf.push(b'\n');
}

const CN_INFO_FILE: &str = "cn.info";
const CN_DISTRIBUTION_SEED: u64 = 42;

pub(crate) fn load_cn_info(pqs_path: impl AsRef<Path>) -> anyResult<HashMap<String, usize>> {
    let path = pqs_path.as_ref().join(CN_INFO_FILE);
    if !path.is_file() {
        log::info!(
            "No optional copy-number file `{}` was found; all contigs use CN=1.",
            path.display()
        );
        return Ok(HashMap::new());
    }

    let reader = BufReader::new(File::open(&path).with_context(|| format!("open {}", path.display()))?);
    let mut copy_numbers = HashMap::new();
    for (line_index, line) in reader.lines().enumerate() {
        let line = line.with_context(|| format!("failed to read `{}`", path.display()))?;
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields = line.split_whitespace().collect::<Vec<_>>();
        if fields.len() != 2 {
            bail!(
                "invalid {} record at line {}: expected '<contig> <CN>', got {:?}",
                path.display(),
                line_index + 1,
                line
            );
        }
        let copy_number = fields[1].parse::<usize>().with_context(|| {
            format!(
                "invalid copy number {:?} for contig {:?} at {}:{}",
                fields[1],
                fields[0],
                path.display(),
                line_index + 1
            )
        })?;
        if copy_number == 0 {
            bail!(
                "copy number for contig {:?} at {}:{} must be at least 1",
                fields[0],
                path.display(),
                line_index + 1
            );
        }
        if copy_numbers
            .insert(fields[0].to_string(), copy_number)
            .is_some()
        {
            bail!("duplicate contig {:?} in `{}`", fields[0], path.display());
        }
    }
    log::info!(
        "Loaded copy numbers for {} contigs from `{}`.",
        copy_numbers.len(),
        path.display()
    );
    Ok(copy_numbers)
}

pub fn copy_cn_info(source: &Path, output: &Path) -> anyResult<()> {
    let source = source.join(CN_INFO_FILE);
    if source.is_file() {
        std::fs::copy(&source, output.join(CN_INFO_FILE)).with_context(|| {
            format!(
                "failed to copy optional PQS sidecar {} to {}",
                source.display(),
                output.display()
            )
        })?;
    }
    Ok(())
}

pub(crate) fn write_remapped_cn_info(
    source_pqs: &Path,
    contig_mapping: &BTreeMap<String, HashSet<String>>,
    output_pqs: &Path,
) -> anyResult<()> {
    let copy_numbers = load_cn_info(source_pqs)?;
    let mut remapped = BTreeMap::<String, usize>::new();
    for (source, copy_number) in copy_numbers {
        let Some(contigs) = contig_mapping.get(&source) else {
            log::warn!(
                "Dropping copy number for source contig {source:?}: it has no chr2ctg BED mapping"
            );
            continue;
        };
        for contig in contigs {
            if let Some(previous) = remapped.insert(contig.clone(), copy_number) {
                if previous != copy_number {
                    bail!(
                        "conflicting copy numbers for chr2ctg target {contig:?}: {previous} and {copy_number}"
                    );
                }
            }
        }
    }

    let path = output_pqs.join(CN_INFO_FILE);
    if remapped.is_empty() {
        if path.exists() {
            std::fs::remove_file(path)?;
        }
        return Ok(());
    }
    let mut writer = common_writer(path.to_string_lossy().as_ref());
    for (contig, copy_number) in remapped {
        writeln!(writer, "{contig}\t{copy_number}")?;
    }
    writer.flush()?;
    Ok(())
}

pub fn merge_cn_info(inputs: &[&String], output: &Path) -> anyResult<()> {
    let mut merged = BTreeMap::<String, usize>::new();
    for input in inputs {
        for (contig, copy_number) in load_cn_info(input)? {
            if let Some(previous) = merged.insert(contig.clone(), copy_number) {
                if previous != copy_number {
                    bail!(
                        "conflicting copy numbers for contig {contig:?}: {previous} and {copy_number}"
                    );
                }
            }
        }
    }
    if !merged.is_empty() {
        let mut writer = common_writer(output.join(CN_INFO_FILE).to_string_lossy().as_ref());
        for (contig, copy_number) in merged {
            writeln!(writer, "{contig}\t{copy_number}")?;
        }
        writer.flush()?;
    }
    Ok(())
}

pub fn write_materialized_cn_info(
    source_pqs: &Path,
    collapsed_list: &str,
    output_pqs: &Path,
) -> anyResult<()> {
    let mut materialized = BTreeMap::<String, HashSet<String>>::new();
    for (line_index, line) in common_reader(collapsed_list).lines().enumerate() {
        let line = line.with_context(|| format!("failed to read `{collapsed_list}`"))?;
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields = line.split_whitespace().collect::<Vec<_>>();
        if fields.len() != 2 {
            bail!(
                "invalid collapsed-contig record at {}:{}: expected '<source> <duplicate>'",
                collapsed_list,
                line_index + 1
            );
        }
        if fields[0] != fields[1] {
            materialized
                .entry(fields[0].to_string())
                .or_default()
                .insert(fields[1].to_string());
        }
    }

    write_materialized_cn_map(source_pqs, &materialized, output_pqs)
}

pub fn write_materialized_cn_map(
    source_pqs: &Path,
    materialized: &BTreeMap<String, HashSet<String>>,
    output_pqs: &Path,
) -> anyResult<()> {
    let mut copy_numbers = load_cn_info(source_pqs)?;

    for (source, duplicates) in materialized {
        copy_numbers.insert(source.clone(), 1);
        for duplicate in duplicates {
            copy_numbers.insert(duplicate.clone(), 1);
        }
    }

    let path = output_pqs.join(CN_INFO_FILE);
    if copy_numbers.is_empty() {
        if path.exists() {
            std::fs::remove_file(path)?;
        }
        return Ok(());
    }
    let mut records = copy_numbers.into_iter().collect::<Vec<_>>();
    records.sort_by(|left, right| left.0.cmp(&right.0));
    let mut writer = common_writer(path.to_string_lossy().as_ref());
    for (contig, copy_number) in records {
        writeln!(writer, "{contig}\t{copy_number}")?;
    }
    writer.flush()?;
    Ok(())
}

pub fn write_broken_cn_info(
    source_pqs: &Path,
    fragments: &BTreeMap<String, HashSet<String>>,
    output_pqs: &Path,
) -> anyResult<()> {
    let mut copy_numbers = load_cn_info(source_pqs)?;
    for (source, names) in fragments {
        if let Some(copy_number) = copy_numbers.remove(source) {
            for name in names {
                copy_numbers.insert(name.clone(), copy_number);
            }
        }
    }

    let path = output_pqs.join(CN_INFO_FILE);
    if copy_numbers.is_empty() {
        if path.exists() {
            std::fs::remove_file(path)?;
        }
        return Ok(());
    }
    let mut records = copy_numbers.into_iter().collect::<Vec<_>>();
    records.sort_by(|left, right| left.0.cmp(&right.0));
    let mut writer = common_writer(path.to_string_lossy().as_ref());
    for (contig, copy_number) in records {
        writeln!(writer, "{contig}\t{copy_number}")?;
    }
    writer.flush()?;
    Ok(())
}

pub fn update_cn_info(pqs_path: &str, collapsed_list: &str) -> anyResult<()> {
    let pqs = Path::new(pqs_path);
    if !pqs.is_dir() || !pqs.join("_contigsizes").is_file() {
        bail!(
            "copy-number-only duplication requires a PQS directory with _contigsizes: {}",
            pqs.display()
        );
    }

    let mut copy_numbers = load_cn_info(pqs_path)?;
    let mut duplicates = BTreeMap::<String, HashSet<String>>::new();
    for (line_index, line) in common_reader(collapsed_list).lines().enumerate() {
        let line = line.with_context(|| format!("failed to read `{collapsed_list}`"))?;
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields = line.split_whitespace().collect::<Vec<_>>();
        if fields.len() != 2 {
            bail!(
                "invalid collapsed-contig record at {}:{}: expected '<source> <duplicate>'",
                collapsed_list,
                line_index + 1
            );
        }
        if fields[0] != fields[1] {
            duplicates
                .entry(fields[0].to_string())
                .or_default()
                .insert(fields[1].to_string());
        }
    }

    for (source, targets) in duplicates {
        copy_numbers.insert(source, targets.len() + 1);
    }

    let path = pqs.join(CN_INFO_FILE);
    let mut writer = common_writer(path.to_string_lossy().as_ref());
    let mut records = copy_numbers.into_iter().collect::<Vec<_>>();
    records.sort_by(|left, right| left.0.cmp(&right.0));
    for (contig, copy_number) in records {
        writeln!(writer, "{contig}\t{copy_number}")?;
    }
    writer.flush()?;
    log::info!("Updated copy-number metadata `{}`.", path.display());
    Ok(())
}

pub(crate) fn copy_name(source: &str, copy_index: usize) -> String {
    if copy_index == 1 {
        source.to_string()
    } else {
        format!("{source}_d{copy_index}")
    }
}

fn expanded_copy_pairs(
    c1: u32,
    c2: u32,
    copy_indices: &HashMap<u32, Vec<u32>>,
    scope: u64,
) -> Vec<(u32, u32)> {
    let copies1 = copy_indices.get(&c1).map(Vec::as_slice).unwrap_or(&[]);
    let copies2 = copy_indices.get(&c2).map(Vec::as_slice).unwrap_or(&[]);
    let mut pairs: Vec<(u32, u32)> = if c1 == c2 {
        copies1.iter().copied().map(|copy| (copy, copy)).collect()
    } else {
        copies1
            .iter()
            .flat_map(|&copy1| copies2.iter().map(move |&copy2| (copy1, copy2)))
            .collect()
    };
    let mut hasher = XxHash64::with_seed(CN_DISTRIBUTION_SEED);
    c1.hash(&mut hasher);
    c2.hash(&mut hasher);
    scope.hash(&mut hasher);
    pairs.shuffle(&mut rand::rngs::SmallRng::seed_from_u64(hasher.finish()));
    pairs
}

// One Rayon worker decodes one file. MAPQ is optional in older PQS shards.
fn read_clm_shard(path: &Path, required_columns: &[&str]) -> PolarsResult<DataFrame> {
    let mut reader = ParquetReader::new(File::open(path)?).read_parallel(ParallelStrategy::None);
    let mut columns: Vec<String> = required_columns
        .iter()
        .map(|&name| name.to_owned())
        .collect();
    if reader.schema()?.contains("mapq") {
        columns.push("mapq".to_owned());
    }
    if columns.is_empty() {
        return Ok(DataFrame::empty());
    }
    reader.with_columns(Some(columns)).finish()
}

fn shuffled_distances(mut distances: Vec<u64>, c1: u32, c2: u32, orientation: u8) -> Vec<u64> {
    shuffled_distances_in_place(&mut distances, c1, c2, orientation);
    distances
}

fn shuffled_distances_in_place<T: Ord>(
    distances: &mut [T],
    c1: u32,
    c2: u32,
    orientation: u8,
) {
    if distances.len() <= 1 {
        return;
    }
    // Sorting first makes the seeded shuffle independent of input shard scheduling.
    distances.sort_unstable();
    let mut hasher = XxHash64::with_seed(CN_DISTRIBUTION_SEED);
    c1.hash(&mut hasher);
    c2.hash(&mut hasher);
    orientation.hash(&mut hasher);
    distances.shuffle(&mut rand::rngs::SmallRng::seed_from_u64(hasher.finish()));
}

const PARQUET_WHOLE_FILE_READ_LIMIT: u64 = 128 * 1024 * 1024;
const PARQUET_PREFETCH_MERGE_GAP: u64 = 256 * 1024;

#[cfg(target_os = "linux")]
#[inline]
pub(crate) fn fadvise_sequential(file: &File) {
    use std::os::fd::AsRawFd;
    const POSIX_FADV_SEQUENTIAL: i32 = 2;
    unsafe extern "C" {
        fn posix_fadvise(fd: i32, offset: i64, len: i64, advice: i32) -> i32;
    }
    unsafe {
        let _ = posix_fadvise(file.as_raw_fd(), 0, 0, POSIX_FADV_SEQUENTIAL);
    }
}

#[cfg(not(target_os = "linux"))]
#[inline]
pub(crate) fn fadvise_sequential(_file: &File) {}

#[cfg(target_os = "linux")]
#[inline]
pub(crate) fn fadvise_willneed(file: &File, offset: u64, len: u64) {
    use std::os::fd::AsRawFd;
    const POSIX_FADV_WILLNEED: i32 = 3;
    unsafe extern "C" {
        fn posix_fadvise(fd: i32, offset: i64, len: i64, advice: i32) -> i32;
    }
    if len == 0 {
        return;
    }
    if let (Ok(off), Ok(l)) = (i64::try_from(offset), i64::try_from(len)) {
        unsafe {
            let _ = posix_fadvise(file.as_raw_fd(), off, l, POSIX_FADV_WILLNEED);
        }
    }
}

#[cfg(not(target_os = "linux"))]
#[inline]
pub(crate) fn fadvise_willneed(_file: &File, _offset: u64, _len: u64) {}

pub(crate) fn collect_parquet_column_spans(
    metadata: &polars::prelude::FileMetadata,
    columns: &[String],
) -> (u64, Vec<(u64, u64)>) {
    let mut raw: Vec<(u64, u64)> = Vec::new();
    let mut selected_bytes = 0u64;
    for rg in &metadata.row_groups {
        if rg.num_rows() == 0 {
            continue;
        }
        for col in rg.parquet_columns() {
            let path = &col.descriptor().path_in_schema;
            if path.len() != 1 || !columns.iter().any(|c| c == path[0].as_str()) {
                continue;
            }
            let meta = col.metadata();
            let len = meta.total_compressed_size.max(0) as u64;
            if len == 0 {
                continue;
            }
            let start = meta
                .dictionary_page_offset
                .map_or(meta.data_page_offset, |d| d.min(meta.data_page_offset))
                .max(0) as u64;
            selected_bytes = selected_bytes.saturating_add(len);
            raw.push((start, start.saturating_add(len)));
        }
    }
    if raw.is_empty() {
        return (0, raw);
    }
    raw.sort_unstable_by_key(|&(s, _)| s);
    let mut merged: Vec<(u64, u64)> = Vec::with_capacity(raw.len());
    for (s, e) in raw {
        if let Some(last) = merged.last_mut() {
            if s <= last.1.saturating_add(PARQUET_PREFETCH_MERGE_GAP) {
                last.1 = last.1.max(e);
                continue;
            }
        }
        merged.push((s, e));
    }
    (selected_bytes, merged)
}

pub(crate) fn fadvise_parquet_columns(
    file: &File,
    metadata: &polars::prelude::FileMetadata,
    columns: &[String],
) -> u64 {
    let (selected_bytes, spans) = collect_parquet_column_spans(metadata, columns);
    for (s, e) in spans {
        fadvise_willneed(file, s, e.saturating_sub(s));
    }
    selected_bytes
}

fn for_each_pqs_row_group<F>(
    path: &Path,
    required_columns: &[&str],
    include_optional_mapq: bool,
    mut on_frame: F,
) -> anyResult<()>
where
    F: FnMut(DataFrame) -> anyResult<()>,
{
    let mut file = File::open(path)?;
    let file_len = file.metadata().map(|m| m.len()).unwrap_or(0);
    let mut probe =
        ParquetReader::new(file.try_clone()?).read_parallel(ParallelStrategy::None);
    let schema = probe.schema()?;
    let mut columns: Vec<String> = required_columns
        .iter()
        .map(|&name| name.to_owned())
        .collect();
    if include_optional_mapq && schema.contains("mapq") {
        columns.push("mapq".to_owned());
    }
    if columns.is_empty() {
        return Ok(());
    }
    let metadata = probe.get_metadata()?.clone();
    let num_row_groups = metadata.row_groups.len();
    if num_row_groups == 0 {
        return Ok(());
    }

    let (selected_bytes, spans) = collect_parquet_column_spans(&metadata, &columns);
    // When selected columns cover >= 75% of a moderate shard, one sequential read into
    // memory avoids cross-row-group disk seeks and repeated syscalls on cold HDDs.
    if file_len > 0
        && file_len <= PARQUET_WHOLE_FILE_READ_LIMIT
        && selected_bytes.saturating_mul(4) >= file_len.saturating_mul(3)
    {
        drop(probe);
        file.seek(SeekFrom::Start(0))?;
        fadvise_sequential(&file);
        let mut bytes = Vec::with_capacity(file_len as usize);
        file.read_to_end(&mut bytes)?;
        drop(file);
        if num_row_groups == 1 {
            let mut reader = ParquetReader::new(Cursor::new(bytes.as_slice()))
                .with_columns(Some(columns))
                .read_parallel(ParallelStrategy::None);
            reader.set_metadata(metadata);
            let df = reader.finish()?;
            if df.height() > 0 {
                on_frame(df)?;
            }
            return Ok(());
        }
        let mut template = (*metadata).clone();
        template.row_groups.clear();
        for group in &metadata.row_groups {
            if group.num_rows() == 0 {
                continue;
            }
            let mut one = template.clone();
            one.num_rows = group.num_rows();
            one.row_groups = vec![group.clone()];
            let mut reader = ParquetReader::new(Cursor::new(bytes.as_slice()))
                .with_columns(Some(columns.clone()))
                .read_parallel(ParallelStrategy::None);
            reader.set_metadata(Arc::new(one));
            let df = reader.finish()?;
            if df.height() > 0 {
                on_frame(df)?;
            }
        }
        return Ok(());
    }

    // Partial projection or large shard: prefetch merged column spans asynchronously
    // before decoding, and reuse the single open file handle across row groups.
    for (s, e) in spans {
        fadvise_willneed(&file, s, e.saturating_sub(s));
    }
    if num_row_groups == 1 {
        let df = probe.with_columns(Some(columns)).finish()?;
        if df.height() > 0 {
            on_frame(df)?;
        }
        return Ok(());
    }
    drop(probe);
    let mut template = (*metadata).clone();
    template.row_groups.clear();
    for group in &metadata.row_groups {
        if group.num_rows() == 0 {
            continue;
        }
        let mut one = template.clone();
        one.num_rows = group.num_rows();
        one.row_groups = vec![group.clone()];
        let mut f = file.try_clone()?;
        f.seek(SeekFrom::Start(0))?;
        let mut reader = ParquetReader::new(f)
            .with_columns(Some(columns.clone()))
            .read_parallel(ParallelStrategy::None);
        reader.set_metadata(Arc::new(one));
        let df = reader.finish()?;
        if df.height() > 0 {
            on_frame(df)?;
        }
    }
    Ok(())
}

struct Components {
    pub comps: Vec<Vec<u32>>,
    pub found: usize,
    pub skipped_large: usize,
}

fn connected_components(adj: &HashMap<u32, HashSet<u32>>, max_component_size: usize) -> Components {
    let mut visited: HashSet<u32> = HashSet::new();
    let mut comps = Vec::new();
    let mut skipped = 0;

    for &node in adj.keys() {
        if !visited.contains(&node) {
            let mut comp = Vec::new();
            let mut stack = vec![node];
            visited.insert(node);

            while let Some(curr) = stack.pop() {
                comp.push(curr);
                if let Some(neighbors) = adj.get(&curr) {
                    for &neighbor in neighbors {
                        if visited.insert(neighbor) {
                            stack.push(neighbor);
                        }
                    }
                }
            }

            if comp.len() > max_component_size {
                skipped += 1;
            } else {
                comps.push(comp);
            }
        }
    }

    Components {
        found: comps.len() + skipped,
        comps,
        skipped_large: skipped,
    }
}

fn load_enzyme_bed_to_lapper(
    bed: &str,
) -> anyResult<(HashMap<String, Lapper<u32, u32>>, Vec<String>)> {
    use std::io::BufRead;
    let f = common_reader(bed);
    let rdr = std::io::BufReader::new(f);

    let mut chrom_to_intervals: HashMap<String, Vec<Interval<u32, u32>>> = HashMap::new();
    let mut frag_id_strs = Vec::new();
    let mut current_id = 0u32;

    for line in rdr.lines().flatten() {
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = s.split_whitespace().collect();
        if fields.len() < 3 {
            continue;
        }

        let chrom = fields[0].to_string();
        let start: u32 = fields[1].parse().unwrap_or(0);
        let end: u32 = fields[2].parse().unwrap_or(0);
        let name = if fields.len() > 3 {
            fields[3].to_string()
        } else {
            format!("{}:{}-{}", chrom, start, end)
        };

        frag_id_strs.push(name);
        chrom_to_intervals.entry(chrom).or_default().push(Interval {
            start,
            stop: end,
            val: current_id,
        });

        current_id += 1;
    }

    let mut chrom_lappers = HashMap::new();
    for (chrom, mut ivs) in chrom_to_intervals {
        ivs.sort_by_key(|iv| iv.start);
        chrom_lappers.insert(chrom, Lapper::new(ivs));
    }

    Ok((chrom_lappers, frag_id_strs))
}

#[inline]
fn map_to_frag_id(
    chrom: &str,
    pos: u32,
    lappers: &HashMap<String, Lapper<u32, u32>>,
) -> Option<u32> {
    if let Some(lapper) = lappers.get(chrom) {
        if let Some(iv) = lapper.find(pos, pos + 1).next() {
            return Some(iv.val);
        }
    }
    None
}

fn bron_kerbosch_pivot<F>(
    r: &mut Vec<u32>,
    p: &HashSet<u32>,
    x: &HashSet<u32>,
    neigh: &F,
    cliques: &mut Vec<Vec<u32>>,
    min_size: usize,
) where
    F: Fn(u32) -> HashSet<u32>,
{
    if p.is_empty() && x.is_empty() {
        if r.len() >= min_size {
            cliques.push(r.clone());
        }
        return;
    }

    let p_union_x: HashSet<u32> = p.union(x).copied().collect();
    if let Some(&pivot) = p_union_x.iter().next() {
        let pivot_neigh = neigh(pivot);
        let p_without_n: HashSet<u32> = p.difference(&pivot_neigh).copied().collect();

        let mut p_copy = p.clone();
        let mut x_copy = x.clone();

        for v in p_without_n {
            let v_neigh = neigh(v);
            let mut new_r = r.clone();
            new_r.push(v);

            let new_p: HashSet<u32> = p_copy.intersection(&v_neigh).copied().collect();
            let new_x: HashSet<u32> = x_copy.intersection(&v_neigh).copied().collect();

            bron_kerbosch_pivot(&mut new_r, &new_p, &new_x, neigh, cliques, min_size);

            p_copy.remove(&v);
            x_copy.insert(v);
        }
    }
}

type SmallIntVec = SmallVec<[u32; 2]>;
type SmallIntVec4 = SmallVec<[u32; 4]>;

pub const _README: &str = r#"
# .pqs file format
The _contigsizes file contains the size of each contig in the .pqs file.
The _metadata file contains the metadata of the .pqs file.
The q0, q1 directory contains the parquet files of the data.

q0 mean the mapping quality of data >= 0.
q1 mean the mapping quality of data >= 1.

.pqs/  
|-- _contigsizes 
|-- _metadata
|-- _readme 
|-- q0/
|   |-- 0.parquet
|   |-- 1.parquet
|   |-- ...
|-- q1/
|   |-- 0.parquet
|   |-- 1.parquet
|   |-- ...
    "#;

pub const _METADATA: &str = r#"
{'format-version': '0.1.0',
 'format-url': 'https://github.com/wangyibin/CPhasing',
 'creation_time': 'REPLACE',
 'is_pqs': True,
 'format': 'pairs',
 'chunksize': CHUNKSIZE,
 'is_with_mapq': True,
 'columns': ['read_idx',
             'chrom1',
             'pos1',
             'chrom2',
             'pos2',
             'strand1',
             'strand2',
             'mapq'],
 'dtypes': {'read_idx': 'U',
            'chrom1': 'U',
            'pos1': 'pos_type_lower',
            'chrom2': 'U',
            'pos2': 'pos_type_lower',
            'strand1': 'U',
            'strand2': 'U',
            'mapq': 'uint8'},
 'schema': {'read_idx': String,
            'chrom1': Categorical,
            'pos1': pos_type,
            'chrom2': Categorical,
            'pos2': pos_type,
            'strand1': Categorical,
            'strand2': Categorical,
            'mapq': UInt8}} 
"#;

fn read_metadata_counts(pqs_dir: &str) -> Option<(u64, u64)> {
    // returns (q1_records, q0_records) if valid and >0
    let path = format!("{}/_metadata_counts", pqs_dir);

    if !std::path::Path::new(&path).exists() {
        return None;
    }

    let f = common_reader(&path);
    let rdr = BufReader::new(f);

    let mut q0: Option<u64> = None;
    let mut q1: Option<u64> = None;

    for line in rdr.lines().flatten() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        // expected: "q0_records\t123"  or "q1_records  456"
        let mut it = line.split_whitespace();
        let k = it.next().unwrap_or("");
        let v = it.next().unwrap_or("");
        if v.is_empty() {
            continue;
        }
        if k == "q0_records" {
            q0 = v.parse::<u64>().ok();
        } else if k == "q1_records" {
            q1 = v.parse::<u64>().ok();
        }
    }

    match (q1, q0) {
        (Some(q1), Some(q0)) => Some((q1, q0)),
        _ => None,
    }
}

fn write_metadata_counts(pqs_dir: &str, q0_records: u64, q1_records: u64) -> anyResult<()> {
    let mut wtr = common_writer(format!("{}/_metadata_counts", pqs_dir).as_str());
    writeln!(wtr, "q0_records\t{}", q0_records)?;
    writeln!(wtr, "q1_records\t{}", q1_records)?;
    wtr.flush()?;
    Ok(())
}

fn copy_metadata_counts(src_dir: &str, dst_dir: &str) -> anyResult<()> {
    let src = format!("{}/_metadata_counts", src_dir);
    let dst = format!("{}/_metadata_counts", dst_dir);
    if Path::new(&src).exists() {
        std::fs::copy(src, dst)?;
    }
    Ok(())
}

fn link_or_copy(source: &Path, destination: &Path) -> anyResult<()> {
    match std::fs::hard_link(source, destination) {
        Ok(()) => Ok(()),
        Err(_) => {
            std::fs::copy(source, destination)?;
            Ok(())
        }
    }
}

type BreakSegments = HashMap<String, Vec<(usize, usize, String)>>;

#[derive(Clone, Debug)]
struct EncodedBreakSegment {
    start: usize,
    stop: usize,
    output_code: u32,
}

struct CategoricalBreakMap {
    unchanged_codes: Vec<Option<u32>>,
    break_segments: Vec<Option<Vec<EncodedBreakSegment>>>,
}

impl CategoricalBreakMap {
    #[inline]
    fn remap(&self, code: u32, position: u32) -> Option<(u32, u32)> {
        let code = code as usize;
        match self.break_segments.get(code)?.as_ref() {
            Some(segments) => segments
                .iter()
                .find(|segment| {
                    position as usize >= segment.start && (position as usize) < segment.stop
                })
                .map(|segment| {
                    (
                        segment.output_code,
                        (position as usize - segment.start + 1) as u32,
                    )
                }),
            None => self
                .unchanged_codes
                .get(code)
                .copied()
                .flatten()
                .map(|output_code| (output_code, position)),
        }
    }

    #[inline]
    fn is_broken(&self, code: u32) -> bool {
        self.break_segments
            .get(code as usize)
            .is_some_and(Option::is_some)
    }
}

fn build_categorical_break_map(
    categorical: &CategoricalChunked,
    break_segments: &BreakSegments,
    output_codes: &HashMap<String, u32>,
) -> PolarsResult<CategoricalBreakMap> {
    polars_ensure!(
        categorical.null_count() == 0,
        ComputeError: "pairs-break does not support null contig identifiers"
    );

    let physical = categorical.physical();
    let rev_map = categorical.get_rev_map();
    let max_id = physical.max().unwrap_or(0) as usize;
    let mut unchanged_codes = vec![None; max_id + 1];
    let mut encoded_segments = vec![None; max_id + 1];

    for code in 0..=max_id {
        let Some(name) = rev_map.get_optional(code as u32) else {
            continue;
        };
        unchanged_codes[code] = output_codes.get(name).copied();
        if let Some(segments) = break_segments.get(name) {
            encoded_segments[code] = Some(
                segments
                    .iter()
                    .map(|(start, stop, output_name)| EncodedBreakSegment {
                        start: *start,
                        stop: *stop,
                        output_code: *output_codes
                            .get(output_name)
                            .expect("break fragment was not registered"),
                    })
                    .collect(),
            );
        }
    }

    Ok(CategoricalBreakMap {
        unchanged_codes,
        break_segments: encoded_segments,
    })
}

fn remap_pairs_parquet_shard(
    source: &Path,
    destination: &Path,
    break_segments: &BreakSegments,
) -> anyResult<()> {
    // A Cursor prevents mmap-backed arrays from retaining one file descriptor
    // per completed shard. This matters when q0 and q1 together exceed the
    // process open-file limit.
    let input = std::fs::read(source)?;
    let mut df = ParquetReader::new(Cursor::new(input))
        .set_low_memory(true)
        .read_parallel(ParallelStrategy::None)
        .finish()
        .with_context(|| format!("failed to read `{}`", source.display()))?;
    let chrom1 = df.column("chrom1")?.categorical()?;
    let chrom2 = df.column("chrom2")?.categorical()?;

    let mut output_names = Vec::new();
    for categorical in [chrom1, chrom2] {
        let physical = categorical.physical();
        let rev_map = categorical.get_rev_map();
        let max_id = physical.max().unwrap_or(0);
        for code in 0..=max_id {
            if let Some(name) = rev_map.get_optional(code) {
                output_names.push(name.to_string());
            }
        }
    }
    for segments in break_segments.values() {
        output_names.extend(
            segments
                .iter()
                .map(|(_, _, output_name)| output_name.clone()),
        );
    }
    output_names.sort_unstable();
    output_names.dedup();

    let mut builder = CategoricalChunkedBuilder::new(
        "contig".into(),
        output_names.len(),
        CategoricalOrdering::Physical,
    );
    for name in &output_names {
        builder.append_value(name);
    }
    let template = builder.finish();
    let registered_codes: Vec<u32> = template.physical().into_no_null_iter().collect();
    let output_codes: HashMap<String, u32> = output_names
        .iter()
        .cloned()
        .zip(registered_codes.iter().copied())
        .collect();
    let max_output_code = registered_codes.iter().copied().max().unwrap_or(0) as usize;
    let mut ranks = vec![usize::MAX; max_output_code + 1];
    for (rank, code) in registered_codes.iter().copied().enumerate() {
        ranks[code as usize] = rank;
    }

    let chrom1_map = build_categorical_break_map(chrom1, break_segments, &output_codes)?;
    let chrom2_map = build_categorical_break_map(chrom2, break_segments, &output_codes)?;
    let chrom1_codes = chrom1.physical();
    let chrom2_codes = chrom2.physical();
    let pos1 = df.column("pos1")?.u32()?;
    let pos2 = df.column("pos2")?.u32()?;
    let original_pos1_dtype = df.column("pos1")?.dtype().clone();
    let original_pos2_dtype = df.column("pos2")?.dtype().clone();

    let mut output_chrom1 = Vec::with_capacity(df.height());
    let mut output_chrom2 = Vec::with_capacity(df.height());
    let mut output_pos1 = Vec::with_capacity(df.height());
    let mut output_pos2 = Vec::with_capacity(df.height());

    for (((code1, code2), position1), position2) in chrom1_codes
        .into_no_null_iter()
        .zip(chrom2_codes.into_no_null_iter())
        .zip(pos1.into_no_null_iter())
        .zip(pos2.into_no_null_iter())
    {
        let broken1 = chrom1_map.is_broken(code1);
        let broken2 = chrom2_map.is_broken(code2);
        let new1 = chrom1_map.remap(code1, position1);
        let new2 = chrom2_map.remap(code2, position2);

        let (new_code1, new_pos1, new_code2, new_pos2) =
            if (broken1 || broken2) && new1.is_some() && new2.is_some() {
                let (candidate_code1, candidate_pos1) = new1.unwrap();
                let (candidate_code2, candidate_pos2) = new2.unwrap();
                if ranks[candidate_code1 as usize] <= ranks[candidate_code2 as usize] {
                    (
                        candidate_code1,
                        candidate_pos1,
                        candidate_code2,
                        candidate_pos2,
                    )
                } else {
                    (
                        candidate_code2,
                        candidate_pos2,
                        candidate_code1,
                        candidate_pos1,
                    )
                }
            } else {
                (
                    *chrom1_map.unchanged_codes[code1 as usize]
                        .as_ref()
                        .expect("input contig was not registered"),
                    position1,
                    *chrom2_map.unchanged_codes[code2 as usize]
                        .as_ref()
                        .expect("input contig was not registered"),
                    position2,
                )
            };

        output_chrom1.push(new_code1);
        output_pos1.push(new_pos1);
        output_chrom2.push(new_code2);
        output_pos2.push(new_pos2);
    }

    for (name, codes) in [("chrom1", output_chrom1), ("chrom2", output_chrom2)] {
        let physical = UInt32Chunked::from_vec(name.into(), codes);
        let categorical = unsafe {
            CategoricalChunked::from_cats_and_rev_map_unchecked(
                physical,
                template.get_rev_map().clone(),
                false,
                CategoricalOrdering::Physical,
            )
        };
        df.replace(name, categorical.into_series())?;
    }
    df.replace(
        "pos1",
        Series::new("pos1".into(), output_pos1).cast(&original_pos1_dtype)?,
    )?;
    df.replace(
        "pos2",
        Series::new("pos2".into(), output_pos2).cast(&original_pos2_dtype)?,
    )?;

    ParquetWriter::new(File::create(destination)?)
        .finish(&mut df)
        .with_context(|| format!("failed to write `{}`", destination.display()))?;
    Ok(())
}

fn categorical_contains_any(
    categorical: &CategoricalChunked,
    targets: &HashMap<String, Vec<String>>,
) -> bool {
    let physical = categorical.physical();
    let rev_map = categorical.get_rev_map();
    let max_id = physical.max().unwrap_or(0);
    (0..=max_id).any(|id| {
        rev_map
            .get_optional(id)
            .is_some_and(|name| targets.contains_key(name))
    })
}

fn duplicate_categorical_column(
    categorical: &CategoricalChunked,
    read_ids: &StringChunked,
    collapsed_contigs: &HashMap<String, Vec<String>>,
    seed: u64,
) -> PolarsResult<Series> {
    polars_ensure!(
        categorical.null_count() == 0,
        ComputeError: "pairs-dup does not support null contig identifiers"
    );

    let physical = categorical.physical();
    let rev_map = categorical.get_rev_map();
    let max_id = physical.max().unwrap_or(0) as usize;
    let mut names_by_code: Vec<Option<Vec<&str>>> = vec![None; max_id + 1];
    let mut registered_count = 0;

    for code in 0..=max_id {
        if let Some(name) = rev_map.get_optional(code as u32) {
            let choices = collapsed_contigs
                .get(name)
                .map(|values| values.iter().map(String::as_str).collect())
                .unwrap_or_else(|| vec![name]);
            registered_count += choices.len();
            names_by_code[code] = Some(choices);
        }
    }

    let mut builder = CategoricalChunkedBuilder::new(
        categorical.name().clone(),
        registered_count,
        CategoricalOrdering::Physical,
    );
    let mut choice_lengths = Vec::with_capacity(max_id + 1);
    for choices in &names_by_code {
        let len = choices.as_ref().map_or(0, Vec::len);
        choice_lengths.push(len);
        if let Some(choices) = choices {
            for choice in choices {
                builder.append_value(choice);
            }
        }
    }

    let template = builder.finish();
    let registered_codes: Vec<u32> = template.physical().into_no_null_iter().collect();
    let mut codes_by_code: Vec<Option<Vec<u32>>> = vec![None; max_id + 1];
    let mut offset = 0;
    for (code, len) in choice_lengths.into_iter().enumerate() {
        if len > 0 {
            codes_by_code[code] = Some(registered_codes[offset..offset + len].to_vec());
            offset += len;
        }
    }

    let mut output_codes = Vec::with_capacity(categorical.len());
    for (row_index, code) in physical.into_no_null_iter().enumerate() {
        let choices = codes_by_code[code as usize]
            .as_ref()
            .expect("categorical code is absent from its reverse mapping");
        let selected = if choices.len() == 1 {
            choices[0]
        } else {
            let mut hasher = XxHash64::with_seed(seed);
            read_ids.get(row_index).unwrap_or("").hash(&mut hasher);
            choices[(hasher.finish() as usize) % choices.len()]
        };
        output_codes.push(selected);
    }

    let physical = UInt32Chunked::from_vec(categorical.name().clone(), output_codes);
    let duplicated = unsafe {
        CategoricalChunked::from_cats_and_rev_map_unchecked(
            physical,
            template.get_rev_map().clone(),
            false,
            CategoricalOrdering::Physical,
        )
    };
    Ok(duplicated.into_series())
}

fn duplicate_parquet_shard(
    source: &Path,
    destination: &Path,
    collapsed_contigs: &HashMap<String, Vec<String>>,
    seed1: u64,
    seed2: u64,
) -> anyResult<()> {
    // Reading through a cursor prevents mmap-backed arrays from retaining one
    // file descriptor per completed shard until Polars releases its buffers.
    let input = std::fs::read(source)?;
    let mut df = ParquetReader::new(Cursor::new(input))
        .set_low_memory(true)
        .read_parallel(ParallelStrategy::None)
        .finish()?;
    let has_collapsed = {
        let chrom1 = df.column("chrom1")?.categorical()?;
        let chrom2 = df.column("chrom2")?.categorical()?;
        categorical_contains_any(chrom1, collapsed_contigs)
            || categorical_contains_any(chrom2, collapsed_contigs)
    };

    if !has_collapsed {
        drop(df);
        return link_or_copy(source, destination);
    }

    let duplicated_chrom1 = {
        let read_ids = df.column("read_idx")?.str()?;
        let chrom1 = df.column("chrom1")?.categorical()?;
        duplicate_categorical_column(chrom1, read_ids, collapsed_contigs, seed1)?
    };
    let duplicated_chrom2 = {
        let read_ids = df.column("read_idx")?.str()?;
        let chrom2 = df.column("chrom2")?.categorical()?;
        duplicate_categorical_column(chrom2, read_ids, collapsed_contigs, seed2)?
    };
    df.with_column(duplicated_chrom1)?;
    df.with_column(duplicated_chrom2)?;

    let mut output = File::create(destination)?;
    ParquetWriter::new(&mut output)
        .set_parallel(false)
        .finish(&mut df)?;
    Ok(())
}

fn sample_df_by_prob(mut df: DataFrame, prob: f64, seed: u64) -> PolarsResult<DataFrame> {
    if prob >= 1.0 || df.height() == 0 {
        return Ok(df);
    }
    if prob <= 0.0 {
        return Ok(df.head(Some(0)));
    }

    let p = prob.max(0.0).min(1.0);
    let mut rng = rand::rngs::SmallRng::seed_from_u64(seed);

    let mut mask: Vec<bool> = Vec::with_capacity(df.height());
    for _ in 0..df.height() {
        mask.push(rng.gen_bool(p));
    }

    let mask = BooleanChunked::from_slice("mask".into(), &mask);
    df.filter(&mask)
}

#[derive(Debug, Clone)]
pub struct PQS {
    pub file: String,
}

impl BaseTable for PQS {
    fn new(name: &String) -> PQS {
        PQS { file: name.clone() }
    }

    fn file_name(&self) -> Cow<'_, str> {
        let path = Path::new(&self.file);
        path.file_name().expect("REASON").to_string_lossy()
    }

    fn prefix(&self) -> String {
        let binding = self.file_name().to_string();
        let file_path = Path::new(&binding);
        let file_prefix = file_path.file_stem().unwrap().to_str().unwrap();

        (*file_prefix).to_string()
    }
}

impl PQS {
    pub fn is_pqs(&self) -> bool {
        let path = Path::new(&self.file);
        let mut is_pqs = false;
        if path.exists() {
            if path.is_dir() {
                if Path::new(format!("{}/q0", self.file).as_str()).exists()
                    && Path::new(format!("{}/q1", self.file).as_str()).exists()
                    && Path::new(format!("{}/_contigsizes", self.file).as_str()).exists()
                {
                    is_pqs = true;
                }
            }
        }

        return is_pqs;
    }

    pub fn to_clm_v_0_3_0(
        &self,
        min_contacts: u32,
        min_quality: u8,
        output: &String,
        output_split_contacts: bool,
        output_depth: bool,
        binsize: u32,
        threads: usize,
        disable_filter: bool,
        max_depth_ratio: f64,
        max_q0_ratio: f64,
    ) -> anyResult<()> {
        use hashbrown::HashMap;
        use std::fmt::Write;
        use twox_hash::XxHash64;

        // polars::enable_string_cache();
        unsafe {
            std::env::set_var("POLARS_MAX_THREADS", format!("{}", "1"));
        }

        let min_mapq = min_quality as u32;

        let output_prefix = crate::clm::clm_output_prefix(output).to_string();

        let files = if min_mapq == 0 {
            collect_parquet_files(format!("{}/q0", self.file).as_str())
        } else {
            collect_parquet_files(format!("{}/q1", self.file).as_str())
        };

        let mut q1_count = 0;
        let mut q0_only_count = 0;
        if min_mapq == 0 {
            if let Some((q1, q0_total)) = read_metadata_counts(self.file.as_str()) {
                q1_count = q1;
                q0_only_count = q0_total.saturating_sub(q1);
                log::info!(
                    "Loaded counts from _metadata_counts: q1_records={}, q0_total_records={}, q0_only_records={}",
                    q1_count,
                    q0_total,
                    q0_only_count
                );
            } else {
                // fallback: scan parquet
                log::info!("Scanning q0 files to calculate sampling ratio...");
                let counts: Vec<(u64, u64)> = files
                    .par_iter()
                    .map(|file| {
                        let mut lf = match LazyFrame::scan_parquet(file, ScanArgsParquet::default())
                        {
                            Ok(lf) => lf,
                            Err(_) => return (0, 0),
                        };
                        let has_mq = lf
                            .collect_schema()
                            .map(|s| s.contains("mapq"))
                            .unwrap_or(false);
                        if !has_mq {
                            return (0, 0);
                        }

                        let df = lf
                            .select([col("mapq")])
                            .collect()
                            .unwrap_or_else(|_| DataFrame::empty());
                        let mq = df.column("mapq").ok().and_then(|s| s.u8().ok());
                        if mq.is_none() {
                            return (0, 0);
                        }
                        let mq = mq.unwrap();

                        let mut c1: u64 = 0;
                        let mut c0: u64 = 0;
                        for v in mq.into_no_null_iter() {
                            if v >= 1 {
                                c1 += 1;
                            } else {
                                c0 += 1;
                            }
                        }
                        (c1, c0)
                    })
                    .collect();
                for (q1, q0) in counts {
                    q1_count += q1;
                    q0_only_count += q0;
                }
            }
        }

        let q0_sample_prob = if min_mapq == 0 && q0_only_count > 0 {
            if max_q0_ratio == 0.0 {
                1.0
            } else {
                let target = (q1_count as f64 * max_q0_ratio).min(q0_only_count as f64);
                (target / q0_only_count as f64).min(1.0)
            }
        } else {
            1.0
        };

        if min_mapq == 0 {
            log::info!(
                "Q1 count: {}, Q0-only count: {}, Sampling prob: {:.4}",
                q1_count,
                q0_only_count,
                q0_sample_prob
            );
        }

        let contigsize_file = format!("{}/_contigsizes", self.file);
        let reader = common_reader(&contigsize_file);
        let mut contigsizes = HashMap::new();
        for record in reader.lines() {
            let record = record.unwrap();
            let record = record.split("\t").collect::<Vec<&str>>();
            let contig = record.get(0).unwrap().to_string();
            let size = record.get(1).unwrap().parse::<u32>().unwrap();
            contigsizes.insert(contig, size);
        }

        let mut sorted_names: Vec<_> = contigsizes.keys().cloned().collect();
        sorted_names.sort();

        let contig_idx: HashMap<String, u32, BuildHasherDefault<XxHash64>> = sorted_names
            .iter()
            .enumerate()
            .map(|(i, k)| (k.clone(), i as u32))
            .collect();
        let idx_contig: HashMap<u32, String, BuildHasherDefault<XxHash64>> = sorted_names
            .iter()
            .enumerate()
            .map(|(i, k)| (i as u32, k.clone()))
            .collect();
        let idx_sizes: HashMap<u32, u32, BuildHasherDefault<XxHash64>> = contigsizes
            .iter()
            .map(|(k, v)| (contig_idx.get(k).unwrap().clone(), v.clone()))
            .collect();
        let idx_contig_sizes: HashMap<u32, (String, u32), BuildHasherDefault<XxHash64>> =
            contigsizes
                .iter()
                .map(|(k, v)| (contig_idx.get(k).unwrap().clone(), (k.clone(), v.clone())))
                .collect();

        let (sender, receiver) = bounded::<LazyFrame>(100);
        type FastHasher = std::hash::BuildHasherDefault<XxHash64>;
        type ShardMap = HashMap<(u32, u32), Vec<SmallIntVec>, FastHasher>;
        let num_shards = 128;
        let shards: Arc<Vec<Mutex<ShardMap>>> = Arc::new(
            (0..num_shards)
                .map(|_| {
                    Mutex::new(ShardMap::with_capacity_and_hasher(
                        2048,
                        FastHasher::default(),
                    ))
                })
                .collect(),
        );
        let contig_idx = Arc::new(contig_idx);

        files.par_iter().for_each(|file| {
            let mut lf = match LazyFrame::scan_parquet(file, ScanArgsParquet::default()) {
                Ok(lf) => lf,
                Err(_) => return,
            };

            let has_mapq = lf
                .collect_schema()
                .map(|s| s.contains("mapq"))
                .unwrap_or(false);
            let select_cols = if has_mapq {
                vec![
                    col("chrom1"),
                    col("chrom2"),
                    col("pos1"),
                    col("pos2"),
                    col("mapq"),
                ]
            } else {
                vec![col("chrom1"), col("chrom2"), col("pos1"), col("pos2")]
            };

            let df = lf
                .select(select_cols)
                .collect()
                .expect("Polars collect failed");
            if df.height() == 0 {
                return;
            }

            let c1_col = df.column("chrom1").unwrap().categorical().unwrap();
            let c2_col = df.column("chrom2").unwrap().categorical().unwrap();
            let p1_col = df.column("pos1").unwrap().u32().unwrap();
            let p2_col = df.column("pos2").unwrap().u32().unwrap();

            let mapq_col = if has_mapq {
                Some(df.column("mapq").unwrap().u8().unwrap())
            } else {
                None
            };

            let rev1 = c1_col.get_rev_map();
            let phys1_ca = c1_col.physical();
            let max_id1 = phys1_ca.max().unwrap_or(0) as usize;
            let mut lookup1 = vec![u32::MAX; max_id1 + 1];
            for i in 0..=max_id1 {
                if let Some(name) = rev1.get_optional(i as u32) {
                    if let Some(&idx) = contig_idx.get(name) {
                        lookup1[i] = idx;
                    }
                }
            }

            let rev2 = c2_col.get_rev_map();
            let phys2_ca = c2_col.physical();
            let max_id2 = phys2_ca.max().unwrap_or(0) as usize;
            let mut lookup2 = vec![u32::MAX; max_id2 + 1];
            for i in 0..=max_id2 {
                if let Some(name) = rev2.get_optional(i as u32) {
                    if let Some(&idx) = contig_idx.get(name) {
                        lookup2[i] = idx;
                    }
                }
            }

            let mut local_map: HashMap<(u32, u32), Vec<SmallIntVec>, FastHasher> =
                HashMap::with_capacity_and_hasher(1024, FastHasher::default());
            let seed = 42;
            let mut rng = rand::rngs::SmallRng::seed_from_u64(seed);
            phys1_ca
                .downcast_iter()
                .zip(phys2_ca.downcast_iter())
                .zip(p1_col.downcast_iter())
                .zip(p2_col.downcast_iter())
                .enumerate()
                .for_each(|(chunk_idx, (((c1, c2), p1), p2))| {
                    let mq_chunk = mapq_col
                        .as_ref()
                        .map(|mq| mq.downcast_iter().nth(chunk_idx).unwrap());
                    for i in 0..c1.len() {
                        if let Some(mq) = mq_chunk {
                            let m = mq.value(i);
                            if m == 0 && min_mapq == 0 {
                                if q0_sample_prob < 1.0 && !rng.gen_bool(q0_sample_prob) {
                                    continue;
                                }
                            } else if m < min_quality {
                                continue;
                            }
                        }

                        let idx1 = lookup1[c1.value(i) as usize];
                        let idx2 = lookup2[c2.value(i) as usize];
                        if idx1 != u32::MAX && idx2 != u32::MAX {
                            let key = if idx1 <= idx2 {
                                (idx1, idx2)
                            } else {
                                (idx2, idx1)
                            };
                            let val = if idx1 <= idx2 {
                                smallvec![p1.value(i), p2.value(i)]
                            } else {
                                smallvec![p2.value(i), p1.value(i)]
                            };
                            local_map.entry(key).or_default().push(val);
                        }
                    }
                });

            let mut shard_buckets: Vec<Vec<((u32, u32), Vec<SmallIntVec>)>> =
                (0..num_shards).map(|_| Vec::new()).collect();
            for (key, val) in local_map {
                let mut s = XxHash64::default();
                key.hash(&mut s);
                let shard_idx = (s.finish() % num_shards as u64) as usize;
                shard_buckets[shard_idx].push((key, val));
            }

            for (idx, bucket) in shard_buckets.into_iter().enumerate() {
                if bucket.is_empty() {
                    continue;
                }
                let mut lock = shards[idx].lock().unwrap();
                for (key, val) in bucket {
                    lock.entry(key).or_default().extend(val);
                }
            }
        });

        let mut data =
            HashMap::with_capacity_and_hasher(contig_idx.len() * 2, FastHasher::default());
        let shards = Arc::try_unwrap(shards).expect("Arc unwrap failed");
        for shard in shards {
            let inner = shard.into_inner().unwrap();
            data.extend(inner);
        }

        if output_split_contacts {
            log::info!("Calculating the distance between split contigs");
            let contacts = Contacts::new(&format!(".{}.pixels", output_prefix));
            let split_contigsizes: HashMap<u32, u32, BuildHasherDefault<XxHash64>> =
                idx_sizes.par_iter().map(|(k, v)| (*k, *v / 2)).collect();

            let writer =
                common_writer(format!("{}.split.contacts.gz", output_prefix.to_string()).as_str());
            let writer = Arc::new(Mutex::new(writer));
            data.par_iter().for_each(|(cp, vec)| {
                if vec.len() < min_contacts as usize {
                    return;
                }
                let (contig1, length1) = idx_contig_sizes.get(&cp.0).unwrap();
                let (contig2, length2) = idx_contig_sizes.get(&cp.1).unwrap();
                let res = vec
                    .iter()
                    .map(|x| {
                        let pos1 = x[0];
                        let pos2 = x[1];
                        let split_index1 = (pos1 / (length1 / 2)) as u8;
                        let split_index2 = (pos2 / (length2 / 2)) as u8;

                        (split_index1, split_index2)
                    })
                    .collect::<Vec<_>>();

                let mut contact_hash = HashMap::with_capacity(4);
                res.iter().for_each(|(split_idx1, split_idx2)| {
                    *contact_hash.entry((split_idx1, split_idx2)).or_insert(0) += 1;
                });

                let mut buffer = Vec::with_capacity(4);
                contact_hash.iter().for_each(|(cp, count)| {
                    if count >= &min_contacts {
                        buffer.push(format!(
                            "{}_{}\t{}_{}\t{}\n",
                            contig1, cp.0, contig2, cp.1, count
                        ));
                    }
                });
                let buffer = buffer.join("");
                let mut writer = writer.lock().unwrap();
                writer.write_all(buffer.as_bytes()).unwrap();
            });

            log::info!(
                "Successful output split contacts file `{}`",
                &format!("{}.split.contacts.gz", output_prefix.to_string())
            );

            drop(split_contigsizes);
        }

        if output_depth {
            log::info!("Calculating the depth of each contig");

            let mut depth: HashMap<u32, Vec<u32>> = idx_sizes
                .clone()
                .into_iter()
                .map(|(chrom, size)| {
                    let num_bins = (size / binsize as u32 + 1) as usize;
                    (chrom, vec![0; num_bins])
                })
                .collect();

            data.iter().for_each(|(cp, vec)| {
                let res = vec
                    .iter()
                    .map(|x| {
                        let pos1 = x[0];
                        let pos2 = x[1];
                        let split_index1 = (pos1 / binsize) as u32;
                        let split_index2 = (pos2 / binsize) as u32;

                        (split_index1, split_index2)
                    })
                    .collect::<Vec<_>>();

                res.iter().for_each(|(split_index1, split_index2)| {
                    if let Some(v) = depth.get_mut(&cp.0) {
                        if let Some(v) = v.get_mut(*split_index1 as usize) {
                            *v += 1;
                        }
                    }

                    if let Some(v) = depth.get_mut(&cp.1) {
                        if let Some(v) = v.get_mut(*split_index2 as usize) {
                            *v += 1;
                        }
                    }

                    // *depth.get_mut(&cp.0).unwrap().get_mut(*split_index1 as usize).unwrap() += 1;
                    // *depth.get_mut(&cp.1).unwrap().get_mut(*split_index2 as usize).unwrap() += 1;
                });
            });

            let depth: BTreeMap<_, _> = depth.into_iter().collect();
            let writer = common_writer(format!("{}.depth", output_prefix.to_string()).as_str());
            let wtr = Arc::new(Mutex::new(writer));

            depth.par_iter().for_each(|(contig, bins)| {
                let (contig, size) = idx_contig_sizes.get(contig).unwrap();

                let mut buffer = Vec::with_capacity(bins.len() * 50);
                for (bin, count) in bins.iter().enumerate() {
                    let bin_start = bin * binsize as usize;
                    let mut bin_end = bin_start + binsize as usize;

                    if bin_end > (*size).try_into().unwrap() {
                        bin_end = *size as usize;
                    }
                    if bin_start == bin_end {
                        continue;
                    }
                    buffer.extend_from_slice(
                        format!("{}\t{}\t{}\t{}\n", contig, bin_start, bin_end, count).as_bytes(),
                    );
                }
                {
                    let mut wtr = wtr.lock().unwrap();
                    wtr.write_all(&buffer).unwrap();
                }
            });

            log::info!(
                "Successful output depth file `{}`",
                &format!("{}.depth", output_prefix.to_string())
            );
        }

        let mut blacklist: HashSet<(u32, u32)> = HashSet::new();

        if !disable_filter && max_depth_ratio > 0.0 {
            log::info!("Identifying high depth regions...");

            let bin_depths: HashMap<(u32, u32), u32> = data
                .par_iter()
                .fold(
                    || HashMap::new(),
                    |mut acc: HashMap<(u32, u32), u32>, ((c1, c2), vec)| {
                        for pair in vec {
                            let pos1 = pair[0];
                            let pos2 = pair[1];
                            let bin1 = pos1 / binsize;
                            let bin2 = pos2 / binsize;

                            *acc.entry((*c1, bin1)).or_insert(0) += 1;
                            *acc.entry((*c2, bin2)).or_insert(0) += 1;
                        }
                        acc
                    },
                )
                .reduce(
                    || HashMap::new(),
                    |mut acc, part| {
                        for (k, v) in part {
                            *acc.entry(k).or_insert(0) += v;
                        }
                        acc
                    },
                );

            if !bin_depths.is_empty() {
                let mut depths: Vec<u32> = bin_depths.values().cloned().collect();
                depths.sort_unstable();
                let n = depths.len();
                let mid = n / 2;
                let median_depth = depths[mid] as f64;

                // let sum_depth: u64 = depths.iter().map(|&x| x as u64).sum();
                // let mean_depth = sum_depth as f64 / depths.len() as f64;

                // let threshold = median_depth * max_depth_ratio;

                let mut deviations: Vec<u32> = depths
                    .iter()
                    .map(|&x| (x as i64 - median_depth as i64).abs() as u32)
                    .collect();
                deviations.sort_unstable();
                let mad = deviations[n / 2] as f64;
                let min_absolute_threshold = 10.0;
                let threshold = median_depth + (max_depth_ratio * mad).max(min_absolute_threshold);
                log::info!(
                    "Median bin depth: {}, Threshold: {:.2}",
                    median_depth,
                    threshold
                );

                for (key, &depth) in bin_depths.iter() {
                    if depth as f64 > threshold {
                        blacklist.insert(*key);
                    }
                }
                log::info!(
                    "Identified {} high depth bins out of {}.",
                    blacklist.len(),
                    bin_depths.len()
                );
            }
        }

        let wtr = common_writer(output.as_str());
        let wtr = Arc::new(Mutex::new(wtr));
        let blacklist = Arc::new(blacklist);

        data.par_iter().for_each(|(cp, vec)| {
            if cp.0 == cp.1 {
                return;
            }

            let (contig1, length1) = idx_contig_sizes.get(&cp.0).unwrap();
            let (contig2, length2) = idx_contig_sizes.get(&cp.1).unwrap();

            let filtered_vec: Vec<&SmallIntVec> = if !disable_filter && !blacklist.is_empty() {
                vec.iter()
                    .filter(|pair| {
                        let bin1 = pair[0] / binsize;
                        let bin2 = pair[1] / binsize;
                        !blacklist.contains(&(cp.0, bin1)) && !blacklist.contains(&(cp.1, bin2))
                    })
                    .collect()
            } else {
                vec.iter().collect()
            };

            let count = filtered_vec.len();
            if count < min_contacts as usize {
                return;
            }

            let p1: Vec<u32> = filtered_vec.iter().map(|v| v[0]).collect();
            let p2: Vec<u32> = filtered_vec.iter().map(|v| v[1]).collect();

            let mut output_buffer = String::with_capacity(count * 50);
            let mut itoa_buf = itoa::Buffer::new();

            for i in 0..4 {
                let header = match i {
                    0 => format!("{}+ {}+\t{}\t", contig1, contig2, count),
                    1 => format!("{}+ {}-\t{}\t", contig1, contig2, count),
                    2 => format!("{}- {}+\t{}\t", contig1, contig2, count),
                    _ => format!("{}- {}-\t{}\t", contig1, contig2, count),
                };
                output_buffer.push_str(&header);

                let mut results = vec![0u32; count];
                let mut chunks_iter = results.chunks_exact_mut(8);
                let p1_chunks = p1.chunks_exact(8);
                let p2_chunks = p2.chunks_exact(8);

                for ((res_c, p1_c), p2_c) in chunks_iter.by_ref().zip(p1_chunks).zip(p2_chunks) {
                    for j in 0..8 {
                        res_c[j] = match i {
                            0 => length1.wrapping_sub(p1_c[j]).wrapping_add(p2_c[j]),
                            1 => length1
                                .wrapping_sub(p1_c[j])
                                .wrapping_add(*length2)
                                .wrapping_sub(p2_c[j]),
                            2 => p1_c[j].wrapping_add(p2_c[j]),
                            _ => p1_c[j].wrapping_add(*length2).wrapping_sub(p2_c[j]),
                        };
                    }
                }

                let rem_res = chunks_iter.into_remainder();
                let rem_p1 = p1.chunks_exact(8).remainder();
                let rem_p2 = p2.chunks_exact(8).remainder();

                for k in 0..rem_res.len() {
                    rem_res[k] = match i {
                        0 => length1.wrapping_sub(rem_p1[k]).wrapping_add(rem_p2[k]),
                        1 => length1
                            .wrapping_sub(rem_p1[k])
                            .wrapping_add(*length2)
                            .wrapping_sub(rem_p2[k]),
                        2 => rem_p1[k].wrapping_add(rem_p2[k]),
                        _ => rem_p1[k].wrapping_add(*length2).wrapping_sub(rem_p2[k]),
                    };
                }

                for (idx, val) in results.iter().enumerate() {
                    output_buffer.push_str(itoa_buf.format(*val));
                    if idx < count - 1 {
                        output_buffer.push(' ');
                    }
                }
                output_buffer.push('\n');
            }
            let mut writer_lock = wtr.lock().unwrap();
            writer_lock.write_all(output_buffer.as_bytes()).unwrap();
        });

        drop(data);
        drop(blacklist);

        {
            let mut wtr = wtr.lock().unwrap();
            wtr.flush().unwrap();
        }

        log::info!("Successful output clm file `{}`", output);

        Ok(())
    }

    pub fn to_clm(
        &self,
        min_contacts: u32,
        min_quality: u8,
        output: &String,
        output_split_contacts: bool,
        output_depth: bool,
        binsize: u32,
        threads: usize,
        disable_filter: bool,
        max_depth_ratio: f64,
        max_q0_ratio: f64,
        use_cn: bool,
    ) -> anyResult<()> {
        use hashbrown::HashMap;
        use std::fmt::Write;
        use std::sync::atomic::{AtomicU32, Ordering};
        use twox_hash::XxHash64;

        let binsize = binsize as u64;
        let min_mapq = min_quality as u32;

        let output_prefix = crate::clm::clm_output_prefix(output).to_string();

        let files = if min_mapq == 0 {
            collect_parquet_files(format!("{}/q0", self.file).as_str())
        } else {
            collect_parquet_files(format!("{}/q1", self.file).as_str())
        };

        let mut q1_count = 0;
        let mut q0_only_count = 0;
        if min_mapq == 0 {
            if let Some((q1, q0_total)) = read_metadata_counts(self.file.as_str()) {
                q1_count = q1;
                q0_only_count = q0_total.saturating_sub(q1);
                log::info!(
                    "Loaded counts from _metadata_counts: q1_records={}, q0_total_records={}, q0_only_records={}",
                    q1_count,
                    q0_total,
                    q0_only_count
                );
            } else {
                log::info!("Scanning q0 files to calculate sampling ratio...");
                (q1_count, q0_only_count) = files
                    .par_iter()
                    .map(|file| -> anyResult<(u64, u64)> {
                        let df = read_clm_shard(file, &[])
                            .with_context(|| format!("failed to read MAPQ from {}", file.display()))?;
                        let Ok(mapq) = df.column("mapq") else {
                            return Ok((0, 0));
                        };
                        let mut counts = (0, 0);
                        for value in mapq.u8()?.into_no_null_iter() {
                            if value >= 1 {
                                counts.0 += 1;
                            } else {
                                counts.1 += 1;
                            }
                        }
                        Ok(counts)
                    })
                    .try_reduce(|| (0, 0), |(a1, a0), (b1, b0)| Ok((a1 + b1, a0 + b0)))?;
            }
        }

        let q0_sample_prob = if min_mapq == 0 && q0_only_count > 0 {
            if max_q0_ratio == 0.0 {
                1.0
            } else {
                let target = (q1_count as f64 * max_q0_ratio).min(q0_only_count as f64);
                (target / q0_only_count as f64).min(1.0)
            }
        } else {
            1.0
        };

        if min_mapq == 0 {
            log::info!(
                "Q1 count: {}, Q0-only count: {}, Sampling prob: {:.4}",
                q1_count,
                q0_only_count,
                q0_sample_prob
            );
        }

        let contigsize_file = format!("{}/_contigsizes", self.file);
        let reader = common_reader(&contigsize_file);
        let mut raw_contigsizes = HashMap::new();
        for record in reader.lines() {
            let record = record.unwrap();
            let record = record.split("\t").collect::<Vec<&str>>();
            let contig = record.get(0).unwrap().to_string();
            let size = record.get(1).unwrap().parse::<u64>().unwrap();
            raw_contigsizes.insert(contig, size);
        }

        let copy_numbers: std::collections::HashMap<String, usize> = if use_cn {
            load_cn_info(&self.file)?
        } else {
            std::collections::HashMap::new()
        };
        let mut contigsizes = raw_contigsizes.clone();
        for (source, &copy_number) in &copy_numbers {
            let source_length = raw_contigsizes.get(source).copied().ok_or_else(|| {
                anyhow::anyhow!(
                    "contig {:?} from {}/{} is absent from _contigsizes",
                    source,
                    self.file,
                    CN_INFO_FILE
                )
            })?;
            for copy_index in 2..=copy_number {
                let duplicate = copy_name(source, copy_index);
                if contigsizes
                    .insert(duplicate.clone(), source_length)
                    .is_some()
                {
                    bail!(
                        "generated duplicate contig {:?} from {}/{} conflicts with an existing contig",
                        duplicate,
                        self.file,
                        CN_INFO_FILE
                    );
                }
            }
        }

        let mut sorted_names: Vec<_> = contigsizes.keys().cloned().collect();
        sorted_names.sort();

        let contig_idx: HashMap<String, u32, BuildHasherDefault<XxHash64>> = sorted_names
            .iter()
            .enumerate()
            .map(|(i, k)| (k.clone(), i as u32))
            .collect();
        let idx_contig: HashMap<u32, String, BuildHasherDefault<XxHash64>> = sorted_names
            .iter()
            .enumerate()
            .map(|(i, k)| (i as u32, k.clone()))
            .collect();
        let contig_lengths: Vec<u64> = sorted_names.iter().map(|name| contigsizes[name]).collect();
        let idx_contig_sizes: HashMap<u32, (String, u64), BuildHasherDefault<XxHash64>> =
            contigsizes
                .iter()
                .map(|(k, v)| (contig_idx.get(k).unwrap().clone(), (k.clone(), v.clone())))
                .collect();
        let copy_indices: std::collections::HashMap<u32, Vec<u32>> = raw_contigsizes
            .keys()
            .map(|source| {
                let source_idx = *contig_idx.get(source).unwrap();
                let copy_number = copy_numbers.get(source).copied().unwrap_or(1);
                let copies = (1..=copy_number)
                    .map(|copy_index| *contig_idx.get(&copy_name(source, copy_index)).unwrap())
                    .collect();
                (source_idx, copies)
            })
            .collect();
        let mut raw_source_indices = raw_contigsizes
            .keys()
            .map(|source| *contig_idx.get(source).unwrap())
            .collect::<Vec<_>>();
        raw_source_indices.sort_unstable();

        let compute_depth = output_depth || (!disable_filter && max_depth_ratio > 0.0);
        let mut depth_offsets = Vec::with_capacity(if compute_depth { contig_lengths.len() } else { 0 });
        let mut depth_num_bins = Vec::with_capacity(if compute_depth { contig_lengths.len() } else { 0 });
        let mut total_bins = 0usize;
        if compute_depth {
            for &size in &contig_lengths {
                let bins = (size / binsize + 1) as usize;
                depth_offsets.push(total_bins);
                depth_num_bins.push(bins);
                total_bins = total_bins
                    .checked_add(bins)
                    .context("pairs2clm depth bin array exceeds addressable memory")?;
            }
        }
        let max_contig_length = contig_lengths.iter().copied().max().unwrap_or(0);
        let use_u32_contacts = max_contig_length <= (u32::MAX as u64) / 2;
        let fast_bin_div = if compute_depth {
            FastDivU32::new(binsize as u32)
        } else {
            FastDivU32::new(1)
        };
        let need_mapq = min_mapq > 1 || (min_mapq == 0 && q0_sample_prob < 1.0);
        let num_shards = 128usize;

        enum ClmShards {
            U32(Vec<Vec<Contact32>>),
            U64(Vec<Vec<Contact>>),
        }

        let worker_count = threads.max(1).min(files.len().max(1));
        let next_file = AtomicUsize::new(0);
        let aborted = std::sync::atomic::AtomicBool::new(false);
        let first_error: Mutex<Option<anyhow::Error>> = Mutex::new(None);
        let mut worker_depths: Vec<Vec<u32>> = Vec::with_capacity(worker_count);
        let mut worker_cis: Vec<HashMap<(u32, u8, u8), u32>> = Vec::with_capacity(worker_count);
        let mut worker_shards_u32: Vec<Vec<Vec<Contact32>>> = Vec::new();
        let mut worker_shards_u64: Vec<Vec<Vec<Contact>>> = Vec::new();

        let worker_results: Vec<(
            Vec<u32>,
            HashMap<(u32, u8, u8), u32>,
            Vec<Vec<Contact32>>,
            Vec<Vec<Contact>>,
        )> = thread::scope(|scope| {
            let handles: Vec<_> = (0..worker_count)
                .map(|_| {
                    scope.spawn(|| {
                        let mut local_depth = if compute_depth {
                            vec![0u32; total_bins]
                        } else {
                            Vec::new()
                        };
                        let mut local_cis_splits: HashMap<(u32, u8, u8), u32> = HashMap::new();
                        let mut worker_use_u32 = use_u32_contacts;
                        let mut local_u32 = if worker_use_u32 {
                            vec![Vec::<Contact32>::new(); num_shards]
                        } else {
                            Vec::new()
                        };
                        let mut local_u64 = if !worker_use_u32 {
                            vec![Vec::<Contact>::new(); num_shards]
                        } else {
                            Vec::new()
                        };

                        let mut lookup1 = Vec::<u32>::new();
                        let mut lookup2 = Vec::<u32>::new();

                        loop {
                            if aborted.load(Ordering::Relaxed) {
                                break;
                            }
                            let file_idx = next_file.fetch_add(1, Ordering::Relaxed);
                            if file_idx >= files.len() {
                                break;
                            }
                            let file = &files[file_idx];
                            let mut rng = rand::rngs::SmallRng::seed_from_u64(42);
                            let step = for_each_pqs_row_group(
                                file,
                                &["chrom1", "chrom2", "pos1", "pos2"],
                                need_mapq,
                                |mut df| -> anyResult<()> {
                                    df.align_chunks();
                                    let c1_col = df.column("chrom1")?.categorical()?;
                                    let c2_col = df.column("chrom2")?.categorical()?;
                                    let p1_series = df.column("pos1")?;
                                    let p2_series = df.column("pos2")?;
                                    let mapq_col = if need_mapq {
                                        df.column("mapq").ok().map(Column::u8).transpose()?
                                    } else {
                                        None
                                    };

                                    let build_lookup =
                                        |cat: &CategoricalChunked, lookup: &mut Vec<u32>| {
                                            let rev = cat.get_rev_map();
                                            let max_id = cat.physical().max().unwrap_or(0) as usize;
                                            lookup.clear();
                                            lookup.resize(max_id + 1, u32::MAX);
                                            for i in 0..=max_id {
                                                if let Some(name) = rev.get_optional(i as u32) {
                                                    if let Some(&idx) = contig_idx.get(name) {
                                                        lookup[i] = idx;
                                                    }
                                                }
                                            }
                                        };
                                    build_lookup(c1_col, &mut lookup1);
                                    build_lookup(c2_col, &mut lookup2);

                                    let phys1_ca = c1_col.physical();
                                    let phys2_ca = c2_col.physical();

                                    macro_rules! record_pair {
                                        ($idx1:expr, $idx2:expr, $pos1_u64:expr, $pos2_u64:expr, $pos_is_u32:expr) => {{
                                            let idx1 = $idx1;
                                            let idx2 = $idx2;
                                            if compute_depth {
                                                let b1 = if $pos_is_u32 {
                                                    fast_bin_div.div($pos1_u64 as u32) as usize
                                                } else {
                                                    ($pos1_u64 / binsize) as usize
                                                };
                                                let i1 = idx1 as usize;
                                                if b1 < depth_num_bins[i1] {
                                                    let cell = &mut local_depth[depth_offsets[i1] + b1];
                                                    *cell = cell.wrapping_add(1);
                                                }
                                                let b2 = if $pos_is_u32 {
                                                    fast_bin_div.div($pos2_u64 as u32) as usize
                                                } else {
                                                    ($pos2_u64 / binsize) as usize
                                                };
                                                let i2 = idx2 as usize;
                                                if b2 < depth_num_bins[i2] {
                                                    let cell = &mut local_depth[depth_offsets[i2] + b2];
                                                    *cell = cell.wrapping_add(1);
                                                }
                                            }
                                            if idx1 == idx2 {
                                                if output_split_contacts {
                                                    let half = contig_lengths[idx1 as usize] / 2;
                                                    let split1 =
                                                        ($pos1_u64).checked_div(half).unwrap_or(0) as u8;
                                                    let split2 =
                                                        ($pos2_u64).checked_div(half).unwrap_or(0) as u8;
                                                    *local_cis_splits
                                                        .entry((idx1, split1, split2))
                                                        .or_insert(0u32) += 1;
                                                }
                                            } else {
                                                let (fc1, fp1, fc2, fp2) = if idx1 <= idx2 {
                                                    (idx1, $pos1_u64, idx2, $pos2_u64)
                                                } else {
                                                    (idx2, $pos2_u64, idx1, $pos1_u64)
                                                };
                                                let shard_idx = fast_pair_shard(fc1, fc2, num_shards);
                                                if worker_use_u32 {
                                                    if !$pos_is_u32
                                                        && (fp1 > u32::MAX as u64
                                                            || fp2 > u32::MAX as u64)
                                                    {
                                                        worker_use_u32 = false;
                                                        local_u64 = local_u32
                                                            .drain(..)
                                                            .map(|bucket| {
                                                                bucket
                                                                    .into_iter()
                                                                    .map(|c| Contact {
                                                                        c1: c.c1,
                                                                        c2: c.c2,
                                                                        p1: u64::from(c.p1),
                                                                        p2: u64::from(c.p2),
                                                                    })
                                                                    .collect()
                                                            })
                                                            .collect();
                                                        local_u64[shard_idx].push(Contact {
                                                            c1: fc1,
                                                            c2: fc2,
                                                            p1: fp1,
                                                            p2: fp2,
                                                        });
                                                    } else {
                                                        local_u32[shard_idx].push(Contact32 {
                                                            c1: fc1,
                                                            c2: fc2,
                                                            p1: fp1 as u32,
                                                            p2: fp2 as u32,
                                                        });
                                                    }
                                                } else {
                                                    local_u64[shard_idx].push(Contact {
                                                        c1: fc1,
                                                        c2: fc2,
                                                        p1: fp1,
                                                        p2: fp2,
                                                    });
                                                }
                                            }
                                        }};
                                    }

                                    macro_rules! load_coordinate_chunks {
                                        ($p1_col:expr, $p2_col:expr, $pos_is_u32:expr) => {{
                                            let mut mapq_chunks =
                                                mapq_col.map(|mq| mq.downcast_iter());
                                            for (((c1, c2), p1), p2) in phys1_ca
                                                .downcast_iter()
                                                .zip(phys2_ca.downcast_iter())
                                                .zip($p1_col.downcast_iter())
                                                .zip($p2_col.downcast_iter())
                                            {
                                                let mq_chunk = mapq_chunks
                                                    .as_mut()
                                                    .map(|chunks| chunks.next().unwrap());
                                                let c1s = c1.values().as_slice();
                                                let c2s = c2.values().as_slice();
                                                let p1s = p1.values().as_slice();
                                                let p2s = p2.values().as_slice();
                                                if let Some(mq) = mq_chunk {
                                                    let mqs = mq.values().as_slice();
                                                    if min_mapq == 0 {
                                                        for i in 0..c1s.len() {
                                                            let m = mqs[i];
                                                            if m == 0
                                                                && q0_sample_prob < 1.0
                                                                && !rng.gen_bool(q0_sample_prob)
                                                            {
                                                                continue;
                                                            }
                                                            let idx1 = lookup1[c1s[i] as usize];
                                                            let idx2 = lookup2[c2s[i] as usize];
                                                            if idx1 != u32::MAX
                                                                && idx2 != u32::MAX
                                                            {
                                                                record_pair!(
                                                                    idx1,
                                                                    idx2,
                                                                    p1s[i] as u64,
                                                                    p2s[i] as u64,
                                                                    $pos_is_u32
                                                                );
                                                            }
                                                        }
                                                    } else {
                                                        for i in 0..c1s.len() {
                                                            if mqs[i] < min_quality {
                                                                continue;
                                                            }
                                                            let idx1 = lookup1[c1s[i] as usize];
                                                            let idx2 = lookup2[c2s[i] as usize];
                                                            if idx1 != u32::MAX
                                                                && idx2 != u32::MAX
                                                            {
                                                                record_pair!(
                                                                    idx1,
                                                                    idx2,
                                                                    p1s[i] as u64,
                                                                    p2s[i] as u64,
                                                                    $pos_is_u32
                                                                );
                                                            }
                                                        }
                                                    }
                                                } else {
                                                    for i in 0..c1s.len() {
                                                        let idx1 = lookup1[c1s[i] as usize];
                                                        let idx2 = lookup2[c2s[i] as usize];
                                                        if idx1 != u32::MAX && idx2 != u32::MAX {
                                                            record_pair!(
                                                                idx1,
                                                                idx2,
                                                                p1s[i] as u64,
                                                                p2s[i] as u64,
                                                                $pos_is_u32
                                                            );
                                                        }
                                                    }
                                                }
                                            }
                                        }};
                                    }

                                    match (p1_series.dtype(), p2_series.dtype()) {
                                        (DataType::UInt32, DataType::UInt32) => {
                                            load_coordinate_chunks!(
                                                p1_series.u32().unwrap(),
                                                p2_series.u32().unwrap(),
                                                true
                                            )
                                        }
                                        (DataType::UInt32, DataType::UInt64) => {
                                            load_coordinate_chunks!(
                                                p1_series.u32().unwrap(),
                                                p2_series.u64().unwrap(),
                                                false
                                            )
                                        }
                                        (DataType::UInt64, DataType::UInt32) => {
                                            load_coordinate_chunks!(
                                                p1_series.u64().unwrap(),
                                                p2_series.u32().unwrap(),
                                                false
                                            )
                                        }
                                        (DataType::UInt64, DataType::UInt64) => {
                                            load_coordinate_chunks!(
                                                p1_series.u64().unwrap(),
                                                p2_series.u64().unwrap(),
                                                false
                                            )
                                        }
                                        (p1_dtype, p2_dtype) => {
                                            log::error!(
                                                "Unsupported coordinate types in {}: pos1={}, pos2={}; expected UInt32 or UInt64",
                                                file.display(),
                                                p1_dtype,
                                                p2_dtype
                                            );
                                            return Ok(());
                                        }
                                    }
                                    Ok(())
                                },
                            )
                            .with_context(|| format!("failed to read PQS shard {}", file.display()));

                            if let Err(err) = step {
                                aborted.store(true, Ordering::Relaxed);
                                let mut guard = first_error.lock().unwrap();
                                if guard.is_none() {
                                    *guard = Some(err);
                                }
                                break;
                            }
                        }

                        (local_depth, local_cis_splits, local_u32, local_u64)
                    })
                })
                .collect();
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        if let Some(err) = first_error.into_inner().unwrap() {
            return Err(err);
        }

        let all_u32 = worker_results.iter().all(|(_, _, _, su64)| su64.is_empty());
        for (d, cis, su32, su64) in worker_results {
            if compute_depth {
                worker_depths.push(d);
            }
            if !cis.is_empty() {
                worker_cis.push(cis);
            }
            if all_u32 {
                worker_shards_u32.push(su32);
            } else if !su64.is_empty() {
                worker_shards_u64.push(su64);
            } else if !su32.is_empty() {
                worker_shards_u64.push(
                    su32.into_iter()
                        .map(|bucket| {
                            bucket
                                .into_iter()
                                .map(|c| Contact {
                                    c1: c.c1,
                                    c2: c.c2,
                                    p1: u64::from(c.p1),
                                    p2: u64::from(c.p2),
                                })
                                .collect()
                        })
                        .collect(),
                );
            }
        }

        let depth: Vec<u32> = if compute_depth {
            let mut merged = worker_depths
                .pop()
                .unwrap_or_else(|| vec![0u32; total_bins]);
            for part in worker_depths {
                for (dst, src) in merged.iter_mut().zip(part) {
                    *dst = dst.wrapping_add(src);
                }
            }
            merged
        } else {
            Vec::new()
        };

        let mut cis_split_counts: HashMap<(u32, u8, u8), u32> = HashMap::new();
        for part in worker_cis {
            for (key, count) in part {
                *cis_split_counts.entry(key).or_insert(0u32) += count;
            }
        }

        log::info!("Sorting contacts per shard...");
        let sort_started = Instant::now();
        let shards = if all_u32 {
            let mut per_shard_parts: Vec<Vec<Vec<Contact32>>> =
                (0..num_shards).map(|_| Vec::with_capacity(worker_shards_u32.len())).collect();
            for mut worker_vec in worker_shards_u32 {
                for (shard_idx, bucket) in worker_vec.drain(..).enumerate() {
                    if !bucket.is_empty() {
                        per_shard_parts[shard_idx].push(bucket);
                    }
                }
            }
            let merged_sorted: Vec<Vec<Contact32>> = per_shard_parts
                .into_par_iter()
                .map(|mut parts| {
                    let mut combined = if parts.len() == 1 {
                        parts.pop().unwrap()
                    } else {
                        let total: usize = parts.iter().map(Vec::len).sum();
                        let mut out = Vec::with_capacity(total);
                        for part in parts {
                            out.extend(part);
                        }
                        out
                    };
                    combined.sort_unstable_by(|left, right| {
                        (left.c1, left.c2).cmp(&(right.c1, right.c2))
                    });
                    combined
                })
                .collect();
            ClmShards::U32(merged_sorted)
        } else {
            let mut per_shard_parts: Vec<Vec<Vec<Contact>>> =
                (0..num_shards).map(|_| Vec::with_capacity(worker_shards_u64.len())).collect();
            for mut worker_vec in worker_shards_u64 {
                for (shard_idx, bucket) in worker_vec.drain(..).enumerate() {
                    if !bucket.is_empty() {
                        per_shard_parts[shard_idx].push(bucket);
                    }
                }
            }
            let merged_sorted: Vec<Vec<Contact>> = per_shard_parts
                .into_par_iter()
                .map(|mut parts| {
                    let mut combined = if parts.len() == 1 {
                        parts.pop().unwrap()
                    } else {
                        let total: usize = parts.iter().map(Vec::len).sum();
                        let mut out = Vec::with_capacity(total);
                        for part in parts {
                            out.extend(part);
                        }
                        out
                    };
                    combined.sort_unstable_by(|left, right| {
                        (left.c1, left.c2).cmp(&(right.c1, right.c2))
                    });
                    combined
                })
                .collect();
            ClmShards::U64(merged_sorted)
        };
        log::info!(
            "pairs2clm shard sorting completed in {:.3} s.",
            sort_started.elapsed().as_secs_f64()
        );

        if output_depth {
            let writer = common_writer(format!("{}.depth", output_prefix).as_str());
            let wtr = Arc::new(Mutex::new(writer));

            raw_source_indices.par_iter().for_each(|&source_idx| {
                let offset = depth_offsets[source_idx as usize];
                let num_bins = depth_num_bins[source_idx as usize];
                let source_size = contig_lengths[source_idx as usize] as usize;
                let copies = copy_indices.get(&source_idx).unwrap();
                let mut buffers = (0..copies.len())
                    .map(|_| Vec::with_capacity(num_bins * 32))
                    .collect::<Vec<_>>();
                let mut itoa_buf = itoa::Buffer::new();
                for bin in 0..num_bins {
                    let count = depth[offset + bin];
                    let bin_start = bin * binsize as usize;
                    let bin_end = (bin_start + binsize as usize).min(source_size);
                    if bin_start == bin_end {
                        continue;
                    }
                    let quotient = count as usize / copies.len();
                    let remainder = count as usize % copies.len();
                    for (copy_offset, &copy_idx) in copies.iter().enumerate() {
                        let copy_count = quotient + usize::from(copy_offset < remainder);
                        let copy_name = &sorted_names[copy_idx as usize];
                        append_depth_line(
                            &mut buffers[copy_offset],
                            &mut itoa_buf,
                            copy_name,
                            bin_start,
                            bin_end,
                            copy_count,
                        );
                    }
                }
                for buffer in buffers {
                    if buffer.is_empty() {
                        continue;
                    }
                    let mut wtr = wtr.lock().unwrap();
                    wtr.write_all(&buffer).unwrap();
                }
            });

            log::info!(
                "Successful output depth file `{}`",
                &format!("{}.depth", output_prefix)
            );
        }

        let mut blacklist_bits: Vec<u64> = Vec::new();
        let mut contig_has_blacklist: Vec<bool> = Vec::new();
        let mut blacklist_count = 0usize;

        if !disable_filter && max_depth_ratio > 0.0 {
            log::info!("Identifying high depth regions...");
            let mut depths: Vec<u32> = depth.iter().copied().filter(|&val| val > 0).collect();

            if !depths.is_empty() {
                depths.sort_unstable();
                let n = depths.len();
                let median_depth = depths[n / 2] as f64;

                let mut deviations: Vec<u32> = depths
                    .iter()
                    .map(|&x| (x as i64 - median_depth as i64).abs() as u32)
                    .collect();
                deviations.sort_unstable();
                let mad = deviations[n / 2] as f64;
                let min_absolute_threshold = 10.0;
                let threshold = median_depth + (max_depth_ratio * mad).max(min_absolute_threshold);
                log::info!(
                    "Median bin depth: {}, Threshold: {:.2}",
                    median_depth,
                    threshold
                );

                blacklist_bits = vec![0u64; total_bins.div_ceil(64)];
                contig_has_blacklist = vec![false; contig_lengths.len()];
                for c in 0..contig_lengths.len() {
                    let offset = depth_offsets[c];
                    let num_bins = depth_num_bins[c];
                    let mut has_any = false;
                    for b in 0..num_bins {
                        if depth[offset + b] as f64 > threshold {
                            let idx = offset + b;
                            blacklist_bits[idx >> 6] |= 1u64 << (idx & 63);
                            has_any = true;
                            blacklist_count += 1;
                        }
                    }
                    contig_has_blacklist[c] = has_any;
                }
                log::info!(
                    "Identified {} high depth bins out of {}.",
                    blacklist_count,
                    n
                );
            }
        }
        drop(depth);

        let output_started = Instant::now();
        let write_split_count = |out: &mut dyn std::io::Write, c1, c2,
                                 (s_idx1, s_idx2): (u8, u8), count: u32| -> std::io::Result<()> {
            if count < min_contacts {
                return Ok(());
            }
            let scope = 0x5350_4c49_5400_0000u64 ^ ((s_idx1 as u64) << 8) ^ s_idx2 as u64;
            let copies = expanded_copy_pairs(c1, c2, &copy_indices, scope);
            let quotient = count as usize / copies.len();
            let remainder = count as usize % copies.len();
            for (offset, (copy1, copy2)) in copies.into_iter().enumerate() {
                let copy_count = quotient + usize::from(offset < remainder);
                if copy_count > 0 {
                    writeln!(
                        out, "{}_{}\t{}_{}\t{}",
                        sorted_names[copy1 as usize], s_idx1,
                        sorted_names[copy2 as usize], s_idx2, copy_count
                    )?;
                }
            }
            Ok(())
        };
        let split_writer = if output_split_contacts {
            let mut w = BufWriter::new(common_writer(&format!("{output_prefix}.split.contacts.gz")));
            for ((id, split1, split2), count) in cis_split_counts {
                if count >= min_contacts && contig_lengths[id as usize] < 2 {
                    bail!(
                        "Cannot split contig {:?} shorter than two bases",
                        sorted_names[id as usize]
                    );
                }
                write_split_count(&mut w, id, id, (split1, split2), count)?;
            }
            Some(Arc::new(Mutex::new(w)))
        } else {
            None
        };

        let total_output_threads = threads.max(1);
        let requested_compression_threads = if output.ends_with(".clmb") {
            std::env::var("CPHASING_IO_THREADS")
                .ok()
                .and_then(|value| value.parse::<usize>().ok())
                .unwrap_or(4)
        } else {
            0
        };
        let compression_threads = if total_output_threads == 1 {
            0
        } else {
            requested_compression_threads.min(total_output_threads - 1)
        };
        let generation_threads = total_output_threads - compression_threads;

        let clmb_writer = if output.ends_with(".clmb") {
            log::info!(
                "CLMB output thread budget: {} generation + {} compression = {} total.",
                generation_threads,
                compression_threads,
                total_output_threads
            );
            Some(Arc::new(Mutex::new(
                ClmbWriter::create_with_compression_threads(
                    output,
                    &sorted_names,
                    CLMB_DEFAULT_BLOCK_SIZE,
                    None,
                    None,
                    compression_threads,
                )?,
            )))
        } else {
            None
        };
        let text_writer = if clmb_writer.is_none() {
            Some(Arc::new(Mutex::new(common_writer(output.as_str()))))
        } else {
            None
        };
        let has_blacklist = !disable_filter && blacklist_count > 0;
        let is_blacklisted = |c: u32, bin: usize| -> bool {
            let ci = c as usize;
            if bin >= depth_num_bins[ci] {
                return false;
            }
            let idx = depth_offsets[ci] + bin;
            ((blacklist_bits[idx >> 6] >> (idx & 63)) & 1) != 0
        };

        log::info!("Generating final .clm output from sorted shards...");
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(generation_threads)
            .build()
            .unwrap();

        pool.install(|| match shards {
            ClmShards::U32(shards_u32) => {
                shards_u32.into_par_iter().for_each_init(
                    || {
                        clmb_writer
                            .as_ref()
                            .map(|writer| ClmbBatchWriter::new(writer, CLMB_DEFAULT_BLOCK_SIZE))
                    },
                    |clmb_batch, shard_contacts| {
                        if shard_contacts.is_empty() {
                            return;
                        }

                        let mut local_split_buf = Vec::with_capacity(256 * 1024);
                        let mut local_clm_buf = Vec::with_capacity(1024 * 1024);
                        let mut filtered_buf: Vec<Contact32> = Vec::new();
                        let mut distances_u32: Vec<u32> = Vec::new();
                        let mut distances_u64: Vec<u64> = Vec::new();
                        let mut itoa_buf = itoa::Buffer::new();

                        let mut i = 0;
                        while i < shard_contacts.len() {
                            let start_idx = i;
                            let c1 = shard_contacts[start_idx].c1;
                            let c2 = shard_contacts[start_idx].c2;

                            while i < shard_contacts.len()
                                && shard_contacts[i].c1 == c1
                                && shard_contacts[i].c2 == c2
                            {
                                i += 1;
                            }
                            let group = &shard_contacts[start_idx..i];
                            let length1 = contig_lengths[c1 as usize];
                            let length2 = contig_lengths[c2 as usize];

                            if output_split_contacts && group.len() >= min_contacts as usize {
                                let half1 = (length1 / 2) as u32;
                                let half2 = (length2 / 2) as u32;
                                let mut counts3x3 = [0u32; 9];
                                let mut overflow: Option<HashMap<(u8, u8), u32>> = None;
                                for contact in group {
                                    let split1 = (contact.p1 / half1) as u8;
                                    let split2 = (contact.p2 / half2) as u8;
                                    if split1 < 3 && split2 < 3 {
                                        counts3x3[(split1 as usize) * 3 + (split2 as usize)] += 1;
                                    } else {
                                        *overflow
                                            .get_or_insert_with(HashMap::new)
                                            .entry((split1, split2))
                                            .or_insert(0) += 1;
                                    }
                                }
                                for s1 in 0..3u8 {
                                    for s2 in 0..3u8 {
                                        let count = counts3x3[(s1 as usize) * 3 + (s2 as usize)];
                                        if count > 0 {
                                            write_split_count(
                                                &mut local_split_buf,
                                                c1,
                                                c2,
                                                (s1, s2),
                                                count,
                                            )
                                            .unwrap();
                                        }
                                    }
                                }
                                if let Some(ov) = overflow {
                                    for (splits, count) in ov {
                                        write_split_count(
                                            &mut local_split_buf,
                                            c1,
                                            c2,
                                            splits,
                                            count,
                                        )
                                        .unwrap();
                                    }
                                }
                            }

                            let active_group: &[Contact32] = if has_blacklist
                                && (contig_has_blacklist[c1 as usize]
                                    || contig_has_blacklist[c2 as usize])
                            {
                                filtered_buf.clear();
                                let check1 = contig_has_blacklist[c1 as usize];
                                let check2 = contig_has_blacklist[c2 as usize];
                                for &contact in group {
                                    if check1 && is_blacklisted(c1, fast_bin_div.div(contact.p1) as usize) {
                                        continue;
                                    }
                                    if check2 && is_blacklisted(c2, fast_bin_div.div(contact.p2) as usize) {
                                        continue;
                                    }
                                    filtered_buf.push(contact);
                                }
                                &filtered_buf
                            } else {
                                group
                            };

                            let count = active_group.len();
                            if count < min_contacts as usize {
                                continue;
                            }

                            let copy_pairs = expanded_copy_pairs(
                                c1,
                                c2,
                                &copy_indices,
                                0x434c_4d00_0000_0000,
                            );
                            let quotient = count / copy_pairs.len();
                            let remainder = count % copy_pairs.len();
                            let l1 = length1 as u32;
                            let l2 = length2 as u32;
                            let max_p_sum = active_group
                                .iter()
                                .map(|c| u64::from(c.p1).max(u64::from(c.p2)))
                                .max()
                                .unwrap_or(0);
                            let fits_u32 =
                                length1.saturating_add(length2).max(max_p_sum.saturating_mul(2))
                                    <= u32::MAX as u64;

                            for orientation in 0..4u8 {
                                if fits_u32 {
                                    distances_u32.clear();
                                    distances_u32.reserve(count);
                                    match orientation {
                                        0 => {
                                            for c in active_group {
                                                distances_u32
                                                    .push(l1.saturating_sub(c.p1).saturating_add(c.p2));
                                            }
                                        }
                                        1 => {
                                            for c in active_group {
                                                distances_u32.push(
                                                    l1.saturating_sub(c.p1)
                                                        .saturating_add(l2)
                                                        .saturating_sub(c.p2),
                                                );
                                            }
                                        }
                                        2 => {
                                            for c in active_group {
                                                distances_u32.push(c.p1.saturating_add(c.p2));
                                            }
                                        }
                                        _ => {
                                            for c in active_group {
                                                distances_u32.push(
                                                    c.p1.saturating_add(l2).saturating_sub(c.p2),
                                                );
                                            }
                                        }
                                    }
                                    shuffled_distances_in_place(
                                        &mut distances_u32,
                                        c1,
                                        c2,
                                        orientation,
                                    );
                                    let mut distance_offset = 0usize;
                                    for (copy_offset, &(copy1, copy2)) in
                                        copy_pairs.iter().enumerate()
                                    {
                                        let copy_count =
                                            quotient + usize::from(copy_offset < remainder);
                                        if copy_count == 0 {
                                            continue;
                                        }
                                        let copy_end = distance_offset + copy_count;
                                        let slice = &distances_u32[distance_offset..copy_end];
                                        distance_offset = copy_end;
                                        if let Some(batch) = clmb_batch.as_mut() {
                                            batch
                                                .write_record_u32(
                                                    encode_endpoint(
                                                        copy1,
                                                        ((orientation >> 1) & 1) as u8,
                                                    )
                                                    .unwrap(),
                                                    encode_endpoint(copy2, (orientation & 1) as u8)
                                                        .unwrap(),
                                                    slice,
                                                )
                                                .unwrap();
                                        } else {
                                            let sign1 = if orientation & 2 == 0 { b'+' } else { b'-' };
                                            let sign2 = if orientation & 1 == 0 { b'+' } else { b'-' };
                                            local_clm_buf
                                                .extend_from_slice(sorted_names[copy1 as usize].as_bytes());
                                            local_clm_buf.push(sign1);
                                            local_clm_buf.push(b' ');
                                            local_clm_buf
                                                .extend_from_slice(sorted_names[copy2 as usize].as_bytes());
                                            local_clm_buf.push(sign2);
                                            local_clm_buf.push(b'\t');
                                            local_clm_buf.extend_from_slice(
                                                itoa_buf.format(copy_count).as_bytes(),
                                            );
                                            local_clm_buf.push(b'\t');
                                            for (di, &dist) in slice.iter().enumerate() {
                                                if di > 0 {
                                                    local_clm_buf.push(b' ');
                                                }
                                                local_clm_buf.extend_from_slice(
                                                    itoa_buf.format(dist).as_bytes(),
                                                );
                                            }
                                            local_clm_buf.push(b'\n');
                                        }
                                    }
                                    debug_assert_eq!(distance_offset, count);
                                } else {
                                    distances_u64.clear();
                                    distances_u64.reserve(count);
                                    for c in active_group {
                                        let cp1 = u64::from(c.p1);
                                        let cp2 = u64::from(c.p2);
                                        let d = match orientation {
                                            0 => length1.saturating_sub(cp1).saturating_add(cp2),
                                            1 => length1
                                                .saturating_sub(cp1)
                                                .saturating_add(length2)
                                                .saturating_sub(cp2),
                                            2 => cp1.saturating_add(cp2),
                                            _ => cp1.saturating_add(length2).saturating_sub(cp2),
                                        };
                                        distances_u64.push(d);
                                    }
                                    shuffled_distances_in_place(
                                        &mut distances_u64,
                                        c1,
                                        c2,
                                        orientation,
                                    );
                                    let mut distance_offset = 0usize;
                                    for (copy_offset, &(copy1, copy2)) in
                                        copy_pairs.iter().enumerate()
                                    {
                                        let copy_count =
                                            quotient + usize::from(copy_offset < remainder);
                                        if copy_count == 0 {
                                            continue;
                                        }
                                        let copy_end = distance_offset + copy_count;
                                        let slice = &distances_u64[distance_offset..copy_end];
                                        distance_offset = copy_end;
                                        if let Some(batch) = clmb_batch.as_mut() {
                                            batch
                                                .write_record_slice(
                                                    encode_endpoint(
                                                        copy1,
                                                        ((orientation >> 1) & 1) as u8,
                                                    )
                                                    .unwrap(),
                                                    encode_endpoint(copy2, (orientation & 1) as u8)
                                                        .unwrap(),
                                                    slice,
                                                )
                                                .unwrap();
                                        } else {
                                            let sign1 = if orientation & 2 == 0 { b'+' } else { b'-' };
                                            let sign2 = if orientation & 1 == 0 { b'+' } else { b'-' };
                                            local_clm_buf
                                                .extend_from_slice(sorted_names[copy1 as usize].as_bytes());
                                            local_clm_buf.push(sign1);
                                            local_clm_buf.push(b' ');
                                            local_clm_buf
                                                .extend_from_slice(sorted_names[copy2 as usize].as_bytes());
                                            local_clm_buf.push(sign2);
                                            local_clm_buf.push(b'\t');
                                            local_clm_buf.extend_from_slice(
                                                itoa_buf.format(copy_count).as_bytes(),
                                            );
                                            local_clm_buf.push(b'\t');
                                            for (di, &dist) in slice.iter().enumerate() {
                                                if di > 0 {
                                                    local_clm_buf.push(b' ');
                                                }
                                                local_clm_buf.extend_from_slice(
                                                    itoa_buf.format(dist).as_bytes(),
                                                );
                                            }
                                            local_clm_buf.push(b'\n');
                                        }
                                    }
                                    debug_assert_eq!(distance_offset, count);
                                }
                            }
                        }

                        if !local_split_buf.is_empty() {
                            let mut writer = split_writer.as_ref().unwrap().lock().unwrap();
                            writer.write_all(&local_split_buf).unwrap();
                        }
                        if !local_clm_buf.is_empty() {
                            let mut writer_lock = text_writer.as_ref().unwrap().lock().unwrap();
                            writer_lock.write_all(&local_clm_buf).unwrap();
                        }
                    },
                );
            }
            ClmShards::U64(shards_u64) => {
                shards_u64.into_par_iter().for_each_init(
                    || {
                        clmb_writer
                            .as_ref()
                            .map(|writer| ClmbBatchWriter::new(writer, CLMB_DEFAULT_BLOCK_SIZE))
                    },
                    |clmb_batch, shard_contacts| {
                        if shard_contacts.is_empty() {
                            return;
                        }

                        let mut local_split_buf = Vec::with_capacity(256 * 1024);
                        let mut local_clm_buf = Vec::with_capacity(1024 * 1024);
                        let mut filtered_buf: Vec<Contact> = Vec::new();
                        let mut distances_u64: Vec<u64> = Vec::new();
                        let mut itoa_buf = itoa::Buffer::new();

                        let mut i = 0;
                        while i < shard_contacts.len() {
                            let start_idx = i;
                            let c1 = shard_contacts[start_idx].c1;
                            let c2 = shard_contacts[start_idx].c2;

                            while i < shard_contacts.len()
                                && shard_contacts[i].c1 == c1
                                && shard_contacts[i].c2 == c2
                            {
                                i += 1;
                            }
                            let group = &shard_contacts[start_idx..i];
                            let length1 = contig_lengths[c1 as usize];
                            let length2 = contig_lengths[c2 as usize];

                            if output_split_contacts && group.len() >= min_contacts as usize {
                                let half1 = length1 / 2;
                                let half2 = length2 / 2;
                                let mut counts3x3 = [0u32; 9];
                                let mut overflow: Option<HashMap<(u8, u8), u32>> = None;
                                for contact in group {
                                    let split1 = (contact.p1 / half1) as u8;
                                    let split2 = (contact.p2 / half2) as u8;
                                    if split1 < 3 && split2 < 3 {
                                        counts3x3[(split1 as usize) * 3 + (split2 as usize)] += 1;
                                    } else {
                                        *overflow
                                            .get_or_insert_with(HashMap::new)
                                            .entry((split1, split2))
                                            .or_insert(0) += 1;
                                    }
                                }
                                for s1 in 0..3u8 {
                                    for s2 in 0..3u8 {
                                        let count = counts3x3[(s1 as usize) * 3 + (s2 as usize)];
                                        if count > 0 {
                                            write_split_count(
                                                &mut local_split_buf,
                                                c1,
                                                c2,
                                                (s1, s2),
                                                count,
                                            )
                                            .unwrap();
                                        }
                                    }
                                }
                                if let Some(ov) = overflow {
                                    for (splits, count) in ov {
                                        write_split_count(
                                            &mut local_split_buf,
                                            c1,
                                            c2,
                                            splits,
                                            count,
                                        )
                                        .unwrap();
                                    }
                                }
                            }

                            let active_group: &[Contact] = if has_blacklist
                                && (contig_has_blacklist[c1 as usize]
                                    || contig_has_blacklist[c2 as usize])
                            {
                                filtered_buf.clear();
                                let check1 = contig_has_blacklist[c1 as usize];
                                let check2 = contig_has_blacklist[c2 as usize];
                                for &contact in group {
                                    if check1 && is_blacklisted(c1, (contact.p1 / binsize) as usize) {
                                        continue;
                                    }
                                    if check2 && is_blacklisted(c2, (contact.p2 / binsize) as usize) {
                                        continue;
                                    }
                                    filtered_buf.push(contact);
                                }
                                &filtered_buf
                            } else {
                                group
                            };

                            let count = active_group.len();
                            if count < min_contacts as usize {
                                continue;
                            }

                            let copy_pairs = expanded_copy_pairs(
                                c1,
                                c2,
                                &copy_indices,
                                0x434c_4d00_0000_0000,
                            );
                            let quotient = count / copy_pairs.len();
                            let remainder = count % copy_pairs.len();
                            for orientation in 0..4u8 {
                                distances_u64.clear();
                                distances_u64.reserve(count);
                                for c in active_group {
                                    let d = match orientation {
                                        0 => length1.saturating_sub(c.p1).saturating_add(c.p2),
                                        1 => length1
                                            .saturating_sub(c.p1)
                                            .saturating_add(length2)
                                            .saturating_sub(c.p2),
                                        2 => c.p1.saturating_add(c.p2),
                                        _ => c.p1.saturating_add(length2).saturating_sub(c.p2),
                                    };
                                    distances_u64.push(d);
                                }
                                shuffled_distances_in_place(
                                    &mut distances_u64,
                                    c1,
                                    c2,
                                    orientation,
                                );
                                let mut distance_offset = 0usize;
                                for (copy_offset, &(copy1, copy2)) in
                                    copy_pairs.iter().enumerate()
                                {
                                    let copy_count =
                                        quotient + usize::from(copy_offset < remainder);
                                    if copy_count == 0 {
                                        continue;
                                    }
                                    let copy_end = distance_offset + copy_count;
                                    let slice = &distances_u64[distance_offset..copy_end];
                                    distance_offset = copy_end;
                                    if let Some(batch) = clmb_batch.as_mut() {
                                        batch
                                            .write_record_slice(
                                                encode_endpoint(
                                                    copy1,
                                                    ((orientation >> 1) & 1) as u8,
                                                )
                                                .unwrap(),
                                                encode_endpoint(copy2, (orientation & 1) as u8)
                                                    .unwrap(),
                                                slice,
                                            )
                                            .unwrap();
                                    } else {
                                        let sign1 = if orientation & 2 == 0 { b'+' } else { b'-' };
                                        let sign2 = if orientation & 1 == 0 { b'+' } else { b'-' };
                                        local_clm_buf
                                            .extend_from_slice(sorted_names[copy1 as usize].as_bytes());
                                        local_clm_buf.push(sign1);
                                        local_clm_buf.push(b' ');
                                        local_clm_buf
                                            .extend_from_slice(sorted_names[copy2 as usize].as_bytes());
                                        local_clm_buf.push(sign2);
                                        local_clm_buf.push(b'\t');
                                        local_clm_buf.extend_from_slice(
                                            itoa_buf.format(copy_count).as_bytes(),
                                        );
                                        local_clm_buf.push(b'\t');
                                        for (di, &dist) in slice.iter().enumerate() {
                                            if di > 0 {
                                                local_clm_buf.push(b' ');
                                            }
                                            local_clm_buf.extend_from_slice(
                                                itoa_buf.format(dist).as_bytes(),
                                            );
                                        }
                                        local_clm_buf.push(b'\n');
                                    }
                                }
                                debug_assert_eq!(distance_offset, count);
                            }
                        }

                        if !local_split_buf.is_empty() {
                            let mut writer = split_writer.as_ref().unwrap().lock().unwrap();
                            writer.write_all(&local_split_buf).unwrap();
                        }
                        if !local_clm_buf.is_empty() {
                            let mut writer_lock = text_writer.as_ref().unwrap().lock().unwrap();
                            writer_lock.write_all(&local_clm_buf).unwrap();
                        }
                    },
                );
            }
        });

        if let Some(w) = split_writer {
            let mut writer = w.lock().unwrap();
            writer.flush().unwrap();
        }

        if let Some(writer) = text_writer {
            writer.lock().unwrap().flush().unwrap();
        }
        if let Some(writer) = clmb_writer {
            Arc::try_unwrap(writer)
                .ok()
                .expect("CLMB writer still has active references")
                .into_inner()
                .unwrap()
                .finish()?;
        }

        log::info!(
            "pairs2clm output generation completed in {:.3} s.",
            output_started.elapsed().as_secs_f64()
        );

        log::info!("Successful output clm file `{}`", output);

        Ok(())
    }

    pub fn to_mnd(&self, min_quality: u8, output: &String, use_cn: bool) -> anyResult<()> {
        enable_string_cache();
        unsafe {
            std::env::set_var("POLARS_MAX_THREADS", format!("{}", 10));
        }

        let min_mapq = min_quality as u32;
        // get prefix of parquet_dir
        let output_prefix = if output.ends_with(".gz") {
            output.trim_end_matches(".gz").to_string()
        } else {
            output.to_string()
        };

        let files = if min_mapq == 0 {
            collect_parquet_files(format!("{}/q0", self.file).as_str())
        } else {
            collect_parquet_files(format!("{}/q1", self.file).as_str())
        };
        let copy_numbers = if use_cn {
            Arc::new(load_cn_info(&self.file)?)
        } else {
            Arc::new(HashMap::new())
        };

        // Bound resident input/output frames independently of shard count.
        // A rendezvous channel permits one batch being written and one being
        // prepared, while preserving the existing file and row order.
        let batch_size = rayon::current_num_threads().clamp(1, 4);
        let prepare = |file: &PathBuf| -> anyResult<LazyFrame> {
            let mut df = LazyFrame::scan_parquet(file, ScanArgsParquet::default())?;

            if min_mapq > 1 {
                df = df.filter(col("mapq").gt_eq(min_mapq));
            }

            let mut df = df.collect()?;
            if !copy_numbers.is_empty() && df.height() > 0 {
                let read_idx = df.column("read_idx")?.str()?;
                let chrom1_series = df
                    .column("chrom1")?
                    .as_materialized_series()
                    .cast(&DataType::String)?;
                let chrom2_series = df
                    .column("chrom2")?
                    .as_materialized_series()
                    .cast(&DataType::String)?;
                let chrom1 = chrom1_series.str()?;
                let chrom2 = chrom2_series.str()?;
                let mut output_chrom1 = Vec::with_capacity(df.height());
                let mut output_chrom2 = Vec::with_capacity(df.height());

                for row in 0..df.height() {
                    let read = read_idx.get(row).unwrap_or("");
                    let source1 = chrom1.get(row).context("null chrom1 in PQS shard")?;
                    let source2 = chrom2.get(row).context("null chrom2 in PQS shard")?;
                    let cn1 = copy_numbers.get(source1).copied().unwrap_or(1);
                    let cn2 = copy_numbers.get(source2).copied().unwrap_or(1);
                    let mut hasher = XxHash64::with_seed(CN_DISTRIBUTION_SEED);
                    read.hash(&mut hasher);
                    source1.hash(&mut hasher);
                    source2.hash(&mut hasher);
                    let choice = hasher.finish() as usize;
                    let (copy1, copy2) = if source1 == source2 {
                        let copy = choice % cn1 + 1;
                        (copy, copy)
                    } else {
                        let combination = choice % (cn1 * cn2);
                        (combination / cn2 + 1, combination % cn2 + 1)
                    };
                    output_chrom1.push(copy_name(source1, copy1));
                    output_chrom2.push(copy_name(source2, copy2));
                }
                df.replace("chrom1", Series::new("chrom1".into(), output_chrom1))?;
                df.replace("chrom2", Series::new("chrom2".into(), output_chrom2))?;
            }

            let result = df.lazy().select(&[
                lit(0i32).alias("strand1"),
                col("chrom1"),
                col("pos1"),
                lit(0u32).alias("frag1"),
                lit(0i32).alias("strand2"),
                col("chrom2"),
                col("pos2"),
                lit(1u32).alias("frag2"),
                col("mapq").alias("mapq1"),
                lit("-").alias("cigar1"),
                lit("-").alias("sequence1"),
                col("mapq").alias("mapq2"),
                lit("-").alias("cigar2"),
                lit("-").alias("sequence2"),
                lit("-").alias("readname1"),
                lit("-").alias("readname2"),
            ]);
            Ok(result)
        };
        let mut writer = BufWriter::new(
            File::create(output)
                .with_context(|| format!("failed to create MND output `{output}`"))?,
        );
        let (sender, receiver) = bounded::<anyResult<Vec<LazyFrame>>>(0);
        thread::scope(|scope| -> anyResult<()> {
            let producer = scope.spawn(move || {
                for batch in files.chunks(batch_size) {
                    let result = batch
                        .par_iter()
                        .map(|file| {
                            prepare(file).with_context(|| {
                                format!("failed to convert PQS shard `{}`", file.display())
                            })
                        })
                        .collect::<anyResult<Vec<_>>>();
                    let failed = result.is_err();
                    if sender.send(result).is_err() || failed {
                        break;
                    }
                }
            });
            let result = (|| -> anyResult<()> {
                for batch in receiver.iter() {
                    for frame in batch? {
                        let mut frame = frame
                            .collect()
                            .context("failed to prepare MND output columns")?;
                        CsvWriter::new(&mut writer)
                            .include_header(false)
                            .with_separator(b' ')
                            .finish(&mut frame)
                            .with_context(|| format!("failed to write MND output `{output}`"))?;
                    }
                }
                writer
                    .flush()
                    .with_context(|| format!("failed to flush MND output `{output}`"))?;
                Ok(())
            })();
            // Disconnect before joining, including on write failure: otherwise
            // a producer waiting to hand off a batch could block forever.
            drop(receiver);
            producer
                .join()
                .map_err(|_| anyhow::anyhow!("PQS MND producer panicked"))?;
            result
        })?;

        log::info!("Successful output mnd file `{}`", output);

        Ok(())
    }

    pub fn to_contacts(
        &self,
        min_contacts: u32,
        min_quality: u8,
        output: &String,
    ) -> anyResult<()> {
        self.write_contact_counts(min_contacts, None, min_quality, output)
    }

    pub fn to_split_contacts(
        &self,
        min_contacts: u32,
        split_num: u32,
        min_quality: u8,
        output: &String,
    ) -> anyResult<()> {
        if split_num == 0 {
            bail!("split count must be at least 1");
        }
        self.write_contact_counts(min_contacts, Some(split_num), min_quality, output)
    }

    fn write_contact_counts(
        &self,
        min_contacts: u32,
        split_num: Option<u32>,
        min_quality: u8,
        output: &str,
    ) -> anyResult<()> {
        // Store only occupied bins, never the underlying contact positions.
        type Counts = hashbrown::HashMap<(usize, usize, u32, u32), u64>;
        let mut contigs = BTreeMap::new();
        let sizes_path = format!("{}/_contigsizes", self.file);
        for (line_no, line) in common_reader(&sizes_path).lines().enumerate() {
            let line = line?;
            let mut fields = line.split_whitespace();
            let name = fields.next().context("missing contig name")?;
            let size = fields
                .next()
                .context("missing contig size")?
                .parse::<u32>()
                .with_context(|| format!("invalid size in {sizes_path}:{}", line_no + 1))?;
            contigs.insert(name.to_owned(), size);
        }
        let names: Vec<_> = contigs.keys().cloned().collect();
        let ids: HashMap<_, _> = names
            .iter()
            .enumerate()
            .map(|(id, name)| (name.as_str(), id))
            .collect();
        let widths: Vec<_> = names
            .iter()
            .map(|name| split_num.map_or(1, |n| (contigs[name] / n).max(1)))
            .collect();
        let directory = format!(
            "{}/{}",
            self.file,
            if min_quality == 0 { "q0" } else { "q1" }
        );
        let mut files = collect_parquet_files(&directory);
        files.sort();
        let mut columns = vec!["chrom1".to_owned(), "chrom2".to_owned()];
        if split_num.is_some() {
            columns.extend(["pos1".to_owned(), "pos2".to_owned()]);
        }
        if min_quality > 1 {
            columns.push("mapq".to_owned());
        }
        // One sequential reader per Rayon worker; no nested Polars pool or
        // fixed consumer threads. The caller's Rayon pool sets the budget.
        let data = files
            .par_iter()
            .try_fold(Counts::new, |mut counts, file| -> anyResult<Counts> {
                let df = ParquetReader::new(File::open(file)?)
                    .with_columns(Some(columns.clone()))
                    .set_low_memory(true)
                    .read_parallel(ParallelStrategy::None)
                    .finish()
                    .with_context(|| format!("failed to read {}", file.display()))?;
                if df.height() == 0 {
                    return Ok(counts);
                }
                let c1 = df.column("chrom1")?.categorical()?;
                let c2 = df.column("chrom2")?.categorical()?;
                let lookup = |column: &CategoricalChunked| -> Vec<Option<usize>> {
                    let max = column.physical().max().unwrap_or(0);
                    (0..=max)
                        .map(|code| {
                            column
                                .get_rev_map()
                                .get_optional(code)
                                .and_then(|name| ids.get(name).copied())
                        })
                        .collect()
                };
                let lookup1 = lookup(c1);
                let lookup2 = lookup(c2);
                let positions = if split_num.is_some() {
                    Some((df.column("pos1")?.u32()?, df.column("pos2")?.u32()?))
                } else {
                    None
                };
                let quality = if min_quality > 1 {
                    Some(df.column("mapq")?.u8()?)
                } else {
                    None
                };
                for row in 0..df.height() {
                    if let Some(quality) = quality {
                        if quality.get(row).is_none_or(|q| q < min_quality) {
                            continue;
                        }
                    }
                    let id = |column: &CategoricalChunked,
                              lookup: &[Option<usize>]|
                     -> anyResult<usize> {
                        column
                            .physical()
                            .get(row)
                            .and_then(|code| lookup.get(code as usize).copied().flatten())
                            .with_context(|| {
                                format!(
                                    "unknown or null contig in {} at row {}",
                                    file.display(),
                                    row + 1
                                )
                            })
                    };
                    let a = id(c1, &lookup1)?;
                    let b = id(c2, &lookup2)?;
                    let (bin1, bin2) = if let (Some(n), Some((p1, p2))) = (split_num, positions) {
                        let p1 = p1.get(row).context("null pos1 in PQS contacts")?;
                        let p2 = p2.get(row).context("null pos2 in PQS contacts")?;
                        ((p1 / widths[a]).min(n - 1), (p2 / widths[b]).min(n - 1))
                    } else {
                        (0, 0)
                    };
                    *counts.entry((a, b, bin1, bin2)).or_insert(0) += 1;
                }
                Ok(counts)
            })
            .try_reduce(Counts::new, |mut left, mut right| {
                if left.len() < right.len() {
                    std::mem::swap(&mut left, &mut right);
                }
                for (key, count) in right {
                    *left.entry(key).or_insert(0) += count;
                }
                Ok(left)
            })?;
        let mut rows: Vec<_> = data
            .into_iter()
            .filter(|(_, count)| *count >= u64::from(min_contacts))
            .collect();
        rows.sort_unstable_by_key(|(key, _)| *key);
        let mut writer = common_writer(output);
        for ((a, b, bin1, bin2), count) in rows {
            if split_num.is_some() {
                writeln!(
                    writer,
                    "{}_{}\t{}_{}\t{}",
                    names[a], bin1, names[b], bin2, count
                )?;
            } else {
                writeln!(writer, "{}\t{}\t{}", names[a], names[b], count)?;
            }
        }
        writer.flush()?;
        Ok(())
    }

    pub fn to_depth(&self, binsize: u32, min_quality: u8, output: &String) {
        use hashbrown::HashMap;

        assert!(binsize > 0, "pairs2depth binsize must be greater than zero");

        let min_mapq = min_quality as u32;
        let mut files = if min_mapq == 0 {
            collect_parquet_files(format!("{}/q0", self.file).as_str())
        } else {
            collect_parquet_files(format!("{}/q1", self.file).as_str())
        };
        files.sort_unstable();

        let contigsize_file = format!("{}/_contigsizes", self.file);
        let reader = common_reader(&contigsize_file);
        let mut contigsizes = HashMap::new();
        for record in reader.lines() {
            let record = record.unwrap();
            let record = record.split("\t").collect::<Vec<&str>>();
            let contig = record.get(0).unwrap().to_string();
            let size = record.get(1).unwrap().parse::<u32>().unwrap();
            contigsizes.insert(contig, size);
        }

        let mut layouts = Vec::with_capacity(contigsizes.len());
        let mut layout_by_name: HashMap<String, (u32, u32), BuildHasherDefault<XxHash64>> =
            HashMap::default();
        let mut total_bins = 0usize;
        for (contig, &size) in &contigsizes {
            let num_bins = (size / binsize + 1) as usize;
            let offset_u32 = u32::try_from(total_bins)
                .expect("pairs2depth bin array exceeds u32::MAX bins");
            let num_bins_u32 = u32::try_from(num_bins)
                .expect("pairs2depth contig bins exceed u32::MAX");
            layout_by_name.insert(contig.clone(), (offset_u32, num_bins_u32));
            layouts.push((contig.clone(), size, total_bins, num_bins));
            total_bins = total_bins
                .checked_add(num_bins)
                .expect("pairs2depth bin array exceeds addressable memory");
        }
        assert!(
            u32::try_from(total_bins).is_ok(),
            "pairs2depth total bins ({total_bins}) exceed u32::MAX"
        );

        let fast_div = FastDivU32::new(binsize);
        let need_mapq = min_mapq > 1;
        let worker_count = rayon::current_num_threads().min(files.len()).max(1);
        let next_file = AtomicUsize::new(0);
        let aborted = std::sync::atomic::AtomicBool::new(false);
        let first_error: Mutex<Option<anyhow::Error>> = Mutex::new(None);

        let worker_depths: Vec<Vec<u32>> = thread::scope(|scope| {
            let handles: Vec<_> = (0..worker_count)
                .map(|_| {
                    scope.spawn(|| {
                        let mut local_depth = vec![0u32; total_bins];
                        let mut chrom1_layout = Vec::<(u32, u32)>::new();
                        let mut chrom2_layout = Vec::<(u32, u32)>::new();

                        loop {
                            if aborted.load(Ordering::Relaxed) {
                                break;
                            }
                            let idx = next_file.fetch_add(1, Ordering::Relaxed);
                            if idx >= files.len() {
                                break;
                            }
                            let file = &files[idx];
                            let step = for_each_pqs_row_group(
                                file,
                                &["chrom1", "pos1", "chrom2", "pos2"],
                                need_mapq,
                                |mut frame| -> anyResult<()> {
                                    frame.align_chunks();
                                    let chrom1 = frame.column("chrom1")?.categorical()?;
                                    let chrom2 = frame.column("chrom2")?.categorical()?;
                                    let pos1 = frame.column("pos1")?.u32()?;
                                    let pos2 = frame.column("pos2")?.u32()?;
                                    let mapq = if need_mapq {
                                        Some(frame.column("mapq")?.u8()?)
                                    } else {
                                        None
                                    };

                                    let build_code_layout =
                                        |categorical: &CategoricalChunked,
                                         out: &mut Vec<(u32, u32)>| {
                                            let physical = categorical.physical();
                                            let rev_map = categorical.get_rev_map();
                                            let max_code = physical.max().unwrap_or(0) as usize;
                                            out.clear();
                                            out.resize(max_code + 1, (0, 0));
                                            for code in 0..=max_code {
                                                let Some(name) =
                                                    rev_map.get_optional(code as u32)
                                                else {
                                                    continue;
                                                };
                                                if let Some(&entry) = layout_by_name.get(name) {
                                                    out[code] = entry;
                                                }
                                            }
                                        };
                                    build_code_layout(chrom1, &mut chrom1_layout);
                                    build_code_layout(chrom2, &mut chrom2_layout);
                                    let chrom1_codes = chrom1.physical();
                                    let chrom2_codes = chrom2.physical();

                                    let mut add_endpoint =
                                        |code: u32, position: u32, code_layout: &[(u32, u32)]| {
                                            let Some(&(offset, num_bins)) =
                                                code_layout.get(code as usize)
                                            else {
                                                return;
                                            };
                                            if num_bins == 0 {
                                                return;
                                            }
                                            let bin = fast_div.div(position);
                                            if bin < num_bins {
                                                let slot =
                                                    &mut local_depth[offset as usize + bin as usize];
                                                *slot = slot.wrapping_add(1);
                                            }
                                        };

                                    if let Some(mapq) = mapq {
                                        if chrom1_codes.null_count() == 0
                                            && chrom2_codes.null_count() == 0
                                            && pos1.null_count() == 0
                                            && pos2.null_count() == 0
                                            && mapq.null_count() == 0
                                        {
                                            for ((((c1, c2), p1), p2), mq) in chrom1_codes
                                                .downcast_iter()
                                                .zip(chrom2_codes.downcast_iter())
                                                .zip(pos1.downcast_iter())
                                                .zip(pos2.downcast_iter())
                                                .zip(mapq.downcast_iter())
                                            {
                                                let c1s = c1.values().as_slice();
                                                let c2s = c2.values().as_slice();
                                                let p1s = p1.values().as_slice();
                                                let p2s = p2.values().as_slice();
                                                let mqs = mq.values().as_slice();
                                                for i in 0..c1s.len() {
                                                    if mqs[i] >= min_quality {
                                                        add_endpoint(
                                                            c1s[i],
                                                            p1s[i],
                                                            &chrom1_layout,
                                                        );
                                                        add_endpoint(
                                                            c2s[i],
                                                            p2s[i],
                                                            &chrom2_layout,
                                                        );
                                                    }
                                                }
                                            }
                                        } else {
                                            chrom1_codes
                                                .into_iter()
                                                .zip(chrom2_codes.into_iter())
                                                .zip(pos1.into_iter())
                                                .zip(pos2.into_iter())
                                                .zip(mapq.into_iter())
                                                .for_each(
                                                    |((((code1, code2), position1), position2), quality)| {
                                                        if quality.unwrap_or(0) < min_quality {
                                                            return;
                                                        }
                                                        if let (Some(code), Some(position)) =
                                                            (code1, position1)
                                                        {
                                                            add_endpoint(
                                                                code,
                                                                position,
                                                                &chrom1_layout,
                                                            );
                                                        }
                                                        if let (Some(code), Some(position)) =
                                                            (code2, position2)
                                                        {
                                                            add_endpoint(
                                                                code,
                                                                position,
                                                                &chrom2_layout,
                                                            );
                                                        }
                                                    },
                                                );
                                        }
                                    } else if chrom1_codes.null_count() == 0
                                        && chrom2_codes.null_count() == 0
                                        && pos1.null_count() == 0
                                        && pos2.null_count() == 0
                                    {
                                        for (((c1, c2), p1), p2) in chrom1_codes
                                            .downcast_iter()
                                            .zip(chrom2_codes.downcast_iter())
                                            .zip(pos1.downcast_iter())
                                            .zip(pos2.downcast_iter())
                                        {
                                            let c1s = c1.values().as_slice();
                                            let c2s = c2.values().as_slice();
                                            let p1s = p1.values().as_slice();
                                            let p2s = p2.values().as_slice();
                                            for i in 0..c1s.len() {
                                                add_endpoint(c1s[i], p1s[i], &chrom1_layout);
                                                add_endpoint(c2s[i], p2s[i], &chrom2_layout);
                                            }
                                        }
                                    } else {
                                        chrom1_codes
                                            .into_iter()
                                            .zip(chrom2_codes.into_iter())
                                            .zip(pos1.into_iter())
                                            .zip(pos2.into_iter())
                                            .for_each(
                                                |(((code1, code2), position1), position2)| {
                                                    if let (Some(code), Some(position)) =
                                                        (code1, position1)
                                                    {
                                                        add_endpoint(
                                                            code,
                                                            position,
                                                            &chrom1_layout,
                                                        );
                                                    }
                                                    if let (Some(code), Some(position)) =
                                                        (code2, position2)
                                                    {
                                                        add_endpoint(
                                                            code,
                                                            position,
                                                            &chrom2_layout,
                                                        );
                                                    }
                                                },
                                            );
                                    }
                                    Ok(())
                                },
                            )
                            .with_context(|| format!("failed to read pairs PQS shard {file:?}"));

                            if let Err(err) = step {
                                aborted.store(true, Ordering::Relaxed);
                                let mut guard = first_error.lock().unwrap();
                                if guard.is_none() {
                                    *guard = Some(err);
                                }
                                break;
                            }
                        }

                        local_depth
                    })
                })
                .collect();
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        if let Some(error) = first_error.into_inner().unwrap() {
            panic!("pairs2depth failed: {error:#}");
        }
        let mut depth_iter = worker_depths.into_iter();
        let mut depth = depth_iter
            .next()
            .unwrap_or_else(|| vec![0u32; total_bins]);
        for part in depth_iter {
            for (dst, src) in depth.iter_mut().zip(part) {
                *dst = dst.wrapping_add(src);
            }
        }

        log::info!("Formatting the depth of each contig");
        let buffers = layouts
            .par_iter()
            .map(|(contig, size, offset, num_bins)| {
                let mut buffer = Vec::with_capacity(*num_bins * 32);
                let mut itoa_buf = itoa::Buffer::new();
                let size_usize = *size as usize;
                for bin in 0..*num_bins {
                    let count = depth[offset + bin] as usize;
                    let bin_start = bin * binsize as usize;
                    let bin_end = (bin_start + binsize as usize).min(size_usize);
                    if bin_start == bin_end {
                        continue;
                    }
                    append_depth_line(
                        &mut buffer,
                        &mut itoa_buf,
                        contig,
                        bin_start,
                        bin_end,
                        count,
                    );
                }
                buffer
            })
            .collect::<Vec<_>>();
        let mut writer = common_writer(output);
        for buffer in buffers {
            writer.write_all(&buffer).unwrap();
        }
        writer.flush().unwrap();

        log::info!("Successful output depth file `{}`", output);
    }

    pub fn break_contigs(&mut self, break_bed: &String, output: &String) {
        // enable_string_cache();
        polars::enable_string_cache();

        let bed = Bed4::new(break_bed);
        let interval_hash = bed.to_interval_hash();
        let break_segments: BreakSegments = interval_hash
            .iter()
            .map(|(source, intervals)| {
                let mut segments = intervals
                    .iter()
                    .map(|interval| (interval.start, interval.stop, interval.val.clone()))
                    .collect::<Vec<_>>();
                segments.sort_unstable_by_key(|(start, _, _)| *start);
                (source.clone(), segments)
            })
            .collect();

        let _ = std::fs::create_dir_all(output);
        let _ = std::fs::create_dir_all(format!("{}/q0", output));
        let _ = std::fs::create_dir_all(format!("{}/q1", output));

        let _ = std::fs::copy(
            format!("{}/_metadata", self.file),
            format!("{}/_metadata", output),
        );
        let _ = std::fs::copy(
            format!("{}/_readme", self.file),
            format!("{}/_readme", output),
        );
        let broken_cn = interval_hash
            .iter()
            .map(|(source, intervals)| {
                (
                    source.clone(),
                    intervals
                        .iter()
                        .map(|interval| interval.val.clone())
                        .collect(),
                )
            })
            .collect::<BTreeMap<String, HashSet<String>>>();
        write_broken_cn_info(Path::new(&self.file), &broken_cn, Path::new(output)).unwrap();

        let contigsize_file = format!("{}/_contigsizes", self.file);
        let reader = common_reader(&contigsize_file);
        let mut contigsizes = HashMap::new();
        for record in reader.lines() {
            let record = record.unwrap();
            let record = record.split("\t").collect::<Vec<&str>>();
            let contig = record.get(0).unwrap().to_string();
            let size = record.get(1).unwrap().parse::<u32>().unwrap();
            contigsizes.insert(contig, size);
        }

        let contigsizes_data: HashMap<String, u32> = contigsizes.clone();
        let mut new_contigsizes_data = contigsizes_data.clone();
        for contig in contigsizes_data.keys() {
            if interval_hash.contains_key(contig) {
                new_contigsizes_data.remove(contig);
                let interval = interval_hash.get(contig).unwrap();
                let res = interval.iter().collect::<Vec<_>>();
                for sub_res in res.iter() {
                    let new_contigs = &sub_res.val;
                    let size = sub_res.stop - sub_res.start + 1;
                    new_contigsizes_data.insert(new_contigs.clone(), size.try_into().unwrap());
                }
            }
        }

        let mut writer = common_writer(format!("{}/_contigsizes", output).as_str());
        for (contig, size) in new_contigsizes_data {
            let buffer = format!("{}\t{}\n", contig, size);
            writer.write_all(buffer.as_bytes()).unwrap();
        }

        let _ = writer.flush();

        let output_q_dir = format!("{}/q0", output);
        let copy_q_dir = format!("{}/q1", output);

        let mut tasks = Vec::new();
        for (quality, destination_dir) in [("q0", &output_q_dir), ("q1", &copy_q_dir)] {
            for source in collect_parquet_files(format!("{}/{}", self.file, quality).as_str()) {
                let destination = Path::new(destination_dir).join(source.file_name().unwrap());
                tasks.push((source, destination));
            }
        }
        tasks.par_iter().for_each(|(source, destination)| {
            remap_pairs_parquet_shard(source, destination, &break_segments).unwrap_or_else(
                |error| {
                    panic!(
                        "failed to remap pairs shard `{}`: {error}",
                        source.display()
                    )
                },
            );
        });

        let _ = copy_metadata_counts(self.file.as_str(), output.as_str());
    }

    pub fn intersect(
        &self,
        hcr_bed: &String,
        invert: bool,
        min_mapq: u8,
        threads: usize,
        max_q0_ratio: f64,
        output: &String,
    ) -> anyResult<()> {
        unsafe {
            std::env::set_var("POLARS_MAX_THREADS", format!("{}", threads));
        }

        enable_string_cache();
        let bed = Bed3::new(hcr_bed);
        let interval_hash = Arc::new(bed.to_interval_hash());

        let files = if min_mapq == 0 {
            collect_parquet_files(format!("{}/q0", self.file).as_str())
        } else {
            collect_parquet_files(format!("{}/q1", self.file).as_str())
        };

        let mut q1_count: u64 = 0;
        let mut q0_only_count: u64 = 0;
        if min_mapq == 0 {
            if let Some((q1, q0_total)) = read_metadata_counts(self.file.as_str()) {
                q1_count = q1;
                q0_only_count = q0_total.saturating_sub(q1);
                log::info!(
                    "[intersect] Loaded counts: q1_records={}, q0_total_records={}, q0_only_records={}",
                    q1_count,
                    q0_total,
                    q0_only_count
                );
            } else {
                log::warn!(
                    "[intersect] Missing _metadata_counts; fallback to keep all q0-only (no sampling)."
                );
            }
        }

        let q0_sample_prob: f64 = if min_mapq == 0 && q0_only_count > 0 {
            if max_q0_ratio <= 0.0 {
                1.0
            } else {
                let target = (q1_count as f64 * max_q0_ratio).min(q0_only_count as f64);
                (target / q0_only_count as f64).min(1.0)
            }
        } else {
            1.0
        };

        if min_mapq == 0 {
            log::info!(
                "[intersect] max_q0_ratio={}, q0_sample_prob={:.4}",
                max_q0_ratio,
                q0_sample_prob
            );
        }
        log::info!("Calculating the intersection of contacts with regions");

        let _ = std::fs::create_dir_all(output);
        let _ = std::fs::create_dir_all(format!("{}/q0", output));
        let _ = std::fs::create_dir_all(format!("{}/q1", output));

        let _ = std::fs::copy(
            format!("{}/_contigsizes", self.file),
            format!("{}/_contigsizes", output),
        );
        let _ = std::fs::copy(
            format!("{}/_metadata", self.file),
            format!("{}/_metadata", output),
        );
        let _ = std::fs::copy(
            format!("{}/_readme", self.file),
            format!("{}/_readme", output),
        );
        copy_cn_info(Path::new(&self.file), Path::new(output))?;

        let q0_total = Arc::new(std::sync::atomic::AtomicU64::new(0));
        let q1_total = Arc::new(std::sync::atomic::AtomicU64::new(0));

        let output_q_dir = if min_mapq == 0 {
            format!("{}/q0", output)
        } else {
            format!("{}/q1", output)
        };
        let copy_q_dir = if min_mapq == 0 {
            format!("{}/q1", output)
        } else {
            format!("{}/q0", output)
        };

        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .stack_size(16 * 1024 * 1024)
            .build()
            .unwrap();
        pool.install(|| {
            files.par_iter().for_each(|file| {
                let mut df =
                    LazyFrame::scan_parquet(file.clone(), ScanArgsParquet::default()).unwrap();

                if min_mapq > 1 {
                    df = df.filter(col("mapq").gt_eq(min_mapq));
                }

                let df_coords = df
                    .clone()
                    .select([col("chrom1"), col("pos1"), col("chrom2"), col("pos2")])
                    .collect()
                    .unwrap();

                let nrows = df_coords.height();
                if nrows == 0 {
                    return;
                }

                let chrom1_col = df_coords.column("chrom1").unwrap().categorical().unwrap();
                let chrom2_col = df_coords.column("chrom2").unwrap().categorical().unwrap();
                let pos1_col = df_coords.column("pos1").unwrap().u32().unwrap();
                let pos2_col = df_coords.column("pos2").unwrap().u32().unwrap();

                let rev_map1 = chrom1_col.get_rev_map();
                let rev_map2 = chrom2_col.get_rev_map();

                let mut lapper_cache1 = HashMap::new();
                if let Ok(unique_phys1) = chrom1_col.physical().unique() {
                    for phys in unique_phys1.into_iter().flatten() {
                        lapper_cache1.insert(phys, interval_hash.get(rev_map1.get(phys)));
                    }
                }

                let mut lapper_cache2 = HashMap::new();
                if let Ok(unique_phys2) = chrom2_col.physical().unique() {
                    for phys in unique_phys2.into_iter().flatten() {
                        lapper_cache2.insert(phys, interval_hash.get(rev_map2.get(phys)));
                    }
                }

                let mask: BooleanChunked = (0..nrows)
                    .map(|i| {
                        let c1 = chrom1_col.physical().get(i);
                        let p1 = pos1_col.get(i);
                        let c2 = chrom2_col.physical().get(i);
                        let p2 = pos2_col.get(i);

                        if let (Some(c1_idx), Some(p1_val), Some(c2_idx), Some(p2_val)) =
                            (c1, p1, c2, p2)
                        {
                            let p1_val = p1_val as usize;
                            let p2_val = p2_val as usize;

                            let is_in =
                                lapper_cache1
                                    .get(&c1_idx)
                                    .and_then(|&l| l)
                                    .map_or(false, |l1| {
                                        l1.find(p1_val, p1_val + 1).next().is_some()
                                            && lapper_cache2
                                                .get(&c2_idx)
                                                .and_then(|&l| l)
                                                .map_or(false, |l2| {
                                                    l2.find(p2_val, p2_val + 1).next().is_some()
                                                })
                                    });
                            is_in ^ invert
                        } else {
                            false
                        }
                    })
                    .collect();
                let mask = mask.with_name("mask".into());

                drop(df_coords);
                drop(lapper_cache1);
                drop(lapper_cache2);

                let full_df = df.collect().unwrap();
                let mut filtered_df = full_df.filter(&mask).unwrap();
                drop(full_df);

                // let mask_s = mask.into_series();
                // let mut lf = LazyFrame::scan_parquet(file.clone(), ScanArgsParquet::default()).unwrap();
                // let original_columns: Vec<Expr> = lf.collect_schema()
                //     .unwrap()
                //     .iter_names()
                //     .map(|n| col(n.as_str()))
                //     .collect();

                // if min_mapq > 1 {
                //     lf = lf.filter(col("mapq").gt_eq(min_mapq));
                // }

                // let mut filtered_df = lf
                //     .with_column(lit(mask_s).alias("mask"))
                //     .filter(col("mask"))
                //     .select(original_columns)

                //     .collect()
                //     .unwrap();

                // let mut df_full = LazyFrame::scan_parquet(file.clone(), ScanArgsParquet::default())
                //         .unwrap();

                // if min_mapq > 1 {
                //     df_full = df_full.filter(col("mapq").gt_eq(min_mapq));
                // }

                // let df_full = df_full.collect().unwrap();
                // let mut filtered_df = df_full.filter(&mask).unwrap();

                // drop(df_full);

                let q0_total_cl = Arc::clone(&q0_total);
                let q1_total_cl = Arc::clone(&q1_total);

                let file_name = Path::new(&file).file_name().unwrap().to_str().unwrap();
                let main_output_path = format!("{}/{}", output_q_dir, file_name);
                let mut main_file = File::create(&main_output_path).unwrap();
                ParquetWriter::new(&mut main_file)
                    .finish(&mut filtered_df)
                    .unwrap();

                if min_mapq == 0 {
                    let mut df_q1 = filtered_df
                        .filter(&filtered_df.column("mapq").unwrap().u8().unwrap().gt_eq(1)) // keep mapq>=1
                        .unwrap();

                    let mut df_q0only = filtered_df
                        .filter(&filtered_df.column("mapq").unwrap().u8().unwrap().equal(0u8)) // keep mapq==0
                        .unwrap();

                    if q0_sample_prob < 1.0 && df_q0only.height() > 0 {
                        df_q0only = sample_df_by_prob(df_q0only, q0_sample_prob, 0).unwrap();
                    }

                    let mut df_q0_out = if df_q0only.height() > 0 {
                        df_q1.vstack(&df_q0only).unwrap()
                    } else {
                        df_q1.clone()
                    };

                    let file_name = Path::new(&file).file_name().unwrap().to_str().unwrap();
                    let q0_out_path = format!("{}/{}", output_q_dir, file_name);
                    let mut q0_file = File::create(&q0_out_path).unwrap();
                    ParquetWriter::new(&mut q0_file)
                        .finish(&mut df_q0_out)
                        .unwrap();

                    let q1_out_path = format!("{}/{}", copy_q_dir, file_name);
                    let mut q1_file = File::create(&q1_out_path).unwrap();
                    ParquetWriter::new(&mut q1_file).finish(&mut df_q1).unwrap();

                    q0_total_cl.fetch_add(
                        df_q0_out.height() as u64,
                        std::sync::atomic::Ordering::Relaxed,
                    );
                    q1_total_cl
                        .fetch_add(df_q1.height() as u64, std::sync::atomic::Ordering::Relaxed);
                } else {
                    q1_total_cl.fetch_add(
                        filtered_df.height() as u64,
                        std::sync::atomic::Ordering::Relaxed,
                    );
                    q0_total_cl.fetch_add(
                        filtered_df.height() as u64,
                        std::sync::atomic::Ordering::Relaxed,
                    );

                    let q0_output_path = format!("{}/{}", copy_q_dir, file_name);
                    let mut q0_file = File::create(q0_output_path).unwrap();
                    ParquetWriter::new(&mut q0_file)
                        .finish(&mut filtered_df)
                        .unwrap();
                }
                // let new_file_path = format!("{}/{}", output_q_dir, file_name);
                // let mut new_file = File::create(new_file_path).unwrap();
                // ParquetWriter::new(&mut new_file).finish(&mut filtered_df).unwrap();
            });
        });

        // let files = collect_parquet_files(format!("{}", output_q_dir).as_str());
        // files.par_iter().for_each(|file| {
        //     let file_name = Path::new(file).file_name().unwrap().to_str().unwrap();
        //     let new_file = format!("{}/{}", copy_q_dir, file_name);
        //     let _ = std::fs::copy(file, new_file);
        // });

        let q0_n = q0_total.load(std::sync::atomic::Ordering::Relaxed);
        let q1_n = q1_total.load(std::sync::atomic::Ordering::Relaxed);
        write_metadata_counts(output.as_str(), q0_n, q1_n)?;

        log::info!("Successful output intersect file `{}`", output);
        Ok(())
    }

    pub fn dup_v0_3_0(&self, collapsed_list: &String, seed: usize, output: &String) {
        enable_string_cache();

        let output = match output.as_str() {
            "-" => {
                let mut output = self.file.clone();
                output.push_str("_dup");
                output
            }
            _ => output.clone(),
        };

        let seed_bytes = seed.to_ne_bytes();
        let mut seed_array = [0u8; 32];
        for (i, byte) in seed_bytes.iter().enumerate() {
            seed_array[i] = *byte;
        }

        let seed_bytes2 = (seed * 2).to_ne_bytes();
        let mut seed_array2 = [0u8; 32];
        for (i, byte) in seed_bytes2.iter().enumerate() {
            seed_array2[i] = *byte;
        }

        let files = collect_parquet_files(format!("{}/q0", self.file).as_str());
        let _ = std::fs::create_dir_all(output.clone());
        let _ = std::fs::create_dir_all(format!("{}/q0", output));
        let _ = std::fs::create_dir_all(format!("{}/q1", output));

        let _ = std::fs::copy(
            format!("{}/_contigsizes", self.file),
            format!("{}/_contigsizes", output),
        );
        let _ = std::fs::copy(
            format!("{}/_metadata", self.file),
            format!("{}/_metadata", output),
        );
        let _ = std::fs::copy(
            format!("{}/_readme", self.file),
            format!("{}/_readme", output),
        );
        let _ =
            write_materialized_cn_info(Path::new(&self.file), collapsed_list, Path::new(&output));

        let reader = common_reader(collapsed_list);
        let mut collapsed_contigs: HashMap<String, Vec<String>> = HashMap::new();
        for record in reader.lines() {
            let record = record.unwrap();
            let s: Vec<&str> = record.split("\t").collect();
            if s.len() != 2 {
                log::warn!("Invalid record: {}", record);
                continue;
            }
            let contig1 = s[0].to_string();
            let contig2 = s[1].to_string();
            collapsed_contigs
                .entry(contig1.clone())
                .or_insert(vec![contig1])
                .push(contig2);
        }

        let contigsize_file = format!("{}/_contigsizes", self.file);
        let reader = common_reader(&contigsize_file);
        let mut contigsizes = HashMap::new();
        for record in reader.lines() {
            let record = record.unwrap();
            let record = record.split("\t").collect::<Vec<&str>>();
            let contig = record.get(0).unwrap().to_string();
            let size = record.get(1).unwrap().parse::<u32>().unwrap();
            contigsizes.insert(contig, size);
        }

        let mut wtr = common_writer(format!("{}/_contigsizes", output).as_str());
        for (contig, size) in contigsizes {
            if let Some(collapsed_contigs) = collapsed_contigs.get(&contig) {
                for collapsed_contig in collapsed_contigs {
                    let buffer = format!("{}\t{}\n", collapsed_contig, size);
                    wtr.write_all(buffer.as_bytes()).unwrap();
                }
            } else {
                let buffer = format!("{}\t{}\n", contig, size);
                wtr.write_all(buffer.as_bytes()).unwrap();
            }
        }

        let output_q_dir = format!("{}/q0", output);
        let copy_q_dir = format!("{}/q1", output);

        let chunksize = (files.len() / 10).max(1);
        files
            .par_chunks(chunksize)
            .enumerate()
            .for_each(|(chunk_idx, file_chunk)| {
                // log::info!("Processing chunk {}: {}", chunk_idx, file_chunk.len());
                let mut rng = StdRng::from_seed(seed_array);
                let mut rng2 = StdRng::from_seed(seed_array2);
                file_chunk.iter().for_each(|file| {
                    let df =
                        LazyFrame::scan_parquet(file.clone(), ScanArgsParquet::default()).unwrap();
                    let mut df = df.collect().unwrap();

                    let c1_cat = df.column("chrom1").unwrap().categorical().unwrap();
                    let c2_cat = df.column("chrom2").unwrap().categorical().unwrap();

                    let rev1 = c1_cat.get_rev_map();
                    let rev2 = c2_cat.get_rev_map();

                    let phys1 = c1_cat.physical();
                    let phys2 = c2_cat.physical();

                    let max_id1 = phys1.max().unwrap_or(0) as usize;
                    let max_id2 = phys2.max().unwrap_or(0) as usize;

                    let mut lookup1: Vec<Option<&Vec<String>>> = vec![None; max_id1 + 1];
                    for i in 0..=max_id1 {
                        if let Some(s) = rev1.get_optional(i as u32) {
                            lookup1[i] = collapsed_contigs.get(s);
                        }
                    }

                    let mut lookup2: Vec<Option<&Vec<String>>> = vec![None; max_id2 + 1];
                    for i in 0..=max_id2 {
                        if let Some(s) = rev2.get_optional(i as u32) {
                            lookup2[i] = collapsed_contigs.get(s);
                        }
                    }

                    let nrows = df.height();
                    let mut new_c1 = Vec::with_capacity(nrows);
                    let mut new_c2 = Vec::with_capacity(nrows);

                    for p in phys1.into_no_null_iter() {
                        let p_usize = p as usize;
                        let s = match lookup1[p_usize] {
                            Some(v) => v[rng.gen_range(0..v.len())].as_str(),
                            None => rev1.get(p),
                        };
                        new_c1.push(s);
                    }

                    for p in phys2.into_no_null_iter() {
                        let p_usize = p as usize;
                        let s = match lookup2[p_usize] {
                            Some(v) => v[rng2.gen_range(0..v.len())].as_str(),
                            None => rev2.get(p),
                        };
                        new_c2.push(s);
                    }

                    let chrom1_series = Series::new("chrom1".into(), new_c1);
                    let chrom2_series = Series::new("chrom2".into(), new_c2);

                    df.with_column(chrom1_series).unwrap();
                    df.with_column(chrom2_series).unwrap();

                    df = df
                        .lazy()
                        .with_column(
                            col("chrom1")
                                .cast(DataType::Categorical(None, CategoricalOrdering::Physical)),
                        )
                        .with_column(
                            col("chrom2")
                                .cast(DataType::Categorical(None, CategoricalOrdering::Physical)),
                        )
                        .collect()
                        .unwrap();

                    let file_name = Path::new(&file).file_name().unwrap().to_str().unwrap();
                    let new_file = format!("{}/{}", output_q_dir, file_name);
                    let mut new_file = File::create(new_file).unwrap();
                    ParquetWriter::new(&mut new_file).finish(&mut df).unwrap();

                    let mut df = df.lazy().filter(col("mapq").gt_eq(1)).collect().unwrap();

                    let file_name = Path::new(&file).file_name().unwrap().to_str().unwrap();

                    let new_file = format!("{}/{}", copy_q_dir, file_name);
                    let mut new_file = File::create(new_file).unwrap();
                    ParquetWriter::new(&mut new_file).finish(&mut df).unwrap();
                })
            });

        let _ = copy_metadata_counts(self.file.as_str(), output.as_str());

        log::info!(
            "Successful output a contig duplicated pairs file into {}",
            output
        );
    }

    pub fn dup(&self, collapsed_list: &String, seed: usize, output: &String) -> anyResult<()> {
        let output = match output.as_str() {
            "-" => {
                let mut output = self.file.clone();
                output.push_str("_dup");
                output
            }
            _ => output.clone(),
        };

        let q0_files = collect_parquet_files(format!("{}/q0", self.file).as_str());
        let q1_files = collect_parquet_files(format!("{}/q1", self.file).as_str());
        let _ = std::fs::create_dir_all(output.clone());
        let _ = std::fs::create_dir_all(format!("{}/q0", output));
        let _ = std::fs::create_dir_all(format!("{}/q1", output));

        let _ = std::fs::copy(
            format!("{}/_contigsizes", self.file),
            format!("{}/_contigsizes", output),
        );
        let _ = std::fs::copy(
            format!("{}/_metadata", self.file),
            format!("{}/_metadata", output),
        );
        let _ = std::fs::copy(
            format!("{}/_readme", self.file),
            format!("{}/_readme", output),
        );
        write_materialized_cn_info(Path::new(&self.file), collapsed_list, Path::new(&output))?;

        let reader = common_reader(collapsed_list);
        let mut collapsed_contigs: HashMap<String, Vec<String>> = HashMap::new();
        for record in reader.lines() {
            let record = record.unwrap();
            let s: Vec<&str> = record.split("\t").collect();
            if s.len() != 2 {
                log::warn!("Invalid record: {}", record);
                continue;
            }
            let contig1 = s[0].to_string();
            let contig2 = s[1].to_string();
            collapsed_contigs
                .entry(contig1.clone())
                .or_insert(vec![contig1])
                .push(contig2);
        }

        let contigsize_file = format!("{}/_contigsizes", self.file);
        let reader = common_reader(&contigsize_file);
        let mut contigsizes = HashMap::new();
        for record in reader.lines() {
            let record = record.unwrap();
            let record = record.split("\t").collect::<Vec<&str>>();
            let contig = record.get(0).unwrap().to_string();
            let size = record.get(1).unwrap().parse::<u32>().unwrap();
            contigsizes.insert(contig, size);
        }

        let mut wtr = common_writer(format!("{}/_contigsizes", output).as_str());
        for (contig, size) in contigsizes {
            if let Some(collapsed_contigs) = collapsed_contigs.get(&contig) {
                for collapsed_contig in collapsed_contigs {
                    let buffer = format!("{}\t{}\n", collapsed_contig, size);
                    wtr.write_all(buffer.as_bytes()).unwrap();
                }
            } else {
                let buffer = format!("{}\t{}\n", contig, size);
                wtr.write_all(buffer.as_bytes()).unwrap();
            }
        }
        drop(wtr);

        let mut tasks = Vec::with_capacity(q0_files.len() + q1_files.len());
        for (quality, files) in [("q0", q0_files), ("q1", q1_files)] {
            for source in files {
                let file_name = source.file_name().unwrap();
                let destination = Path::new(&output).join(quality).join(file_name);
                tasks.push((source, destination));
            }
        }
        tasks.par_iter().try_for_each(|(source, destination)| {
            duplicate_parquet_shard(
                source,
                destination,
                &collapsed_contigs,
                seed as u64,
                (seed as u64).wrapping_mul(2),
            )
        })?;
        copy_metadata_counts(self.file.as_str(), output.as_str())?;

        log::info!(
            "Successful output a contig duplicated pairs file into {}",
            output
        );
        Ok(())
    }

    pub fn to_bam(&self, min_quality: u8, output: &String, threads: usize) -> anyResult<()> {
        use hashbrown::HashMap;
        use polars::prelude::*;
        use rust_htslib::bam::record::{Cigar, CigarString};
        use rust_htslib::bam::{self, Header, HeaderView, Record, Writer, header::HeaderRecord};

        polars::enable_string_cache();

        let min_mapq = min_quality as u32;
        let files = if min_mapq == 0 {
            collect_parquet_files(format!("{}/q0", self.file).as_str())
        } else {
            collect_parquet_files(format!("{}/q1", self.file).as_str())
        };

        log::info!("Parsing _contigsizes for BAM header ...");
        let contigsize_file = format!("{}/_contigsizes", self.file);
        let reader = crate::core::common_reader(&contigsize_file);

        let mut bam_header = Header::new();
        let mut hd_record = HeaderRecord::new(b"HD");
        hd_record.push_tag(b"VN", &"1.6");
        hd_record.push_tag(b"SO", &"unsorted");
        bam_header.push_record(&hd_record);

        let mut contig_idx: HashMap<String, i32> = HashMap::new();
        for (i, record) in reader.lines().enumerate() {
            let record = record.unwrap();
            let mut s = record.split('\t');
            if let (Some(contig), Some(size_str)) = (s.next(), s.next()) {
                let size: u64 = size_str.parse().unwrap_or(0);
                let mut sq_record = HeaderRecord::new(b"SQ");
                sq_record.push_tag(b"SN", contig);
                sq_record.push_tag(b"LN", &size);
                bam_header.push_record(&sq_record);
                contig_idx.insert(contig.to_string(), i as i32);
            }
        }

        let mut pg_record = HeaderRecord::new(b"PG");
        pg_record.push_tag(b"ID", &"pqs2bam");
        pg_record.push_tag(b"PN", &"cphasing-rs");
        pg_record.push_tag(b"VN", env!("CARGO_PKG_VERSION"));
        bam_header.push_record(&pg_record);

        let bam_header_view = HeaderView::from_header(&bam_header);
        let mut wtr = Writer::from_path(output, &bam_header, bam::Format::Bam).unwrap();
        let _ = wtr.set_threads(threads);

        let dummy_cigar = CigarString(vec![Cigar::Match(1)]);

        log::info!("Writing mapping records to {} ...", output);
        for file in files.into_iter() {
            let df = match LazyFrame::scan_parquet(&file, ScanArgsParquet::default()) {
                Ok(df) => df,
                Err(_) => {
                    log::warn!("Skip empty or unparsable file: {:?}", file);
                    continue;
                }
            };

            let df = if min_mapq > 1 {
                df.filter(col("mapq").gt_eq(min_mapq))
            } else {
                df
            }
            .collect()
            .unwrap();

            let nrows = df.height();
            if nrows == 0 {
                continue;
            }

            let cat_col1 = df.column("chrom1").unwrap().categorical().unwrap();
            let rev_map1 = cat_col1.get_rev_map();

            let cat_col2 = df.column("chrom2").unwrap().categorical().unwrap();
            let rev_map2 = cat_col2.get_rev_map();

            let strand_col1 = df.column("strand1").unwrap().categorical().unwrap();
            let rev_strand1 = strand_col1.get_rev_map();

            let strand_col2 = df.column("strand2").unwrap().categorical().unwrap();
            let rev_strand2 = strand_col2.get_rev_map();

            for i in 0..nrows {
                let row = df.get(i).unwrap();
                let read_idx = match row.get(0) {
                    Some(AnyValue::String(v)) => v,
                    _ => continue,
                };
                let chrom1 = match row.get(1) {
                    Some(AnyValue::Categorical(v, _, _)) => rev_map1.get(*v),
                    _ => continue,
                };
                let pos1: i64 = match row.get(2) {
                    Some(AnyValue::UInt32(v)) => *v as i64,
                    Some(AnyValue::UInt64(v)) => *v as i64,
                    Some(AnyValue::Int32(v)) => *v as i64,
                    Some(AnyValue::Int64(v)) => *v as i64,
                    _ => continue,
                };
                let chrom2 = match row.get(3) {
                    Some(AnyValue::Categorical(v, _, _)) => rev_map2.get(*v),
                    _ => continue,
                };
                let pos2: i64 = match row.get(4) {
                    Some(AnyValue::UInt32(v)) => *v as i64,
                    Some(AnyValue::UInt64(v)) => *v as i64,
                    Some(AnyValue::Int32(v)) => *v as i64,
                    Some(AnyValue::Int64(v)) => *v as i64,
                    _ => continue,
                };
                let strand1 = match row.get(5) {
                    Some(AnyValue::Categorical(v, _, _)) => rev_strand1.get(*v),
                    _ => continue,
                };
                let strand2 = match row.get(6) {
                    Some(AnyValue::Categorical(v, _, _)) => rev_strand2.get(*v),
                    _ => continue,
                };
                let mapq = match row.get(7) {
                    Some(AnyValue::UInt8(v)) => *v,
                    _ => 60,
                };

                let tid1 = *contig_idx.get(chrom1).unwrap_or(&-1);
                let tid2 = *contig_idx.get(chrom2).unwrap_or(&-1);

                if tid1 == -1 || tid2 == -1 {
                    continue;
                }

                let rev1 = strand1 == "-";
                let rev2 = strand2 == "-";

                // Pair-format is 1-based, however BAM pos is 0-based. Subtract 1 and clamp to at least 0.
                let p1_0based = (pos1 - 1).max(0);
                let p2_0based = (pos2 - 1).max(0);

                let mut rec1 = Record::new();
                let mut rec2 = Record::new();

                // Read 1 Setup
                rec1.set(read_idx.as_bytes(), Some(&dummy_cigar), b"N", b"!");
                rec1.set_tid(tid1);
                rec1.set_pos(p1_0based);
                rec1.set_mtid(tid2);
                rec1.set_mpos(p2_0based);
                rec1.set_mapq(mapq);
                let flag1 =
                    0x01 | 0x40 | (if rev1 { 0x10 } else { 0 }) | (if rev2 { 0x20 } else { 0 });
                rec1.set_flags(flag1);

                // Read 2 Setup
                rec2.set(read_idx.as_bytes(), Some(&dummy_cigar), b"N", b"!");
                rec2.set_tid(tid2);
                rec2.set_pos(p2_0based);
                rec2.set_mtid(tid1);
                rec2.set_mpos(p1_0based);
                rec2.set_mapq(mapq);
                let flag2 =
                    0x01 | 0x80 | (if rev2 { 0x10 } else { 0 }) | (if rev1 { 0x20 } else { 0 });
                rec2.set_flags(flag2);

                wtr.write(&rec1).unwrap();
                wtr.write(&rec2).unwrap();
            }
        }

        log::info!("Successful output bam file `{}`", output);
        Ok(())
    }

    pub fn to_porec(
        &self,
        min_quality: u8,
        output: &String,
        enzyme_bed: &String,
        min_edge_support: u32,
        min_clique_size: usize,
        max_component_size: usize,
        threads: usize,
    ) -> anyResult<()> {
        use polars::prelude::*;
        use rayon::prelude::*;
        use rust_lapper::{Interval, Lapper};

        enable_string_cache();

        unsafe {
            std::env::set_var("POLARS_MAX_THREADS", format!("{}", threads));
        }

        let (chrom_lappers, frag_id_strs) = load_enzyme_bed_to_lapper(enzyme_bed)?;

        let min_mapq = min_quality as u32;
        let files = if min_mapq == 0 {
            collect_parquet_files(format!("{}/q0", self.file).as_str())
        } else {
            collect_parquet_files(format!("{}/q1", self.file).as_str())
        };

        log::info!(
            "[to_porec] start: files={}, enzyme_bed={}, min_mapq={}, min_edge_support={}, min_clique_size={}, max_component_size={}",
            files.len(),
            enzyme_bed,
            min_mapq,
            min_edge_support,
            min_clique_size,
            max_component_size
        );

        type Node = u32;
        type EdgeKey = (Node, Node);

        let n_shards = 128usize;
        let shards_adj: Arc<Vec<Mutex<HashMap<Node, HashSet<Node>>>>> =
            Arc::new((0..n_shards).map(|_| Mutex::new(HashMap::new())).collect());
        let shards_sup: Arc<Vec<Mutex<HashMap<EdgeKey, u32>>>> =
            Arc::new((0..n_shards).map(|_| Mutex::new(HashMap::new())).collect());

        let shard_of = |a: Node, b: Node| -> usize {
            let mut h = XxHash64::default();
            a.hash(&mut h);
            b.hash(&mut h);
            (h.finish() as usize) % n_shards
        };

        files.par_iter().for_each(|file| {
            let mut lf = match LazyFrame::scan_parquet(file, ScanArgsParquet::default()) {
                Ok(lf) => lf,
                Err(_) => return,
            };

            let mut has_mapq = lf
                .collect_schema()
                .map(|s| s.contains("mapq"))
                .unwrap_or(false);
            let mut lf = lf.select([
                col("chrom1"),
                col("pos1"),
                col("chrom2"),
                col("pos2"),
                if has_mapq {
                    col("mapq")
                } else {
                    lit(255u8).alias("mapq")
                },
            ]);

            if min_mapq > 0 {
                lf = lf.filter(col("mapq").cast(DataType::UInt32).gt_eq(lit(min_mapq)));
            }

            let df = match lf.collect() {
                Ok(df) => df,
                Err(_) => return,
            };
            if df.height() == 0 {
                return;
            }

            let chrom1 = match df.column("chrom1").and_then(|s| s.categorical()) {
                Ok(x) => x,
                Err(_) => return,
            };
            let chrom2 = match df.column("chrom2").and_then(|s| s.categorical()) {
                Ok(x) => x,
                Err(_) => return,
            };
            let pos1 = match df.column("pos1").and_then(|s| s.u32()) {
                Ok(x) => x,
                Err(_) => return,
            };
            let pos2 = match df.column("pos2").and_then(|s| s.u32()) {
                Ok(x) => x,
                Err(_) => return,
            };

            let rev1 = chrom1.get_rev_map();
            let rev2 = chrom2.get_rev_map();

            let pchrom1 = chrom1.physical();
            let pchrom2 = chrom2.physical();

            let mut local_edges: HashMap<EdgeKey, u32> = HashMap::new();
            let n = df.height();

            for i in 0..n {
                let c1p = pchrom1.get(i);
                let c2p = pchrom2.get(i);
                let p1 = pos1.get(i);
                let p2 = pos2.get(i);
                if c1p.is_none() || c2p.is_none() || p1.is_none() || p2.is_none() {
                    continue;
                }

                let c1 = rev1.get(c1p.unwrap());
                let c2 = rev2.get(c2p.unwrap());

                let p1_1 = p1.unwrap();
                let p2_1 = p2.unwrap();
                if p1_1 == 0 || p2_1 == 0 {
                    continue;
                }
                let p1_0 = p1_1 - 1;
                let p2_0 = p2_1 - 1;

                let f1 = map_to_frag_id(c1, p1_0, &chrom_lappers);
                let f2 = map_to_frag_id(c2, p2_0, &chrom_lappers);
                let (Some(f1), Some(f2)) = (f1, f2) else {
                    continue;
                };
                if f1 == f2 {
                    continue;
                }

                let (a, b) = if f1 < f2 { (f1, f2) } else { (f2, f1) };
                *local_edges.entry((a, b)).or_insert(0) += 1;
            }

            for ((a, b), c) in local_edges {
                let sid = shard_of(a, b);
                {
                    let mut sup = shards_sup[sid].lock().unwrap();
                    *sup.entry((a, b)).or_insert(0) += c;
                }
            }
        });

        (0..n_shards).into_par_iter().for_each(|sid| {
            let sup = {
                let mut lock = shards_sup[sid].lock().unwrap();
                std::mem::take(&mut *lock)
            };
            if sup.is_empty() {
                return;
            }

            let mut adj_local: HashMap<Node, HashSet<Node>> = HashMap::new();
            for ((a, b), c) in sup {
                if c < min_edge_support {
                    continue;
                }
                adj_local.entry(a).or_default().insert(b);
                adj_local.entry(b).or_default().insert(a);
            }

            for (node, neighs) in adj_local {
                let nid = (node as usize) % n_shards;
                let mut lock = shards_adj[nid].lock().unwrap();
                lock.entry(node).or_default().extend(neighs);
            }
        });

        let mut adj: HashMap<Node, HashSet<Node>> = HashMap::new();
        let shards_adj = Arc::try_unwrap(shards_adj).expect("adj Arc unwrap failed");
        for m in shards_adj {
            let inner = m.into_inner().unwrap();
            for (k, v) in inner {
                adj.entry(k).or_default().extend(v);
            }
        }

        log::info!("[to_porec] graph nodes={}, output={}", adj.len(), output);

        let components = connected_components(&adj, max_component_size);
        log::info!(
            "[to_porec] components={}, skipped_large={}",
            components.found,
            components.skipped_large
        );

        let mut wtr = common_writer(output.as_str());
        let wtr = Arc::new(Mutex::new(&mut wtr));

        components
            .comps
            .into_par_iter()
            .enumerate()
            .for_each(|(ci, comp)| {
                let mut comp_nodes = comp;
                comp_nodes.sort_unstable();

                let comp_set: HashSet<Node> = comp_nodes.iter().copied().collect();
                if comp_nodes.len() < min_clique_size {
                    return;
                }

                let neigh = |v: Node| -> HashSet<Node> {
                    adj.get(&v)
                        .map(|hs| {
                            hs.iter()
                                .filter(|&&u| comp_set.contains(&u))
                                .copied()
                                .collect()
                        })
                        .unwrap_or_default()
                };

                let all_vertices: HashSet<Node> = comp_set.clone();
                let mut cliques: Vec<Vec<Node>> = Vec::new();

                bron_kerbosch_pivot(
                    &mut Vec::new(),
                    &all_vertices,
                    &HashSet::new(),
                    &neigh,
                    &mut cliques,
                    min_clique_size,
                );

                if cliques.is_empty() {
                    return;
                }

                let mut out = String::new();
                for (ki, mut clique) in cliques.into_iter().enumerate() {
                    clique.sort_unstable();
                    if clique.len() < min_clique_size {
                        continue;
                    }

                    let read_id = format!("v_read_comp{}_cl{}", ci, ki);
                    out.push_str(&read_id);
                    for &fid in &clique {
                        let name = frag_id_strs
                            .get(fid as usize)
                            .map(|s| s.as_str())
                            .unwrap_or("NA:0");
                        out.push_str(&format!("\t{}", name));
                    }
                    out.push('\n');
                }

                if !out.is_empty() {
                    let mut lock = wtr.lock().unwrap();
                    let _ = lock.write_all(out.as_bytes());
                }
            });
        {
            let mut w = wtr.lock().unwrap();
            w.flush()?;
        }

        log::info!("[to_porec] done: {}", output);
        Ok(())
    }
}

fn collect_parquet_files(parquets_dir: &str) -> Vec<PathBuf> {
    let mut files = Vec::new();
    for entry in WalkDir::new(parquets_dir) {
        match entry {
            Ok(entry) => {
                if entry.path().is_file() {
                    let path = entry.path();
                    if let Some(ext) = path.extension() {
                        if ext == "parquet" || ext == "pq" {
                            files.push(path.to_path_buf());
                        }
                    }
                }
            }
            Err(e) => {
                eprintln!("Error reading directory entry: {}", e);
            }
        }
    }
    files
}

pub fn merge_pqs(input: Vec<&String>, output: &String) -> anyResult<()> {
    let _ = std::fs::create_dir_all(output);
    let _ = std::fs::create_dir_all(format!("{}/q0", output));
    let _ = std::fs::create_dir_all(format!("{}/q1", output));

    let _ = std::fs::copy(
        format!("{}/_contigsizes", input[0]),
        format!("{}/_contigsizes", output),
    );
    let _ = std::fs::copy(
        format!("{}/_metadata", input[0]),
        format!("{}/_metadata", output),
    );
    let _ = std::fs::copy(
        format!("{}/_readme", input[0]),
        format!("{}/_readme", output),
    );
    merge_cn_info(&input, Path::new(output))?;

    let mut q0_pq_files = Vec::new();
    let mut q1_pq_files = Vec::new();

    let mut q0_total: u64 = 0;
    let mut q1_total: u64 = 0;

    for file in input {
        let p = PQS::new(file);
        if !p.is_pqs() {
            log::warn!("{} is not a valid PQS directory, skipped.", file);
            continue;
        }

        if let Some((q1, q0)) = read_metadata_counts(file.as_str()) {
            q0_total = q0_total.saturating_add(q0);
            q1_total = q1_total.saturating_add(q1);
        } else {
            log::warn!(
                "No _metadata_counts in {}, merged output will miss these counts unless regenerated.",
                file
            );
        }

        let q0 = format!("{}/q0", file);
        let q1 = format!("{}/q1", file);

        let q0_files = collect_parquet_files(q0.as_str());
        let q1_files = collect_parquet_files(q1.as_str());

        q0_pq_files.extend(q0_files);
        q1_pq_files.extend(q1_files);
    }

    rayon::join(
        || {
            q0_pq_files.par_iter().enumerate().for_each(|(idx, file)| {
                let output_file = format!("{}/q0/{}.parquet", output, idx);
                let _ = std::fs::copy(file, output_file);
            });
        },
        || {
            q1_pq_files.par_iter().enumerate().for_each(|(idx, file)| {
                let output_file = format!("{}/q1/{}.parquet", output, idx);
                let _ = std::fs::copy(file, output_file);
            });
        },
    );

    if q0_total > 0 || q1_total > 0 {
        if let Err(e) = write_metadata_counts(output.as_str(), q0_total, q1_total) {
            log::warn!("Failed to write _metadata_counts for merged PQS: {}", e);
        }
    } else {
        log::warn!("Merged PQS: no counts found from inputs; _metadata_counts not written.");
    }
    // q0_pq_files.into_par_iter().enumerate().for_each(|(idx, file)| {
    //     let output_file = format!("{}/q0/{}.parquet", output, idx);
    //     let _ = std::fs::copy(file, output_file);
    // });

    // q1_pq_files.into_par_iter().enumerate().for_each(|(idx, file)| {
    //     let output_file = format!("{}/q1/{}.parquet", output, idx);
    //     let _ = std::fs::copy(file, output_file);
    // });
    Ok(())
}

#[derive(Debug, Clone)]
struct ContigMapRec {
    contig: String,
    start: u32,
    end: u32,
}

fn parse_contig_bed_to_lapper(
    bed: &str,
) -> anyResult<(
    HashMap<String, Lapper<u32, usize>>,
    Vec<ContigMapRec>,
    HashMap<String, u32>,
    BTreeMap<String, HashSet<String>>,
)> {
    // Return:
    // 1) per-chrom lapper of intervals -> index into `recs`
    // 2) recs: idx -> (contig, start, end)
    // 3) contig_sizes: contig -> length
    let f = common_reader(bed);
    let rdr = BufReader::new(f);

    let mut recs: Vec<ContigMapRec> = Vec::new();
    let mut chrom_to_intervals: HashMap<String, Vec<Interval<u32, usize>>> = HashMap::new();
    let mut contig_sizes: HashMap<String, u32> = HashMap::new();
    let mut cn_mapping = BTreeMap::<String, HashSet<String>>::new();

    for (ln, line) in rdr.lines().enumerate() {
        let line = line?;
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = s.split_whitespace().collect();
        if fields.len() < 4 {
            return Err(anyhow::anyhow!(
                "Invalid BED at line {}: expected 4 cols, got {}",
                ln + 1,
                fields.len()
            ));
        }
        let chrom = fields[0].to_string();
        let start: u32 = fields[1].parse()?;
        let end: u32 = fields[2].parse()?;
        let contig = fields[3].to_string();
        if end <= start {
            return Err(anyhow::anyhow!(
                "Invalid interval at line {}: start>=end ({}-{})",
                ln + 1,
                start,
                end
            ));
        }

        let idx = recs.len();
        recs.push(ContigMapRec {
            contig: contig.clone(),
            start,
            end,
        });

        chrom_to_intervals.entry(chrom).or_default().push(Interval {
            start,
            stop: end,
            val: idx,
        });

        cn_mapping
            .entry(fields[0].to_string())
            .or_default()
            .insert(contig.clone());
        contig_sizes.insert(contig, end - start);
    }

    let mut chrom_lappers: HashMap<String, Lapper<u32, usize>> = HashMap::new();
    for (chrom, mut ivs) in chrom_to_intervals {
        ivs.sort_by_key(|iv| iv.start);
        chrom_lappers.insert(chrom, Lapper::new(ivs));
    }
    Ok((chrom_lappers, recs, contig_sizes, cn_mapping))
}

#[inline]
fn map_chrpos_to_contig(
    chrom: &str,
    pos_1based: u32,
    chrom_lappers: &HashMap<String, Lapper<u32, usize>>,
    recs: &Vec<ContigMapRec>,
) -> Option<(String, u32)> {
    let p0 = pos_1based.checked_sub(1)?;
    let lap = chrom_lappers.get(chrom)?;
    let mut it = lap.find(p0, p0 + 1);
    let hit = it.next()?;

    // hit.val: usize (not a reference)
    let rec = &recs[hit.val];

    let contig_pos_1based = p0 - rec.start + 1;
    Some((rec.contig.clone(), contig_pos_1based))
}

#[derive(Debug, Clone)]
struct BedContigIv {
    start: u32,
    end: u32,
    contig_id: u32,
    contig_start: u32, // for converting chr pos to contig pos
}

fn parse_contig_bed_index(
    bed: &str,
) -> anyResult<(
    HashMap<String, Vec<BedContigIv>>,
    Vec<String>,
    HashMap<String, u32>,
)> {
    let f = common_reader(bed);
    let rdr = BufReader::new(f);

    let mut contig_name_to_id: HashMap<String, u32> = HashMap::new();
    let mut contigs: Vec<String> = Vec::new();
    let mut contig_sizes: HashMap<String, u32> = HashMap::new();

    let mut chrom_ivs: HashMap<String, Vec<BedContigIv>> = HashMap::new();

    for (ln, line) in rdr.lines().enumerate() {
        let line = line?;
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = s.split_whitespace().collect();
        if fields.len() < 4 {
            return Err(anyhow::anyhow!(
                "Invalid BED at line {}: expected 4 cols, got {}",
                ln + 1,
                fields.len()
            ));
        }
        let chrom = fields[0].to_string();
        let start: u32 = fields[1].parse()?;
        let end: u32 = fields[2].parse()?;
        let contig = fields[3].to_string();
        if end <= start {
            return Err(anyhow::anyhow!(
                "Invalid interval at line {}: start>=end ({}-{})",
                ln + 1,
                start,
                end
            ));
        }

        let contig_id = *contig_name_to_id.entry(contig.clone()).or_insert_with(|| {
            let id = contigs.len() as u32;
            contigs.push(contig.clone());
            id
        });

        chrom_ivs.entry(chrom).or_default().push(BedContigIv {
            start,
            end,
            contig_id,
            contig_start: start,
        });

        contig_sizes.insert(contig, end - start);
    }

    // sort each chrom intervals by start for binary search
    for (_chrom, ivs) in chrom_ivs.iter_mut() {
        ivs.sort_by_key(|x| x.start);
    }

    Ok((chrom_ivs, contigs, contig_sizes))
}

#[inline]
fn map_chrpos_to_contig_fast(
    chrom: &str,
    pos_1based: u32,
    chrom_ivs: &HashMap<String, Vec<BedContigIv>>,
) -> Option<(u32, u32)> {
    let p0 = pos_1based.checked_sub(1)?;
    let ivs = chrom_ivs.get(chrom)?;
    // find rightmost interval with start <= p0
    let mut lo = 0usize;
    let mut hi = ivs.len();
    while lo < hi {
        let mid = (lo + hi) >> 1;
        if ivs[mid].start <= p0 {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    if lo == 0 {
        return None;
    }
    let iv = &ivs[lo - 1];
    if p0 < iv.end {
        let contig_pos_1based = p0 - iv.contig_start + 1;
        Some((iv.contig_id, contig_pos_1based))
    } else {
        None
    }
}

pub fn chr_pairs_pqs_to_contig_pqs(
    input_pqs: &String,
    contig_bed: &String,
    output: &String,
    threads: usize,
) -> anyResult<()> {
    enable_string_cache();

    let input_path = Path::new(input_pqs);
    if !input_path.is_dir() {
        bail!(
            "pairs-chr2ctg only supports a pairs PQS directory; text .pairs and .pairs.gz inputs are not supported: {}",
            input_path.display()
        );
    }
    let p = PQS::new(input_pqs);
    if !p.is_pqs() {
        bail!(
            "pairs-chr2ctg requires a valid pairs PQS directory containing q0, q1, and _contigsizes: {}",
            input_path.display()
        );
    }
    let metadata_path = input_path.join("_metadata");
    let metadata = std::fs::read_to_string(&metadata_path)
        .with_context(|| format!("failed to read {}", metadata_path.display()))?;
    if !(metadata.contains("'format': 'pairs'") || metadata.contains("\"format\": \"pairs\"")) {
        bail!(
            "pairs-chr2ctg requires a pairs PQS input ('format': 'pairs'); other PQS formats are not supported: {}",
            input_path.display()
        );
    }

    let (chrom_lappers, recs, contig_sizes, cn_mapping) = parse_contig_bed_to_lapper(contig_bed)?;

    // prepare output dirs
    std::fs::create_dir_all(output)?;
    std::fs::create_dir_all(format!("{}/q0", output))?;
    std::fs::create_dir_all(format!("{}/q1", output))?;
    let _ = std::fs::copy(
        format!("{}/_metadata", input_pqs),
        format!("{}/_metadata", output),
    );
    let _ = std::fs::copy(
        format!("{}/_readme", input_pqs),
        format!("{}/_readme", output),
    );

    // write new _contigsizes
    {
        let mut w = common_writer(format!("{}/_contigsizes", output).as_str());
        let mut names: Vec<_> = contig_sizes.keys().cloned().collect();
        names.sort();
        for name in names {
            let sz = contig_sizes.get(&name).unwrap();
            writeln!(w, "{}\t{}", name, sz)?;
        }
        w.flush()?;
    }

    // only read q0
    let q0_files = collect_parquet_files(format!("{}/q0", input_pqs).as_str());

    let q0_total = Arc::new(AtomicU64::new(0));
    let q1_total = Arc::new(AtomicU64::new(0));

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()?;
    pool.install(|| -> anyResult<()> {
        q0_files
            .par_iter()
            .enumerate()
            .try_for_each(|(idx, file)| -> anyResult<()> {
                let lf = LazyFrame::scan_parquet(file, ScanArgsParquet::default())
                    .map_err(|e| anyhow::anyhow!("scan_parquet failed: {:?}: {}", file, e))?;

                let df = lf
                    .select([
                        col("read_idx"),
                        col("chrom1"),
                        col("pos1"),
                        col("chrom2"),
                        col("pos2"),
                        col("strand1"),
                        col("strand2"),
                        col("mapq"),
                    ])
                    .collect()
                    .map_err(|e| anyhow::anyhow!("collect failed: {:?}: {}", file, e))?;

                // empty input -> write empty outputs
                if df.height() == 0 {
                    let out_q0 = format!("{}/q0/{}.parquet", output, idx);
                    let out_q1 = format!("{}/q1/{}.parquet", output, idx);
                    let mut f0 = File::create(&out_q0)?;
                    let mut f1 = File::create(&out_q1)?;
                    let mut empty0 = df.clone();
                    let mut empty1 = df;
                    ParquetWriter::new(&mut f0).finish(&mut empty0)?;
                    ParquetWriter::new(&mut f1).finish(&mut empty1)?;
                    return Ok(());
                }

                // Convert to concrete types for fast loop
                let read_idx = df.column("read_idx")?.str()?;
                let chrom1 = df.column("chrom1")?.categorical()?;
                let pos1 = df.column("pos1")?.u32()?;
                let chrom2 = df.column("chrom2")?.categorical()?;
                let pos2 = df.column("pos2")?.u32()?;
                let strand1 = df.column("strand1")?.categorical()?;
                let strand2 = df.column("strand2")?.categorical()?;
                let mapq = df.column("mapq")?.u8()?;

                let rev_c1 = chrom1.get_rev_map();
                let rev_c2 = chrom2.get_rev_map();
                let rev_s1 = strand1.get_rev_map();
                let rev_s2 = strand2.get_rev_map();

                let n = df.height();
                let mut out_read: Vec<String> = Vec::with_capacity(n);
                let mut out_c1: Vec<String> = Vec::with_capacity(n);
                let mut out_p1: Vec<u32> = Vec::with_capacity(n);
                let mut out_c2: Vec<String> = Vec::with_capacity(n);
                let mut out_p2: Vec<u32> = Vec::with_capacity(n);
                let mut out_s1: Vec<String> = Vec::with_capacity(n);
                let mut out_s2: Vec<String> = Vec::with_capacity(n);
                let mut out_mq: Vec<u8> = Vec::with_capacity(n);

                for i in 0..n {
                    let rid = read_idx.get(i);
                    let c1_phys = chrom1.physical().get(i);
                    let c2_phys = chrom2.physical().get(i);
                    let p1 = pos1.get(i);
                    let p2 = pos2.get(i);
                    let s1_phys = strand1.physical().get(i);
                    let s2_phys = strand2.physical().get(i);
                    let mq = mapq.get(i);

                    if rid.is_none()
                        || c1_phys.is_none()
                        || c2_phys.is_none()
                        || p1.is_none()
                        || p2.is_none()
                        || s1_phys.is_none()
                        || s2_phys.is_none()
                        || mq.is_none()
                    {
                        continue;
                    }

                    let chrom1_name = rev_c1.get(c1_phys.unwrap());
                    let chrom2_name = rev_c2.get(c2_phys.unwrap());
                    let p1 = p1.unwrap();
                    let p2 = p2.unwrap();

                    let m1 = map_chrpos_to_contig(chrom1_name, p1, &chrom_lappers, &recs);
                    let m2 = map_chrpos_to_contig(chrom2_name, p2, &chrom_lappers, &recs);
                    if m1.is_none() || m2.is_none() {
                        continue;
                    }
                    let (nc1, np1) = m1.unwrap();
                    let (nc2, np2) = m2.unwrap();

                    let (fc1, fp1, fc2, fp2) = if nc1 <= nc2 {
                        (nc1, np1, nc2, np2)
                    } else {
                        (nc2, np2, nc1, np1)
                    };

                    out_read.push(rid.unwrap().to_string());
                    out_c1.push(fc1);
                    out_p1.push(fp1);
                    out_c2.push(fc2);
                    out_p2.push(fp2);
                    out_s1.push(rev_s1.get(s1_phys.unwrap()).to_string());
                    out_s2.push(rev_s2.get(s2_phys.unwrap()).to_string());
                    out_mq.push(mq.unwrap());
                }

                let mut out_df = df![
                    "read_idx" => out_read,
                    "chrom1" => out_c1,
                    "pos1" => out_p1,
                    "chrom2" => out_c2,
                    "pos2" => out_p2,
                    "strand1" => out_s1,
                    "strand2" => out_s2,
                    "mapq" => out_mq
                ]?;

                out_df = out_df
                    .lazy()
                    .with_column(
                        col("chrom1")
                            .cast(DataType::Categorical(None, CategoricalOrdering::Physical)),
                    )
                    .with_column(
                        col("chrom2")
                            .cast(DataType::Categorical(None, CategoricalOrdering::Physical)),
                    )
                    .with_column(
                        col("strand1")
                            .cast(DataType::Categorical(None, CategoricalOrdering::Physical)),
                    )
                    .with_column(
                        col("strand2")
                            .cast(DataType::Categorical(None, CategoricalOrdering::Physical)),
                    )
                    .collect()?;

                // write q0
                let out_q0 = format!("{}/q0/{}.parquet", output, idx);
                let mut f0 = File::create(&out_q0)?;
                ParquetWriter::new(&mut f0).finish(&mut out_df)?;
                q0_total.fetch_add(out_df.height() as u64, Ordering::Relaxed);

                // derive and write q1 from q0 output
                let mut out_df_q1 = out_df
                    .lazy()
                    .filter(col("mapq").gt_eq(lit(1u8)))
                    .collect()?;
                let out_q1 = format!("{}/q1/{}.parquet", output, idx);
                let mut f1 = File::create(&out_q1)?;
                ParquetWriter::new(&mut f1).finish(&mut out_df_q1)?;
                q1_total.fetch_add(out_df_q1.height() as u64, Ordering::Relaxed);

                Ok(())
            })?;
        Ok(())
    })?;

    write_metadata_counts(
        output.as_str(),
        q0_total.load(Ordering::Relaxed),
        q1_total.load(Ordering::Relaxed),
    )?;
    write_remapped_cn_info(input_path, &cn_mapping, Path::new(output))?;
    Ok(())
}

pub fn downsample_pqs(
    input_pqs: &String,
    output: &String,
    n: Option<u64>,
    prob: Option<f64>,
    seed: u64,
    min_mapq: u8,
    threads: usize,
) -> anyResult<()> {
    enable_string_cache();

    let p = PQS::new(input_pqs);
    if !p.is_pqs() {
        return Err(anyhow::anyhow!(
            "Input is not a valid PQS dir: {}",
            input_pqs
        ));
    }

    if n.is_none() && prob.is_none() {
        return Err(anyhow::anyhow!(
            "downsample_pqs: either n or prob must be provided"
        ));
    }
    if let Some(p) = prob {
        if !(0.0..=1.0).contains(&p) {
            return Err(anyhow::anyhow!(
                "downsample_pqs: prob must be in [0,1], got {}",
                p
            ));
        }
    }

    // prepare output dirs
    std::fs::create_dir_all(output)?;
    std::fs::create_dir_all(format!("{}/q0", output))?;
    std::fs::create_dir_all(format!("{}/q1", output))?;

    // copy metadata/readme/contigsizes
    let _ = std::fs::copy(
        format!("{}/_contigsizes", input_pqs),
        format!("{}/_contigsizes", output),
    );
    let _ = std::fs::copy(
        format!("{}/_metadata", input_pqs),
        format!("{}/_metadata", output),
    );
    let _ = std::fs::copy(
        format!("{}/_readme", input_pqs),
        format!("{}/_readme", output),
    );
    copy_cn_info(Path::new(input_pqs), Path::new(output))?;

    let q0_files = collect_parquet_files(format!("{}/q0", input_pqs).as_str());
    if q0_files.is_empty() {
        return Err(anyhow::anyhow!(
            "No parquet files found under {}/q0",
            input_pqs
        ));
    }

    // ---------- Pass 1: count eligible rows ----------
    // Eligibility: (min_mapq==0) or (mapq >= min_mapq)
    let total_eligible = Arc::new(AtomicU64::new(0));

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .stack_size(16 * 1024 * 1024)
        .build()?;

    pool.install(|| {
        q0_files.par_iter().for_each(|file| {
            let lf = match LazyFrame::scan_parquet(file, ScanArgsParquet::default()) {
                Ok(lf) => lf,
                Err(_) => return,
            };

            // Only need mapq column
            let df = match lf.select([col("mapq")]).collect() {
                Ok(df) => df,
                Err(_) => return,
            };
            if df.height() == 0 {
                return;
            }

            let mq = match df.column("mapq").ok().and_then(|s| s.u8().ok()) {
                Some(x) => x,
                None => return,
            };

            let mut c: u64 = 0;
            if min_mapq == 0 {
                c = mq.len() as u64;
            } else {
                for v in mq.into_no_null_iter() {
                    if v >= min_mapq {
                        c += 1;
                    }
                }
            }
            total_eligible.fetch_add(c, Ordering::Relaxed);
        });
    });

    let total_eligible = total_eligible.load(Ordering::Relaxed);
    if total_eligible == 0 {
        // still write empty outputs (and metadata_counts=0)
        for (i, _file) in q0_files.iter().enumerate() {
            let out_q0 = format!("{}/q0/{}.parquet", output, i);
            let out_q1 = format!("{}/q1/{}.parquet", output, i);
            let mut f0 = File::create(&out_q0)?;
            let mut f1 = File::create(&out_q1)?;
            let mut empty = DataFrame::empty();
            ParquetWriter::new(&mut f0).finish(&mut empty)?;
            ParquetWriter::new(&mut f1).finish(&mut empty)?;
        }
        write_metadata_counts(output.as_str(), 0, 0)?;
        return Ok(());
    }

    // ---------- Determine sampling parameters ----------
    // If `n` is set, compute keep_prob = min(1, n/total_eligible), then do prob sampling.
    // This is deterministic and parallel-friendly, but keeps approximately n rows (binomial variance).
    // For a strict "exactly n" sampler, we would need a reservoir across all parquet rows.
    let keep_prob: f64 = if let Some(n_keep) = n {
        if n_keep >= total_eligible {
            1.0
        } else {
            (n_keep as f64) / (total_eligible as f64)
        }
    } else {
        prob.unwrap_or(1.0)
    };

    log::info!(
        "[downsample] eligible_records={}, target_n={:?}, prob_arg={:?}, effective_keep_prob={:.6}, min_mapq={}",
        total_eligible,
        n,
        prob,
        keep_prob,
        min_mapq
    );

    // ---------- Pass 2: write downsampled PQS ----------
    let out_q0_total = Arc::new(AtomicU64::new(0));
    let out_q1_total = Arc::new(AtomicU64::new(0));

    pool.install(|| {
        q0_files.par_iter().enumerate().for_each(|(idx, file)| {
            let lf = match LazyFrame::scan_parquet(file, ScanArgsParquet::default()) {
                Ok(lf) => lf,
                Err(_) => return,
            };

            // select minimal required columns (keep full schema if you prefer, but this is consistent with other converters)
            let df = match lf
                .select([
                    col("read_idx"),
                    col("chrom1"),
                    col("pos1"),
                    col("chrom2"),
                    col("pos2"),
                    col("strand1"),
                    col("strand2"),
                    col("mapq"),
                ])
                .collect()
            {
                Ok(df) => df,
                Err(_) => return,
            };

            if df.height() == 0 {
                // write empty
                let out_q0 = format!("{}/q0/{}.parquet", output, idx);
                let out_q1 = format!("{}/q1/{}.parquet", output, idx);
                let _ = File::create(&out_q0).and_then(|mut f| {
                    ParquetWriter::new(&mut f)
                        .finish(&mut DataFrame::empty())
                        .map_err(|e| std::io::Error::new(std::io::ErrorKind::Other, e))
                });
                let _ = File::create(&out_q1).and_then(|mut f| {
                    ParquetWriter::new(&mut f)
                        .finish(&mut DataFrame::empty())
                        .map_err(|e| std::io::Error::new(std::io::ErrorKind::Other, e))
                });
                return;
            }

            // We downsample by building a boolean mask, using per-row stable seeding:
            // Randomness is independent of row ordering and parallelism.
            //
            // key = (global_seed, file_idx, row_idx, mapq, chrom1_phys, chrom2_phys, pos1, pos2)
            // -> deterministic pseudo-random u64 -> uniform in [0,1)
            //
            // This avoids having to share RNG across threads.
            let mq = match df.column("mapq").ok().and_then(|s| s.u8().ok()) {
                Some(x) => x,
                None => return,
            };

            let chrom1_cat = df.column("chrom1").ok().and_then(|s| s.categorical().ok());
            let chrom2_cat = df.column("chrom2").ok().and_then(|s| s.categorical().ok());
            let pos1 = df.column("pos1").ok().and_then(|s| s.u32().ok());
            let pos2 = df.column("pos2").ok().and_then(|s| s.u32().ok());
            if chrom1_cat.is_none() || chrom2_cat.is_none() || pos1.is_none() || pos2.is_none() {
                return;
            }
            let chrom1_phys = chrom1_cat.unwrap().physical();
            let chrom2_phys = chrom2_cat.unwrap().physical();
            let pos1 = pos1.unwrap();
            let pos2 = pos2.unwrap();

            // Build mask
            let nrows = df.height();
            let mut mask: Vec<bool> = Vec::with_capacity(nrows);

            for i in 0..nrows {
                let mqv = mq.get(i);
                let c1 = chrom1_phys.get(i);
                let c2 = chrom2_phys.get(i);
                let p1 = pos1.get(i);
                let p2 = pos2.get(i);

                if mqv.is_none() || c1.is_none() || c2.is_none() || p1.is_none() || p2.is_none() {
                    mask.push(false);
                    continue;
                }
                let mqv = mqv.unwrap();
                if min_mapq > 0 && mqv < min_mapq {
                    mask.push(false);
                    continue;
                }
                if keep_prob >= 1.0 {
                    mask.push(true);
                    continue;
                }
                if keep_prob <= 0.0 {
                    mask.push(false);
                    continue;
                }

                // deterministic hash -> uniform
                let mut h = XxHash64::with_seed(seed);
                // mix file/row coordinates + some content to reduce accidental correlations
                h.write_u64(idx as u64);
                h.write_u64(i as u64);
                h.write_u8(mqv);
                h.write_u32(c1.unwrap());
                h.write_u32(c2.unwrap());
                h.write_u32(p1.unwrap());
                h.write_u32(p2.unwrap());
                let x = h.finish();
                // convert top 53 bits to f64 in [0,1)
                let u = ((x >> 11) as f64) / ((1u64 << 53) as f64);
                mask.push(u < keep_prob);
            }

            let mask = BooleanChunked::from_slice("mask".into(), &mask);
            let mut out_df = match df.filter(&mask) {
                Ok(df) => df,
                Err(_) => return,
            };

            // Ensure categorical back (may already be categorical)
            out_df = match out_df
                .lazy()
                .with_column(
                    col("chrom1").cast(DataType::Categorical(None, CategoricalOrdering::Physical)),
                )
                .with_column(
                    col("chrom2").cast(DataType::Categorical(None, CategoricalOrdering::Physical)),
                )
                .with_column(
                    col("strand1").cast(DataType::Categorical(None, CategoricalOrdering::Physical)),
                )
                .with_column(
                    col("strand2").cast(DataType::Categorical(None, CategoricalOrdering::Physical)),
                )
                .collect()
            {
                Ok(df) => df,
                Err(_) => return,
            };

            // write q0
            let out_q0_path = format!("{}/q0/{}.parquet", output, idx);
            if let Ok(mut f0) = File::create(&out_q0_path) {
                let _ = ParquetWriter::new(&mut f0).finish(&mut out_df.clone());
            }
            let out_q0_n = out_df.height() as u64;

            // derive q1 as mapq>=1 subset of q0 output
            let mut out_df_q1 = match out_df.lazy().filter(col("mapq").gt_eq(lit(1u8))).collect() {
                Ok(df) => df,
                Err(_) => DataFrame::empty(),
            };
            let out_q1_path = format!("{}/q1/{}.parquet", output, idx);
            if let Ok(mut f1) = File::create(&out_q1_path) {
                let _ = ParquetWriter::new(&mut f1).finish(&mut out_df_q1);
            }

            out_q0_total.fetch_add(out_q0_n, Ordering::Relaxed);

            out_q1_total.fetch_add(out_df_q1.height() as u64, Ordering::Relaxed);
        });
    });

    write_metadata_counts(
        output.as_str(),
        out_q0_total.load(Ordering::Relaxed),
        out_q1_total.load(Ordering::Relaxed),
    )?;

    Ok(())
}

fn parse_prune_table(table_path: &str) -> anyResult<HashSet<(String, String)>> {
    let f = common_reader(table_path);
    let rdr = BufReader::new(f);
    let mut set = HashSet::new();
    for line in rdr.lines().flatten() {
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = s.split_whitespace().collect();
        if fields.len() < 2 {
            continue;
        }
        let c1 = fields[0].to_string();
        let c2 = fields[1].to_string();
        if c1 <= c2 {
            set.insert((c1, c2));
        } else {
            set.insert((c2, c1));
        }
    }
    Ok(set)
}

pub fn prune_pqs(
    input_pqs: &String,
    prune_table: &String,
    output: &String,
    threads: usize,
) -> anyResult<()> {
    enable_string_cache();

    let p = PQS::new(input_pqs);
    if !p.is_pqs() {
        return Err(anyhow::anyhow!(
            "Input is not a valid PQS dir: {}",
            input_pqs
        ));
    }

    let blacklist = parse_prune_table(prune_table)?;
    log::info!(
        "Loaded {} contig pairs to prune from {}",
        blacklist.len(),
        prune_table
    );

    std::fs::create_dir_all(output)?;
    std::fs::create_dir_all(format!("{}/q0", output))?;
    std::fs::create_dir_all(format!("{}/q1", output))?;

    let _ = std::fs::copy(
        format!("{}/_contigsizes", input_pqs),
        format!("{}/_contigsizes", output),
    );
    let _ = std::fs::copy(
        format!("{}/_metadata", input_pqs),
        format!("{}/_metadata", output),
    );
    let _ = std::fs::copy(
        format!("{}/_readme", input_pqs),
        format!("{}/_readme", output),
    );
    copy_cn_info(Path::new(input_pqs), Path::new(output))?;

    let q0_files = collect_parquet_files(format!("{}/q0", input_pqs).as_str());
    if q0_files.is_empty() {
        return Err(anyhow::anyhow!(
            "No parquet files found under {}/q0",
            input_pqs
        ));
    }

    let out_q0_total = Arc::new(AtomicU64::new(0));
    let out_q1_total = Arc::new(AtomicU64::new(0));

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .stack_size(16 * 1024 * 1024)
        .build()?;

    pool.install(|| {
        q0_files.par_iter().enumerate().for_each(|(idx, file)| {
            let lf = match LazyFrame::scan_parquet(file, ScanArgsParquet::default()) {
                Ok(lf) => lf,
                Err(_) => return,
            };

            let df = match lf
                .select([
                    col("read_idx"),
                    col("chrom1"),
                    col("pos1"),
                    col("chrom2"),
                    col("pos2"),
                    col("strand1"),
                    col("strand2"),
                    col("mapq"),
                ])
                .collect()
            {
                Ok(df) => df,
                Err(_) => return,
            };

            if df.height() == 0 {
                let out_q0 = format!("{}/q0/{}.parquet", output, idx);
                let out_q1 = format!("{}/q1/{}.parquet", output, idx);
                let _ = File::create(&out_q0).and_then(|mut f| {
                    ParquetWriter::new(&mut f)
                        .finish(&mut DataFrame::empty())
                        .map_err(|e| std::io::Error::new(std::io::ErrorKind::Other, e))
                });
                let _ = File::create(&out_q1).and_then(|mut f| {
                    ParquetWriter::new(&mut f)
                        .finish(&mut DataFrame::empty())
                        .map_err(|e| std::io::Error::new(std::io::ErrorKind::Other, e))
                });
                return;
            }

            let chrom1_cat = df.column("chrom1").unwrap().categorical().unwrap();
            let chrom2_cat = df.column("chrom2").unwrap().categorical().unwrap();

            let rev1 = chrom1_cat.get_rev_map();
            let rev2 = chrom2_cat.get_rev_map();

            let mut name1_to_phys = HashMap::new();
            let max_id1 = chrom1_cat.physical().max().unwrap_or(0) as usize;
            for i in 0..=max_id1 {
                if let Some(name) = rev1.get_optional(i as u32) {
                    name1_to_phys.insert(name, i as u32);
                }
            }

            let mut name2_to_phys = HashMap::new();
            let max_id2 = chrom2_cat.physical().max().unwrap_or(0) as usize;
            for i in 0..=max_id2 {
                if let Some(name) = rev2.get_optional(i as u32) {
                    name2_to_phys.insert(name, i as u32);
                }
            }

            let mut blacklist_phys = HashSet::new();
            for (c1, c2) in blacklist.iter() {
                if let (Some(&p1), Some(&p2)) = (
                    name1_to_phys.get(c1.as_str()),
                    name2_to_phys.get(c2.as_str()),
                ) {
                    blacklist_phys.insert((p1, p2));
                }
                if let (Some(&p1), Some(&p2)) = (
                    name1_to_phys.get(c2.as_str()),
                    name2_to_phys.get(c1.as_str()),
                ) {
                    blacklist_phys.insert((p1, p2));
                }
            }

            let nrows = df.height();
            let mut mask: Vec<bool> = Vec::with_capacity(nrows);

            let chrom1_phys = chrom1_cat.physical();
            let chrom2_phys = chrom2_cat.physical();

            for i in 0..nrows {
                let c1 = chrom1_phys.get(i);
                let c2 = chrom2_phys.get(i);

                if c1.is_none() || c2.is_none() {
                    mask.push(false);
                    continue;
                }
                let c1_val = c1.unwrap();
                let c2_val = c2.unwrap();

                mask.push(!blacklist_phys.contains(&(c1_val, c2_val)));
            }

            let mask = BooleanChunked::from_slice("mask".into(), &mask);
            let mut out_df = match df.filter(&mask) {
                Ok(df) => df,
                Err(_) => return,
            };

            out_df = match out_df
                .lazy()
                .with_column(
                    col("chrom1").cast(DataType::Categorical(None, CategoricalOrdering::Physical)),
                )
                .with_column(
                    col("chrom2").cast(DataType::Categorical(None, CategoricalOrdering::Physical)),
                )
                .with_column(
                    col("strand1").cast(DataType::Categorical(None, CategoricalOrdering::Physical)),
                )
                .with_column(
                    col("strand2").cast(DataType::Categorical(None, CategoricalOrdering::Physical)),
                )
                .collect()
            {
                Ok(df) => df,
                Err(_) => return,
            };

            let out_q0_path = format!("{}/q0/{}.parquet", output, idx);
            if let Ok(mut f0) = File::create(&out_q0_path) {
                let _ = ParquetWriter::new(&mut f0).finish(&mut out_df.clone());
            }
            let out_q0_n = out_df.height() as u64;

            let mut out_df_q1 = match out_df.lazy().filter(col("mapq").gt_eq(lit(1u8))).collect() {
                Ok(df) => df,
                Err(_) => DataFrame::empty(),
            };
            let out_q1_path = format!("{}/q1/{}.parquet", output, idx);
            if let Ok(mut f1) = File::create(&out_q1_path) {
                let _ = ParquetWriter::new(&mut f1).finish(&mut out_df_q1);
            }

            out_q0_total.fetch_add(out_q0_n, Ordering::Relaxed);
            out_q1_total.fetch_add(out_df_q1.height() as u64, Ordering::Relaxed);
        });
    });

    write_metadata_counts(
        output.as_str(),
        out_q0_total.load(Ordering::Relaxed),
        out_q1_total.load(Ordering::Relaxed),
    )?;

    log::info!("Successful output pruned PQS to `{}`", output);
    Ok(())
}

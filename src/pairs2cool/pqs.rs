//! Project only contact coordinates and quality, without materializing IDs or strands.
use super::*;

use polars::prelude::{
    Column, DataType, ParallelStrategy, ParquetReader, SerReader, UInt8Chunked, UInt32Chunked,
    UInt64Chunked,
};
use std::fs::File;
use std::sync::Arc;
use std::sync::{
    Mutex,
    atomic::{AtomicBool, Ordering},
    mpsc,
};
use std::thread;

// ChunkedArray clones share their buffers; normal PQS integer columns never
// need to be expanded to u64 solely to construct row records.
enum Numbers {
    U8(UInt8Chunked),
    U32(UInt32Chunked),
    U64(UInt64Chunked),
}
impl Numbers {
    fn new(column: &Column) -> Result<Self> {
        Ok(match column.dtype() {
            DataType::UInt8 => Self::U8(column.u8()?.clone()),
            DataType::UInt32 => Self::U32(column.u32()?.clone()),
            DataType::UInt64 => Self::U64(column.u64()?.clone()),
            _ => Self::U64(column.cast(&DataType::UInt64)?.u64()?.clone()),
        })
    }
    fn at(&self, i: usize) -> Result<u64> {
        match self {
            Self::U8(c) => c.get(i).map(u64::from),
            Self::U32(c) => c.get(i).map(u64::from),
            Self::U64(c) => c.get(i),
        }
        .context("null integer in PQS")
    }
}
enum Codes<T> {
    Local {
        indices: UInt32Chunked,
        values: Vec<Option<T>>,
    },
    Plain(Vec<T>),
}
impl<T: Copy> Codes<T> {
    fn new(column: &Column, decode: impl Fn(&str) -> Result<T>) -> Result<Self> {
        if matches!(column.dtype(), DataType::Categorical(_, _)) {
            let cat = column.as_materialized_series().categorical()?;
            let rev = cat.get_rev_map();
            if rev.is_local() {
                // Unused dictionary entries may contain values removed by a
                // quality filter. Validate only codes that are actually read.
                let values = rev
                    .get_categories()
                    .values_iter()
                    .map(|s| decode(s).ok())
                    .collect();
                return Ok(Self::Local {
                    indices: cat.physical().clone(),
                    values,
                });
            }
        }
        let strings = column.cast(&DataType::String)?;
        let values = strings
            .str()?
            .into_iter()
            .map(|s| decode(s.context("null categorical value")?))
            .collect::<Result<Vec<_>>>()?;
        Ok(Self::Plain(values))
    }
    fn at(&self, i: usize) -> Result<T> {
        match self {
            Self::Local { indices, values } => {
                let code = indices.get(i).context("null categorical code")?;
                values
                    .get(code as usize)
                    .copied()
                    .flatten()
                    .context("invalid contig or strand in categorical column")
            }
            Self::Plain(values) => values.get(i).copied().context("missing categorical value"),
        }
    }
}

struct Job {
    path: PathBuf,
    reader: ParquetReader<File>,
}

// A row group normally decodes to one non-null chunk per column. Borrow its
// contiguous values once, avoiding a ChunkedArray::get search for every cell.
// Unusual or nullable columns retain the shared reader's checked fallback.
enum NumberView<'a> {
    U8(&'a [u8]),
    U32(&'a [u32]),
    U64(&'a [u64]),
    General(&'a Numbers),
}
impl<'a> NumberView<'a> {
    fn new(numbers: &'a Numbers) -> Self {
        let view = match numbers {
            Numbers::U8(c) => c.cont_slice().ok().map(Self::U8),
            Numbers::U32(c) => c.cont_slice().ok().map(Self::U32),
            Numbers::U64(c) => c.cont_slice().ok().map(Self::U64),
        };
        view.unwrap_or(Self::General(numbers))
    }
    #[inline]
    fn at(&self, i: usize) -> Result<u64> {
        match self {
            Self::U8(c) => c.get(i).copied().map(u64::from),
            Self::U32(c) => c.get(i).copied().map(u64::from),
            Self::U64(c) => c.get(i).copied(),
            Self::General(c) => return c.at(i),
        }
        .context("missing integer in PQS")
    }
}

enum CodeView<'a> {
    Local(&'a [u32], &'a [Option<usize>]),
    Plain(&'a [usize]),
    General(&'a Codes<usize>),
}
impl<'a> CodeView<'a> {
    fn new(codes: &'a Codes<usize>) -> Self {
        match codes {
            Codes::Local { indices, values } => indices
                .cont_slice()
                .map(|indices| Self::Local(indices, values))
                .unwrap_or(Self::General(codes)),
            Codes::Plain(values) => Self::Plain(values),
        }
    }
    #[inline]
    fn at(&self, i: usize) -> Result<usize> {
        match self {
            Self::Local(indices, values) => indices
                .get(i)
                .and_then(|&code| values.get(code as usize))
                .copied()
                .flatten()
                .context("invalid contig in categorical column"),
            Self::Plain(values) => values.get(i).copied().context("missing categorical value"),
            Self::General(codes) => codes.at(i),
        }
    }
}

fn jobs(
    files: impl Iterator<Item = PathBuf>,
    min_mapq: u8,
    mut submit: impl FnMut(Job) -> Result<()>,
) -> Result<()> {
    for path in files {
        let mut footer = ParquetReader::new(File::open(&path)?);
        let mut columns = ["chrom1", "pos1", "chrom2", "pos2"]
            .map(String::from)
            .to_vec();
        if min_mapq > 0 {
            ensure!(
                footer.schema()?.get("mapq").is_some(),
                "{}: --min-mapq requires a mapq column",
                path.display()
            );
            columns.push("mapq".into());
        }
        let metadata = footer
            .get_metadata()
            .with_context(|| format!("PQS shard {}", path.display()))?;
        // Clone the full row-group list once, not once per job (quadratic work).
        let mut template = metadata.as_ref().clone();
        template.row_groups.clear();
        for group in &metadata.row_groups {
            if group.num_rows() == 0 {
                continue;
            }
            let mut one = template.clone();
            one.num_rows = group.num_rows();
            one.row_groups = vec![group.clone()];
            // Independent file handles, so concurrent decoders never share a seek position.
            let mut reader = ParquetReader::new(File::open(&path)?)
                .with_columns(Some(columns.clone()))
                .read_parallel(ParallelStrategy::None);
            reader.set_metadata(Arc::new(one));
            submit(Job {
                path: path.clone(),
                reader,
            })?;
        }
    }
    Ok(())
}

fn process(
    job: Job,
    refs: &References,
    options: &CoolOptions,
    mut emit: impl FnMut(Vec<sort::Pixel>) -> Result<()>,
) -> Result<Statistics> {
    (|| -> Result<Statistics> {
        let frame = job.reader.finish()?;
        let chromosome = |name| {
            Codes::new(frame.column(name)?, |value| {
                refs.ids
                    .get(value)
                    .copied()
                    .context("unknown contig in shard")
            })
        };
        let a = chromosome("chrom1")?;
        let b = chromosome("chrom2")?;
        let x = Numbers::new(frame.column("pos1")?)?;
        let y = Numbers::new(frame.column("pos2")?)?;
        let quality = frame.column("mapq").ok().map(Numbers::new).transpose()?;
        let (a, b) = (CodeView::new(&a), CodeView::new(&b));
        let (x, y, quality) = (
            NumberView::new(&x),
            NumberView::new(&y),
            quality.as_ref().map(NumberView::new),
        );
        let mut stats = Statistics::default();
        let mut rows = Vec::new();
        for i in 0..frame.height() {
            // Validate required column values even when MAPQ removes a record.
            let (a, b, x, y) = (a.at(i)?, b.at(i)?, x.at(i)?, y.at(i)?);
            let mapq = match &quality {
                Some(q) => u8::try_from(q.at(i)?).context("MAPQ exceeds UInt8")?,
                None => 0,
            };
            stats.input_records += 1;
            if mapq < options.min_mapq {
                stats.skipped_mapq += 1;
                continue;
            }
            let (one, two) = (refs.pqs_bin(a, x)?, refs.pqs_bin(b, y)?);
            rows.push(sort::Pixel {
                bin1: one.min(two),
                bin2: one.max(two),
                count: 1,
            });
            stats.contacts += 1;
            if rows.len() == BATCH_ROWS {
                emit(std::mem::take(&mut rows))?;
            }
        }
        if !rows.is_empty() {
            emit(rows)?;
        }
        Ok(stats)
    })()
    .with_context(|| format!("PQS shard {}", job.path.display()))
}

fn add_stats(total: &mut Statistics, part: Statistics) {
    total.input_records += part.input_records;
    total.skipped_mapq += part.skipped_mapq;
    total.contacts += part.contacts;
}

pub(super) fn load(
    files: impl Iterator<Item = PathBuf> + Send,
    refs: &References,
    options: &CoolOptions,
    stats: &mut Statistics,
    sorter: &mut sort::Sorter,
) -> Result<()> {
    if options.threads == 1 {
        return jobs(files, options.min_mapq, |job| {
            add_stats(
                stats,
                process(job, refs, options, |rows| sorter.extend(rows))?,
            );
            Ok(())
        });
    }
    enum Message {
        Pixels(Vec<sort::Pixel>),
        Stats(Statistics),
        Error(anyhow::Error),
    }
    thread::scope(|scope| -> Result<()> {
        let (send_job, receive_job) = mpsc::sync_channel::<Job>(options.threads);
        let receive_job = Arc::new(Mutex::new(receive_job));
        let cancelled = Arc::new(AtomicBool::new(false));
        let (send, receive) = mpsc::sync_channel(options.threads);
        for index in 0..options.threads {
            let (jobs, output, cancelled) = (
                Arc::clone(&receive_job),
                send.clone(),
                Arc::clone(&cancelled),
            );
            thread::Builder::new()
                .name(format!("cool-read-{index}"))
                .spawn_scoped(scope, move || {
                    let result =
                        std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| -> Result<()> {
                            while !cancelled.load(Ordering::Relaxed) {
                                let job = jobs
                                    .lock()
                                    .map_err(|_| anyhow::anyhow!("PQS job queue poisoned"))?
                                    .recv();
                                let Ok(job) = job else {
                                    break;
                                };
                                let stats = process(job, refs, options, |rows| {
                                    output
                                        .send(Message::Pixels(rows))
                                        .context("Cooler conversion cancelled")
                                })?;
                                output
                                    .send(Message::Stats(stats))
                                    .context("Cooler conversion cancelled")?;
                            }
                            Ok(())
                        }))
                        .unwrap_or_else(|_| Err(anyhow::anyhow!("PQS decoder worker panicked")));
                    if let Err(error) = result {
                        cancelled.store(true, Ordering::Relaxed);
                        let _ = output.send(Message::Error(error));
                    }
                })
                .context("cannot start PQS decoder worker")?;
        }
        // Only workers retain the job receiver. Dropping the result receiver on
        // error releases blocked producers, then all scoped threads are joined.
        drop(receive_job);
        let output = send.clone();
        thread::Builder::new()
            .name("cool-footers".into())
            .spawn_scoped(scope, move || {
                let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    jobs(files, options.min_mapq, |job| {
                        ensure!(
                            !cancelled.load(Ordering::Relaxed),
                            "Cooler conversion cancelled"
                        );
                        send_job.send(job).context("Cooler conversion cancelled")
                    })
                }))
                .unwrap_or_else(|_| Err(anyhow::anyhow!("PQS footer worker panicked")));
                if let Err(error) = result {
                    // A decoder that cancelled us sends its own contextual error.
                    // Do not race it with a generic "conversion cancelled" message.
                    if !cancelled.load(Ordering::Relaxed) {
                        let _ = output.send(Message::Error(error));
                    }
                }
            })
            .context("cannot start PQS footer worker")?;
        drop(send);
        for message in receive {
            match message {
                Message::Pixels(rows) => sorter.extend(rows)?,
                Message::Stats(part) => add_stats(stats, part),
                Message::Error(error) => return Err(error),
            }
        }
        Ok(())
    })
}

struct ConcatJob {
    path: PathBuf,
    reader: ParquetReader<File>,
    mq_col: Option<&'static str>,
}

fn concat_jobs(
    files: impl Iterator<Item = PathBuf>,
    min_mapq: u8,
    mut submit: impl FnMut(ConcatJob) -> Result<()>,
) -> Result<()> {
    for path in files {
        let mut probe = ParquetReader::new(File::open(&path)?);
        let schema = probe.schema()?;
        let mq_col = if min_mapq > 0 {
            if schema.get("mapping_quality").is_some() {
                Some("mapping_quality")
            } else if schema.get("mapq").is_some() {
                Some("mapq")
            } else {
                bail!(
                    "{}: --min-mapq requires a mapping_quality or mapq column",
                    path.display()
                );
            }
        } else {
            None
        };
        let mut columns = vec![
            "read_idx".to_string(),
            "chrom".to_string(),
            "start".to_string(),
            "end".to_string(),
        ];
        if let Some(m) = mq_col {
            columns.push(m.to_string());
        }
        // Read each concat shard as a whole job so reads are never split across row groups.
        let reader = ParquetReader::new(File::open(&path)?)
            .with_columns(Some(columns))
            .read_parallel(ParallelStrategy::None)
            .set_rechunk(true);
        submit(ConcatJob {
            path,
            reader,
            mq_col,
        })?;
    }
    Ok(())
}

#[inline]
fn flush_concat_bins(
    hits: &mut Vec<(i64, u8)>,
    accepted: &mut Vec<i64>,
    options: &CoolOptions,
    stats: &mut Statistics,
    rows: &mut Vec<sort::Pixel>,
    emit: &mut impl FnMut(Vec<sort::Pixel>) -> Result<()>,
) -> Result<()> {
    let order = hits.len();
    if order >= 2 && order < options.max_order {
        let total_pairs = (order * (order - 1) / 2) as u64;
        accepted.clear();
        for &(bin, mq) in hits.iter() {
            if mq >= options.min_mapq {
                accepted.push(bin);
            }
        }
        let k = accepted.len();
        let emitted = (k * k.saturating_sub(1) / 2) as u64;
        stats.input_records += total_pairs;
        stats.skipped_mapq += total_pairs - emitted;
        stats.contacts += emitted;
        for i in 0..k {
            let b1 = accepted[i];
            for j in (i + 1)..k {
                let b2 = accepted[j];
                rows.push(sort::Pixel {
                    bin1: b1.min(b2),
                    bin2: b1.max(b2),
                    count: 1,
                });
                if rows.len() == BATCH_ROWS {
                    emit(std::mem::take(rows))?;
                }
            }
        }
    }
    hits.clear();
    Ok(())
}

fn is_numeric_ridx_grouped(ridx: &NumberView<'_>, nrows: usize) -> Result<bool> {
    let mut seen = std::collections::HashSet::with_capacity(nrows / 3 + 16);
    let mut prev = u64::MAX;
    for i in 0..nrows {
        let rv = ridx.at(i)?;
        if i == 0 || rv != prev {
            if !seen.insert(rv) {
                return Ok(false);
            }
            prev = rv;
        }
    }
    Ok(true)
}

fn process_concat(
    job: ConcatJob,
    refs: &References,
    options: &CoolOptions,
    mut emit: impl FnMut(Vec<sort::Pixel>) -> Result<()>,
) -> Result<Statistics> {
    (|| -> Result<Statistics> {
        let frame = job.reader.finish()?;
        let nrows = frame.height();
        if nrows == 0 {
            return Ok(Statistics::default());
        }
        let chrom = Codes::new(frame.column("chrom")?, |value| {
            refs.ids
                .get(value)
                .copied()
                .context("unknown contig in concat shard")
        })?;
        let start = Numbers::new(frame.column("start")?)?;
        let end = Numbers::new(frame.column("end")?)?;
        let quality = job
            .mq_col
            .map(|name| Numbers::new(frame.column(name)?))
            .transpose()?;

        let chrom_v = CodeView::new(&chrom);
        let start_v = NumberView::new(&start);
        let end_v = NumberView::new(&end);
        let quality_v = quality.as_ref().map(NumberView::new);

        let mut stats = Statistics::default();
        let mut rows = Vec::with_capacity(BATCH_ROWS);
        let mut accepted = Vec::with_capacity(64);

        let ridx_col = frame.column("read_idx")?;
        let ridx_is_num = matches!(
            ridx_col.dtype(),
            DataType::UInt64 | DataType::Int64 | DataType::UInt32 | DataType::Int32
        );

        if ridx_is_num {
            let ridx_num = Numbers::new(ridx_col)?;
            let ridx_v = NumberView::new(&ridx_num);
            if is_numeric_ridx_grouped(&ridx_v, nrows)? {
                let mut cur_rid = u64::MAX;
                let mut cur_hits: Vec<(i64, u8)> = Vec::with_capacity(64);
                for i in 0..nrows {
                    let rid = ridx_v.at(i)?;
                    let c = chrom_v.at(i)?;
                    let s = start_v.at(i)?;
                    let e = end_v.at(i)?;
                    let mq = match &quality_v {
                        Some(q) => u8::try_from(q.at(i)?).context("MAPQ exceeds UInt8")?,
                        None => 0,
                    };
                    let mid = s.min(e) + s.abs_diff(e) / 2;
                    let bin = refs.pqs_bin(c, mid)?;
                    if i > 0 && rid != cur_rid {
                        flush_concat_bins(
                            &mut cur_hits,
                            &mut accepted,
                            options,
                            &mut stats,
                            &mut rows,
                            &mut emit,
                        )?;
                    }
                    cur_rid = rid;
                    cur_hits.push((bin, mq));
                }
                if !cur_hits.is_empty() {
                    flush_concat_bins(
                        &mut cur_hits,
                        &mut accepted,
                        options,
                        &mut stats,
                        &mut rows,
                        &mut emit,
                    )?;
                }
            } else {
                let mut by_read: HashMap<u64, Vec<(i64, u8)>> = HashMap::new();
                for i in 0..nrows {
                    let rid = ridx_v.at(i)?;
                    let c = chrom_v.at(i)?;
                    let s = start_v.at(i)?;
                    let e = end_v.at(i)?;
                    let mq = match &quality_v {
                        Some(q) => u8::try_from(q.at(i)?).context("MAPQ exceeds UInt8")?,
                        None => 0,
                    };
                    let mid = s.min(e) + s.abs_diff(e) / 2;
                    let bin = refs.pqs_bin(c, mid)?;
                    by_read.entry(rid).or_default().push((bin, mq));
                }
                for (_, mut hits) in by_read {
                    flush_concat_bins(
                        &mut hits,
                        &mut accepted,
                        options,
                        &mut stats,
                        &mut rows,
                        &mut emit,
                    )?;
                }
            }
        } else {
            let ridx_str_col = if matches!(ridx_col.dtype(), DataType::String) {
                None
            } else {
                Some(ridx_col.cast(&DataType::String)?)
            };
            let ridx_ca = ridx_str_col.as_ref().unwrap_or(ridx_col).str()?;
            let mut by_read: HashMap<String, Vec<(i64, u8)>> = HashMap::new();
            for i in 0..nrows {
                let rid = ridx_ca.get(i).context("null read_idx in concat shard")?;
                let c = chrom_v.at(i)?;
                let s = start_v.at(i)?;
                let e = end_v.at(i)?;
                let mq = match &quality_v {
                    Some(q) => u8::try_from(q.at(i)?).context("MAPQ exceeds UInt8")?,
                    None => 0,
                };
                let mid = s.min(e) + s.abs_diff(e) / 2;
                let bin = refs.pqs_bin(c, mid)?;
                by_read.entry(rid.to_string()).or_default().push((bin, mq));
            }
            for (_, mut hits) in by_read {
                flush_concat_bins(
                    &mut hits,
                    &mut accepted,
                    options,
                    &mut stats,
                    &mut rows,
                    &mut emit,
                )?;
            }
        }

        if !rows.is_empty() {
            emit(rows)?;
        }
        Ok(stats)
    })()
    .with_context(|| format!("concat PQS shard {}", job.path.display()))
}

pub(super) fn load_concat(
    files: impl Iterator<Item = PathBuf> + Send,
    refs: &References,
    options: &CoolOptions,
    stats: &mut Statistics,
    sorter: &mut sort::Sorter,
) -> Result<()> {
    if options.threads == 1 {
        return concat_jobs(files, options.min_mapq, |job| {
            add_stats(
                stats,
                process_concat(job, refs, options, |rows| sorter.extend(rows))?,
            );
            Ok(())
        });
    }
    enum Message {
        Pixels(Vec<sort::Pixel>),
        Stats(Statistics),
        Error(anyhow::Error),
    }
    thread::scope(|scope| -> Result<()> {
        let (send_job, receive_job) = mpsc::sync_channel::<ConcatJob>(options.threads);
        let receive_job = Arc::new(Mutex::new(receive_job));
        let cancelled = Arc::new(AtomicBool::new(false));
        let (send, receive) = mpsc::sync_channel(options.threads);
        for index in 0..options.threads {
            let (jobs, output, cancelled) = (
                Arc::clone(&receive_job),
                send.clone(),
                Arc::clone(&cancelled),
            );
            thread::Builder::new()
                .name(format!("cool-concat-{index}"))
                .spawn_scoped(scope, move || {
                    let result =
                        std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| -> Result<()> {
                            while !cancelled.load(Ordering::Relaxed) {
                                let job = jobs
                                    .lock()
                                    .map_err(|_| anyhow::anyhow!("concat PQS job queue poisoned"))?
                                    .recv();
                                let Ok(job) = job else {
                                    break;
                                };
                                let stats = process_concat(job, refs, options, |rows| {
                                    output
                                        .send(Message::Pixels(rows))
                                        .context("Cooler conversion cancelled")
                                })?;
                                output
                                    .send(Message::Stats(stats))
                                    .context("Cooler conversion cancelled")?;
                            }
                            Ok(())
                        }))
                        .unwrap_or_else(|_| {
                            Err(anyhow::anyhow!("concat PQS decoder worker panicked"))
                        });
                    if let Err(error) = result {
                        cancelled.store(true, Ordering::Relaxed);
                        let _ = output.send(Message::Error(error));
                    }
                })
                .context("cannot start concat PQS decoder worker")?;
        }
        drop(receive_job);
        let output = send.clone();
        thread::Builder::new()
            .name("cool-concat-open".into())
            .spawn_scoped(scope, move || {
                let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    concat_jobs(files, options.min_mapq, |job| {
                        ensure!(
                            !cancelled.load(Ordering::Relaxed),
                            "Cooler conversion cancelled"
                        );
                        send_job.send(job).context("Cooler conversion cancelled")
                    })
                }))
                .unwrap_or_else(|_| Err(anyhow::anyhow!("concat PQS opener worker panicked")));
                if let Err(error) = result {
                    if !cancelled.load(Ordering::Relaxed) {
                        let _ = output.send(Message::Error(error));
                    }
                }
            })
            .context("cannot start concat PQS opener worker")?;
        drop(send);
        for message in receive {
            match message {
                Message::Pixels(rows) => sorter.extend(rows)?,
                Message::Stats(part) => add_stats(stats, part),
                Message::Error(error) => return Err(error),
            }
        }
        Ok(())
    })
}

//! Native Cooler v3 conversion, adapted from pqsio (see LICENSE).
use anyhow::{Context, Result, bail, ensure};
use clap::{Args, Parser, Subcommand};
use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::io::{BufRead, BufReader};
#[cfg(unix)]
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
mod cn;
mod compressed;
mod packed;
mod pqs;
mod sort;
mod sort_pool;
mod text;
mod write;

fn bin_size(value: &str) -> Result<u64, String> {
    let lower = value.to_ascii_lowercase();
    let (digits, scale) = if let Some(digits) = lower.strip_suffix('k') {
        (digits, 1_000)
    } else if let Some(digits) = lower.strip_suffix('m') {
        (digits, 1_000_000)
    } else {
        (lower.as_str(), 1)
    };
    digits
        .parse::<u64>()
        .ok()
        .and_then(|n| n.checked_mul(scale))
        .filter(|&n| n > 0 && n <= i64::MAX as u64)
        .ok_or_else(|| {
            format!("expected a positive bin size in bp, optionally with k or m: {value}")
        })
}

#[derive(Args)]
pub struct CoolOptions {
    /// Pairs or concat PQS directory (CPhasing binning) or 1-based .pairs[.gz] text.
    input: PathBuf,
    /// Output .cool file. Atomically replaces an existing file on success.
    #[arg(short, long)]
    output: PathBuf,
    /// Bin size in bp (e.g. 20000 or 20k).
    #[arg(short='b', long, visible_alias="binsize", default_value="10000", value_parser=bin_size)]
    bin_size: u64,
    /// Minimum MAPQ, inclusive. Use 0 for inputs without mapping quality.
    #[arg(short = 'q', long, default_value_t = 1)]
    min_mapq: u8,
    /// Distribute aggregated pixels across contig copies from the PQS cn.info file (default CN=1).
    #[arg(long)]
    use_cn: bool,
    /// Workers per decoding, sorting or compression stage.
    #[arg(short, long, default_value_t = 10)]
    threads: usize,
    /// Use CPhasing fast text conventions (pos / bin size, optional positional MAPQ).
    #[arg(long)]
    cphasing_text: bool,
    /// Chromosome sizes for pairs text without #chromsize headers.
    #[arg(long)]
    contigsizes: Option<PathBuf>,
    /// Parent directory for temporary sort runs (default: output directory).
    #[arg(long)]
    tmpdir: Option<PathBuf>,
    /// Maximum accepted contacts buffered per initial sort chunk.
    #[arg(long, default_value_t = 1_000_000)]
    chunk_size: usize,
    /// Maximum concatemer order (exclusive) when converting concat PQS input.
    #[arg(long, default_value_t = 50)]
    max_order: usize,
}
const BATCH_ROWS: usize = 65_536;

struct Contig {
    name: String,
    length: u64,
}

struct References {
    contigs: Vec<Contig>,
    ids: HashMap<String, usize>,
    offsets: Vec<i64>,
    bin_size: u64,
}
impl References {
    fn new(bin_size: u64) -> Self {
        Self {
            contigs: vec![],
            ids: HashMap::new(),
            offsets: vec![0],
            bin_size,
        }
    }
    fn add(&mut self, name: &str, length: u64) -> Result<()> {
        ensure!(
            !name.is_empty()
                && name.is_ascii()
                && !name.contains('\0')
                && !name.chars().any(char::is_whitespace)
                && !matches!(name, "!" | "*"),
            "Cooler chromosome names must be nonempty ASCII without whitespace or NUL: {name:?}"
        );
        ensure!(
            length > 0 && length <= i64::MAX as u64,
            "chromosome length must fit positive Int64"
        );
        if let Some(&id) = self.ids.get(name) {
            ensure!(
                self.contigs[id].length == length,
                "conflicting length for chromosome {name}"
            );
        } else {
            ensure!(
                self.contigs.len() < i32::MAX as usize,
                "too many chromosomes for Cooler"
            );
            let bins = i64::try_from(length.div_ceil(self.bin_size))?;
            let offset = self
                .offsets
                .last()
                .unwrap()
                .checked_add(bins)
                .context("bin count exceeds Int64")?;
            self.ids.insert(name.into(), self.contigs.len());
            self.contigs.push(Contig {
                name: name.into(),
                length,
            });
            self.offsets.push(offset);
        }
        Ok(())
    }
    fn text_bin(&self, chrom: usize, position: u64) -> Result<i64> {
        let reference = self
            .contigs
            .get(chrom)
            .context("chromosome ID out of range")?;
        ensure!(
            position > 0 && position <= reference.length,
            "1-based position {position} is outside chromosome {} (length {})",
            reference.name,
            reference.length
        );
        Ok(self.offsets[chrom] + ((position - 1) / self.bin_size) as i64)
    }
    fn pqs_bin(&self, chrom: usize, position: u64) -> Result<i64> {
        let reference = &self.contigs[chrom];
        ensure!(
            position <= reference.length,
            "position {position} exceeds length of {}",
            reference.name
        );
        // CPhasing PQS uses pos / bin_size. A terminal 1-based position on an
        // exactly divisible contig must stay in the last bin of that contig.
        let local = position.min(reference.length - 1) / self.bin_size;
        Ok(self.offsets[chrom] + local as i64)
    }
}
#[derive(Default)]
struct Statistics {
    input_records: u64,
    skipped_mapq: u64,
    skipped_unmapped: u64,
    contacts: u64,
}

fn collect_partition_shards(dir: &Path) -> Result<Vec<PathBuf>> {
    let mut files = Vec::new();
    for entry in walkdir::WalkDir::new(dir) {
        let entry = entry.with_context(|| format!("read PQS partition {}", dir.display()))?;
        let path = entry.path();
        if matches!(
            path.extension().and_then(|s| s.to_str()),
            Some("parquet" | "pq")
        ) && path.is_file()
        {
            files.push(entry.into_path());
        }
    }
    files.sort_unstable();
    Ok(files)
}

fn load_pqs(
    source: &Path,
    refs: &mut References,
    options: &CoolOptions,
    stats: &mut Statistics,
    sorter: &mut sort::Sorter,
) -> Result<Option<cn::CopyLayout>> {
    let metadata = fs::read_to_string(source.join("_metadata")).context("read PQS _metadata")?;
    let pairs_format = regex::Regex::new(r#"['"]format['"]\s*:\s*['"]pairs['"]"#)?;
    let concat_format = regex::Regex::new(r#"['"]format['"]\s*:\s*['"](?:concat|porec)['"]"#)?;
    let is_concat = if pairs_format.is_match(&metadata) {
        false
    } else if concat_format.is_match(&metadata) {
        true
    } else {
        bail!("expected a pairs or concat PQS archive");
    };
    // Python binnify sorts by chromosome name before assigning global bin IDs.
    let mut sizes = BTreeMap::new();
    for line in BufReader::new(
        fs::File::open(source.join("_contigsizes")).context("read PQS _contigsizes")?,
    )
    .lines()
    {
        let line = line?;
        let mut fields = line.split_whitespace();
        let name = fields.next().context("missing contig name")?;
        let length = fields.next().context("missing contig length")?.parse()?;
        ensure!(
            fields.next().is_none() && sizes.insert(name.to_owned(), length).is_none(),
            "invalid or duplicate PQS contig: {name}"
        );
    }
    for (name, length) in sizes {
        refs.add(&name, length)?;
    }
    sorter.use_pqs_bins(*refs.offsets.last().unwrap() as u64);
    let copies = if options.use_cn {
        cn::CopyLayout::load(source, refs)?
    } else {
        None
    };
    // q0 is the complete partition. Always evaluate full concatemer order (for concat PQS)
    // and apply the requested MAPQ threshold once, matching `concat2pairs -> pairs2cool`.
    let files = collect_partition_shards(&source.join("q0"))?;
    if !is_concat {
        pqs::load(files.into_iter(), refs, options, stats, sorter)?;
    } else {
        pqs::load_concat(files.into_iter(), refs, options, stats, sorter)?;
    }
    Ok(copies)
}

pub fn run(options: CoolOptions) -> Result<()> {
    let source = &options.input;
    let (target, previous) = match fs::metadata(&options.output) {
        Ok(metadata) => {
            ensure!(
                metadata.is_file(),
                "output is not a regular file: {}",
                options.output.display()
            );
            let target = options.output.canonicalize()?;
            ensure!(
                target != source.canonicalize()?,
                "output is also the pairs input"
            );
            if let Some(sizes) = &options.contigsizes {
                ensure!(
                    target != sizes.canonicalize()?,
                    "output is also the chromosome sizes input"
                );
            }
            (target, Some(metadata))
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            (std::path::absolute(&options.output)?, None)
        }
        Err(e) => return Err(e).context("inspect Cooler output"),
    };
    let parent = target.parent().context("missing output directory")?;
    ensure!(
        options.threads > 0 && options.chunk_size > 0,
        "threads and chunk-size must be positive"
    );
    let scratch = tempfile::Builder::new()
        .prefix(".pairs2cool-")
        .tempdir_in(options.tmpdir.as_deref().unwrap_or(parent))
        .context("create Cooler scratch directory")?;
    let mut sorter = sort::Sorter::new(scratch.path(), options.chunk_size, options.threads);
    let mut refs = References::new(options.bin_size);
    let mut stats = Statistics::default();
    let copies = if source.is_dir() {
        ensure!(
            !options.cphasing_text,
            "--cphasing-text is for text pairs only"
        );
        ensure!(
            options.contigsizes.is_none(),
            "pairs PQS uses its own _contigsizes"
        );
        load_pqs(source, &mut refs, &options, &mut stats, &mut sorter)?
    } else {
        ensure!(!options.use_cn, "--use-cn requires a pairs PQS directory");
        text::load(source, &options, &mut refs, &mut stats, &mut sorter)?;
        None
    };
    ensure!(
        !refs.contigs.is_empty(),
        "no chromosome sizes found; provide --contigsizes or #chromsize headers"
    );
    let mut rows = sorter.finish()?;
    if let Some(copies) = copies {
        // Raw runs can still be open during redistribution; give the second sorter its own paths.
        let directory = scratch.path().join("copies");
        fs::create_dir(&directory)?;
        let mut distributed = sort::Sorter::new(&directory, options.chunk_size, options.threads);
        copies.distribute(rows, &refs, &mut distributed)?;
        refs = copies.expanded;
        rows = distributed.finish()?;
    }
    let mut builder = tempfile::Builder::new();
    #[cfg(unix)]
    if previous.is_none() {
        // Use ordinary output-file permissions subject to the caller's umask.
        builder.permissions(fs::Permissions::from_mode(0o666));
    }
    let staging = builder.tempfile_in(parent)?;
    let nnz = write::cooler(staging.path(), source, &refs, &mut rows, &stats, &options)?;
    #[cfg(unix)]
    if let Some(metadata) = previous {
        staging
            .as_file()
            .set_permissions(fs::Permissions::from_mode(
                metadata.permissions().mode() & 0o777,
            ))?;
    }
    staging.persist(&target).context("publish Cooler output")?;
    log::info!(
        "wrote {} contacts in {} nonzero pixels to {}",
        stats.contacts,
        nnz,
        target.display()
    );
    Ok(())
}

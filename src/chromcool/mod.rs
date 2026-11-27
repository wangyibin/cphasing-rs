//! AGP remapping of fixed-resolution contig Cooler matrices.
mod aggregate;
mod mapping;
mod output;
use anyhow::{Context, Result, ensure};
use std::{fmt, fs, path::PathBuf};

/// A valid input outside the native backend's supported layout. CLI exit code 3.
#[derive(Debug)]
pub struct Unsupported(&'static str);
impl fmt::Display for Unsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.0)
    }
}
impl std::error::Error for Unsupported {}

#[derive(clap::Args)]
pub struct Options {
    /// Input fixed-resolution, symmetric-upper contig Cooler.
    input: PathBuf,
    #[arg(long)]
    agp: PathBuf,
    #[arg(short, long)]
    output: PathBuf,
    /// Target resolution in multiples of the input bin size.
    #[arg(long,default_value_t=1,value_parser=clap::value_parser!(i64).range(1..))]
    coarsen_factor: i64,
    #[arg(short, long, default_value_t = 4)]
    threads: usize,
    /// Distribute each count across all valid placement pairs (default).
    #[arg(long, conflicts_with = "no_auto_copy")]
    auto_copy: bool,
    /// Give each placement pair the full source count.
    #[arg(long)]
    no_auto_copy: bool,
}

pub fn run(opts: Options) -> Result<()> {
    ensure!(opts.threads > 0, "--threads must be positive");
    let file = hdf5::File::open(&opts.input).context("open input Cooler")?;
    let string_attr = |key| -> Result<String> {
        Ok(file
            .attr(key)?
            .read_scalar::<hdf5::types::VarLenUnicode>()?
            .as_str()
            .to_owned())
    };
    if string_attr("bin-type")? != "fixed" || string_attr("storage-mode")? != "symmetric-upper" {
        return Err(Unsupported("only fixed symmetric-upper Cooler matrices are supported").into());
    }
    let mut map = mapping::build(&file, &opts.agp, opts.coarsen_factor)?;
    map.distribute &= !opts.no_auto_copy;
    let bins = *map.offsets.last().unwrap();
    let output = std::path::absolute(&opts.output)?;
    let target = match fs::metadata(&output) {
        Ok(meta) => {
            ensure!(meta.is_file(), "output must be a regular file");
            fs::canonicalize(output)?
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => output,
        Err(e) => return Err(e.into()),
    };
    ensure!(
        target != fs::canonicalize(&opts.input)? && target != fs::canonicalize(&opts.agp)?,
        "output must differ from inputs"
    );
    let parent = target.parent().context("missing output directory")?;
    fs::create_dir_all(parent)?;
    let mut builder = tempfile::Builder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        builder.permissions(fs::Permissions::from_mode(0o666));
    }
    let tmp = builder.tempfile_in(parent)?;
    rayon::ThreadPoolBuilder::new()
        .num_threads(opts.threads)
        .build()?
        .install(|| -> Result<()> {
            match &map.placements {
                mapping::Placements::Narrow(ids) => {
                    let parts = if aggregate::use_dense(bins) {
                        aggregate::dense(&file, ids, map.distribute, opts.threads, bins)?
                    } else {
                        aggregate::sparse(&file, ids, map.distribute, opts.threads)?
                    };
                    output::write(tmp.path(), &map, parts, opts.threads)
                }
                mapping::Placements::Wide(ids) => output::write(
                    tmp.path(),
                    &map,
                    aggregate::sparse(&file, ids, map.distribute, opts.threads)?,
                    opts.threads,
                ),
            }
        })?;
    #[cfg(unix)]
    if let Ok(meta) = fs::metadata(&target) {
        use std::os::unix::fs::PermissionsExt;
        tmp.as_file().set_permissions(fs::Permissions::from_mode(
            meta.permissions().mode() & 0o777,
        ))?;
    }
    tmp.persist(target).context("publish chromosome Cooler")?;
    Ok(())
}

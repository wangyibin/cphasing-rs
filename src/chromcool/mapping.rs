use anyhow::{Context, Result, ensure};
use hdf5::{File, types::FixedAscii};
use std::{
    collections::{HashMap, HashSet},
    fs,
    path::Path,
};

pub enum Placements {
    Narrow(Vec<Vec<i32>>),
    Wide(Vec<Vec<i64>>),
}
impl Placements {
    pub fn new(nbins: usize, source_bins: usize) -> Result<Self> {
        ensure!(
            nbins > 0 && nbins.checked_add(1).is_some() && i64::try_from(nbins).is_ok(),
            "bin count must fit Cooler Int64 metadata"
        );
        Ok(if nbins - 1 <= i32::MAX as usize {
            Self::Narrow(vec![Vec::new(); source_bins])
        } else {
            Self::Wide(vec![Vec::new(); source_bins])
        })
    }
    pub fn push(&mut self, source: usize, id: usize) -> Result<()> {
        match self {
            Self::Narrow(rows) => rows[source].push(i32::try_from(id)?),
            Self::Wide(rows) => rows[source].push(i64::try_from(id)?),
        }
        Ok(())
    }
}

pub struct Mapping {
    pub names: Vec<String>,
    pub lengths: Vec<i64>,
    pub offsets: Vec<usize>,
    pub placements: Placements,
    pub distribute: bool,
    pub resolution: i64,
}

pub fn build(f: &File, agp: &Path, factor: i64) -> Result<Mapping> {
    let resolution = f
        .attr("bin-size")?
        .read_scalar::<i64>()?
        .checked_mul(factor)
        .context("bin size overflow")?;
    ensure!(resolution > 0 && factor > 0);
    let input_names = f.dataset("chroms/name")?;
    if !matches!(
        input_names.dtype()?.to_descriptor()?,
        hdf5::types::TypeDescriptor::FixedAscii(1..=256)
    ) {
        return Err(super::Unsupported("unsupported chromosome name type or width").into());
    }
    let names = input_names.read_raw::<FixedAscii<256>>()?;
    let ids: HashMap<_, _> = names
        .iter()
        .enumerate()
        .map(|(i, n)| (n.as_str(), i))
        .collect();
    let offsets = f.dataset("indexes/chrom_offset")?.read_raw::<i64>()?;
    let starts = f.dataset("bins/start")?.read_raw::<i64>()?;
    let ends = f.dataset("bins/end")?.read_raw::<i64>()?;
    ensure!(
        starts.len() == ends.len()
            && offsets.len() == names.len() + 1
            && offsets[0] == 0
            && offsets.last() == Some(&(ends.len() as i64))
            && offsets.windows(2).all(|p| p[0] <= p[1])
    );
    let agp = fs::read_to_string(agp)?;
    let mut chrom_ids = HashMap::new();
    let mut chroms = Vec::new();
    let mut lengths = Vec::<i64>::new();
    let mut rows = Vec::new();
    let mut seen = HashSet::new();
    let mut distribute = false;
    for line in agp
        .lines()
        .map(|l| l.split('#').next().unwrap().trim())
        .filter(|l| !l.is_empty())
    {
        let v: Vec<_> = line.split_whitespace().collect();
        ensure!(v.len() == 9, "bad AGP row");
        if v[4] != "W" {
            continue;
        }
        let chr = *chrom_ids.entry(v[0]).or_insert_with(|| {
            chroms.push(v[0].to_string());
            lengths.push(0);
            chroms.len() - 1
        });
        let start = v[1]
            .parse::<i64>()?
            .checked_sub(1)
            .context("AGP start underflow")?;
        let end = v[2].parse::<i64>()?;
        let lo = v[6]
            .parse::<i64>()?
            .checked_sub(1)
            .context("AGP component start underflow")?;
        let hi = v[7].parse::<i64>()?;
        ensure!(
            start >= 0 && end > start && lo >= 0 && hi > lo && end - start == hi - lo,
            "inconsistent AGP component"
        );
        lengths[chr] = lengths[chr].max(end);
        if !seen.insert(v[5]) {
            distribute = true;
        }
        if let Some(&src) = ids.get(v[5]) {
            rows.push((chr, start, src, lo, hi, v[8] == "+"));
        }
    }
    ensure!(!chroms.is_empty());
    let mut target = vec![0usize];
    for &len in &lengths {
        let n = 1 + (len - 1) / resolution;
        target.push(
            target
                .last()
                .unwrap()
                .checked_add(usize::try_from(n)?)
                .context("bin count overflow")?,
        );
    }
    let bins = *target.last().unwrap();
    let mut placements = Placements::new(bins, starts.len())?;
    for (chr, start, src, lo, hi, forward) in rows {
        for i in offsets[src] as usize..offsets[src + 1] as usize {
            if ends[i] <= lo || starts[i] >= hi {
                continue;
            }
            let rel = if forward {
                starts[i].max(lo) - lo
            } else {
                hi - ends[i].min(hi)
            };
            let id = target[chr] + ((start + rel) / resolution) as usize;
            ensure!(id < target[chr + 1]);
            placements.push(i, id)?;
        }
    }
    Ok(Mapping {
        names: chroms,
        lengths,
        offsets: target,
        placements,
        distribute,
        resolution,
    })
}

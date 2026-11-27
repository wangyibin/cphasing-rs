use super::{aggregate::Pixels, mapping::Mapping};
use anyhow::{Result, ensure};
use hdf5::{
    Dataset, File, Group, H5Type, Location,
    types::{TypeDescriptor, VarLenUnicode},
};
use libdeflater::{CompressionLvl, Compressor};
use rayon::prelude::*;
use std::path::Path;

fn text(loc: &Location, name: &str, s: &str) -> Result<()> {
    loc.new_attr::<VarLenUnicode>()
        .shape(())
        .create(name)?
        .write_scalar(&s.parse::<VarLenUnicode>()?)?;
    Ok(())
}
fn attr<T: H5Type>(file: &File, key: &str, value: T) -> Result<()> {
    file.new_attr::<T>()
        .shape(())
        .create(key)?
        .write_scalar(&value)?;
    Ok(())
}
fn column<T: H5Type>(g: &Group, name: &str, data: &[T]) -> Result<Dataset> {
    let ds = g
        .new_dataset::<T>()
        .shape((data.len(),))
        .chunk((data.len().clamp(1, 65536),))
        .shuffle()
        .deflate(6)
        .create(name)?;
    ds.write_raw(data)?;
    Ok(ds)
}

pub(crate) trait Bytes: H5Type + Copy + Sync {
    fn byte(self, i: usize) -> u8;
}
impl Bytes for i32 {
    fn byte(self, i: usize) -> u8 {
        self.to_le_bytes()[i]
    }
}
impl Bytes for i64 {
    fn byte(self, i: usize) -> u8 {
        self.to_le_bytes()[i]
    }
}
impl Bytes for f64 {
    fn byte(self, i: usize) -> u8 {
        self.to_le_bytes()[i]
    }
}

fn pixel_column<T: Bytes>(g: &Group, name: &str, values: &[T], threads: usize) -> Result<()> {
    let chunk = values.len().clamp(1, 65536);
    let ds = g
        .new_dataset::<T>()
        .shape((values.len()..,))
        .chunk((chunk,))
        .shuffle()
        .deflate(6)
        .create(name)?;
    let width = std::mem::size_of::<T>();
    for (batch_index, batch) in values.chunks(chunk * threads * 2).enumerate() {
        let blocks = batch
            .par_chunks(chunk)
            .map_init(
                || Compressor::new(CompressionLvl::new(6).unwrap()),
                |codec, vs| {
                    let mut shuffled = vec![0; chunk * width];
                    for j in 0..width {
                        for (dest, v) in shuffled[j * chunk..].iter_mut().zip(vs) {
                            *dest = v.byte(j)
                        }
                    }
                    let mut out = vec![0; codec.zlib_compress_bound(shuffled.len())];
                    let n = codec
                        .zlib_compress(&shuffled, &mut out)
                        .expect("zlib bound");
                    out.truncate(n);
                    out
                },
            )
            .collect::<Vec<_>>();
        for (index, b) in blocks.into_iter().enumerate() {
            let offset = ((batch_index * threads * 2 + index) * chunk) as u64;
            let status = hdf5::sync::sync(|| unsafe {
                hdf5_sys::h5d::H5Dwrite_chunk(ds.id(), 0, 0, &offset, b.len(), b.as_ptr().cast())
            });
            ensure!(status >= 0, "HDF5 pixel chunk write failed");
        }
    }
    Ok(())
}
// Generate one Cooler column at a time. No coordinate array scales with nbins.
fn stream_column<T: H5Type>(
    group: &Group,
    name: &str,
    size: usize,
    values: impl Iterator<Item = T>,
) -> Result<Dataset> {
    let chunk = size.clamp(1, 65_536);
    let ds = group
        .new_dataset::<T>()
        .shape((size,))
        .chunk((chunk,))
        .shuffle()
        .deflate(6)
        .create(name)?;
    let mut data = Vec::with_capacity(chunk);
    let mut offset = 0;
    for value in values {
        data.push(value);
        if data.len() == chunk {
            ds.write_slice(&data[..], offset..offset + chunk)?;
            offset += chunk;
            data.clear();
        }
    }
    if !data.is_empty() {
        ds.write_slice(&data[..], offset..offset + data.len())?;
    }
    ensure!(offset + data.len() == size, "incorrect length for {name}");
    Ok(ds)
}

fn coordinate_column(
    group: &Group,
    name: &str,
    size: usize,
    values: impl Iterator<Item = i64>,
    wide: bool,
) -> Result<()> {
    if wide {
        stream_column(group, name, size, values)?;
    } else {
        // Every value lies in [0, longest chromosome], checked by the caller.
        stream_column(group, name, size, values.map(|v| v as i32))?;
    }
    Ok(())
}

pub fn write<T: Bytes + Into<i64>>(
    path: &Path,
    m: &Mapping,
    parts: Vec<Pixels<T>>,
    threads: usize,
) -> Result<()> {
    let f = File::create(path)?;
    let chrom = f.create_group("chroms")?;
    let bins = f.create_group("bins")?;
    let pix = f.create_group("pixels")?;
    let ix = f.create_group("indexes")?;
    let width = m.names.iter().map(String::len).max().unwrap();
    let mut names = vec![0u8; width * m.names.len()];
    for (i, n) in m.names.iter().enumerate() {
        ensure!(n.is_ascii());
        names[i * width..i * width + n.len()].copy_from_slice(n.as_bytes());
    }
    let ds = chrom
        .new_dataset_builder()
        .empty_as(&TypeDescriptor::FixedAscii(width))
        .shape((m.names.len(),))
        .chunk((m.names.len().min(8192),))
        .shuffle()
        .deflate(6)
        .create("name")?;
    let dtype = ds.dtype()?;
    let status = hdf5::sync::sync(|| unsafe {
        hdf5_sys::h5d::H5Dwrite(ds.id(), dtype.id(), 0, 0, 0, names.as_ptr().cast())
    });
    ensure!(status >= 0);
    let wide = m.lengths.iter().any(|&length| length > i64::from(i32::MAX));
    let nbins = *m.offsets.last().unwrap();
    coordinate_column(
        &chrom,
        "length",
        m.lengths.len(),
        m.lengths.iter().copied(),
        wide,
    )?;
    let ids = m
        .offsets
        .windows(2)
        .enumerate()
        .flat_map(|(i, b)| std::iter::repeat_n(i, b[1] - b[0]));
    let chrom_col = if m.names.len() - 1 <= i32::MAX as usize {
        stream_column(&bins, "chrom", nbins, ids.map(|i| i as i32))?
    } else {
        stream_column(&bins, "chrom", nbins, ids.map(|i| i as i64))?
    };
    text(&chrom_col, "enum_path", "/chroms/name")?;
    let bin_positions = || {
        m.lengths.iter().flat_map(|&len| {
            (0..len)
                .step_by(m.resolution as usize)
                .map(move |pos| (pos, len))
        })
    };
    coordinate_column(
        &bins,
        "start",
        nbins,
        bin_positions().map(|(pos, _)| pos),
        wide,
    )?;
    coordinate_column(
        &bins,
        "end",
        nbins,
        bin_positions().map(|(pos, len)| pos.saturating_add(m.resolution).min(len)),
        wide,
    )?;
    let nnz: usize = parts.iter().map(|p| p.values.len()).sum();
    let mut x = Vec::with_capacity(nnz);
    let mut y = Vec::with_capacity(nnz);
    let mut v = Vec::with_capacity(nnz);
    for p in parts {
        x.extend(p.b1);
        y.extend(p.b2);
        v.extend(p.values);
    }
    // bin1_id is sorted: advance one cursor for all rows, including empty rows.
    let mut cursor = 0;
    stream_column(
        &ix,
        "bin1_offset",
        nbins + 1,
        (0..=nbins).map(|row| {
            while cursor < x.len() && x[cursor].into() < row as i64 {
                cursor += 1;
            }
            cursor as i64
        }),
    )?;
    column(
        &ix,
        "chrom_offset",
        &m.offsets.iter().map(|&x| x as i64).collect::<Vec<_>>(),
    )?;
    pixel_column(&pix, "bin1_id", &x, threads)?;
    drop(x);
    pixel_column(&pix, "bin2_id", &y, threads)?;
    drop(y);
    if m.distribute {
        pixel_column(&pix, "count", &v, threads)?;
        // Pairwise reduction of subtotals limits rounding error in root metadata.
        attr(
            &f,
            "sum",
            v.chunks(128)
                .map(|x| x.iter().sum::<f64>())
                .collect::<Vec<_>>()
                .par_iter()
                .sum::<f64>(),
        )?;
    } else {
        // Python's Polars aggregation accumulates undistributed counts in Int32.
        if v.iter().any(|&count| count > i32::MAX as f64) {
            return Err(super::Unsupported(
                "undistributed count exceeds Python Int32 aggregation range",
            )
            .into());
        }
        let counts = v.into_iter().map(|x| x as i64).collect::<Vec<_>>();
        pixel_column(&pix, "count", &counts, threads)?;
        attr(&f, "sum", counts.iter().sum::<i64>())?;
    }
    for (k, v) in [
        ("format", "HDF5::Cooler"),
        ("format-url", "https://github.com/open2c/cooler"),
        ("storage-mode", "symmetric-upper"),
        ("bin-type", "fixed"),
        ("genome-assembly", "unknown"),
        ("metadata", "{}"),
        (
            "generated-by",
            concat!("cphasing-rs-", env!("CARGO_PKG_VERSION")),
        ),
    ] {
        text(&f, k, v)?;
    }
    text(&f, "creation-date", &chrono::Utc::now().to_rfc3339())?;
    for (k, v) in [
        ("format-version", 3),
        ("bin-size", m.resolution),
        ("nbins", nbins as i64),
        ("nchroms", m.names.len() as i64),
        ("nnz", nnz as i64),
    ] {
        attr(&f, k, v)?;
    }
    f.flush()?;
    Ok(())
}

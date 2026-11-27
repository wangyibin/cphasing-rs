use anyhow::{Result, bail, ensure};
use hdf5::{Dataset, File, filters::Filter};
use libdeflater::Decompressor;
use rayon::prelude::*;
use std::{collections::HashMap, hash::Hash};

const ROWS: usize = 32;
type Event = (u32, f64);
pub struct Pixels<T> {
    pub b1: Vec<T>,
    pub b2: Vec<T>,
    pub values: Vec<f64>,
}
impl<T> Pixels<T> {
    fn new() -> Self {
        Self {
            b1: vec![],
            b2: vec![],
            values: vec![],
        }
    }
}

// Query the on-disk size at a logical coordinate before allocating the read buffer.
fn raw_chunk(ds: &Dataset, offset: usize) -> Result<Vec<u8>> {
    let offset = offset as u64;
    hdf5::sync::sync(|| unsafe {
        let (mut size, mut addr, mut mask) = (0u64, 0u64, 0u32);
        ensure!(
            hdf5_sys::h5d::H5Dget_chunk_info_by_coord(
                ds.id(),
                &offset,
                &mut mask,
                &mut addr,
                &mut size
            ) >= 0
                && size > 0,
            "expected a shuffled, compressed chunk"
        );
        if mask != 0 {
            return Err(super::Unsupported("pixel chunk skipped a compression filter").into());
        }
        let mut bytes = vec![0; usize::try_from(size)?];
        ensure!(
            hdf5_sys::h5d::H5Dread_chunk(ds.id(), 0, &offset, &mut mask, bytes.as_mut_ptr().cast())
                >= 0
                && mask == 0
        );
        Ok(bytes)
    })
}

fn decode(encoded: &[u8], chunk: usize, valid: usize, d: &mut Decompressor) -> Result<Vec<i64>> {
    let mut bytes = vec![0; chunk * 8];
    ensure!(
        d.zlib_decompress(encoded, &mut bytes)
            .map_err(|e| anyhow::anyhow!("{e:?}"))?
            == bytes.len()
    );
    let mut values = vec![0i64; valid];
    for byte in 0..8 {
        for (value, &v) in values
            .iter_mut()
            .zip(&bytes[byte * chunk..byte * chunk + valid])
        {
            *value |= (v as i64) << (byte * 8);
        }
    }
    Ok(values)
}

// Bound each dense worker to 64 MiB. Above this size the sparse path uses
// explicit bin pairs and only allocates accumulator entries for observed pixels.
pub fn use_dense(nbins: usize) -> bool {
    nbins <= (64 << 20) / (ROWS * 8)
}

fn visit_batches<T, B, Init, Push, Consume>(
    f: &File,
    placements: &[Vec<T>],
    distribute: bool,
    threads: usize,
    init: Init,
    push: Push,
    mut consume: Consume,
) -> Result<()>
where
    T: Copy + Ord + Sync,
    B: Send,
    Init: Fn() -> B + Sync,
    Push: Fn(&mut B, T, T, f64) + Sync,
    Consume: FnMut(B),
{
    let cols = ["bin1_id", "bin2_id", "count"].map(|s| f.dataset(&format!("pixels/{s}")));
    let [a, b, c] = cols;
    let ds = [a?, b?, c?];
    let chunk = ds[0].chunk().and_then(|x| x.first().copied()).unwrap_or(0);
    let n = ds[0].size();
    for d in &ds {
        ensure!(
            d.ndim() == 1 && d.size() == n,
            "inconsistent pixel column shapes"
        );
        if !(chunk > 0
            && chunk <= 2_000_000
            && d.chunk() == Some(vec![chunk])
            && d.dtype()?.is::<i64>()
            && cfg!(target_endian = "little")
            && matches!(
                d.filters().as_slice(),
                [Filter::Shuffle, Filter::Deflate(_)]
            ))
        {
            return Err(super::Unsupported(
                "pixel columns require matching shuffled, gzip-compressed native Int64 chunks",
            )
            .into());
        }
    }
    let batch = threads * 2;
    for start in (0..n).step_by(batch * chunk) {
        let mut jobs = Vec::new();
        for i in (start..n.min(start + batch * chunk)).step_by(chunk) {
            jobs.push((
                raw_chunk(&ds[0], i)?,
                raw_chunk(&ds[1], i)?,
                raw_chunk(&ds[2], i)?,
                (n - i).min(chunk),
            ));
        }
        let local = jobs
            .into_par_iter()
            .map(|(a, b, c, len)| -> Result<B> {
                let mut d = Decompressor::new();
                let first = decode(&a, chunk, len, &mut d)?;
                let second = decode(&b, chunk, len, &mut d)?;
                let count = decode(&c, chunk, len, &mut d)?;
                let mut parts = init();
                for ((&a, &b), &c) in first.iter().zip(&second).zip(&count) {
                    if a < 0 || b < 0 {
                        continue;
                    }
                    let (Some(xs), Some(ys)) =
                        (placements.get(a as usize), placements.get(b as usize))
                    else {
                        bail!("invalid source bin")
                    };
                    if xs.is_empty() || ys.is_empty() {
                        continue;
                    }
                    if !(0..=i64::from(i32::MAX)).contains(&c) {
                        return Err(super::Unsupported(
                            "source count outside supported Int32 range",
                        )
                        .into());
                    }
                    let weight = if distribute {
                        c as f64 / (xs.len() as f64 * ys.len() as f64)
                    } else {
                        c as f64
                    };
                    for &x in xs {
                        for &y in ys {
                            push(&mut parts, x.min(y), x.max(y), weight);
                        }
                    }
                }
                Ok(parts)
            })
            .collect::<Result<Vec<_>>>()?;
        for parts in local {
            consume(parts);
        }
    }
    Ok(())
}

pub fn sparse<T: Copy + Ord + Hash + Send + Sync>(
    f: &File,
    placements: &[Vec<T>],
    distribute: bool,
    threads: usize,
) -> Result<Vec<Pixels<T>>> {
    let mut counts = HashMap::<(T, T), f64>::new();
    visit_batches(
        f,
        placements,
        distribute,
        threads,
        Vec::new,
        |events, a, b, w| events.push(((a, b), w)),
        |events| {
            for (pair, w) in events {
                *counts.entry(pair).or_default() += w;
            }
        },
    )?;
    let mut sorted: Vec<_> = counts.into_iter().collect();
    sorted.par_sort_unstable_by_key(|&(pair, _)| pair);
    let mut out = Pixels::new();
    for ((a, b), value) in sorted {
        out.b1.push(a);
        out.b2.push(b);
        out.values.push(value);
    }
    Ok(vec![out])
}

pub fn dense(
    f: &File,
    placements: &[Vec<i32>],
    distribute: bool,
    threads: usize,
    bins: usize,
) -> Result<Vec<Pixels<i32>>> {
    ensure!(use_dense(bins));
    let groups = bins.div_ceil(ROWS);
    let new_buckets = || (0..groups).map(|_| Vec::<Event>::new()).collect::<Vec<_>>();
    let mut buckets = new_buckets();
    visit_batches(
        f,
        placements,
        distribute,
        threads,
        new_buckets,
        |parts, x, y, w| {
            let row = x as usize;
            parts[row / ROWS].push((((row % ROWS) * bins + y as usize) as u32, w));
        },
        |parts| {
            for (bucket, part) in buckets.iter_mut().zip(parts) {
                bucket.extend(part);
            }
        },
    )?;
    let result = buckets
        .into_par_iter()
        .enumerate()
        .map(|(group, events)| {
            let mut out = Pixels::new();
            if events.is_empty() {
                return out;
            }
            let start = group * ROWS;
            let rows = ROWS.min(bins - start);
            let mut dense = vec![f64::NAN; rows * bins];
            for (key, w) in events {
                let p = &mut dense[key as usize];
                if p.is_nan() { *p = w } else { *p += w }
            }
            for (local, row) in dense.chunks_exact(bins).enumerate() {
                let b1 = start + local;
                for (b2, &v) in row.iter().enumerate().skip(b1) {
                    if !v.is_nan() {
                        out.b1.push(b1 as i32);
                        out.b2.push(b2 as i32);
                        out.values.push(v);
                    }
                }
            }
            out
        })
        .collect();
    Ok(result)
}

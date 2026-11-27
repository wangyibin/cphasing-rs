//! Range-partitioned sorter for unit-count contacts with u32 bin IDs.
use super::sort::{Merged, Pixel, Sorter};
use anyhow::Result;
use rayon::prelude::*;
use std::{
    collections::VecDeque,
    fs::{self, File},
    io::{Read, Write},
    path::{Path, PathBuf},
};

// A native-endian key on disk for this invocation only. Byte arrays allow
// bulk I/O using safe slices without copying or casting unaligned memory.
type Key = [u8; 8];

enum Bucket {
    Memory(Vec<Key>),
    File(PathBuf, usize),
}
impl Bucket {
    fn len(&self) -> usize {
        match self {
            Self::Memory(values) => values.len(),
            Self::File(_, n) => *n,
        }
    }
    fn sorted(self) -> Result<Vec<Key>> {
        let mut values = match self {
            Self::Memory(values) => values,
            Self::File(path, n) => {
                let mut values = vec![[0; 8]; n];
                File::open(path)?.read_exact(values.as_flattened_mut())?;
                values
            }
        };
        values.sort_unstable_by_key(|key| u64::from_ne_bytes(*key));
        Ok(values)
    }
}

struct Part {
    values: Vec<Key>,
    spilled: bool,
    total: usize,
}

pub(super) struct Packed {
    parts: Vec<Part>,
    shift: u32,
    directory: PathBuf,
    buffered: usize,
    limit: usize,
    threads: usize,
}
impl Packed {
    pub fn new(directory: &Path, bins: u64, limit: usize, threads: usize) -> Self {
        // 128 ordered bin1 ranges; even a skewed range can spill independently.
        let shift = (64 - bins.saturating_sub(1).leading_zeros()).saturating_sub(7);
        let parts = (0..128)
            .map(|_| Part {
                values: vec![],
                spilled: false,
                total: 0,
            })
            .collect();
        Self {
            parts,
            shift,
            directory: directory.into(),
            buffered: 0,
            limit: limit.min(16_000_000),
            threads,
        }
    }
    fn path(&self, i: usize) -> PathBuf {
        self.directory.join(format!("keys-{i}"))
    }
    fn flush(&mut self) -> Result<()> {
        let reusable_capacity = 2 * self.limit.div_ceil(self.parts.len());
        for (i, p) in self.parts.iter_mut().enumerate() {
            if p.values.is_empty() {
                continue;
            }
            // Open only the current bucket, even on hosts with a small FD limit.
            File::options()
                .create(true)
                .append(true)
                .open(self.directory.join(format!("keys-{i}")))?
                .write_all(p.values.as_flattened())?;
            p.spilled = true;
            // Do not retain a large allocation in every bucket as the skew moves.
            if p.values.capacity() > reusable_capacity {
                p.values = Vec::new();
            } else {
                p.values.clear();
            }
        }
        self.buffered = 0;
        Ok(())
    }
    pub fn extend(&mut self, mut pixels: &[Pixel]) -> Result<()> {
        while !pixels.is_empty() {
            if self.buffered == self.limit {
                self.flush()?;
            }
            let n = (self.limit - self.buffered).min(pixels.len());
            for p in &pixels[..n] {
                debug_assert!(p.count == 1 && p.bin2 <= u32::MAX as i64);
                let b = &mut self.parts[(p.bin1 as usize) >> self.shift];
                b.values
                    .push(((p.bin1 as u64) << 32 | p.bin2 as u64).to_ne_bytes());
                b.total += 1;
            }
            self.buffered += n;
            pixels = &pixels[n..];
        }
        Ok(())
    }
    pub fn finish(mut self) -> Result<Stream> {
        let mut pending = VecDeque::new();
        for i in 0..self.parts.len() {
            let path = self.path(i);
            let p = &mut self.parts[i];
            if p.spilled {
                if !p.values.is_empty() {
                    File::options()
                        .append(true)
                        .open(&path)?
                        .write_all(p.values.as_flattened())?;
                }
                pending.push_back(Bucket::File(path, p.total));
            } else if !p.values.is_empty() {
                pending.push_back(Bucket::Memory(std::mem::take(&mut p.values)));
            }
        }
        let workers = self.threads.min(pending.len());
        let pool = if workers > 1 {
            Some(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(workers)
                    .build()?,
            )
        } else {
            None
        };
        Ok(Stream {
            pending,
            ready: VecDeque::new(),
            active: Vec::new().into_iter().peekable(),
            large: None,
            directory: self.directory,
            limit: self.limit,
            threads: self.threads,
            pool,
        })
    }
}
pub(super) struct Stream {
    pending: VecDeque<Bucket>,
    ready: VecDeque<Vec<Key>>,
    active: std::iter::Peekable<std::vec::IntoIter<Key>>,
    large: Option<Box<Merged>>,
    directory: PathBuf,
    limit: usize,
    threads: usize,
    pool: Option<rayon::ThreadPool>,
}
impl Stream {
    fn fill(&mut self) -> Result<()> {
        // Sort a bounded group in parallel and emit in ascending range order.
        let budget = self
            .limit
            .saturating_mul(self.threads)
            .clamp(65_536, 16_000_000);
        if self.pending[0].len() > budget {
            let Bucket::File(path, n) = self.pending.pop_front().unwrap() else {
                // An in-memory partition fits the original requested run budget.
                unreachable!("oversized memory range")
            };
            let dir = self.directory.join(format!("large-{}", self.pending.len()));
            fs::create_dir(&dir)?;
            let mut sorter = Sorter::new(&dir, self.limit, self.threads);
            let mut source = File::open(path)?;
            let mut buf = vec![[0; 8]; n.min(65_536)];
            for begin in (0..n).step_by(buf.len()) {
                let size = buf.len().min(n - begin);
                source.read_exact(buf[..size].as_flattened_mut())?;
                for &bytes in &buf[..size] {
                    let k = u64::from_ne_bytes(bytes);
                    sorter.push((k >> 32) as i64, k as u32 as i64, 1)?;
                }
            }
            self.large = Some(Box::new(sorter.finish()?));
            return Ok(());
        }
        let mut group = Vec::new();
        let mut size = 0;
        while let Some(b) = self.pending.front() {
            if group.len() >= self.threads || b.len() > budget - size {
                break;
            }
            size += b.len();
            group.push(self.pending.pop_front().unwrap());
        }
        if let Some(pool) = &self.pool {
            let sorted = pool.install(|| {
                group
                    .into_par_iter()
                    .map(Bucket::sorted)
                    .collect::<Result<Vec<_>>>()
            })?;
            self.ready.extend(sorted);
        } else {
            for bucket in group {
                self.ready.push_back(bucket.sorted()?);
            }
        }
        Ok(())
    }

    pub fn next(&mut self) -> Result<Option<Pixel>> {
        loop {
            if let Some(key) = self.active.next() {
                let mut count = 1i64;
                while self.active.next_if_eq(&key).is_some() {
                    count += 1;
                }
                let key = u64::from_ne_bytes(key);
                return Ok(Some(Pixel {
                    bin1: (key >> 32) as i64,
                    bin2: key as u32 as i64,
                    count,
                }));
            }
            if let Some(large) = &mut self.large {
                if let Some(row) = large.next()? {
                    return Ok(Some(row));
                }
                self.large = None;
            }
            if let Some(buf) = self.ready.pop_front() {
                self.active = buf.into_iter().peekable();
            } else if self.pending.is_empty() {
                return Ok(None);
            } else {
                self.fill()?;
            }
        }
    }
}

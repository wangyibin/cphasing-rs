use flate2::read::MultiGzDecoder;
use gzp::{deflate::Mgzip, par::decompress::ParDecompressBuilder};
use hashbrown::HashMap;
use rayon::prelude::*;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};

const CHUNK_BYTES: usize = 2 << 20;
const MAX_PARSERS: usize = 4;

struct Queries {
    labels: HashMap<String, u32>,
    pairs: HashMap<(u32, u32), usize>,
}

fn ordered(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

impl Queries {
    fn read() -> io::Result<Self> {
        let mut labels = HashMap::new();
        let mut pairs = HashMap::new();
        for (i, line) in io::stdin().lock().lines().enumerate() {
            let line = line?;
            let (a, b) = line.split_once('\t').ok_or(io::ErrorKind::InvalidData)?;
            let mut intern = |s: &str| {
                let next = labels.len() as u32;
                *labels.entry_ref(s).or_insert(next)
            };
            let k = ordered(intern(a), intern(b));
            if pairs.insert(k, i).is_some() {
                return Err(io::ErrorKind::InvalidData.into());
            }
        }
        Ok(Self { labels, pairs })
    }

    // Noncanonical text is delegated to the exact production parser.
    fn matches(&self, bytes: &[u8]) -> Option<Vec<(usize, f64)>> {
        if !bytes.is_ascii() {
            return None;
        }
        let text = std::str::from_utf8(bytes).ok()?;
        let mut hits = Vec::new();
        let mut previous = "";
        let mut left_id = None;
        for line in text.split_terminator('\n') {
            let line = line.strip_suffix('\r').unwrap_or(line);
            if line.is_empty() {
                continue;
            }
            if line.starts_with('#') {
                if line.contains('\r') {
                    return None;
                }
                continue;
            }
            let (left, rest) = line.split_once('\t')?;
            let (right, count) = rest.split_once('\t')?;
            for label in [left, right] {
                let (prefix, half) = label.rsplit_once('_')?;
                if prefix.is_empty()
                    || !matches!(half, "0" | "1")
                    || prefix.bytes().any(|b| b <= b' ' || b == 127)
                {
                    return None;
                }
            }
            let value = match count.as_bytes() {
                [digit @ b'0'..=b'9'] => f64::from(*digit - b'0'),
                _ => count.parse::<f64>().ok()?,
            };
            if !value.is_finite() || value < 0.0 {
                return None;
            }
            if left != previous {
                previous = left;
                left_id = self.labels.get(left).copied();
            }
            if let Some(a) = left_id {
                if let Some(b) = self.labels.get(right) {
                    if let Some(&idx) = self.pairs.get(&ordered(a, *b)) {
                        hits.push((idx, value));
                    }
                }
            }
        }
        Some(hits)
    }
}

fn input(path: &str, io_threads: usize) -> io::Result<Box<dyn BufRead>> {
    let mut probe = BufReader::new(File::open(path)?);
    let head = probe.fill_buf()?;
    let gzip = head.starts_with(&[31, 139]);
    // The project writes Mgzip with an IG extra field describing each member's length.
    let mgzip = gzip && head.get(3) == Some(&4) && head.get(12..16) == Some(b"IG\x04\x00");
    let decoded: Box<dyn Read> = if mgzip && io_threads > 0 {
        Box::new(
            ParDecompressBuilder::<Mgzip>::new()
                .num_threads(io_threads)
                .map_err(io::Error::other)?
                .from_reader(probe),
        )
    } else if gzip {
        Box::new(MultiGzDecoder::new(probe))
    } else {
        Box::new(probe)
    };
    Ok(Box::new(BufReader::with_capacity(256 << 10, decoded)))
}

/// Read requested endpoint pairs from stdin. Publish the count vector only after
/// the entire input has been validated. False requests the legacy text parser.
pub fn scan(path: &str) -> anyhow::Result<bool> {
    let available = std::thread::available_parallelism().map_or(1, usize::from);
    let parsers = available.min(MAX_PARSERS);
    let io_threads = std::env::var("CPHASING_IO_THREADS")
        .ok()
        .and_then(|s| s.parse::<usize>().ok())
        .unwrap_or(6)
        .min(available.saturating_sub(parsers));
    let queries = Queries::read()?;
    let mut sums = vec![f64::NAN; queries.pairs.len()];
    let mut reader = input(path, io_threads)?;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(parsers)
        .build()?;
    loop {
        let mut chunks = Vec::new();
        for _ in 0..parsers * 2 {
            let mut chunk = Vec::with_capacity(CHUNK_BYTES + 4096);
            (&mut reader)
                .take(CHUNK_BYTES as u64)
                .read_to_end(&mut chunk)?;
            if chunk.is_empty() {
                break;
            }
            if !chunk.ends_with(b"\n") {
                reader.read_until(b'\n', &mut chunk)?;
            }
            chunks.push(chunk);
        }
        if chunks.is_empty() {
            break;
        }
        let matches: Vec<_> =
            pool.install(|| chunks.par_iter().map(|c| queries.matches(c)).collect());
        // Preserve file order, including multiple contributions to a key in different chunks.
        for chunk in matches {
            let Some(rows) = chunk else { return Ok(false) };
            for (idx, value) in rows {
                if sums[idx].is_nan() {
                    sums[idx] = 0.0;
                }
                sums[idx] += value;
            }
        }
    }
    let mut output = BufWriter::new(io::stdout().lock());
    for sum in sums {
        output.write_all(&sum.to_le_bytes())?;
    }
    output.flush()?;
    Ok(true)
}

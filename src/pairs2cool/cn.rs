//! Copy-number distribution operates on globally aggregated raw pixels.
use super::{
    References,
    sort::{Merged, Sorter},
};
use crate::pqs::{copy_name, load_cn_info};
use anyhow::{Context, Result, ensure};
use blake2b_simd::Params;
use smallvec::SmallVec;
use std::{collections::BTreeMap, path::Path};

pub(super) struct CopyLayout {
    pub expanded: References,
    // Indexed by raw contig ID, then by numerical copy order (1, 2, ..., 10).
    copy_offsets: Vec<SmallVec<[i64; 1]>>,
}

impl CopyLayout {
    pub fn load(source: &Path, raw: &References) -> Result<Option<Self>> {
        let numbers = load_cn_info(source)?;
        for name in numbers.keys() {
            ensure!(
                raw.ids.contains_key(name),
                "cn.info contig {name} is absent from _contigsizes"
            );
        }
        if numbers.values().all(|&n| n == 1) {
            return Ok(None);
        }

        let mut names = BTreeMap::new();
        for (id, contig) in raw.contigs.iter().enumerate() {
            let copies = numbers.get(&contig.name).copied().unwrap_or(1);
            ensure!(
                copies <= (i32::MAX as usize - names.len()),
                "too many chromosomes for Cooler"
            );
            for copy in 1..=copies {
                let name = copy_name(&contig.name, copy);
                ensure!(
                    copy == 1 || !raw.ids.contains_key(&name),
                    "generated copy {name} conflicts with an existing contig"
                );
                names.insert(name, (id, copy));
            }
        }
        let mut expanded = References::new(raw.bin_size);
        let mut copy_offsets: Vec<SmallVec<[i64; 1]>> = raw
            .contigs
            .iter()
            .map(|c| smallvec::smallvec![0; numbers.get(&c.name).copied().unwrap_or(1)])
            .collect();
        // Python sorts the expanded bin table lexically, including for CN >= 10.
        for (name, (id, copy)) in names {
            copy_offsets[id][copy - 1] = *expanded.offsets.last().unwrap();
            expanded.add(&name, raw.contigs[id].length)?;
        }
        Ok(Some(Self {
            expanded,
            copy_offsets,
        }))
    }

    pub fn distribute(
        &self,
        mut raw_pixels: Merged,
        raw: &References,
        output: &mut Sorter,
    ) -> Result<()> {
        let mut hash = Params::new();
        hash.hash_length(8).personal(b"cphasing-cn");
        while let Some(pixel) = raw_pixels.next()? {
            let left = raw.offsets.partition_point(|&x| x <= pixel.bin1) - 1;
            let right = raw.offsets.partition_point(|&x| x <= pixel.bin2) - 1;
            let local1 = pixel.bin1 - raw.offsets[left];
            let local2 = pixel.bin2 - raw.offsets[right];
            let a = &self.copy_offsets[left];
            let b = &self.copy_offsets[right];
            if a.len() == 1 && b.len() == 1 {
                output.push(a[0] + local1, b[0] + local2, pixel.count)?;
                continue;
            }

            let cis = left == right;
            let targets = if cis {
                a.len()
            } else {
                a.len()
                    .checked_mul(b.len())
                    .context("too many copy pairs")?
            };
            let count = u64::try_from(pixel.count)?;
            let quotient = count / targets as u64;
            let remainder = (count % targets as u64) as usize;
            let rotation = if remainder == 0 {
                0
            } else {
                (rotation_hash(&hash, pixel.bin1, pixel.bin2) % targets as u64) as usize
            };
            // For sparse pixels, visit only the copies that receive a positive count.
            let occupied = if quotient == 0 { remainder } else { targets };
            for rank in 0..occupied {
                let i = (rotation + rank) % targets;
                let (first, second) = if cis {
                    (i, i)
                } else {
                    (i / b.len(), i % b.len())
                };
                let share = quotient as i64 + i64::from(rank < remainder);
                output.push(a[first] + local1, b[second] + local2, share)?;
            }
        }
        Ok(())
    }
}

// Match PQS._stable_rotation: decimal raw bin IDs terminated by NUL, personalized
// BLAKE2b with an eight-byte digest interpreted as an unsigned little-endian integer.
fn rotation_hash(params: &Params, bin1: i64, bin2: i64) -> u64 {
    let mut buf = itoa::Buffer::new();
    let mut state = params.to_state();
    for bin in [bin1, bin2] {
        state.update(buf.format(bin).as_bytes()).update(&[0]);
    }
    u64::from_le_bytes(state.finalize().as_bytes().try_into().unwrap())
}

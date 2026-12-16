use anyhow::{Context, Result, bail};
use flate2::Compression;
use flate2::write::GzEncoder;
use gzp::Compression as ParallelCompression;
use gzp::deflate::Mgzip;
use gzp::par::compress::ParCompressBuilder;
use hashbrown::HashMap;
use rayon::prelude::*;
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fmt::Write as FmtWrite;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::Arc;
use std::time::Instant;
use tempfile::{Builder, NamedTempFile, tempdir_in, tempfile_in};

use crate::clm::{
    CLMB_DEFAULT_BLOCK_SIZE, ClmbReader, ClmbRecord, ClmbWriter, EncodedClmbBlock, encode_endpoint,
    is_clmb_file,
};
use crate::core::{common_reader, open_buf_reader, parse_output};

const IO_BUFFER_SIZE: usize = 256 * 1024;
const CONTACT_CHUNK_SIZE: usize = 8 * 1024 * 1024;
const CLUSTER_CLMB_BLOCK_SIZE: usize = 256 * 1024;
const CONTACT_OUTPUT_BATCH_RECORDS: usize = 1_000_000;
const CONTACT_OUTPUT_CHUNK_RECORDS: usize = 50_000;

type EndContactKey = (u32, u8, u32, u8);
type SegmentEndKey = (u32, u8);
type RankedContact = (EndContactKey, f64);

fn canonical_contact_key(left: SegmentEndKey, right: SegmentEndKey) -> EndContactKey {
    let (left, right) = if left <= right {
        (left, right)
    } else {
        (right, left)
    };
    (left.0, left.1, right.0, right.1)
}

fn contact_ends(key: EndContactKey) -> (SegmentEndKey, SegmentEndKey) {
    ((key.0, key.1), (key.2, key.3))
}

struct SegmentTable {
    ids: HashMap<String, u32>,
    names: Vec<String>,
    lengths: Vec<u64>,
}

struct ContactChunkReader {
    reader: Box<dyn BufRead + Send + 'static>,
    next_line: usize,
    finished: bool,
}

impl ContactChunkReader {
    fn new(path: &str) -> Self {
        Self {
            reader: common_reader(path),
            next_line: 1,
            finished: false,
        }
    }
}

impl Iterator for ContactChunkReader {
    type Item = Result<(usize, Vec<u8>)>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.finished {
            return None;
        }
        let start_line = self.next_line;
        let mut chunk = Vec::with_capacity(CONTACT_CHUNK_SIZE + IO_BUFFER_SIZE);
        let mut lines = 0usize;
        while chunk.len() < CONTACT_CHUNK_SIZE {
            match self.reader.read_until(b'\n', &mut chunk) {
                Ok(0) => {
                    self.finished = true;
                    break;
                }
                Ok(_) => lines += 1,
                Err(error) => {
                    self.finished = true;
                    return Some(Err(error.into()));
                }
            }
        }
        if chunk.is_empty() {
            None
        } else {
            self.next_line += lines;
            Some(Ok((start_line, chunk)))
        }
    }
}

fn parse_contact_end(value: &str, line_number: usize) -> Result<(&str, u8)> {
    let (segment, suffix) = value.rsplit_once('_').with_context(|| {
        format!(
            "invalid split-contact end label `{}` on line {}",
            value, line_number
        )
    })?;
    if segment.is_empty() {
        bail!(
            "empty segment in split-contact end label on line {}",
            line_number
        );
    }
    let side = match suffix {
        "0" => 0,
        "1" => 1,
        _ => bail!(
            "invalid split-contact end label `{}` on line {}; expected '<segment>_0' or '<segment>_1'",
            value,
            line_number
        ),
    };
    Ok((segment, side))
}

fn aggregate_contact_chunk(
    segments: &SegmentTable,
    queried_ends: &[[bool; 2]],
    start_line: usize,
    chunk: Vec<u8>,
) -> Result<HashMap<EndContactKey, f64>> {
    let mut counts = HashMap::<EndContactKey, f64>::new();
    for (offset, raw_line) in chunk.split(|value| *value == b'\n').enumerate() {
        let line_number = start_line + offset;
        let raw_line = raw_line.strip_suffix(b"\r").unwrap_or(raw_line);
        if raw_line.is_empty() || raw_line.starts_with(b"#") {
            continue;
        }
        let record = std::str::from_utf8(raw_line)
            .with_context(|| format!("non-UTF-8 split-contact line {}", line_number))?;
        let mut fields = record.split('\t');
        let raw1 = fields
            .next()
            .with_context(|| format!("missing first endpoint on line {}", line_number))?;
        let raw2 = fields
            .next()
            .with_context(|| format!("missing second endpoint on line {}", line_number))?;
        let raw_count = fields
            .next()
            .with_context(|| format!("missing contact count on line {}", line_number))?;
        let (segment1, side1) = parse_contact_end(raw1, line_number)?;
        let (segment2, side2) = parse_contact_end(raw2, line_number)?;
        let (Some(&segment1), Some(&segment2)) =
            (segments.ids.get(segment1), segments.ids.get(segment2))
        else {
            continue;
        };
        if segment1 == segment2 {
            continue;
        }
        let count = raw_count
            .parse::<f64>()
            .with_context(|| format!("invalid contact count on line {}", line_number))?;
        if !count.is_finite() || count < 0.0 {
            bail!(
                "contact count on line {} must be finite and non-negative",
                line_number
            );
        }
        // A contact touching either queried end can contribute a competitor score.
        if !queried_ends[segment1 as usize][side1 as usize]
            && !queried_ends[segment2 as usize][side2 as usize]
        {
            continue;
        }
        let key = canonical_contact_key((segment1, side1), (segment2, side2));
        *counts.entry(key).or_insert(0.0) += count;
    }
    Ok(counts)
}

fn parse_gfa_links(path: &str, segments: &SegmentTable) -> Result<Vec<EndContactKey>> {
    let mut links = Vec::new();
    let mut reader = common_reader(path);
    let mut line = String::new();
    let mut line_number = 0usize;
    while reader.read_line(&mut line)? != 0 {
        line_number += 1;
        let record = line.trim_end_matches(&['\r', '\n'][..]);
        if record.is_empty() || record.starts_with('#') {
            line.clear();
            continue;
        }
        let fields: Vec<_> = record.split('\t').collect();
        if fields.len() != 4 {
            bail!(
                "malformed GFA link line {}: expected 4 tab-separated fields",
                line_number
            );
        }
        let side = |value: &str| -> Result<u8> {
            match value {
                "L" => Ok(0),
                "R" => Ok(1),
                _ => bail!(
                    "invalid GFA segment end `{}` on line {}",
                    value,
                    line_number
                ),
            }
        };
        let segment1 = *segments.ids.get(fields[0]).with_context(|| {
            format!(
                "unknown GFA-link segment `{}` on line {}",
                fields[0], line_number
            )
        })?;
        let segment2 = *segments.ids.get(fields[2]).with_context(|| {
            format!(
                "unknown GFA-link segment `{}` on line {}",
                fields[2], line_number
            )
        })?;
        links.push(canonical_contact_key(
            (segment1, side(fields[1])?),
            (segment2, side(fields[3])?),
        ));
        line.clear();
    }
    Ok(links)
}

fn contact_score(key: EndContactKey, count: f64, segments: &SegmentTable) -> f64 {
    let half_length1 = (segments.lengths[key.0 as usize] as f64 / 2.0).max(1.0);
    let half_length2 = (segments.lengths[key.2 as usize] as f64 / 2.0).max(1.0);
    count / (half_length1 * half_length2)
}

fn update_top_contacts(
    top_contacts: &mut HashMap<SegmentEndKey, [Option<RankedContact>; 2]>,
    endpoint: SegmentEndKey,
    key: EndContactKey,
    score: f64,
) {
    let top = top_contacts.entry(endpoint).or_insert([None, None]);
    if top[0].is_none_or(|(_, current)| score > current) {
        top[1] = top[0];
        top[0] = Some((key, score));
    } else if top[0].is_some_and(|(current_key, _)| current_key != key)
        && top[1].is_none_or(|(_, current)| score > current)
    {
        top[1] = Some((key, score));
    }
}

fn competitor_score(
    top_contacts: &HashMap<SegmentEndKey, [Option<RankedContact>; 2]>,
    endpoint: SegmentEndKey,
    excluded: EndContactKey,
) -> f64 {
    let Some(top) = top_contacts.get(&endpoint) else {
        return 0.0;
    };
    for candidate in top.iter().flatten() {
        if candidate.0 != excluded {
            return candidate.1;
        }
    }
    0.0
}

fn merge_contact_counts(
    mut left: HashMap<EndContactKey, f64>,
    right: HashMap<EndContactKey, f64>,
) -> Result<HashMap<EndContactKey, f64>> {
    if left.len() < right.len() {
        return merge_contact_counts(right, left);
    }
    for (key, count) in right {
        *left.entry(key).or_insert(0.0) += count;
    }
    Ok(left)
}

/// Aggregate and normalize split-contact evidence between allowed GFA ends.
///
/// The output is deliberately simple TSV so Python can retain the existing
/// topology matching and audit-table implementation without scanning the
/// complete contacts file itself.
pub fn aggregate_gfa_end_contacts(
    segments_path: &str,
    contacts_path: &str,
    gfa_links_path: &str,
    output_path: &str,
    threads: usize,
) -> Result<()> {
    let mut segment_lengths = HashMap::<String, u64>::new();
    let mut reader = common_reader(segments_path);
    let mut line = String::new();
    let mut line_number = 0usize;
    while reader.read_line(&mut line)? != 0 {
        line_number += 1;
        let record = line.trim_end_matches(&['\r', '\n'][..]);
        if record.is_empty() || record.starts_with('#') {
            line.clear();
            continue;
        }
        let mut fields = record.split('\t');
        let segment = fields.next().context("missing segment name")?;
        let length = fields
            .next()
            .with_context(|| format!("missing segment length on line {}", line_number))?
            .parse::<u64>()
            .with_context(|| format!("invalid segment length on line {}", line_number))?;
        segment_lengths.insert(segment.to_string(), length);
        line.clear();
    }

    let mut names: Vec<_> = segment_lengths.keys().cloned().collect();
    names.sort_unstable();
    let lengths = names.iter().map(|name| segment_lengths[name]).collect();
    let ids = names
        .iter()
        .enumerate()
        .map(|(index, name)| (name.clone(), index as u32))
        .collect();
    let segments = SegmentTable {
        ids,
        names,
        lengths,
    };
    let links = parse_gfa_links(gfa_links_path, &segments)?;
    let mut queried_ends = vec![[false; 2]; segments.names.len()];
    for &key in &links {
        let (end1, end2) = contact_ends(key);
        queried_ends[end1.0 as usize][end1.1 as usize] = true;
        queried_ends[end2.0 as usize][end2.1 as usize] = true;
    }

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()
        .context("cannot create GFA contact aggregation thread pool")?;
    let counts = pool.install(|| {
        ContactChunkReader::new(contacts_path)
            .par_bridge()
            .map(|chunk| {
                let (start_line, chunk) = chunk?;
                aggregate_contact_chunk(&segments, &queried_ends, start_line, chunk)
            })
            .try_reduce(HashMap::new, merge_contact_counts)
    })?;

    let mut top_contacts = HashMap::<SegmentEndKey, [Option<RankedContact>; 2]>::new();
    for (&key, &count) in &counts {
        let score = contact_score(key, count, &segments);
        let (end1, end2) = contact_ends(key);
        if queried_ends[end1.0 as usize][end1.1 as usize] {
            update_top_contacts(&mut top_contacts, end1, key, score);
        }
        if queried_ends[end2.0 as usize][end2.1 as usize] {
            update_top_contacts(&mut top_contacts, end2, key, score);
        }
    }

    let mut writer = fast_writer(output_path)?;
    writeln!(
        writer,
        "#Segment1\tEnd1\tSegment2\tEnd2\tCount\tScore\tCompetitor1\tCompetitor2"
    )?;
    for key in links {
        let count = counts.get(&key).copied().unwrap_or(0.0);
        let score = contact_score(key, count, &segments);
        let (end1, end2) = contact_ends(key);
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            segments.names[key.0 as usize],
            if key.1 == 0 { 'L' } else { 'R' },
            segments.names[key.2 as usize],
            if key.3 == 0 { 'L' } else { 'R' },
            count,
            score,
            competitor_score(&top_contacts, end1, key),
            competitor_score(&top_contacts, end2, key),
        )?;
    }
    writer.flush()?;
    Ok(())
}

#[derive(Clone, Debug)]
struct OrientedMapping {
    orientation: char,
    left_offset: u64,
    right_offset: u64,
}

#[derive(Clone, Debug)]
struct SegmentMapping {
    unit: String,
    halves: [String; 2],
    plus: OrientedMapping,
    minus: OrientedMapping,
}

#[derive(Debug)]
struct MappingTable {
    segments: HashMap<String, SegmentMapping>,
    first_unit: Option<String>,
}

impl MappingTable {
    fn from_path(path: &str) -> Result<Self> {
        let mut segments = HashMap::new();
        let mut first_unit = None;
        let mut reader = common_reader(path);
        let mut line = String::new();
        let mut line_number = 0usize;
        while reader.read_line(&mut line)? != 0 {
            line_number += 1;
            let record = line.trim_end_matches(&['\r', '\n'][..]);
            if record.is_empty() || record.starts_with('#') {
                line.clear();
                continue;
            }
            let fields: Vec<&str> = record.split('\t').collect();
            if fields.len() != 10 {
                bail!(
                    "Malformed GFA remap table at line {}: expected 10 tab-separated fields, found {}",
                    line_number,
                    fields.len()
                );
            }
            let parse_orientation = |value: &str| -> Result<char> {
                match value {
                    "+" => Ok('+'),
                    "-" => Ok('-'),
                    _ => bail!("invalid mapped orientation `{}`", value),
                }
            };
            let parse_offset = |value: &str| -> Result<u64> {
                value
                    .parse::<u64>()
                    .with_context(|| format!("invalid block offset `{}`", value))
            };
            let mapping = SegmentMapping {
                unit: fields[1].to_string(),
                halves: [fields[2].to_string(), fields[3].to_string()],
                plus: OrientedMapping {
                    orientation: parse_orientation(fields[4])?,
                    left_offset: parse_offset(fields[5])?,
                    right_offset: parse_offset(fields[6])?,
                },
                minus: OrientedMapping {
                    orientation: parse_orientation(fields[7])?,
                    left_offset: parse_offset(fields[8])?,
                    right_offset: parse_offset(fields[9])?,
                },
            };
            if first_unit.is_none() {
                first_unit = Some(mapping.unit.clone());
            }
            segments.insert(fields[0].to_string(), mapping);
            line.clear();
        }
        Ok(Self {
            segments,
            first_unit,
        })
    }

    fn map_clm_token(&self, token: &str, left_role: bool) -> Option<(&str, char, u64)> {
        let (segment, orientation) = if let Some(segment) = token.strip_suffix('+') {
            (segment, '+')
        } else if let Some(segment) = token.strip_suffix('-') {
            (segment, '-')
        } else {
            return None;
        };
        self.map_clm_parts(segment, orientation, left_role)
    }

    fn map_clm_parts(
        &self,
        segment: &str,
        orientation: char,
        left_role: bool,
    ) -> Option<(&str, char, u64)> {
        let mapping = self.segments.get(segment)?;
        let oriented = if orientation == '+' {
            &mapping.plus
        } else if orientation == '-' {
            &mapping.minus
        } else {
            return None;
        };
        let offset = if left_role {
            oriented.left_offset
        } else {
            oriented.right_offset
        };
        Some((&mapping.unit, oriented.orientation, offset))
    }

    fn units(&self) -> Vec<String> {
        self.segments
            .values()
            .map(|mapping| mapping.unit.clone())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect()
    }
}

#[derive(Clone, Copy)]
struct ContractedHalfMapping {
    unit: u32,
    halves: [u32; 2],
}

struct ContactContractionTable {
    segments: HashMap<String, ContractedHalfMapping>,
    labels: Vec<String>,
    first_unit: Option<String>,
}

impl ContactContractionTable {
    fn from_mapping(mapping: &MappingTable) -> Self {
        let mut units = mapping
            .segments
            .values()
            .map(|item| item.unit.clone())
            .collect::<Vec<_>>();
        units.sort_unstable();
        units.dedup();
        let unit_ids = units
            .into_iter()
            .enumerate()
            .map(|(index, unit)| (unit, index as u32))
            .collect::<HashMap<_, _>>();

        let mut labels = mapping
            .segments
            .values()
            .flat_map(|item| item.halves.iter().cloned())
            .collect::<Vec<_>>();
        labels.sort_unstable();
        labels.dedup();
        let label_ids = labels
            .iter()
            .enumerate()
            .map(|(index, label)| (label.clone(), index as u32))
            .collect::<HashMap<_, _>>();

        let segments = mapping
            .segments
            .iter()
            .map(|(segment, item)| {
                (
                    segment.clone(),
                    ContractedHalfMapping {
                        unit: unit_ids[&item.unit],
                        halves: [label_ids[&item.halves[0]], label_ids[&item.halves[1]]],
                    },
                )
            })
            .collect();
        Self {
            segments,
            labels,
            first_unit: mapping.first_unit.clone(),
        }
    }
}

type ContractedContactKey = (u32, u32);

fn parse_half_label(label: &str) -> Option<(&str, usize)> {
    let (segment, suffix) = label.rsplit_once('_')?;
    let index = match suffix {
        "0" => 0,
        "1" => 1,
        _ => return None,
    };
    Some((segment, index))
}

#[derive(Clone, Copy)]
pub enum ContractedContactsOutput<'a> {
    File(&'a str),
    Groups {
        directory: &'a str,
        clusters: &'a str,
    },
}

struct ContactGroups {
    names: Vec<String>,
    // Map each half-label ID to its parent, then to its groups in cluster-file order.
    parents: Vec<usize>,
    memberships: Vec<smallvec::SmallVec<[(usize, bool); 1]>>,
    empty_contact_group: Option<usize>,
}

impl ContactGroups {
    fn load(table: &ContactContractionTable, path: &str) -> Result<Self> {
        let mut groups = indexmap::IndexMap::<String, Vec<String>>::new();
        for (index, line) in common_reader(path).lines().enumerate() {
            let line = line?;
            let mut fields = line.split_whitespace();
            let name = fields
                .next()
                .with_context(|| format!("empty cluster at line {}", index + 1))?;
            anyhow::ensure!(
                Path::new(name).file_name().and_then(|s| s.to_str()) == Some(name),
                "invalid group name for contact output: {name}"
            );
            // splitcontacts treats every field following the group name as a member.
            groups
                .entry(name.to_owned())
                .or_default()
                .extend(fields.map(str::to_owned));
        }

        let mut ids = HashMap::new();
        let mut memberships = vec![smallvec::SmallVec::<[(usize, bool); 1]>::new()];
        for (group, members) in groups.values().enumerate() {
            for member in members {
                let parent = *ids.entry(member.as_str()).or_insert_with(|| {
                    memberships.push(smallvec::SmallVec::new());
                    memberships.len() - 1
                });
                match memberships[parent].last_mut() {
                    Some((previous, repeated)) if *previous == group => *repeated = true,
                    _ => memberships[parent].push((group, false)),
                }
            }
        }
        let parents = table
            .labels
            .iter()
            .map(|label| {
                let parent = label
                    .rsplit_once('_')
                    .map_or(label.as_str(), |(name, _)| name);
                ids.get(parent).copied().unwrap_or(0)
            })
            .collect();
        let empty_contact_group = table
            .first_unit
            .as_ref()
            .and_then(|unit| ids.get(unit.as_str()))
            .and_then(|&id| memberships[id].iter().rev().find(|entry| entry.1))
            .map(|entry| entry.0);
        drop(ids);
        Ok(Self {
            names: groups.into_keys().collect(),
            parents,
            memberships,
            empty_contact_group,
        })
    }

    fn destination(&self, left: u32, right: u32) -> Option<usize> {
        let left = self.parents[left as usize];
        let right = self.parents[right as usize];
        let first = &self.memberships[left];
        let second = &self.memberships[right];
        if left == right {
            return first
                .iter()
                .rev()
                .find(|entry| entry.1)
                .map(|entry| entry.0);
        }
        if let ([(a, _)], [(b, _)]) = (first.as_slice(), second.as_slice()) {
            return (a == b).then_some(*a);
        }
        // Last common group wins, as in pair-map insertion with this traversal order.
        first
            .iter()
            .rev()
            .find(|(group, _)| second.binary_search_by_key(group, |entry| entry.0).is_ok())
            .map(|entry| entry.0)
    }

    fn write(
        &self,
        directory: &str,
        table: &ContactContractionTable,
        counts: HashMap<ContractedContactKey, f64>,
        saw_mapped: bool,
        pool: &rayon::ThreadPool,
    ) -> Result<()> {
        std::fs::create_dir_all(directory)?;
        let mut buckets = vec![Vec::new(); self.names.len()];
        for (key, count) in counts {
            let group = self
                .destination(key.0, key.1)
                .context("missing destination for retained contact")?;
            buckets[group].push((key, count));
        }
        pool.install(|| {
            buckets
                .into_par_iter()
                .enumerate()
                .try_for_each(|(group, mut rows)| -> Result<()> {
                    rows.sort_unstable_by_key(|row| row.0);
                    let path = Path::new(directory)
                        .join(format!("{}.split.contacts.gz", self.names[group]));
                    let mut staged = NamedTempFile::new_in(directory)?;
                    let mut writer =
                        GzEncoder::new(BufWriter::new(staged.as_file_mut()), Compression::fast());
                    let mut line = Vec::new();
                    for ((left, right), count) in rows {
                        line.clear();
                        write_contact_record(
                            &mut line,
                            &table.labels[left as usize],
                            &table.labels[right as usize],
                            count,
                        )?;
                        // Match splitcontacts' separate record and newline writes for identical gzip bytes.
                        writer.write_all(&line[..line.len() - 1])?;
                        writer.write_all(b"\n")?;
                    }
                    if !saw_mapped && self.empty_contact_group == Some(group) {
                        if let Some(unit) = &table.first_unit {
                            writeln!(writer, "{unit}_0\t{unit}_1\t0")?;
                        }
                    }
                    writer.finish()?.flush()?;
                    staged
                        .persist(&path)
                        .with_context(|| format!("cannot publish {}", path.display()))?;
                    Ok(())
                })
        })
    }
}

fn contract_contact_chunk(
    mapping: &ContactContractionTable,
    start_line: usize,
    chunk: Vec<u8>,
    groups: Option<&ContactGroups>,
) -> Result<(HashMap<ContractedContactKey, f64>, bool)> {
    let mut saw_mapped = false;
    let mut counts = HashMap::<ContractedContactKey, f64>::new();
    // split.contacts is ordered by segment pair.  Cache both segment lookups
    // within each chunk: the left segment commonly spans thousands of rows,
    // and the right segment commonly spans all four half combinations.
    let mut cached1: Option<(&str, Option<ContractedHalfMapping>)> = None;
    let mut cached2: Option<(&str, Option<ContractedHalfMapping>)> = None;
    for (offset, raw_line) in chunk.split(|value| *value == b'\n').enumerate() {
        let line_number = start_line + offset;
        let raw_line = raw_line.strip_suffix(b"\r").unwrap_or(raw_line);
        if raw_line.is_empty() || raw_line.starts_with(b"#") {
            continue;
        }
        let record = std::str::from_utf8(raw_line)
            .with_context(|| format!("non-UTF-8 split-contact line {}", line_number))?;
        let mut fields = record.splitn(3, '\t');
        let raw1 = fields
            .next()
            .with_context(|| format!("missing first contacts endpoint on line {}", line_number))?;
        let raw2 = fields
            .next()
            .with_context(|| format!("missing second contacts endpoint on line {}", line_number))?;
        let raw_count = fields
            .next()
            .with_context(|| format!("missing contacts count on line {}", line_number))?;
        let (Some((segment1, half1)), Some((segment2, half2))) =
            (parse_half_label(raw1), parse_half_label(raw2))
        else {
            continue;
        };
        let mapping1 = if cached1.is_some_and(|(segment, _)| segment == segment1) {
            cached1.unwrap().1
        } else {
            let value = mapping.segments.get(segment1).copied();
            cached1 = Some((segment1, value));
            value
        };
        let mapping2 = if cached2.is_some_and(|(segment, _)| segment == segment2) {
            cached2.unwrap().1
        } else {
            let value = mapping.segments.get(segment2).copied();
            cached2 = Some((segment2, value));
            value
        };
        let (Some(mapping1), Some(mapping2)) = (mapping1, mapping2) else {
            continue;
        };
        let mapped1 = (mapping1.unit, mapping1.halves[half1]);
        let mapped2 = (mapping2.unit, mapping2.halves[half2]);
        if mapped1.0 == mapped2.0 {
            continue;
        }
        let count = raw_count.parse::<f64>().with_context(|| {
            format!(
                "invalid contacts count `{}` on line {}",
                raw_count, line_number
            )
        })?;
        saw_mapped = true;
        if groups.is_some_and(|g| g.destination(mapped1.1, mapped2.1).is_none()) {
            continue;
        }
        let key = if mapped1.1 <= mapped2.1 {
            (mapped1.1, mapped2.1)
        } else {
            (mapped2.1, mapped1.1)
        };
        *counts.entry(key).or_insert(0.0) += count;
    }
    Ok((counts, saw_mapped))
}

fn merge_contracted_contacts(
    mut left: HashMap<ContractedContactKey, f64>,
    right: HashMap<ContractedContactKey, f64>,
) -> Result<HashMap<ContractedContactKey, f64>> {
    if left.len() < right.len() {
        return merge_contracted_contacts(right, left);
    }
    for (key, count) in right {
        *left.entry(key).or_insert(0.0) += count;
    }
    Ok(left)
}

fn fast_writer(path: &str) -> Result<Box<dyn Write>> {
    let file = File::create(path).with_context(|| format!("cannot create `{}`", path))?;
    let buffered = BufWriter::with_capacity(IO_BUFFER_SIZE, file);
    if Path::new(path).extension().and_then(|value| value.to_str()) == Some("gz") {
        Ok(Box::new(GzEncoder::new(buffered, Compression::fast())))
    } else {
        Ok(Box::new(buffered))
    }
}

fn parallel_fast_writer(path: &str, threads: usize) -> Result<Box<dyn Write + Send>> {
    let buffered = parse_output(Some(PathBuf::from(path)))?;
    if Path::new(path).extension().and_then(|value| value.to_str()) != Some("gz") {
        return Ok(buffered);
    }
    let writer = ParCompressBuilder::<Mgzip>::new()
        .num_threads(threads.max(1))?
        .compression_level(ParallelCompression::fast())
        .from_writer(buffered);
    Ok(Box::new(writer))
}

fn run_sort(
    source: &Path,
    output: &Path,
    temporary_directory: &Path,
    keys: &[&str],
    buffer_size: &str,
    threads: usize,
) -> Result<()> {
    let mut command = Command::new("sort");
    command
        .arg("--stable")
        .arg("--field-separator=\t")
        .arg(format!("--buffer-size={}", buffer_size))
        .arg(format!("--parallel={}", threads.max(1)))
        .arg(format!(
            "--temporary-directory={}",
            temporary_directory.display()
        ));
    for key in keys {
        command.arg(format!("--key={}", key));
    }
    let result = command
        .arg(format!("--output={}", output.display()))
        .arg(source)
        .env("LC_ALL", "C")
        .stdout(Stdio::null())
        .stderr(Stdio::piped())
        .output()
        .context("failed to start `sort`; install GNU coreutils or ensure `sort` is on PATH")?;
    if !result.status.success() {
        bail!(
            "external sort failed: {}",
            String::from_utf8_lossy(&result.stderr).trim()
        );
    }
    Ok(())
}

fn temporary_root(requested: Option<&str>) -> Result<PathBuf> {
    if let Some(path) = requested {
        let path = PathBuf::from(path);
        if !path.is_dir() {
            bail!("temporary directory `{}` does not exist", path.display());
        }
        Ok(path)
    } else {
        Ok(env::temp_dir())
    }
}

fn remap_contacts(
    mapping: &MappingTable,
    input: &str,
    output: ContractedContactsOutput,
    threads: usize,
    output_threads: usize,
) -> Result<()> {
    let contraction = ContactContractionTable::from_mapping(mapping);
    let (output, groups) = match output {
        ContractedContactsOutput::File(path) => (path, None),
        ContractedContactsOutput::Groups { directory, clusters } => {
            (directory, Some(ContactGroups::load(&contraction, clusters)?))
        }
    };
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()
        .context("cannot create contact contraction thread pool")?;
    let aggregation_started = Instant::now();
    let (counts, saw_mapped) = pool.install(|| {
        ContactChunkReader::new(input)
            .par_bridge()
            .map(|chunk| {
                let (start_line, chunk) = chunk?;
                contract_contact_chunk(&contraction, start_line, chunk, groups.as_ref())
            })
            .try_reduce(|| (HashMap::new(), false), |(left, a), (right, b)| {
                Ok((merge_contracted_contacts(left, right)?, a || b))
            })
    })?;
    log::info!(
        "GFA preprocessing timing: contact aggregation: {:.3} s",
        aggregation_started.elapsed().as_secs_f64()
    );

    if let Some(groups) = groups {
        let started = Instant::now();
        groups.write(output, &contraction, counts, saw_mapped, &pool)?;
        log::info!("GFA preprocessing timing: grouped contact output: {:.3} s", started.elapsed().as_secs_f64());
        return Ok(());
    }
    let mut contacts = counts.into_iter().collect::<Vec<_>>();
    let sort_started = Instant::now();
    contacts.sort_unstable_by_key(|item| item.0);
    log::info!(
        "GFA preprocessing timing: output sorting: {:.3} s",
        sort_started.elapsed().as_secs_f64()
    );
    let output_started = Instant::now();
    let mut writer = parallel_fast_writer(output, output_threads)?;
    for batch in contacts.chunks(CONTACT_OUTPUT_BATCH_RECORDS) {
        let buffers = pool.install(|| {
            batch
                .par_chunks(CONTACT_OUTPUT_CHUNK_RECORDS)
                .map(|chunk| {
                    let mut buffer = Vec::with_capacity(chunk.len().saturating_mul(48));
                    for ((end1, end2), count) in chunk {
                        write_contact_record(
                            &mut buffer,
                            &contraction.labels[*end1 as usize],
                            &contraction.labels[*end2 as usize],
                            *count,
                        )?;
                    }
                    Ok(buffer)
                })
                .collect::<Result<Vec<_>>>()
        })?;
        for buffer in buffers {
            writer.write_all(&buffer)?;
        }
    }
    if contacts.is_empty() {
        if let Some(unit) = &contraction.first_unit {
            writeln!(writer, "{}_0\t{}_1\t0", unit, unit)?;
        }
    }
    writer.flush()?;
    log::info!(
        "GFA preprocessing timing: contact output: {:.3} s",
        output_started.elapsed().as_secs_f64()
    );
    Ok(())
}

fn write_contact_record(writer: &mut dyn Write, end1: &str, end2: &str, count: f64) -> Result<()> {
    if count.fract() == 0.0 {
        writeln!(writer, "{}\t{}\t{:.0}", end1, end2, count)?;
    } else {
        writeln!(writer, "{}\t{}\t{}", end1, end2, count)?;
    }
    Ok(())
}

fn flush_clm_group(spool: &mut File, writer: &mut dyn Write, key: &str, count: u64) -> Result<()> {
    spool.flush()?;
    spool.seek(SeekFrom::Start(0))?;
    write!(writer, "{}\t{}\t", key, count)?;
    io::copy(spool, writer)?;
    writer.write_all(b"\n")?;
    spool.set_len(0)?;
    spool.seek(SeekFrom::Start(0))?;
    Ok(())
}

fn clm_key(record: &str) -> Result<&str> {
    record
        .split_once('\t')
        .map(|fields| fields.0)
        .context("missing sorted CLM key")
}

fn clm_chunk_boundaries(path: &Path, threads: usize) -> Result<Vec<u64>> {
    let length = path.metadata()?.len();
    if length == 0 {
        return Ok(vec![0]);
    }
    let mut boundaries = vec![0];
    for index in 1..threads.max(1) {
        let target = length.saturating_mul(index as u64) / threads.max(1) as u64;
        let mut reader = BufReader::with_capacity(IO_BUFFER_SIZE, File::open(path)?);
        reader.seek(SeekFrom::Start(target))?;
        if target > 0 {
            let mut partial = String::new();
            reader.read_line(&mut partial)?;
        }
        let mut first_key = String::new();
        let mut line = String::new();
        loop {
            let position = reader.stream_position()?;
            line.clear();
            if reader.read_line(&mut line)? == 0 {
                break;
            }
            let key = clm_key(line.trim_end_matches(&['\r', '\n'][..]))?;
            if first_key.is_empty() {
                first_key.push_str(key);
            } else if first_key != key {
                boundaries.push(position);
                break;
            }
        }
    }
    boundaries.push(length);
    boundaries.sort_unstable();
    boundaries.dedup();
    Ok(boundaries)
}

fn process_clm_chunk(
    sorted_path: &Path,
    output_path: &Path,
    temporary_directory: &Path,
    start: u64,
    end: u64,
) -> Result<()> {
    let mut file = File::open(sorted_path)?;
    file.seek(SeekFrom::Start(start))?;
    let mut reader = BufReader::with_capacity(IO_BUFFER_SIZE, file.take(end - start));
    let mut writer = fast_writer(
        output_path
            .to_str()
            .context("temporary CLM output path is not valid UTF-8")?,
    )?;
    let mut spool = tempfile_in(temporary_directory)?;
    let mut line = String::new();
    let mut current_key = String::new();
    let mut distance_count = 0u64;
    while reader.read_line(&mut line)? != 0 {
        let record = line.trim_end_matches(&['\r', '\n'][..]);
        let mut fields = record.splitn(4, '\t');
        let key = fields.next().context("missing sorted CLM key")?;
        fields.next().context("missing sorted CLM sequence")?;
        let shift = fields
            .next()
            .context("missing sorted CLM shift")?
            .parse::<u128>()?;
        let distances = fields.next().context("missing sorted CLM distances")?;
        if !current_key.is_empty() && current_key != key {
            flush_clm_group(&mut spool, &mut writer, &current_key, distance_count)?;
            distance_count = 0;
        }
        if current_key.is_empty() || current_key != key {
            current_key.clear();
            current_key.push_str(key);
        }
        let mut adjusted = String::with_capacity(distances.len() + 32);
        for value in distances.split_whitespace() {
            let original = value
                .parse::<i128>()
                .with_context(|| format!("invalid CLM distance `{}`", value))?;
            let shifted = (original + shift as i128).max(2);
            if distance_count > 0 || !adjusted.is_empty() {
                adjusted.push(' ');
            }
            write!(adjusted, "{}", shifted)?;
            distance_count += 1;
        }
        spool.write_all(adjusted.as_bytes())?;
        line.clear();
    }
    if !current_key.is_empty() {
        flush_clm_group(&mut spool, &mut writer, &current_key, distance_count)?;
    }
    writer.flush()?;
    Ok(())
}

fn process_clm_chunks(
    sorted_path: &Path,
    output: &str,
    temporary_directory: &Path,
    threads: usize,
) -> Result<()> {
    let boundaries = clm_chunk_boundaries(sorted_path, threads)?;
    if boundaries.len() < 2 {
        let mut writer = fast_writer(output)?;
        writer.flush()?;
        return Ok(());
    }
    let compressed = Path::new(output)
        .extension()
        .and_then(|value| value.to_str())
        == Some("gz");
    let suffix = if compressed { ".clm.gz" } else { ".clm" };
    let shards = boundaries
        .windows(2)
        .map(|_| {
            Builder::new()
                .suffix(suffix)
                .tempfile_in(temporary_directory)
        })
        .collect::<io::Result<Vec<_>>>()?;

    std::thread::scope(|scope| -> Result<()> {
        let handles = boundaries
            .windows(2)
            .zip(shards.iter())
            .map(|(range, shard)| {
                let sorted_path = sorted_path.to_path_buf();
                let shard_path = shard.path().to_path_buf();
                let temporary_directory = temporary_directory.to_path_buf();
                let start = range[0];
                let end = range[1];
                scope.spawn(move || {
                    process_clm_chunk(&sorted_path, &shard_path, &temporary_directory, start, end)
                })
            })
            .collect::<Vec<_>>();
        for handle in handles {
            handle
                .join()
                .map_err(|_| anyhow::anyhow!("CLM block worker panicked"))??;
        }
        Ok(())
    })?;

    let mut writer = BufWriter::with_capacity(IO_BUFFER_SIZE, File::create(output)?);
    for shard in shards {
        let mut reader = BufReader::with_capacity(IO_BUFFER_SIZE, File::open(shard.path())?);
        io::copy(&mut reader, &mut writer)?;
    }
    writer.flush()?;
    Ok(())
}

#[allow(dead_code)]
fn parse_sort_buffer(value: &str) -> Option<u64> {
    let (digits, multiplier) = match value.as_bytes().last().copied() {
        Some(b'K') | Some(b'k') => (&value[..value.len() - 1], 1024u64),
        Some(b'M') | Some(b'm') => (&value[..value.len() - 1], 1024u64.pow(2)),
        Some(b'G') | Some(b'g') => (&value[..value.len() - 1], 1024u64.pow(3)),
        _ => (value, 1u64),
    };
    digits.parse::<u64>().ok()?.checked_mul(multiplier)
}

#[allow(dead_code)]
fn divided_sort_buffer(value: &str, divisor: usize) -> String {
    parse_sort_buffer(value)
        .map(|bytes| (bytes / divisor.max(1) as u64).max(1024 * 1024).to_string())
        .unwrap_or_else(|| value.to_string())
}

fn parse_clm_endpoint_token(token: &str) -> Result<(&str, char)> {
    if let Some(segment) = token.strip_suffix('+') {
        Ok((segment, '+'))
    } else if let Some(segment) = token.strip_suffix('-') {
        Ok((segment, '-'))
    } else {
        bail!("CLM endpoint `{token}` has no orientation")
    }
}

fn adjusted_clm_distances(distances: &[u64], shift: u64) -> Result<Cow<'_, [u64]>> {
    if shift == 0 && distances.iter().all(|distance| *distance >= 2) {
        return Ok(Cow::Borrowed(distances));
    }
    distances
        .iter()
        .map(|distance| {
            distance
                .checked_add(shift)
                .map(|value| value.max(2))
                .context("contracted CLM distance exceeds u64")
        })
        .collect::<Result<Vec<_>>>()
        .map(Cow::Owned)
}

fn stream_clm_records(
    input: &str,
    mut consume: impl FnMut(&str, char, &str, char, &[u64]) -> Result<()>,
) -> Result<()> {
    if is_clmb_file(input)? {
        let mut reader = ClmbReader::open(input)?;
        let contigs = reader.header.contigs.clone();
        while let Some(block) = reader.next_block()? {
            for record in block {
                let orientation1 = if record.orientation1() == 0 { '+' } else { '-' };
                let orientation2 = if record.orientation2() == 0 { '+' } else { '-' };
                consume(
                    &contigs[record.contig1() as usize],
                    orientation1,
                    &contigs[record.contig2() as usize],
                    orientation2,
                    &record.distances,
                )?;
            }
        }
        return Ok(());
    }

    let mut reader = common_reader(input);
    let mut line = String::new();
    let mut line_number = 0usize;
    while reader.read_line(&mut line)? != 0 {
        line_number += 1;
        let record = line.trim_end_matches(&['\r', '\n'][..]);
        if record.is_empty() || record.starts_with('#') {
            line.clear();
            continue;
        }
        let mut fields = record.splitn(3, '\t');
        let pair = fields.next().context("missing CLM contig pair")?;
        let declared_count = fields
            .next()
            .context("missing CLM count")?
            .parse::<usize>()
            .with_context(|| format!("invalid CLM count on line {line_number}"))?;
        let distance_field = fields.next().context("missing CLM distances")?;
        let mut tokens = pair.split_whitespace();
        let token1 = tokens.next().context("missing first CLM token")?;
        let token2 = tokens.next().context("missing second CLM token")?;
        if tokens.next().is_some() {
            bail!("too many CLM endpoints on line {line_number}");
        }
        let (segment1, orientation1) = parse_clm_endpoint_token(token1)?;
        let (segment2, orientation2) = parse_clm_endpoint_token(token2)?;
        let distances = distance_field
            .split_whitespace()
            .map(|value| {
                value.parse::<u64>().with_context(|| {
                    format!("invalid CLM distance `{value}` on line {line_number}")
                })
            })
            .collect::<Result<Vec<_>>>()?;
        if distances.len() != declared_count {
            bail!(
                "CLM count mismatch on line {line_number}: declared {declared_count}, observed {}",
                distances.len()
            );
        }
        consume(segment1, orientation1, segment2, orientation2, &distances)?;
        line.clear();
    }
    Ok(())
}

fn remap_clm_to_clmb(mapping: &MappingTable, input: &str, output: &str) -> Result<()> {
    let units = mapping.units();
    let unit_ids = units
        .iter()
        .enumerate()
        .map(|(id, unit)| Ok((unit.clone(), u32::try_from(id)?)))
        .collect::<Result<HashMap<_, _>>>()?;
    let mut writer = ClmbWriter::create(output, &units, CLMB_DEFAULT_BLOCK_SIZE, None, None)?;
    stream_clm_records(
        input,
        |segment1, orientation1, segment2, orientation2, distances| {
            let (Some(mapped1), Some(mapped2)) = (
                mapping.map_clm_parts(segment1, orientation1, true),
                mapping.map_clm_parts(segment2, orientation2, false),
            ) else {
                return Ok(());
            };
            if mapped1.0 == mapped2.0 {
                return Ok(());
            }
            let shift = mapped1
                .2
                .checked_add(mapped2.2)
                .context("contracted CLM shift exceeds u64")?;
            let adjusted = adjusted_clm_distances(distances, shift)?;
            let endpoint1 =
                encode_endpoint(unit_ids[mapped1.0], if mapped1.1 == '+' { 0 } else { 1 })?;
            let endpoint2 =
                encode_endpoint(unit_ids[mapped2.0], if mapped2.1 == '+' { 0 } else { 1 })?;
            writer.write_record(endpoint1, endpoint2, adjusted.as_ref())
        },
    )?;
    writer.finish()
}

#[derive(Clone, Copy)]
struct ClmbSegmentRemap {
    unit: u32,
    orientations: [u8; 2],
    left_offsets: [u64; 2],
    right_offsets: [u64; 2],
}

struct ClmbClusterRemapPlan {
    segments: Vec<Option<ClmbSegmentRemap>>,
    unit_group_masks: Vec<Vec<u64>>,
    units: Vec<String>,
    groups: Vec<String>,
}

impl ClmbClusterRemapPlan {
    fn new(mapping: &MappingTable, contigs: &[String], cluster_path: &str) -> Result<Self> {
        let units = mapping.units();
        let unit_ids = units
            .iter()
            .enumerate()
            .map(|(id, unit)| Ok((unit.clone(), u32::try_from(id)?)))
            .collect::<Result<HashMap<_, _>>>()?;
        let orientation_id = |orientation: char| -> Result<u8> {
            match orientation {
                '+' => Ok(0),
                '-' => Ok(1),
                _ => bail!("invalid mapped CLM orientation `{orientation}`"),
            }
        };
        let segments = contigs
            .iter()
            .map(|contig| {
                mapping
                    .segments
                    .get(contig)
                    .map(|item| {
                        Ok(ClmbSegmentRemap {
                            unit: unit_ids[&item.unit],
                            orientations: [
                                orientation_id(item.plus.orientation)?,
                                orientation_id(item.minus.orientation)?,
                            ],
                            left_offsets: [item.plus.left_offset, item.minus.left_offset],
                            right_offsets: [item.plus.right_offset, item.minus.right_offset],
                        })
                    })
                    .transpose()
            })
            .collect::<Result<Vec<_>>>()?;

        let mut groups = Vec::new();
        let mut group_units = Vec::new();
        let mut cluster_reader = common_reader(cluster_path);
        let mut line = String::new();
        while cluster_reader.read_line(&mut line)? != 0 {
            let mut fields = line.split_whitespace();
            if let Some(group) = fields.next() {
                fields.next();
                groups.push(group.to_string());
                group_units.push(
                    fields
                        .filter_map(|unit| unit_ids.get(unit).copied())
                        .collect::<Vec<_>>(),
                );
            }
            line.clear();
        }
        let mask_words = groups.len().div_ceil(64);
        let mut unit_group_masks = vec![vec![0u64; mask_words]; units.len()];
        for (group_id, group_members) in group_units.into_iter().enumerate() {
            for unit in group_members {
                unit_group_masks[unit as usize][group_id / 64] |= 1u64 << (group_id % 64);
            }
        }
        Ok(Self {
            segments,
            unit_group_masks,
            units,
            groups,
        })
    }

    fn remap_block(&self, records: Vec<ClmbRecord>) -> Result<Vec<(Vec<usize>, ClmbRecord)>> {
        let mut mapped_records = Vec::with_capacity(records.len());
        for mut record in records {
            let Some(mapping1) = self
                .segments
                .get(record.contig1() as usize)
                .copied()
                .flatten()
            else {
                continue;
            };
            let Some(mapping2) = self
                .segments
                .get(record.contig2() as usize)
                .copied()
                .flatten()
            else {
                continue;
            };
            if mapping1.unit == mapping2.unit {
                continue;
            }
            let mut shared_groups = Vec::new();
            for (word_index, (&left, &right)) in self.unit_group_masks[mapping1.unit as usize]
                .iter()
                .zip(&self.unit_group_masks[mapping2.unit as usize])
                .enumerate()
            {
                let mut shared = left & right;
                while shared != 0 {
                    let bit = shared.trailing_zeros() as usize;
                    shared_groups.push(word_index * 64 + bit);
                    shared &= shared - 1;
                }
            }
            if shared_groups.is_empty() {
                continue;
            }
            let orientation1 = record.orientation1() as usize;
            let orientation2 = record.orientation2() as usize;
            let shift = mapping1.left_offsets[orientation1]
                .checked_add(mapping2.right_offsets[orientation2])
                .context("contracted CLM shift exceeds u64")?;
            for distance in &mut record.distances {
                *distance = distance
                    .checked_add(shift)
                    .context("contracted CLM distance exceeds u64")?
                    .max(2);
            }
            record.endpoint1 = encode_endpoint(mapping1.unit, mapping1.orientations[orientation1])?;
            record.endpoint2 = encode_endpoint(mapping2.unit, mapping2.orientations[orientation2])?;
            mapped_records.push((shared_groups, record));
        }
        Ok(mapped_records)
    }
}

fn write_mapped_clmb_block(
    writers: &mut [ClmbWriter],
    records: Vec<(Vec<usize>, ClmbRecord)>,
) -> Result<()> {
    for (groups, record) in records {
        for group in groups {
            writers[group].write_record(record.endpoint1, record.endpoint2, &record.distances)?;
        }
    }
    Ok(())
}

fn remap_clmb_by_cluster_parallel(
    mapping: &MappingTable,
    cluster_path: &str,
    input: &str,
    output_directory: &str,
    threads: usize,
) -> Result<()> {
    let output_directory = PathBuf::from(output_directory);
    std::fs::create_dir_all(&output_directory)?;
    let reader = ClmbReader::open(input)?;
    let plan = Arc::new(ClmbClusterRemapPlan::new(
        mapping,
        &reader.header.contigs,
        cluster_path,
    )?);
    let mut writers = plan
        .groups
        .iter()
        .map(|group| {
            ClmbWriter::create_synchronous(
                output_directory.join(format!("{group}.clmb")),
                &plan.units,
                CLUSTER_CLMB_BLOCK_SIZE,
                None,
                None,
            )
        })
        .collect::<Result<Vec<_>>>()?;
    let worker_count = threads.max(1);
    let queue_capacity = worker_count.saturating_mul(2).max(2);
    let (job_sender, job_receiver) =
        crossbeam_channel::bounded::<(usize, EncodedClmbBlock)>(queue_capacity);
    let (result_sender, result_receiver) = crossbeam_channel::bounded::<
        Result<(usize, Vec<(Vec<usize>, ClmbRecord)>)>,
    >(queue_capacity);

    std::thread::scope(|scope| -> Result<()> {
        let producer_results = result_sender.clone();
        let producer = scope.spawn(move || {
            let mut reader = reader;
            let mut block_id = 0usize;
            loop {
                match reader.next_encoded_block() {
                    Ok(Some(block)) => {
                        if job_sender.send((block_id, block)).is_err() {
                            break;
                        }
                        block_id += 1;
                    }
                    Ok(None) => break,
                    Err(error) => {
                        let _ = producer_results.send(Err(error));
                        break;
                    }
                }
            }
        });

        let mut workers = Vec::with_capacity(worker_count);
        for _ in 0..worker_count {
            let jobs = job_receiver.clone();
            let results = result_sender.clone();
            let plan = Arc::clone(&plan);
            workers.push(scope.spawn(move || {
                for (block_id, block) in jobs {
                    let result = block
                        .decode(plan.segments.len())
                        .with_context(|| format!("failed to decode CLMB block in `{input}`"))
                        .and_then(|records| plan.remap_block(records))
                        .map(|records| (block_id, records));
                    if results.send(result).is_err() {
                        break;
                    }
                }
            }));
        }
        drop(job_receiver);
        drop(result_sender);

        let mut pending = BTreeMap::new();
        let mut next_block = 0usize;
        let mut first_error = None;
        for result in result_receiver {
            match result {
                Ok((block_id, records)) if first_error.is_none() => {
                    pending.insert(block_id, records);
                    while let Some(records) = pending.remove(&next_block) {
                        if let Err(error) = write_mapped_clmb_block(&mut writers, records) {
                            first_error = Some(error);
                            pending.clear();
                            break;
                        }
                        next_block += 1;
                    }
                }
                Ok(_) => {}
                Err(error) if first_error.is_none() => {
                    first_error = Some(error);
                    pending.clear();
                }
                Err(_) => {}
            }
        }
        producer
            .join()
            .map_err(|_| anyhow::anyhow!("CLMB block producer panicked"))?;
        for worker in workers {
            worker
                .join()
                .map_err(|_| anyhow::anyhow!("CLMB remap worker panicked"))?;
        }
        if let Some(error) = first_error {
            return Err(error);
        }
        Ok(())
    })?;

    for writer in writers {
        writer.finish()?;
    }
    Ok(())
}

fn remap_text_clm_by_cluster_to_clmb(
    mapping: &MappingTable,
    cluster_path: &str,
    input: &str,
    output_directory: &str,
) -> Result<()> {
    let output_directory = PathBuf::from(output_directory);
    std::fs::create_dir_all(&output_directory)?;
    let units = mapping.units();
    let unit_ids = units
        .iter()
        .enumerate()
        .map(|(id, unit)| Ok((unit.clone(), u32::try_from(id)?)))
        .collect::<Result<HashMap<_, _>>>()?;

    let mut groups = Vec::new();
    let mut unit_groups: HashMap<String, Vec<usize>> = HashMap::new();
    let mut cluster_reader = common_reader(cluster_path);
    let mut line = String::new();
    while cluster_reader.read_line(&mut line)? != 0 {
        let mut fields = line.split_whitespace();
        if let Some(group) = fields.next() {
            fields.next();
            let group_index = groups.len();
            groups.push(group.to_string());
            for unit in fields {
                let memberships = unit_groups.entry(unit.to_string()).or_default();
                if memberships.last() != Some(&group_index) {
                    memberships.push(group_index);
                }
            }
        }
        line.clear();
    }
    let mut writers = groups
        .iter()
        .map(|group| {
            ClmbWriter::create_synchronous(
                output_directory.join(format!("{group}.clmb")),
                &units,
                CLUSTER_CLMB_BLOCK_SIZE,
                None,
                None,
            )
        })
        .collect::<Result<Vec<_>>>()?;

    stream_clm_records(
        input,
        |segment1, orientation1, segment2, orientation2, distances| {
            let (Some(mapped1), Some(mapped2)) = (
                mapping.map_clm_parts(segment1, orientation1, true),
                mapping.map_clm_parts(segment2, orientation2, false),
            ) else {
                return Ok(());
            };
            if mapped1.0 == mapped2.0 {
                return Ok(());
            }
            let (Some(groups1), Some(groups2)) =
                (unit_groups.get(mapped1.0), unit_groups.get(mapped2.0))
            else {
                return Ok(());
            };
            let shift = mapped1
                .2
                .checked_add(mapped2.2)
                .context("contracted CLM shift exceeds u64")?;
            let adjusted = adjusted_clm_distances(distances, shift)?;
            let endpoint1 =
                encode_endpoint(unit_ids[mapped1.0], if mapped1.1 == '+' { 0 } else { 1 })?;
            let endpoint2 =
                encode_endpoint(unit_ids[mapped2.0], if mapped2.1 == '+' { 0 } else { 1 })?;
            for group in groups1 {
                if groups2.binary_search(group).is_ok() {
                    writers[*group].write_record(endpoint1, endpoint2, adjusted.as_ref())?;
                }
            }
            Ok(())
        },
    )?;
    for writer in writers {
        writer.finish()?;
    }
    Ok(())
}

fn remap_clm_by_cluster_to_clmb(
    mapping: &MappingTable,
    cluster_path: &str,
    input: &str,
    output_directory: &str,
    threads: usize,
) -> Result<()> {
    if is_clmb_file(input)? {
        remap_clmb_by_cluster_parallel(mapping, cluster_path, input, output_directory, threads)
    } else {
        remap_text_clm_by_cluster_to_clmb(mapping, cluster_path, input, output_directory)
    }
}

#[allow(dead_code)]
fn remap_clm_by_cluster(
    mapping: &MappingTable,
    cluster_path: &str,
    input: &str,
    output_directory: &str,
    temporary_directory: &Path,
    sort_buffer: &str,
    threads: usize,
) -> Result<()> {
    let workspace = tempdir_in(temporary_directory)
        .context("cannot create temporary directory for clustered remapped CLM")?;
    let output_directory = PathBuf::from(output_directory);
    std::fs::create_dir_all(&output_directory)?;

    let mut groups = Vec::new();
    let mut unit_groups: HashMap<String, Vec<usize>> = HashMap::new();
    let mut cluster_reader = common_reader(cluster_path);
    let mut line = String::new();
    while cluster_reader.read_line(&mut line)? != 0 {
        let mut fields = line.split_whitespace();
        if let Some(group) = fields.next() {
            fields.next();
            let group_index = groups.len();
            groups.push(group.to_string());
            for unit in fields {
                let memberships = unit_groups.entry(unit.to_string()).or_default();
                if memberships.last() != Some(&group_index) {
                    memberships.push(group_index);
                }
            }
        }
        line.clear();
    }

    let mapped_paths = (0..groups.len())
        .map(|index| workspace.path().join(format!("group-{}.mapped.tsv", index)))
        .collect::<Vec<_>>();
    let sorted_paths = (0..groups.len())
        .map(|index| workspace.path().join(format!("group-{}.sorted.tsv", index)))
        .collect::<Vec<_>>();
    let mut writers = mapped_paths
        .iter()
        .map(|path| File::create(path).map(|file| BufWriter::with_capacity(IO_BUFFER_SIZE, file)))
        .collect::<io::Result<Vec<_>>>()?;

    let mut reader = common_reader(input);
    let mut sequence = 0u64;
    while reader.read_line(&mut line)? != 0 {
        let record = line.trim_end_matches(&['\r', '\n'][..]);
        if record.is_empty() || record.starts_with('#') {
            line.clear();
            continue;
        }
        let mut fields = record.splitn(3, '\t');
        let pair = fields.next().context("missing CLM contig pair")?;
        fields.next().context("missing CLM count")?;
        let distances = fields.next().context("missing CLM distances")?;
        let mut tokens = pair.split_whitespace();
        let token1 = tokens.next().context("missing first CLM token")?;
        let token2 = tokens.next().context("missing second CLM token")?;
        if let (Some(mapped1), Some(mapped2)) = (
            mapping.map_clm_token(token1, true),
            mapping.map_clm_token(token2, false),
        ) {
            if mapped1.0 != mapped2.0 {
                let groups1 = unit_groups.get(mapped1.0);
                let groups2 = unit_groups.get(mapped2.0);
                if let (Some(groups1), Some(groups2)) = (groups1, groups2) {
                    let shift = mapped1.2 as u128 + mapped2.2 as u128;
                    for group in groups1 {
                        if groups2.binary_search(group).is_ok() {
                            writeln!(
                                writers[*group],
                                "{}{} {}{}\t{}\t{}\t{}",
                                mapped1.0,
                                mapped1.1,
                                mapped2.0,
                                mapped2.1,
                                sequence,
                                shift,
                                distances
                            )?;
                            sequence += 1;
                        }
                    }
                }
            }
        }
        line.clear();
    }
    for writer in &mut writers {
        writer.flush()?;
    }
    drop(writers);

    let nonempty = mapped_paths
        .iter()
        .enumerate()
        .filter_map(|(index, path)| {
            path.metadata()
                .ok()
                .filter(|metadata| metadata.len() > 0)
                .map(|_| index)
        })
        .collect::<Vec<_>>();
    let worker_count = threads.max(1).min(nonempty.len().max(1));
    let threads_per_group = (threads.max(1) / worker_count).max(1);
    let group_sort_buffer = divided_sort_buffer(sort_buffer, worker_count);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(worker_count)
        .build()?;
    pool.install(|| {
        nonempty.par_iter().try_for_each(|index| -> Result<()> {
            run_sort(
                &mapped_paths[*index],
                &sorted_paths[*index],
                workspace.path(),
                &["1,1", "2,2n"],
                &group_sort_buffer,
                threads_per_group,
            )?;
            let output = output_directory.join(format!("{}.clm", groups[*index]));
            process_clm_chunks(
                &sorted_paths[*index],
                output
                    .to_str()
                    .context("clustered CLM output path is not valid UTF-8")?,
                workspace.path(),
                threads_per_group,
            )
        })
    })?;

    for (index, group) in groups.iter().enumerate() {
        let output = output_directory.join(format!("{}.clm", group));
        if !output.exists() || mapped_paths[index].metadata()?.len() == 0 {
            File::create(output)?;
        }
    }
    Ok(())
}

fn remap_clm(
    mapping: &MappingTable,
    input: &str,
    output: &str,
    temporary_directory: &Path,
    sort_buffer: &str,
    threads: usize,
) -> Result<()> {
    let workspace = tempdir_in(temporary_directory)
        .context("cannot create temporary directory for remapped CLM")?;
    let mut mapped = NamedTempFile::new_in(workspace.path())?;
    let sorted = NamedTempFile::new_in(workspace.path())?;
    {
        let mut writer = BufWriter::with_capacity(IO_BUFFER_SIZE, mapped.as_file_mut());
        let mut reader = common_reader(input);
        let mut line = String::new();
        let mut sequence = 0u64;
        while reader.read_line(&mut line)? != 0 {
            let record = line.trim_end_matches(&['\r', '\n'][..]);
            if record.is_empty() || record.starts_with('#') {
                line.clear();
                continue;
            }
            let mut fields = record.splitn(3, '\t');
            let pair = fields.next().context("missing CLM contig pair")?;
            fields.next().context("missing CLM count")?;
            let distances = fields.next().context("missing CLM distances")?;
            let mut tokens = pair.split_whitespace();
            let token1 = tokens.next().context("missing first CLM token")?;
            let token2 = tokens.next().context("missing second CLM token")?;
            let mapped1 = mapping.map_clm_token(token1, true);
            let mapped2 = mapping.map_clm_token(token2, false);
            if let (Some(mapped1), Some(mapped2)) = (mapped1, mapped2) {
                if mapped1.0 != mapped2.0 {
                    let shift = mapped1.2 as u128 + mapped2.2 as u128;
                    writeln!(
                        writer,
                        "{}{} {}{}\t{}\t{}\t{}",
                        mapped1.0, mapped1.1, mapped2.0, mapped2.1, sequence, shift, distances
                    )?;
                    sequence += 1;
                }
            }
            line.clear();
        }
        writer.flush()?;
    }
    run_sort(
        mapped.path(),
        sorted.path(),
        workspace.path(),
        &["1,1", "2,2n"],
        sort_buffer,
        threads,
    )?;

    process_clm_chunks(sorted.path(), output, workspace.path(), threads)
}

pub fn contract_gfa_scaffolding_inputs(
    mapping_path: &str,
    contacts_input: &str,
    contacts_output: &str,
    clm_input: Option<&str>,
    clm_output: Option<&str>,
    cluster_path: Option<&str>,
    clm_output_directory: Option<&str>,
    temporary_directory: Option<&str>,
    sort_buffer: &str,
    threads: usize,
) -> Result<()> {
    contract_gfa_inputs(
        mapping_path, contacts_input, ContractedContactsOutput::File(contacts_output), clm_input,
        clm_output, cluster_path, clm_output_directory, temporary_directory, sort_buffer, threads,
    )
}

pub fn contract_gfa_inputs(
    mapping_path: &str,
    contacts_input: &str,
    contacts_output: ContractedContactsOutput,
    clm_input: Option<&str>,
    clm_output: Option<&str>,
    cluster_path: Option<&str>,
    clm_output_directory: Option<&str>,
    temporary_directory: Option<&str>,
    sort_buffer: &str,
    threads: usize,
) -> Result<()> {
    let full_clm_mode = clm_input.is_some() && clm_output.is_some();
    let split_clm_mode =
        clm_input.is_some() && cluster_path.is_some() && clm_output_directory.is_some();
    if clm_input.is_some() && full_clm_mode == split_clm_mode {
        bail!("supply either --clm-output or both --clusters and --clm-output-dir");
    }
    let mapping = MappingTable::from_path(mapping_path)?;
    let temporary_root = temporary_root(temporary_directory)?;
    let threads = threads.max(1);
    let concurrent_contact_threads = (threads / 2).max(1);
    let concurrent_clm_threads = threads.saturating_sub(concurrent_contact_threads).max(1);
    if split_clm_mode {
        let input = clm_input.unwrap();
        let cluster_path = cluster_path.unwrap();
        let output_directory = clm_output_directory.unwrap();
        std::thread::scope(|scope| -> Result<()> {
            let contacts = scope.spawn(|| {
                let started = Instant::now();
                let result = remap_contacts(
                    &mapping,
                    contacts_input,
                    contacts_output,
                    concurrent_contact_threads,
                    threads,
                );
                log::info!(
                    "GFA preprocessing timing: contract contacts: {:.3} s",
                    started.elapsed().as_secs_f64()
                );
                result
            });
            let clm = scope.spawn(|| {
                let started = Instant::now();
                let result = remap_clm_by_cluster_to_clmb(
                    &mapping,
                    cluster_path,
                    input,
                    output_directory,
                    concurrent_clm_threads,
                );
                log::info!(
                    "GFA preprocessing timing: contract CLM: {:.3} s",
                    started.elapsed().as_secs_f64()
                );
                result
            });
            contacts
                .join()
                .map_err(|_| anyhow::anyhow!("contacts remapping thread panicked"))??;
            clm.join()
                .map_err(|_| anyhow::anyhow!("clustered CLM remapping thread panicked"))??;
            Ok(())
        })?;
    } else if let (Some(input), Some(output)) = (clm_input, clm_output) {
        std::thread::scope(|scope| -> Result<()> {
            let contacts = scope.spawn(|| {
                let started = Instant::now();
                let result = remap_contacts(
                    &mapping,
                    contacts_input,
                    contacts_output,
                    concurrent_contact_threads,
                    threads,
                );
                log::info!(
                    "GFA preprocessing timing: contract contacts: {:.3} s",
                    started.elapsed().as_secs_f64()
                );
                result
            });
            let clm = scope.spawn(|| {
                let started = Instant::now();
                let result = if output.ends_with(".clmb") {
                    remap_clm_to_clmb(&mapping, input, output)
                } else {
                    remap_clm(
                        &mapping,
                        input,
                        output,
                        &temporary_root,
                        sort_buffer,
                        concurrent_clm_threads,
                    )
                };
                log::info!(
                    "GFA preprocessing timing: contract CLM: {:.3} s",
                    started.elapsed().as_secs_f64()
                );
                result
            });
            contacts
                .join()
                .map_err(|_| anyhow::anyhow!("contacts remapping thread panicked"))??;
            clm.join()
                .map_err(|_| anyhow::anyhow!("CLM remapping thread panicked"))??;
            Ok(())
        })?;
    } else {
        remap_contacts(&mapping, contacts_input, contacts_output, threads, threads)?;
    }
    Ok(())
}

fn write_stripped_s_line<W: Write>(
    writer: &mut W,
    name: &[u8],
    seq_len: u64,
    is_star: bool,
    tags: &[u8],
) -> io::Result<()> {
    writer.write_all(b"S\t")?;
    writer.write_all(name)?;
    writer.write_all(b"\t*")?;
    let has_ln = !tags.is_empty()
        && tags
            .split(|&b| b == b'\t')
            .any(|tag| tag.starts_with(b"LN:i:"));
    if !has_ln && !is_star {
        let mut len_buf = itoa::Buffer::new();
        writer.write_all(b"\tLN:i:")?;
        writer.write_all(len_buf.format(seq_len).as_bytes())?;
    }
    if !tags.is_empty() {
        writer.write_all(b"\t")?;
        writer.write_all(tags)?;
    }
    writer.write_all(b"\n")
}

fn strip_gfa_sequences_stream<R: BufRead, W: Write>(
    reader: &mut R,
    writer: &mut W,
    topology_only: bool,
) -> Result<()> {
    enum State {
        LineStart,
        ConsumeOptionalLf,
        AfterTag(u8),
        CopyUntilNewline,
        SkipUntilNewline,
        SName,
        SSeq {
            seq_len: u64,
            first_byte: Option<u8>,
        },
        STags {
            seq_len: u64,
            is_star: bool,
        },
    }

    let mut state = State::LineStart;
    let mut s_name: Vec<u8> = Vec::with_capacity(64);
    let mut s_tags: Vec<u8> = Vec::with_capacity(128);

    loop {
        let buf = match reader.fill_buf() {
            Ok(b) => b,
            Err(err) if err.kind() == io::ErrorKind::Interrupted => continue,
            Err(err) => return Err(err.into()),
        };
        if buf.is_empty() {
            break;
        }

        match state {
            State::ConsumeOptionalLf => {
                let consume = usize::from(buf[0] == b'\n');
                if consume > 0 {
                    reader.consume(consume);
                }
                state = State::LineStart;
            }
            State::LineStart => {
                let b = buf[0];
                if !topology_only {
                    if b == b'S' {
                        reader.consume(1);
                        state = State::AfterTag(b'S');
                    } else {
                        state = State::CopyUntilNewline;
                    }
                } else if b == b'S' || b == b'L' || b == b'H' {
                    reader.consume(1);
                    state = State::AfterTag(b);
                } else if b == b'\n' {
                    reader.consume(1);
                } else {
                    state = State::SkipUntilNewline;
                }
            }
            State::AfterTag(tag) => {
                let b = buf[0];
                if tag == b'S' {
                    if b == b'\t' {
                        reader.consume(1);
                        s_name.clear();
                        state = State::SName;
                    } else if !topology_only {
                        writer.write_all(&[b'S'])?;
                        state = State::CopyUntilNewline;
                    } else if b == b'\n' {
                        reader.consume(1);
                        state = State::LineStart;
                    } else {
                        state = State::SkipUntilNewline;
                    }
                } else if tag == b'L' {
                    if b == b'\t' {
                        reader.consume(1);
                        writer.write_all(b"L\t")?;
                        state = State::CopyUntilNewline;
                    } else if b == b'\n' {
                        reader.consume(1);
                        state = State::LineStart;
                    } else {
                        state = State::SkipUntilNewline;
                    }
                } else {
                    // tag == b'H' (topology_only == true)
                    if b == b'\t' {
                        reader.consume(1);
                        writer.write_all(b"H\t")?;
                        state = State::CopyUntilNewline;
                    } else if b == b'\n' {
                        reader.consume(1);
                        writer.write_all(b"H\n")?;
                        state = State::LineStart;
                    } else if b == b'\r' {
                        reader.consume(1);
                        writer.write_all(b"H\n")?;
                        state = State::ConsumeOptionalLf;
                    } else {
                        state = State::SkipUntilNewline;
                    }
                }
            }
            State::CopyUntilNewline => {
                if let Some(idx) = memchr::memchr(b'\n', buf) {
                    writer.write_all(&buf[..=idx])?;
                    reader.consume(idx + 1);
                    state = State::LineStart;
                } else {
                    writer.write_all(buf)?;
                    let n = buf.len();
                    reader.consume(n);
                }
            }
            State::SkipUntilNewline => {
                if let Some(idx) = memchr::memchr(b'\n', buf) {
                    reader.consume(idx + 1);
                    state = State::LineStart;
                } else {
                    let n = buf.len();
                    reader.consume(n);
                }
            }
            State::SName => {
                if let Some(idx) = memchr::memchr3(b'\t', b'\r', b'\n', buf) {
                    s_name.extend_from_slice(&buf[..idx]);
                    let delim = buf[idx];
                    if delim == b'\t' {
                        reader.consume(idx + 1);
                        state = State::SSeq {
                            seq_len: 0,
                            first_byte: None,
                        };
                    } else if !topology_only {
                        writer.write_all(b"S\t")?;
                        writer.write_all(&s_name)?;
                        reader.consume(idx);
                        state = State::CopyUntilNewline;
                    } else {
                        reader.consume(idx + 1);
                        state = if delim == b'\r' {
                            State::ConsumeOptionalLf
                        } else {
                            State::LineStart
                        };
                    }
                } else {
                    s_name.extend_from_slice(buf);
                    let n = buf.len();
                    reader.consume(n);
                }
            }
            State::SSeq {
                mut seq_len,
                mut first_byte,
            } => {
                if let Some(idx) = memchr::memchr3(b'\t', b'\r', b'\n', buf) {
                    if idx > 0 && first_byte.is_none() {
                        first_byte = Some(buf[0]);
                    }
                    seq_len += idx as u64;
                    let is_star = seq_len == 1 && first_byte == Some(b'*');
                    let delim = buf[idx];
                    reader.consume(idx + 1);
                    if delim == b'\t' {
                        s_tags.clear();
                        state = State::STags { seq_len, is_star };
                    } else {
                        write_stripped_s_line(writer, &s_name, seq_len, is_star, &[])?;
                        state = if delim == b'\r' {
                            State::ConsumeOptionalLf
                        } else {
                            State::LineStart
                        };
                    }
                } else {
                    if first_byte.is_none() {
                        first_byte = Some(buf[0]);
                    }
                    seq_len += buf.len() as u64;
                    let n = buf.len();
                    reader.consume(n);
                    state = State::SSeq {
                        seq_len,
                        first_byte,
                    };
                }
            }
            State::STags { seq_len, is_star } => {
                if let Some(idx) = memchr::memchr(b'\n', buf) {
                    s_tags.extend_from_slice(&buf[..idx]);
                    reader.consume(idx + 1);
                    let tags = s_tags.strip_suffix(b"\r").unwrap_or(&s_tags);
                    write_stripped_s_line(writer, &s_name, seq_len, is_star, tags)?;
                    state = State::LineStart;
                } else {
                    s_tags.extend_from_slice(buf);
                    let n = buf.len();
                    reader.consume(n);
                }
            }
        }
    }

    match state {
        State::LineStart | State::ConsumeOptionalLf | State::SkipUntilNewline => {}
        State::AfterTag(tag) => {
            if !topology_only {
                writer.write_all(&[tag])?;
            } else if tag == b'H' {
                writer.write_all(b"H\n")?;
            }
        }
        State::CopyUntilNewline => {
            if topology_only {
                writer.write_all(b"\n")?;
            }
        }
        State::SName => {
            if !topology_only {
                writer.write_all(b"S\t")?;
                writer.write_all(&s_name)?;
            }
        }
        State::SSeq {
            seq_len,
            first_byte,
        } => {
            let is_star = seq_len == 1 && first_byte == Some(b'*');
            write_stripped_s_line(writer, &s_name, seq_len, is_star, &[])?;
        }
        State::STags { seq_len, is_star } => {
            let tags = s_tags.strip_suffix(b"\r").unwrap_or(&s_tags);
            write_stripped_s_line(writer, &s_name, seq_len, is_star, tags)?;
        }
    }

    writer.flush()?;
    Ok(())
}

pub fn strip_gfa_sequences(
    input: &str,
    output: &str,
    topology_only: bool,
    threads: usize,
) -> Result<()> {
    if input != "-" && output != "-" {
        if let (Ok(in_canon), Ok(out_canon)) = (
            std::fs::canonicalize(input),
            std::fs::canonicalize(output),
        ) {
            if in_canon == out_canon {
                bail!("input and output GFA paths refer to the same file: {output}");
            }
        }
    }

    let mut reader = open_buf_reader(input, threads)?;

    if output == "-" {
        let stdout = io::stdout();
        let mut writer = BufWriter::with_capacity(1024 * 1024, stdout.lock());
        match strip_gfa_sequences_stream(&mut reader, &mut writer, topology_only) {
            Ok(()) => {}
            Err(err)
                if err
                    .downcast_ref::<io::Error>()
                    .is_some_and(|e| e.kind() == io::ErrorKind::BrokenPipe) => {}
            Err(err) => return Err(err),
        }
    } else {
        let out_file = File::create(output)
            .with_context(|| format!("failed to create output GFA `{output}`"))?;
        let mut writer = BufWriter::with_capacity(1024 * 1024, out_file);
        strip_gfa_sequences_stream(&mut reader, &mut writer, topology_only)?;
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn borrows_unchanged_clm_distances() {
        let unchanged = [2, 10, 100];
        assert!(matches!(
            adjusted_clm_distances(&unchanged, 0).unwrap(),
            Cow::Borrowed(_)
        ));
        assert_eq!(adjusted_clm_distances(&[1, 2], 0).unwrap().as_ref(), [2, 2]);
        assert_eq!(
            adjusted_clm_distances(&[2, 10], 5).unwrap().as_ref(),
            [7, 15]
        );
    }

    #[test]
    fn aggregate_contact_chunk_filters_by_end_after_count_validation() {
        let segments = SegmentTable {
            ids: HashMap::from([("A".into(), 0), ("B".into(), 1)]),
            names: vec!["A".into(), "B".into()],
            lengths: vec![100, 100],
        };
        let queried = [[false, true], [false, false]];
        let contacts = b"A_1\tB_0\t2\nA_0\tB_0\t50\nB_0\tA_1\t3\n";
        let counts = aggregate_contact_chunk(&segments, &queried, 1, contacts.to_vec()).unwrap();
        assert_eq!(counts, HashMap::from([((0, 1, 1, 0), 5.0)]));

        let invalid = b"B_1\tA_0\t-2\n";
        let error = aggregate_contact_chunk(&segments, &queried, 7, invalid.to_vec()).unwrap_err();
        assert_eq!(
            error.to_string(),
            "contact count on line 7 must be finite and non-negative"
        );
    }

    #[test]
    fn aggregates_normalized_gfa_end_contacts() {
        let directory = tempfile::tempdir().unwrap();
        let segments = directory.path().join("segments.tsv");
        let contacts = directory.path().join("contacts.tsv");
        let links = directory.path().join("links.tsv");
        let output = directory.path().join("output.tsv");
        fs::write(&segments, "#Segment\tLength\nA\t100\nB\t200\n").unwrap();
        fs::write(
            &contacts,
            "A_1\tB_0\t2.5\nB_0\tA_1\t3.5\nA_0\tA_1\t10\nA_1\tmissing_0\t20\n",
        )
        .unwrap();
        fs::write(&links, "A\tR\tB\tL\n").unwrap();

        aggregate_gfa_end_contacts(
            segments.to_str().unwrap(),
            contacts.to_str().unwrap(),
            links.to_str().unwrap(),
            output.to_str().unwrap(),
            4,
        )
        .unwrap();

        assert_eq!(
            fs::read_to_string(output).unwrap(),
            "#Segment1\tEnd1\tSegment2\tEnd2\tCount\tScore\tCompetitor1\tCompetitor2\nA\tR\tB\tL\t6\t0.0012\t0\t0\n"
        );
    }

    #[test]
    fn remaps_contacts_and_updates_all_clm_distances() {
        let directory = tempfile::tempdir().unwrap();
        let mapping = directory.path().join("mapping.tsv");
        let contacts = directory.path().join("input.contacts");
        let clm = directory.path().join("input.clm");
        let output_contacts = directory.path().join("output.contacts");
        let output_clm = directory.path().join("output.clm");
        fs::write(
            &mapping,
            "#Segment\tUnit\tHalf0\tHalf1\tPlusOrientation\tPlusLeftOffset\tPlusRightOffset\tMinusOrientation\tMinusLeftOffset\tMinusRightOffset\n\
A\tblock\tblock_0\tblock_0\t+\t135\t100\t-\t100\t135\n\
B\tblock\tblock_1\tblock_1\t+\t0\t95\t-\t95\t0\n\
C\tC\tC_0\tC_1\t+\t0\t7\t-\t0\t11\n",
        )
        .unwrap();
        fs::write(&contacts, "A_0\tC_1\t2.5\nA_0\tC_1\t3.5\nA_1\tB_0\t20\n").unwrap();
        fs::write(
            &clm,
            "A+ C+\t2\t10 20\nA+ C-\t1\t10\nB- C+\t1\t30\nB- C-\t1\t30\nA+ B+\t1\t5\n",
        )
        .unwrap();

        contract_gfa_scaffolding_inputs(
            mapping.to_str().unwrap(),
            contacts.to_str().unwrap(),
            output_contacts.to_str().unwrap(),
            Some(clm.to_str().unwrap()),
            Some(output_clm.to_str().unwrap()),
            None,
            None,
            Some(directory.path().to_str().unwrap()),
            "1M",
            4,
        )
        .unwrap();

        assert_eq!(
            fs::read_to_string(output_contacts).unwrap(),
            "C_1\tblock_0\t6\n"
        );
        assert_eq!(
            fs::read_to_string(output_clm).unwrap(),
            "block+ C+\t2\t152 162\nblock+ C-\t1\t156\nblock- C+\t1\t132\nblock- C-\t1\t136\n"
        );
    }
}

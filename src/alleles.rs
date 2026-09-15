#![allow(unused)]
#![allow(dead_code)]
#![allow(non_snake_case)]
#![allow(unused_variables, unused_assignments)]
use anyhow::{Context, Result as anyResult};
// use rdst::RadixSort;
use noodles::fasta;
use serde::{Deserialize, Serialize};
use std::borrow::Cow;
use std::cmp::Ordering;
use std::collections::{HashMap, HashSet, VecDeque};
use std::error::Error;
use std::io::{BufRead, BufReader, Write};
use std::ops::Range;
use std::path::Path;
use std::process::exit;
use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};
use std::time::{Duration, Instant};
// use petgraph::prelude::*;
// use petgraph::visit::NodeIndexable;
use rayon::ThreadPoolBuilder;
use rayon::prelude::*;

use crate::core::{BaseTable, ContigPair, ContigPair2};
use crate::core::{common_reader, common_writer};
use crate::sketch::{MinimizerData, MinimizerData32, MinimizerRecord, sketch, sketch32};

// // maximal cliques
// pub fn bron_kerbosch(
//     graph: &Graph<(), u64, Undirected>,
//     mut r: HashSet<NodeIndex>,
//     mut p: HashSet<NodeIndex>,
//     mut x: HashSet<NodeIndex>,
//     cliques: &mut Vec<HashSet<NodeIndex>>,
// ) {
//     if p.is_empty() && x.is_empty() {
//         cliques.push(r.clone());
//         return;
//     }

//     let mut p_candidates = p.clone();
//     p_candidates.retain(|&v| {
//         let mut neighbors = graph.neighbors(v);
//         neighbors.all(|n| p.contains(&n))
//     });

//     let p_cloned = p.clone();
//     for v in p_cloned {
//         let mut neighbors = graph.neighbors(v);
//         let mut r_new = r.clone();
//         r_new.insert(v);

//         let p_new = p.intersection(&neighbors.clone().collect::<HashSet<_>>()).cloned().collect();
//         let x_new = x.intersection(&neighbors.collect::<HashSet<_>>()).cloned().collect();

//         bron_kerbosch(graph, r_new, p_new, x_new, cliques);

//         p.remove(&v);
//         x.insert(v);
//     }
// }

// pub fn find_cliques(graph: &Graph<(), u64, Undirected>) -> Vec<HashSet<NodeIndex>> {
//     let mut cliques = Vec::new();
//     let n = graph.node_count();
//     let mut all_nodes = (0..n).map(NodeIndex::new).collect::<HashSet<NodeIndex>>();
//     let r = HashSet::new();

//     let x = HashSet::new();

//     bron_kerbosch(graph, r, all_nodes, x, &mut cliques);
//     cliques
// }

#[derive(Debug, Clone)]
pub struct AlleleHeader {
    pub header: Vec<String>,
    pub contigsizes: HashMap<String, u64>,
    pub contigs: HashSet<String>,
    pub minimizer: HashMap<String, u64>,
    pub unique_minimizer: HashMap<String, u64>,
}

impl AlleleHeader {
    pub fn new() -> Self {
        Self {
            header: Vec::new(),
            contigsizes: HashMap::new(),
            contigs: HashSet::new(),
            minimizer: HashMap::new(),
            unique_minimizer: HashMap::new(),
        }
    }

    pub fn from_file(&mut self, file: &str) -> anyResult<()> {
        let input = common_reader(file);
        let reader = BufReader::new(input);
        let mut header: Vec<String> = Vec::new();
        let mut contigsizes: HashMap<String, u64> = HashMap::new();
        let mut contigs: HashSet<String> = HashSet::new();
        let mut minimizer: HashMap<String, u64> = HashMap::new();
        let mut unique_minimizer: HashMap<String, u64> = HashMap::new();

        for result in reader.lines() {
            let line = result?;
            if !line.starts_with("#") {
                break;
            }
            let line_vec = line
                .strip_prefix("#")
                .unwrap()
                .split(" ")
                .collect::<Vec<&str>>();
            let contig = line_vec[0].to_string();
            let size = line_vec[1].parse::<u64>().unwrap();
            let min = line_vec[2].parse::<u64>().unwrap();
            let unique_min = line_vec[3].parse::<u64>().unwrap();
            header.push(contig.clone());
            contigsizes.insert(contig.clone(), size);
            contigs.insert(contig.clone());
            minimizer.insert(contig.clone(), min);
            unique_minimizer.insert(contig.clone(), unique_min);
        }

        self.header = header;
        self.contigsizes = contigsizes;
        self.contigs = contigs;
        self.minimizer = minimizer;
        self.unique_minimizer = unique_minimizer;

        Ok(())
    }

    pub fn to_unique_minimizer_density(&mut self) -> HashMap<String, f64> {
        let mut density_hash: HashMap<String, f64> = HashMap::new();
        for (contig, min) in self.unique_minimizer.iter() {
            let minimizer = self.minimizer.get(contig).unwrap();
            let density = *min as f64 / *minimizer as f64;
            density_hash.insert(contig.clone(), density);
        }

        density_hash
    }
}

#[derive(Debug, Deserialize, Serialize)]
pub struct AlleleRecord2 {
    pub idx1: u32,
    pub idx2: u32,
    pub contig1: String,
    pub contig2: String,
    pub mz1: u32,
    pub mz2: u32,
    pub mz_shared: u32,
    pub similarity: f64,
    pub strand: i8,
}

#[derive(Debug)]
pub struct AlleleTable2 {
    pub file: String,
    pub header: AlleleHeader,
    pub allele_records: Vec<AlleleRecord2>,
}

impl BaseTable for AlleleTable2 {
    fn new(name: &String) -> AlleleTable2 {
        let mut header = AlleleHeader::new();
        let _ = header.from_file(name);

        AlleleTable2 {
            file: name.clone(),
            header: header,
            allele_records: Vec::new(),
        }
    }

    fn file_name(&self) -> Cow<'_, str> {
        let path = Path::new(&self.file);
        path.file_name().expect("REASON").to_string_lossy()
    }

    fn prefix(&self) -> String {
        let binding = self.file_name().to_string();
        let file_path = Path::new(&binding);
        let file_prefix = file_path.file_stem().unwrap().to_str().unwrap();

        (*file_prefix).to_string()
    }
}

impl AlleleTable2 {
    pub fn parse(&self) -> anyResult<csv::Reader<Box<dyn BufRead + Send>>> {
        let input = common_reader(&self.file);
        let rdr = csv::ReaderBuilder::new()
            .flexible(true)
            .has_headers(false)
            .comment(Some(b'#'))
            .delimiter(b'\t')
            .from_reader(input);

        Ok(rdr)
    }

    pub fn parse_header(&self) -> anyResult<AlleleHeader> {
        let mut header = AlleleHeader::new();
        let input = common_reader(&self.file);
        let reader = BufReader::new(input);

        for result in reader.lines() {
            let line = result?;
            if !line.starts_with("#") {
                break;
            }
            let line_vec = line
                .strip_prefix("#")
                .unwrap()
                .split(" ")
                .collect::<Vec<&str>>();
            let contig = line_vec[0].to_string();
            let size = line_vec[1].parse::<u64>().unwrap();
            let min = line_vec[2].parse::<u64>().unwrap();
            let unique_min = line_vec[3].parse::<u64>().unwrap();
            header.header.push(contig.clone());
            header.contigsizes.insert(contig.clone(), size);
            header.contigs.insert(contig.clone());
            header.minimizer.insert(contig.clone(), min);
            header.unique_minimizer.insert(contig.clone(), unique_min);
        }

        Ok(header)
    }

    pub fn allele_records(&self) -> anyResult<Vec<AlleleRecord2>> {
        let parse_result = self.parse();
        let mut records: Vec<AlleleRecord2> = Vec::new();

        match parse_result {
            Ok(mut rdr) => {
                for result in rdr.deserialize() {
                    let record: AlleleRecord2 = result?;
                    records.push(record);
                }
            }
            Err(e) => {
                eprintln!("Error parsing allele table: {}", e);
                exit(1);
            }
        }

        Ok(records)
    }

    pub fn get_allelic_contig_pairs(&self) -> HashSet<ContigPair2<'_>> {
        let mut contig_pairs: HashSet<ContigPair2> = HashSet::new();
        let mut records = &self.allele_records;
        // sort records by mz_shared in ascending order
        // records.sort_by(|a, b| a.mz_shared.partial_cmp(&b.mz_shared).unwrap());

        for record in records {
            let contig1 = &record.contig1;
            let contig2 = &record.contig2;
            let mut contig_pair = ContigPair2::new(&contig1, &contig2);
            contig_pair.order();
            contig_pairs.insert(contig_pair);
        }

        contig_pairs
    }

    pub fn get_allelic_record_by_contig_pairs(&self) -> HashMap<ContigPair2<'_>, &AlleleRecord2> {
        let mut data: HashMap<ContigPair2, &AlleleRecord2> = HashMap::new();
        let records = &self.allele_records;
        for record in records {
            let mut contig_pair = ContigPair2::new(&record.contig1, &record.contig2);
            contig_pair.order();
            data.insert(contig_pair, &record);
        }

        data
    }

    pub fn get_allelic_contigs_precise(
        &self,
        whitehash: &HashSet<&String>,
    ) -> HashMap<&String, Vec<Vec<&String>>> {
        let mut data: HashMap<&String, Vec<Vec<&String>>> = HashMap::new();
        let check_whitehash = !whitehash.is_empty();

        for record in &self.allele_records {
            if check_whitehash
                && (!whitehash.contains(&record.contig1) || !whitehash.contains(&record.contig2))
            {
                continue;
            }

            if !data.contains_key(&record.contig1) {
                data.insert(
                    &record.contig1,
                    vec![vec![&record.contig1, &record.contig2]],
                );
            } else {
                data.get_mut(&record.contig1).unwrap()[0].push(&record.contig2);
            }
        }

        data
    }

    pub fn get_allelic_contigs(
        &self,
        method: &str,
        whitehash: &HashSet<&String>,
    ) -> HashMap<&String, Vec<Vec<&String>>> {
        let mut data: HashMap<&String, Vec<Vec<&String>>> = HashMap::new();
        for record in &self.allele_records {
            if !whitehash.is_empty()
                && (!whitehash.contains(&record.contig1) || !whitehash.contains(&record.contig2))
            {
                continue;
            }

            if !data.contains_key(&record.contig1) {
                data.insert(
                    &record.contig1,
                    vec![vec![&record.contig1, &record.contig2]],
                );
            } else {
                if method == "fast" {
                    continue;
                }
                data.get_mut(&record.contig1)
                    .unwrap()
                    .push(vec![&record.contig1, &record.contig2]);
            }
        }

        data
    }

    pub fn write(&self, records: &Vec<AlleleRecord2>) -> anyResult<()> {
        let writer = common_writer(&self.file);
        let mut wtr = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(writer);

        for record in records {
            wtr.serialize(record)?;
        }

        wtr.flush()?;
        Ok(())
    }
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct AlleleStrandRecord {
    pub idx1: u32,
    pub idx2: u32,
    pub contig1: String,
    pub contig2: String,
    pub length1: u32,
    pub length2: u32,
    pub matches: u32,
    pub identity: f32,
    pub strand: i8,
}

#[derive(Debug, Clone)]
pub struct AlleleStrandTable {
    pub file: String,
    pub allele_strand_records: Vec<AlleleStrandRecord>,
}

impl BaseTable for AlleleStrandTable {
    fn new(name: &String) -> AlleleStrandTable {
        AlleleStrandTable {
            file: name.clone(),
            allele_strand_records: Vec::new(),
        }
    }

    fn file_name(&self) -> Cow<'_, str> {
        let path = Path::new(&self.file);
        path.file_name().expect("REASON").to_string_lossy()
    }

    fn prefix(&self) -> String {
        let binding = self.file_name().to_string();
        let file_path = Path::new(&binding);
        let file_prefix = file_path.file_stem().unwrap().to_str().unwrap();

        (*file_prefix).to_string()
    }
}

impl AlleleStrandTable {
    pub fn parse(&self) -> anyResult<csv::Reader<Box<dyn BufRead + Send>>> {
        let input = common_reader(&self.file);
        let rdr = csv::ReaderBuilder::new()
            .flexible(true)
            .has_headers(false)
            .comment(Some(b'#'))
            .delimiter(b'\t')
            .from_reader(input);

        Ok(rdr)
    }

    pub fn get_allele_strand_records(&mut self) {
        let parse_result = self.parse();

        match parse_result {
            Ok(mut rdr) => {
                for result in rdr.deserialize() {
                    let record: AlleleStrandRecord = result.unwrap();
                    self.allele_strand_records.push(record);
                }
            }
            Err(e) => {
                eprintln!("Error parsing allele table: {}", e);
                exit(1);
            }
        }
    }

    pub fn get_info(&self) -> HashMap<ContigPair2<'_>, &AlleleStrandRecord> {
        let mut data: HashMap<ContigPair2, &AlleleStrandRecord> = HashMap::new();

        for record in &self.allele_strand_records {
            if record.contig1 >= record.contig2 {
                continue;
            }

            let mut contig_pair = ContigPair2::new(&record.contig1, &record.contig2);

            data.insert(contig_pair, &record);
        }

        data
    }
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct AlleleRecord {
    pub data: Vec<String>,
}

#[derive(Debug)]
pub struct AlleleTable {
    pub file: String,
    pub allele_records: Vec<AlleleRecord>,
}

impl AlleleTable {
    pub fn new(name: &String) -> AlleleTable {
        AlleleTable {
            file: name.clone(),
            allele_records: Vec::new(),
        }
    }

    pub fn parse(&self) -> anyResult<Box<dyn BufRead + Send>> {
        let input = common_reader(&self.file);

        Ok(input)
    }

    pub fn allele_records(&self) -> anyResult<Vec<AlleleRecord>> {
        let parse_result = self.parse();
        let mut records: Vec<AlleleRecord> = Vec::new();

        let reader = BufReader::new(parse_result.unwrap());
        for result in reader.lines() {
            let line = result?;
            if line.starts_with("#") {
                continue;
            }
            //remove whitespace suffix
            let line = line.trim_end();
            let line_vec = line.split("\t").collect::<Vec<&str>>();

            // convert Vec<&str> to Vec<String>
            let record = line_vec[2..]
                .iter()
                .map(|x| x.to_string())
                .collect::<Vec<String>>();
            if record.len() < 2 {
                continue;
            }
            records.push(AlleleRecord { data: record });
        }

        Ok(records)
    }

    pub fn to_contig_db(
        &self,
        method: &str,
        whitehash: &HashSet<&String>,
    ) -> HashMap<&String, Vec<&AlleleRecord>> {
        let mut data: HashMap<&String, Vec<&AlleleRecord>> = HashMap::new();
        for record in &self.allele_records {
            'inner: for contig in &record.data {
                if whitehash.len() > 0 {
                    if !whitehash.contains(contig) {
                        continue 'inner;
                    }
                }

                match method {
                    "fast" => {
                        if data.contains_key(contig) {
                            continue;
                        }
                        data.entry(contig).or_insert_with(Vec::new);
                        data.get_mut(contig).unwrap().push(record);
                    }
                    "precise" => {
                        data.entry(contig).or_insert_with(Vec::new);
                        data.get_mut(contig).unwrap().push(record);
                    }
                    _ => todo!(),
                }
            }
        }

        data
    }

    pub fn get_allelic_contig_pairs(
        &self,
        whitehash: &HashSet<&String>,
    ) -> HashSet<ContigPair2<'_>> {
        let mut contig_pairs: HashSet<ContigPair2> = HashSet::new();

        for record in &self.allele_records {
            for i in 0..record.data.len() - 1 {
                'inner: for j in (i + 1)..record.data.len() {
                    let contig1 = &record.data[i];
                    let contig2 = &record.data[j];
                    if whitehash.len() == 0 {
                        if !whitehash.contains(contig1) || !whitehash.contains(contig2) {
                            continue 'inner;
                        }
                    }
                    let contig_pair = ContigPair2::new(&contig1, &contig2);

                    contig_pairs.insert(contig_pair);
                }
            }
        }

        contig_pairs
    }
}

// https://github.com/lh3/partig

pub struct Uinfo {
    pub cnt1: u32,
    pub cnt2: u32,
}

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct Anchor {
    key: u64,
    pos1: u64,
    pos2: u64,
}

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct Anchor32 {
    key: u64,
    pos1: u32,
    pos2: u32,
}

#[inline]
fn anchor_key(rid1: u32, rid2: u32, rev: u8) -> u64 {
    debug_assert!(rid1 < (1 << 31) && rid2 < (1 << 31));
    (u64::from(rid1) << 33) | (u64::from(rid2) << 1) | u64::from(rev)
}

#[inline]
fn key_rid1(key: u64) -> u32 {
    (key >> 33) as u32
}

#[inline]
fn key_rid2(key: u64) -> u32 {
    (key as u32) >> 1
}

#[inline]
fn key_rev(key: u64) -> u8 {
    (key & 1) as u8
}

impl Anchor {
    #[inline]
    fn new(rid1: u32, pos1: u64, rid2: u32, pos2: u64, rev: u8) -> Self {
        Self {
            key: anchor_key(rid1, rid2, rev),
            pos1,
            pos2,
        }
    }

    #[inline]
    fn rid1(&self) -> u32 {
        key_rid1(self.key)
    }

    #[inline]
    fn rid2(&self) -> u32 {
        key_rid2(self.key)
    }

    #[inline]
    fn rev(&self) -> u8 {
        key_rev(self.key)
    }
}

impl Ord for Anchor {
    fn cmp(&self, other: &Self) -> Ordering {
        self.key.cmp(&other.key)
    }
}

impl PartialOrd for Anchor {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Anchor32 {
    #[inline]
    fn new(rid1: u32, pos1: u64, rid2: u32, pos2: u64, rev: u8) -> Self {
        debug_assert!(pos1 <= u64::from(u32::MAX) && pos2 <= u64::from(u32::MAX));
        Self {
            key: anchor_key(rid1, rid2, rev),
            pos1: pos1 as u32,
            pos2: pos2 as u32,
        }
    }
}

impl Ord for Anchor32 {
    fn cmp(&self, other: &Self) -> Ordering {
        self.key.cmp(&other.key)
    }
}

impl PartialOrd for Anchor32 {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

trait MatchPosition: Copy + Ord + Send + Sync {
    fn from_positions(source: u64, target: u64) -> Self;
    fn source(self) -> u64;
    fn target(self) -> u64;
}

impl MatchPosition for u64 {
    #[inline]
    fn from_positions(source: u64, target: u64) -> Self {
        debug_assert!(source <= u64::from(u32::MAX) && target <= u64::from(u32::MAX));
        // Numeric order is exactly the original (source, target) tuple order.
        (source << 32) | target
    }

    #[inline]
    fn source(self) -> u64 { self >> 32 }

    #[inline]
    fn target(self) -> u64 { u64::from(self as u32) }
}

impl MatchPosition for (u64, u64) {
    #[inline]
    fn from_positions(source: u64, target: u64) -> Self { (source, target) }

    #[inline]
    fn source(self) -> u64 { self.0 }

    #[inline]
    fn target(self) -> u64 { self.1 }
}

trait AnchorRecord: Copy + Ord + Send + Sync {
    type Position: MatchPosition;
    fn key(&self) -> u64;
    fn pos1(&self) -> u64;
    fn pos2(&self) -> u64;
}

impl AnchorRecord for Anchor {
    type Position = (u64, u64);

    #[inline]
    fn key(&self) -> u64 {
        self.key
    }

    #[inline]
    fn pos1(&self) -> u64 {
        self.pos1
    }

    #[inline]
    fn pos2(&self) -> u64 {
        self.pos2
    }
}

impl AnchorRecord for Anchor32 {
    type Position = u64;

    #[inline]
    fn key(&self) -> u64 {
        self.key
    }

    #[inline]
    fn pos1(&self) -> u64 {
        u64::from(self.pos1)
    }

    #[inline]
    fn pos2(&self) -> u64 {
        u64::from(self.pos2)
    }
}

enum AnchorStorage {
    U32(Vec<Anchor32>),
    U64(Vec<Anchor>),
}

enum MinimizerStorage {
    U32(Vec<MinimizerData32>),
    U64(Vec<MinimizerData>),
}

struct TrimmedSequence {
    rid: u32,
    name: String,
    sequence: Vec<u8>,
    trimmed_range: Range<usize>,
}

impl TrimmedSequence {
    fn trimmed_sequence(&self) -> &[u8] {
        &self.sequence[self.trimmed_range.clone()]
    }

    fn trimmed_length(&self) -> usize {
        self.trimmed_range.len()
    }

    fn into_trimmed_sequence(mut self) -> Vec<u8> {
        if self.trimmed_range.start == 0 && self.trimmed_range.end == self.sequence.len() {
            return self.sequence;
        }
        let trimmed_length = self.trimmed_range.len();
        self.sequence.copy_within(self.trimmed_range, 0);
        self.sequence.truncate(trimmed_length);
        self.sequence
    }
}

struct SequenceMetadata {
    rid: u32,
    name: String,
    length: u64,
}

struct SketchedSequence {
    metadata: SequenceMetadata,
    minimizers: MinimizerStorage,
}

#[derive(Default)]
struct SketchAccumulator {
    metadata: Vec<SequenceMetadata>,
    minimizers: Option<MinimizerStorage>,
}

const ANCHOR_SCAN_CHUNK: usize = 1 << 20;

fn candidate_anchor_ranges<A: AnchorRecord>(
    anchor: &[A],
    counts: &[usize],
    k: usize,
    min_chain: usize,
    min_sim: f64,
) -> Vec<Vec<Range<usize>>> {
    (0..anchor.len().div_ceil(ANCHOR_SCAN_CHUNK))
        .into_par_iter()
        .map(|chunk| {
            let chunk_start = chunk * ANCHOR_SCAN_CHUNK;
            let chunk_end = (chunk_start + ANCHOR_SCAN_CHUNK).min(anchor.len());
            let mut start = chunk_start;
            // Only the chunk containing a group's first record owns that group.
            if start > 0 && anchor[start - 1].key() == anchor[start].key() {
                let key = anchor[start].key();
                start += anchor[start..chunk_end].partition_point(|item| item.key() == key);
            }
            let mut ranges = Vec::new();
            while start < chunk_end {
                let key = anchor[start].key();
                let mut end = start + 1;
                while end < chunk_end && anchor[end].key() == key {
                    end += 1;
                }
                if end == chunk_end {
                    // Sorted keys make the continuation a prefix, even when a
                    // single group spans many chunks.
                    end += anchor[end..].partition_point(|item| item.key() == key);
                }
                if end - start >= min_chain {
                    let n1 = counts[key_rid1(key) as usize];
                    let n2 = counts[key_rid2(key) as usize];
                    // LIS cannot exceed the number of anchors. Keep the original
                    // floating-point expression and inclusive threshold boundary.
                    let upper =
                        (2.0 * (end - start) as f64 / (n1 + n2) as f64).powf(1.0 / k as f64);
                    if upper >= min_sim {
                        ranges.push(start..end);
                    }
                }
                start = end;
            }
            ranges
        })
        .collect()
}

// Bound the number of dense per-contig counter arrays while leaving several
// chunks per worker for load balancing. Groups belong to their first record.
const MINIMIZER_SCAN_CHUNK: usize = 1 << 16;

struct MinimizerGroups {
    ranges: Vec<Range<usize>>,
    unique_counts: Vec<usize>,
    considered_counts: Vec<usize>,
}

fn group_minimizers<M: MinimizerRecord>(
    minimizers: &[M],
    contig_count: usize,
    max_occurrence: usize,
) -> MinimizerGroups {
    let chunk_size = minimizers
        .len()
        .div_ceil(rayon::current_num_threads().saturating_mul(8).max(1))
        .max(MINIMIZER_SCAN_CHUNK);
    let chunks: Vec<_> = (0..minimizers.len().div_ceil(chunk_size))
        .into_par_iter()
        .map(|chunk| {
            let chunk_start = chunk * chunk_size;
            let chunk_end = (chunk_start + chunk_size).min(minimizers.len());
            let mut result = MinimizerGroups {
                ranges: Vec::new(),
                unique_counts: vec![0; contig_count],
                considered_counts: vec![0; contig_count],
            };
            let mut start = chunk_start;
            if start > 0 && minimizers[start - 1].minimizer() == minimizers[start].minimizer() {
                let hash = minimizers[start].minimizer();
                start += minimizers[start..chunk_end]
                    .partition_point(|record| record.minimizer() == hash);
            }
            while start < chunk_end {
                let hash = minimizers[start].minimizer();
                let mut end = start + 1;
                while end < chunk_end && minimizers[end].minimizer() == hash {
                    end += 1;
                }
                if end == chunk_end {
                    end += minimizers[end..]
                        .partition_point(|record| record.minimizer() == hash);
                }
                let count = end - start;
                if count == 1 {
                    result.unique_counts[minimizers[start].rid() as usize] += 1;
                } else if count <= max_occurrence {
                    for record in &minimizers[start..end] {
                        result.considered_counts[record.rid() as usize] += 1;
                    }
                    result.ranges.push(start..end);
                }
                start = end;
            }
            result
        })
        .collect();
    let mut result = MinimizerGroups {
        ranges: Vec::with_capacity(chunks.iter().map(|chunk| chunk.ranges.len()).sum()),
        unique_counts: vec![0; contig_count],
        considered_counts: vec![0; contig_count],
    };
    // Indexed parallel collection preserves chunk order, and thus the original
    // group order. Move ranges once; combine only integer per-contig counters.
    for chunk in chunks {
        result.ranges.extend(chunk.ranges);
        for (total, count) in result.unique_counts.iter_mut().zip(chunk.unique_counts) {
            *total += count;
        }
        for (total, count) in result.considered_counts.iter_mut().zip(chunk.considered_counts) {
            *total += count;
        }
    }
    result
}

fn count_cross_contig_pairs<M: MinimizerRecord>(group: &[M], occurrences: &mut [usize]) -> usize {
    // Incremental form of C(n, 2) - sum C(contig_occurrences, 2).
    // Count each record's earlier partners from other contigs in O(n), without
    // enumerating pairs or overflowing a larger intermediate n * (n - 1).
    let mut count = 0usize;
    for (previous, record) in group.iter().enumerate() {
        let same_contig = &mut occurrences[record.rid() as usize];
        count = count
            .checked_add(previous - *same_contig)
            .expect("anchor count exceeds addressable memory");
        *same_contig += 1;
    }
    // Reset only the contigs touched by this group; duplicates are harmless.
    for record in group {
        occurrences[record.rid() as usize] = 0;
    }
    count
}

const MINIMIZERS_PER_BLOCK: usize = 1 << 20;

#[derive(Default)]
struct SketchBlocks {
    metadata: Vec<SequenceMetadata>,
    batches: Vec<MinimizerStorage>,
    pending: SketchAccumulator,
}

impl SketchBlocks {
    fn flush(&mut self) {
        self.metadata.append(&mut self.pending.metadata);
        if let Some(batch) = self.pending.minimizers.take() {
            self.batches.push(batch);
        }
    }

    fn push(&mut self, record: SketchedSequence, k: usize) {
        self.pending.push(record, k);
        // Limit local accumulation rather than retaining thousands of small
        // allocations. A single long record may exceed this target.
        if self
            .pending
            .minimizers
            .as_ref()
            .is_some_and(|batch| batch.len() >= MINIMIZERS_PER_BLOCK)
        {
            self.flush();
        }
    }

    fn merge(mut self, mut other: Self) -> Self {
        self.flush();
        other.flush();
        self.metadata = append_into_larger(self.metadata, other.metadata);
        // Only descriptors move here; minimizer payloads are not merged.
        self.batches = append_into_larger(self.batches, other.batches);
        self
    }

    fn finish(mut self) -> (Vec<SequenceMetadata>, Vec<MinimizerStorage>) {
        self.flush();
        (self.metadata, self.batches)
    }
}

fn append_into_larger<T>(mut left: Vec<T>, mut right: Vec<T>) -> Vec<T> {
    if right.capacity() > left.capacity() {
        std::mem::swap(&mut left, &mut right);
    }
    left.append(&mut right);
    left
}

fn extend_wide_from_compact(
    wide: &mut Vec<MinimizerData>,
    compact: Vec<MinimizerData32>,
    k: usize,
) {
    wide.reserve(compact.len());
    wide.extend(compact.into_iter().map(|item| {
        MinimizerData::from_parts(
            item.minimizer(),
            item.rid(),
            item.pos(),
            item.rev(),
            k as u8,
        )
    }));
}

// Unlike tree reduction, this copies each record only once into the final
// allocation. Sources are freed by their worker after its disjoint copy ends.
fn concatenate_minimizer_batches<T, F>(batches: Vec<MinimizerStorage>, item: F) -> Vec<T>
where
    T: Copy + Send,
    F: Fn(&MinimizerStorage, usize) -> T + Sync,
{
    let total = batches
        .iter()
        .try_fold(0usize, |sum, batch| sum.checked_add(batch.len()))
        .expect("minimizer count exceeds addressable memory");
    let mut output = Vec::<T>::with_capacity(total);
    let mut remaining = output.spare_capacity_mut();
    let jobs: Vec<_> = batches
        .into_iter()
        .map(|batch| {
            let (slots, rest) = std::mem::take(&mut remaining).split_at_mut(batch.len());
            remaining = rest;
            (batch, slots)
        })
        .collect();
    jobs.into_par_iter().for_each(|(batch, slots)| {
        for (index, slot) in slots.iter_mut().enumerate() {
            slot.write(item(&batch, index));
        }
    });
    // SAFETY: the safe slice partition covers exactly `total` slots and every
    // slot is initialized by the loop above before Rayon returns. On panic the
    // Vec still has length zero, and T: Copy has no destructors to leak.
    unsafe { output.set_len(total) };
    output
}

impl MinimizerStorage {
    fn concatenate(mut batches: Vec<Self>, k: usize) -> Self {
        if batches.len() == 1 {
            return batches.pop().unwrap();
        }
        if batches.iter().all(Self::is_compact) {
            Self::U32(concatenate_minimizer_batches(
                batches,
                |batch, index| match batch {
                    Self::U32(values) => values[index],
                    Self::U64(_) => unreachable!("wide batch in compact minimizer concatenation"),
                },
            ))
        } else {
            Self::U64(concatenate_minimizer_batches(
                batches,
                |batch, index| match batch {
                    Self::U64(values) => values[index],
                    Self::U32(values) => {
                        let value = values[index];
                        MinimizerData::from_parts(
                            value.minimizer(),
                            value.rid(),
                            value.pos(),
                            value.rev(),
                            k as u8,
                        )
                    }
                },
            ))
        }
    }

    fn len(&self) -> usize {
        match self {
            Self::U32(minimizers) => minimizers.len(),
            Self::U64(minimizers) => minimizers.len(),
        }
    }

    fn is_compact(&self) -> bool {
        matches!(self, Self::U32(_))
    }

    fn par_sort_unstable(&mut self) {
        match self {
            Self::U32(minimizers) => sort_minimizer_buckets(minimizers),
            Self::U64(minimizers) => sort_minimizer_buckets(minimizers),
        }
    }

    fn merge(self, other: Self, k: usize) -> Self {
        match (self, other) {
            (Self::U32(left), Self::U32(right)) => Self::U32(append_into_larger(left, right)),
            (Self::U64(left), Self::U64(right)) => Self::U64(append_into_larger(left, right)),
            (Self::U64(mut wide), Self::U32(compact)) => {
                extend_wide_from_compact(&mut wide, compact, k);
                Self::U64(wide)
            }
            (Self::U32(compact), Self::U64(mut wide)) => {
                extend_wide_from_compact(&mut wide, compact, k);
                Self::U64(wide)
            }
        }
    }
}

impl SketchAccumulator {
    fn push(&mut self, record: SketchedSequence, k: usize) {
        self.metadata.push(record.metadata);
        self.minimizers = Some(match self.minimizers.take() {
            Some(minimizers) => minimizers.merge(record.minimizers, k),
            None => record.minimizers,
        });
    }

    fn merge(mut self, mut other: Self, k: usize) -> Self {
        self.metadata = append_into_larger(self.metadata, other.metadata);
        self.minimizers = match (self.minimizers, other.minimizers) {
            (Some(left), Some(right)) => Some(left.merge(right, k)),
            (Some(minimizers), None) | (None, Some(minimizers)) => Some(minimizers),
            (None, None) => None,
        };
        self
    }
}

impl AnchorStorage {
    fn len(&self) -> usize {
        match self {
            Self::U32(anchor) => anchor.len(),
            Self::U64(anchor) => anchor.len(),
        }
    }

    fn sort_by_key(&mut self) {
        match self {
            Self::U32(anchor) => parallel_sort_anchor_keys(anchor),
            Self::U64(anchor) => parallel_sort_anchor_keys(anchor),
        }
    }
}

const RADIX_BITS: u32 = 11;
const RADIX_BUCKETS: usize = 1 << RADIX_BITS;
const RADIX_MASK: u64 = (RADIX_BUCKETS as u64) - 1;
const RADIX_MIN_LENGTH: usize = 1 << 16;

fn radix_pass<A: Copy + Send + Sync>(
    source: &[A],
    destination: *mut A,
    shift: u32,
    key: impl Fn(&A) -> u64 + Sync,
) {
    let workers = rayon::current_num_threads().max(1).min(source.len());
    let chunk_length = source.len().div_ceil(workers);
    let counts = source
        .par_chunks(chunk_length)
        .map(|chunk| {
            let mut local = vec![0_usize; RADIX_BUCKETS];
            for item in chunk {
                local[((key(item) >> shift) & RADIX_MASK) as usize] += 1;
            }
            local
        })
        .collect::<Vec<_>>();

    let mut offsets = vec![vec![0_usize; RADIX_BUCKETS]; counts.len()];
    let mut bucket_start = 0_usize;
    for bucket in 0..RADIX_BUCKETS {
        let mut cursor = bucket_start;
        for chunk in 0..counts.len() {
            offsets[chunk][bucket] = cursor;
            cursor += counts[chunk][bucket];
        }
        bucket_start = cursor;
    }
    debug_assert_eq!(bucket_start, source.len());

    // The prefix sums above assign every input chunk a disjoint output range
    // for every bucket. Each destination slot is therefore written exactly
    // once, and all writes complete before this function returns.
    let destination_address = destination as usize;
    source
        .par_chunks(chunk_length)
        .zip(offsets.into_par_iter())
        .for_each(|(chunk, mut local_offsets)| {
            let destination = destination_address as *mut A;
            for item in chunk {
                let bucket = ((key(item) >> shift) & RADIX_MASK) as usize;
                let index = local_offsets[bucket];
                local_offsets[bucket] += 1;
                // SAFETY: per-chunk prefix sums are disjoint, in bounds, and
                // cover the full destination exactly once.
                unsafe { destination.add(index).write(*item) };
            }
        });
}

// One most-significant varying digit partitions the comparison sort into
// independent ranges, without imposing any ordering on equal hashes.
fn sort_minimizer_buckets<M: MinimizerRecord>(values: &mut Vec<M>) {
    if values.len() < RADIX_MIN_LENGTH {
        values.par_sort_unstable();
        return;
    }
    let first = values[0].minimizer();
    let varying = values
        .par_iter()
        .map(|v| v.minimizer() ^ first)
        .reduce(|| 0, |a, b| a | b);
    if varying == 0 {
        return;
    }
    let shift = (64 - varying.leading_zeros()).saturating_sub(RADIX_BITS);
    let counts = values
        .par_chunks(65536)
        .map(|chunk| {
            let mut counts = vec![0usize; RADIX_BUCKETS];
            for v in chunk {
                counts[((v.minimizer() >> shift) & RADIX_MASK) as usize] += 1;
            }
            counts
        })
        .reduce(
            || vec![0usize; RADIX_BUCKETS],
            |mut a, b| {
                for (a, b) in a.iter_mut().zip(b) {
                    *a += b;
                }
                a
            },
        );
    let mut scratch = Vec::<M>::new();
    if scratch.try_reserve_exact(values.len()).is_err() {
        values.par_sort_unstable();
        return;
    }
    radix_pass(
        values,
        scratch.as_mut_ptr(),
        shift,
        MinimizerRecord::minimizer,
    );
    // SAFETY: radix_pass initialized exactly values.len() disjoint slots and
    // joined all workers. Until it succeeds scratch has length zero, so a
    // panic cannot expose partially initialized records. M is Copy.
    unsafe { scratch.set_len(values.len()) };
    let mut remaining = scratch.as_mut_slice();
    let mut buckets = Vec::with_capacity(RADIX_BUCKETS);
    for count in counts {
        let (bucket, rest) = std::mem::take(&mut remaining).split_at_mut(count);
        remaining = rest;
        if count > 1 {
            buckets.push(bucket);
        }
    }
    buckets
        .into_par_iter()
        .for_each(|bucket| bucket.par_sort_unstable());
    // Keep the sorted allocation instead of copying every record back to the
    // old buffer. Equal-hash order remains whatever the bucket sort produced.
    *values = scratch;
}

fn parallel_sort_anchor_keys<A: AnchorRecord>(values: &mut [A]) {
    // Only equal-key contiguity is needed: calculate_simularity sorts each
    // candidate's coordinates independently. In-place parallel sorting avoids
    // a second full anchor array (tens of GiB on large polyploid assemblies).
    values.par_sort_unstable_by_key(AnchorRecord::key);
}


// At most one bounded scratch allocation per actively sorting worker. Large
// skewed buckets fall back to in-place sorting instead of copying all anchors.
const ANCHOR_SORT_SCRATCH_BYTES: usize = 256 * 1024 * 1024;
const ANCHOR_SOURCE_BUCKET_BITS: u32 = 10;
const ANCHOR_SCATTER_BUFFER: usize = 64;

#[inline]
fn dense_anchor_key(key: u64, target_bits: u32) -> u64 {
    // Remove the unused gap between source and target IDs. This preserves the
    // lexicographic (source, target, strand) order for valid packed anchor keys.
    ((key >> 33) << target_bits) | u64::from(key as u32)
}

fn sort_anchor_bucket<A: AnchorRecord>(
    values: &mut [A],
    target_bits: u32,
    scratch_limit: usize,
) {
    if values.len() < RADIX_MIN_LENGTH
        || values.len() > scratch_limit / std::mem::size_of::<A>()
    {
        parallel_sort_anchor_keys(values);
        return;
    }
    let first = dense_anchor_key(values[0].key(), target_bits);
    let varying = values.iter().fold(0, |bits, record| {
        bits | (dense_anchor_key(record.key(), target_bits) ^ first)
    });
    if varying == 0 {
        return;
    }
    let mut scratch = Vec::<A>::new();
    if scratch.try_reserve_exact(values.len()).is_err() {
        parallel_sort_anchor_keys(values);
        return;
    }
    // Each pass assigns exactly one destination slot to each input record.
    // Both destination allocations are distinct from their source and contain
    // at least source.len() slots. No nested parallel work retains scratch.
    let scatter = |source: &[A], destination: *mut A, shift: u32| {
        let mut offsets = [0usize; RADIX_BUCKETS];
        for record in source {
            let bucket = ((dense_anchor_key(record.key(), target_bits) >> shift) & RADIX_MASK) as usize;
            offsets[bucket] += 1;
        }
        let mut start = 0;
        for count in &mut offsets {
            let next = start + *count;
            *count = start;
            start = next;
        }
        for record in source {
            let bucket = ((dense_anchor_key(record.key(), target_bits) >> shift) & RADIX_MASK) as usize;
            let slot = offsets[bucket];
            // SAFETY: prefix sums partition all destination slots, and each
            // bucket cursor advances once per occurrence of that bucket.
            unsafe { destination.add(slot).write(*record) };
            offsets[bucket] += 1;
        }
    };
    let mut passes = 0;
    for shift in (0..64).step_by(RADIX_BITS as usize) {
        if (varying >> shift) & RADIX_MASK == 0 {
            continue;
        }
        if passes % 2 == 0 {
            scatter(values, scratch.as_mut_ptr(), shift);
            // SAFETY: the completed pass initializes every slot; A is Copy.
            unsafe { scratch.set_len(values.len()) };
        } else {
            scatter(&scratch, values.as_mut_ptr(), shift);
        }
        passes += 1;
    }
    if passes % 2 != 0 {
        values.copy_from_slice(&scratch);
    }
}

fn sort_bucketed_anchor_keys<A: AnchorRecord>(
    values: &mut [A],
    sizes: &[usize],
    contig_count: usize,
) {
    let target_bits = usize::BITS - contig_count.saturating_sub(1).leading_zeros() + 1;
    let mut remaining = values;
    let buckets: Vec<_> = sizes.iter().map(|&size| {
        let (bucket, rest) = std::mem::take(&mut remaining).split_at_mut(size);
        remaining = rest;
        bucket
    }).collect();
    assert!(remaining.is_empty(), "anchor bucket sizes do not cover the output");
    buckets.into_par_iter().for_each(|bucket| {
        sort_anchor_bucket(bucket, target_bits, ANCHOR_SORT_SCRATCH_BYTES);
    });
}


#[inline]
fn use_32bit_anchor_coordinates(lengths: &[u64]) -> bool {
    lengths.iter().all(|&length| length <= u64::from(u32::MAX))
}

const MAX_PACKED_CONTIGS: usize = 1_usize << 31;

#[inline]
fn use_32bit_minimizer_coordinates(lengths: &[u64], contig_count: usize) -> bool {
    contig_count <= MAX_PACKED_CONTIGS
        && lengths
            .iter()
            .all(|&length| length <= u64::from(u32::MAX) + 1)
}

fn trimmed_sequence_range(sequence_length: usize, trim_length: usize) -> Range<usize> {
    if sequence_length > trim_length.saturating_mul(3) {
        trim_length..sequence_length - trim_length
    } else {
        0..sequence_length
    }
}

fn trimmed_fasta_records(
    file: &str,
    trim_length: usize,
) -> impl Iterator<Item = anyResult<TrimmedSequence>> + Send {
    let mut reader = fasta::Reader::new(common_reader(file));
    let mut raw_definition = String::new();
    let mut next_rid = 0_usize;
    let mut finished = false;

    std::iter::from_fn(move || {
        if finished {
            return None;
        }

        let result: anyResult<Option<TrimmedSequence>> = (|| {
            raw_definition.clear();
            let record_number = next_rid + 1;
            let definition_length =
                reader
                    .read_definition(&mut raw_definition)
                    .with_context(|| {
                        format!("failed to read FASTA definition for record {record_number}")
                    })?;
            if definition_length == 0 {
                return Ok(None);
            }
            let definition: fasta::record::Definition = raw_definition
                .parse()
                .with_context(|| format!("invalid FASTA definition for record {record_number}"))?;
            anyhow::ensure!(
                next_rid < MAX_PACKED_CONTIGS,
                "alleles supports at most {MAX_PACKED_CONTIGS} contigs"
            );

            let mut sequence = Vec::new();
            reader.read_sequence(&mut sequence).with_context(|| {
                format!("failed to read FASTA sequence for record {record_number}")
            })?;
            let trimmed_range = trimmed_sequence_range(sequence.len(), trim_length);

            let record = TrimmedSequence {
                rid: next_rid as u32,
                name: definition.name().to_owned(),
                sequence,
                trimmed_range,
            };
            next_rid += 1;
            Ok(Some(record))
        })();

        match result {
            Ok(Some(record)) => Some(Ok(record)),
            Ok(None) => {
                finished = true;
                None
            }
            Err(error) => {
                finished = true;
                Some(Err(error))
            }
        }
    })
}

#[derive(Debug)]
struct SplitRegion {
    name: String,
    start: usize,
    end: usize,
}

fn load_split_regions(file: &str) -> anyResult<HashMap<String, Vec<SplitRegion>>> {
    let reader = common_reader(file);
    let mut regions: HashMap<String, Vec<SplitRegion>> = HashMap::new();
    let mut split_names = HashSet::new();

    for (line_index, line) in reader.lines().enumerate() {
        let line_number = line_index + 1;
        let line = line.with_context(|| {
            format!("failed to read split-regions file `{file}` at line {line_number}")
        })?;
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }

        let fields = line.split('\t').collect::<Vec<_>>();
        anyhow::ensure!(
            fields.len() == 4,
            "invalid split-regions line {line_number} in `{file}`: expected 4 tab-separated fields"
        );
        let split_name = fields[0];
        let source_contig = fields[1];
        anyhow::ensure!(
            !split_name.is_empty() && !source_contig.is_empty(),
            "invalid split-regions line {line_number} in `{file}`: contig names cannot be empty"
        );
        anyhow::ensure!(
            split_names.insert(split_name.to_owned()),
            "duplicate split sequence name `{split_name}` in `{file}`"
        );
        let start = fields[2].parse::<usize>().with_context(|| {
            format!("invalid start coordinate at line {line_number} in `{file}`")
        })?;
        let end = fields[3]
            .parse::<usize>()
            .with_context(|| format!("invalid end coordinate at line {line_number} in `{file}`"))?;
        anyhow::ensure!(
            start < end,
            "invalid interval {start}_{end} for `{split_name}`: start must be smaller than end"
        );
        regions
            .entry(source_contig.to_owned())
            .or_default()
            .push(SplitRegion {
                name: split_name.to_owned(),
                start,
                end,
            });
    }

    anyhow::ensure!(!regions.is_empty(), "split-regions file `{file}` is empty");
    Ok(regions)
}

fn split_fasta_records(
    fasta_file: &str,
    regions_file: &str,
    trim_length: usize,
) -> anyResult<impl Iterator<Item = anyResult<TrimmedSequence>> + Send> {
    let regions = load_split_regions(regions_file)?;
    let mut reader = fasta::Reader::new(common_reader(fasta_file));
    let mut raw_definition = String::new();
    let mut pending = VecDeque::new();
    let mut seen_sources = HashSet::new();
    let mut next_rid = 0_usize;
    let mut finished = false;

    Ok(std::iter::from_fn(move || {
        loop {
            if let Some(record) = pending.pop_front() {
                return Some(Ok(record));
            }
            if finished {
                return None;
            }

            raw_definition.clear();
            let result: anyResult<bool> = (|| {
                let definition_length = reader
                    .read_definition(&mut raw_definition)
                    .context("failed to read FASTA definition while applying split regions")?;
                if definition_length == 0 {
                    let mut missing = regions
                        .keys()
                        .filter(|name| !seen_sources.contains(*name))
                        .cloned()
                        .collect::<Vec<_>>();
                    missing.sort_unstable();
                    anyhow::ensure!(
                        missing.is_empty(),
                        "split-regions source contigs were not found in FASTA: {}",
                        missing.join(", ")
                    );
                    return Ok(false);
                }

                let definition: fasta::record::Definition = raw_definition
                    .parse()
                    .context("invalid FASTA definition while applying split regions")?;
                let mut sequence = Vec::new();
                reader.read_sequence(&mut sequence).with_context(|| {
                    format!("failed to read FASTA sequence `{}`", definition.name())
                })?;

                let Some(source_regions) = regions.get(definition.name()) else {
                    return Ok(true);
                };
                seen_sources.insert(definition.name().to_owned());
                for region in source_regions {
                    anyhow::ensure!(
                        region.end <= sequence.len(),
                        "split interval {}_{} for `{}` exceeds source contig `{}` length {}",
                        region.start,
                        region.end,
                        region.name,
                        definition.name(),
                        sequence.len()
                    );
                    anyhow::ensure!(
                        next_rid < MAX_PACKED_CONTIGS,
                        "alleles supports at most {MAX_PACKED_CONTIGS} contigs"
                    );
                    let split_sequence = sequence[region.start..region.end].to_vec();
                    let trimmed_range = trimmed_sequence_range(split_sequence.len(), trim_length);
                    pending.push_back(TrimmedSequence {
                        rid: next_rid as u32,
                        name: region.name.clone(),
                        sequence: split_sequence,
                        trimmed_range,
                    });
                    next_rid += 1;
                }
                Ok(true)
            })();

            match result {
                Ok(true) => continue,
                Ok(false) => {
                    finished = true;
                    return None;
                }
                Err(error) => {
                    finished = true;
                    return Some(Err(error));
                }
            }
        }
    }))
}

#[derive(Copy, Clone, Debug)]
pub struct MatchRecord {
    pub rid1: u32,
    pub rid2: u32,
    pub rev: u8,
    pub mz1: u32,
    pub mz2: u32,
    pub mz_shared: u32,
    pub similarity: f64,
}

impl PartialEq for MatchRecord {
    fn eq(&self, other: &Self) -> bool {
        self.rid1 == other.rid1 && self.rid2 == other.rid2 && self.rev == other.rev
    }
}

impl Eq for MatchRecord {}

impl Ord for MatchRecord {
    fn cmp(&self, other: &Self) -> Ordering {
        self.rid1
            .cmp(&other.rid1)
            .then(self.rid2.cmp(&other.rid2))
            .then(self.rev.cmp(&other.rev))
    }
}

impl PartialOrd for MatchRecord {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

const MATCH_TIMING_PHASES: usize = 6;

#[derive(Clone, Copy)]
enum MatchPhase {
    CoordinateCopy,
    ForwardSort,
    ForwardLis,
    ReverseCoordinates,
    ReverseSort,
    ReverseLis,
}

#[derive(Default)]
struct MatchTimingTotals {
    elapsed_ns: [AtomicU64; MATCH_TIMING_PHASES],
    calls: [AtomicU64; MATCH_TIMING_PHASES],
}

struct LocalMatchTiming<'a> {
    totals: Option<&'a MatchTimingTotals>,
    elapsed: [Duration; MATCH_TIMING_PHASES],
    calls: [u64; MATCH_TIMING_PHASES],
}

impl<'a> LocalMatchTiming<'a> {
    fn new(totals: Option<&'a MatchTimingTotals>) -> Self {
        Self {
            totals,
            elapsed: [Duration::ZERO; MATCH_TIMING_PHASES],
            calls: [0; MATCH_TIMING_PHASES],
        }
    }

    fn start(&self) -> Option<Instant> {
        self.totals.map(|_| Instant::now())
    }

    fn record(&mut self, phase: MatchPhase, start: Option<Instant>) {
        if let Some(start) = start {
            self.elapsed[phase as usize] += start.elapsed();
            self.calls[phase as usize] += 1;
        }
    }
}

impl Drop for LocalMatchTiming<'_> {
    fn drop(&mut self) {
        if let Some(totals) = self.totals {
            // Reduce once per Rayon workspace, not once per candidate. This
            // also retains measurements for candidates rejected early.
            for phase in 0..MATCH_TIMING_PHASES {
                totals.elapsed_ns[phase].fetch_add(
                    self.elapsed[phase].as_nanos() as u64,
                    AtomicOrdering::Relaxed,
                );
                totals.calls[phase].fetch_add(self.calls[phase], AtomicOrdering::Relaxed);
            }
        }
    }
}

impl MatchTimingTotals {
    fn log(&self) {
        for (phase, name) in [
            "coordinate copy",
            "forward coordinate sort",
            "forward LIS",
            "reverse coordinate transform",
            "reverse coordinate sort",
            "reverse LIS",
        ]
        .iter()
        .enumerate()
        {
            // These are summed elapsed intervals, not CPU times or disjoint
            // portions of end-to-end wall time. Concurrent intervals overlap
            // and can include time when a worker was descheduled.
            log::info!(
                "Alleles timing: {name} accumulated-worker-wall={:.3}s, calls={}",
                self.elapsed_ns[phase].load(AtomicOrdering::Relaxed) as f64 / 1e9,
                self.calls[phase].load(AtomicOrdering::Relaxed),
            );
        }
    }
}

pub struct AllelesFasta {
    pub file: String,
    pub contigs: Vec<String>,
    pub contig_lengths: HashMap<String, u64>,
    pub split_regions: Option<String>,
}

#[derive(Debug, Clone, Copy)]
pub struct AllelesOptions {
    pub k: usize,
    pub w: usize,
    pub trim_length: usize,
    pub min_similarity: f64,
    pub max_occurrence: usize,
    pub min_chain: usize,
    pub diff_threshold: f64,
}

impl Default for AllelesOptions {
    fn default() -> Self {
        Self {
            k: 19,
            w: 19,
            trim_length: 0,
            min_similarity: 0.85,
            max_occurrence: 100,
            min_chain: 5,
            diff_threshold: 0.1,
        }
    }
}

impl BaseTable for AllelesFasta {
    fn new(name: &String) -> AllelesFasta {
        AllelesFasta {
            file: name.clone(),
            contigs: Vec::new(),
            contig_lengths: HashMap::new(),
            split_regions: None,
        }
    }

    fn file_name(&self) -> Cow<'_, str> {
        let path = Path::new(&self.file);
        path.file_name().expect("REASON").to_string_lossy()
    }

    fn prefix(&self) -> String {
        let binding = self.file_name().to_string();
        let file_path = Path::new(&binding);
        let file_prefix = file_path.file_stem().unwrap().to_str().unwrap();

        (*file_prefix).to_string()
    }
}

impl AllelesFasta {
    pub fn set_split_regions(&mut self, split_regions: Option<String>) {
        self.split_regions = split_regions;
    }

    fn format_allele_table_similarity(record: &MatchRecord) -> String {
        // Match PartigRecords.to_alleletable(): partig first serializes the
        // core similarity with %.6f, then CPhasing raises it to either
        // directional shared-minimizer fraction (capped at one), and finally
        // writes four decimal places without insignificant trailing zeroes.
        let core_similarity = (record.similarity * 1_000_000.0).round() / 1_000_000.0;
        let similarity1 = f64::from(record.mz_shared) / f64::from(record.mz1);
        let similarity2 = f64::from(record.mz_shared) / f64::from(record.mz2);
        let similarity = core_similarity.max(similarity1).max(similarity2).min(1.0);
        let mut formatted = format!("{similarity:.4}");
        while formatted.ends_with('0') {
            formatted.pop();
        }
        if formatted.ends_with('.') {
            formatted.push('0');
        }
        formatted
    }

    fn commit_sequence_metadata(&mut self, mut metadata: Vec<SequenceMetadata>) -> anyResult<()> {
        metadata.sort_unstable_by_key(|record| record.rid);
        for (expected_rid, record) in metadata.iter().enumerate() {
            anyhow::ensure!(
                record.rid as usize == expected_rid,
                "internal FASTA record ordering error: expected rid {expected_rid}, found {}",
                record.rid
            );
        }

        let mut contigs = Vec::with_capacity(metadata.len());
        let mut contig_lengths = HashMap::with_capacity(metadata.len());
        for record in metadata {
            contig_lengths.insert(record.name.clone(), record.length);
            contigs.push(record.name);
        }
        self.contigs = contigs;
        self.contig_lengths = contig_lengths;
        Ok(())
    }

    pub fn seqs(&mut self, trim_length: usize) -> anyResult<Vec<Vec<u8>>> {
        let records = trimmed_fasta_records(&self.file, trim_length)
            .collect::<anyResult<Vec<TrimmedSequence>>>()?;
        let metadata = records
            .iter()
            .map(|record| SequenceMetadata {
                rid: record.rid,
                name: record.name.clone(),
                length: record.trimmed_length() as u64,
            })
            .collect();
        self.commit_sequence_metadata(metadata)?;
        Ok(records
            .into_iter()
            .map(TrimmedSequence::into_trimmed_sequence)
            .collect())
    }

    fn collect_minimizers(
        &mut self,
        k: usize,
        w: usize,
        trim_length: usize,
    ) -> anyResult<MinimizerStorage> {
        // `par_bridge` keeps FASTA parsing sequential while allowing the other
        // workers to sketch records already read. It uses the existing Rayon
        // pool, so this pipeline neither creates another worker pool nor queues
        // the complete FASTA in memory.
        let records: Box<dyn Iterator<Item = anyResult<TrimmedSequence>> + Send> =
            match self.split_regions.as_deref() {
                Some(regions_file) => {
                    Box::new(split_fasta_records(&self.file, regions_file, trim_length)?)
                }
                None => Box::new(trimmed_fasta_records(&self.file, trim_length)),
            };
        let accumulator = records
            .par_bridge()
            .map(|record| -> anyResult<SketchedSequence> {
                let record = record?;
                let length = record.trimmed_length() as u64;
                let minimizers = if use_32bit_minimizer_coordinates(&[length], 1) {
                    MinimizerStorage::U32(sketch32(record.trimmed_sequence(), record.rid, k, w))
                } else {
                    MinimizerStorage::U64(sketch(record.trimmed_sequence(), record.rid, k, w))
                };
                Ok(SketchedSequence {
                    metadata: SequenceMetadata {
                        rid: record.rid,
                        name: record.name,
                        length,
                    },
                    minimizers,
                })
            })
            .try_fold(SketchBlocks::default, |mut blocks, record| {
                blocks.push(record?, k);
                Ok::<SketchBlocks, anyhow::Error>(blocks)
            })
            .try_reduce(SketchBlocks::default, |left, right| Ok(left.merge(right)))?;
        let (metadata, batches) = accumulator.finish();
        let sequence_count = metadata.len();
        let mut minimizers = MinimizerStorage::concatenate(batches, k);
        log::info!("Load `{sequence_count}` sequences.");
        if minimizers.is_compact() {
            log::info!("Use 16-byte minimizers with 32-bit coordinates.");
        } else {
            log::info!("Use 24-byte minimizers with 64-bit coordinates.");
        }
        log::info!("Collected {} minimizers.", minimizers.len());
        let sort_start = Instant::now();
        minimizers.par_sort_unstable();
        log::info!(
            "Alleles timing: minimizer sort wall={:.3}s",
            sort_start.elapsed().as_secs_f64(),
        );
        self.commit_sequence_metadata(metadata)?;
        Ok(minimizers)
    }

    fn generate_canonical_anchors<M, A, F>(
        minimizers: &[M],
        ranges: &[Range<usize>],
        lengths: &[u64],
        k: usize,
        make_anchor: F,
    ) -> Vec<A>
    where
        M: MinimizerRecord,
        A: Copy + Send,
        F: Fn(u32, u64, u32, u64, u8) -> A + Send + Sync,
    {
        let count_start = Instant::now();
        // Count per batch rather than per group: large assemblies can contain
        // tens of millions of groups. Keep scheduling/offset metadata bounded
        // to one entry per batch, while retaining parallelism on small inputs.
        let batch_size = ranges
            .len()
            .div_ceil(rayon::current_num_threads().saturating_mul(8).max(1))
            .clamp(1, 1024);
        let counts: Vec<usize> = ranges
            .par_chunks(batch_size)
            .map_init(
                || vec![0usize; lengths.len()],
                |occurrences, batch| {
                    batch.iter().fold(0usize, |count, range| {
                        count
                            .checked_add(count_cross_contig_pairs(
                                &minimizers[range.clone()],
                                occurrences,
                            ))
                            .expect("anchor count exceeds addressable memory")
                    })
                },
            )
            .collect();
        let total = counts
            .iter()
            .try_fold(0usize, |sum, &count| sum.checked_add(count))
            .expect("anchor count exceeds addressable memory");
        log::info!(
            "Alleles timing: anchor counting wall={:.3}s",
            count_start.elapsed().as_secs_f64(),
        );
        if total == 0 {
            log::info!("Alleles timing: anchor generation wall=0.000s (no anchors)");
            return Vec::new();
        }
        // Include allocation, output partitioning and filling in generation.
        let generation_start = Instant::now();
        let mut anchors = Vec::<A>::with_capacity(total);
        let mut remaining = anchors.spare_capacity_mut();
        let jobs: Vec<_> = ranges
            .chunks(batch_size)
            .zip(counts)
            .map(|(batch, count)| {
                let (output, rest) = std::mem::take(&mut remaining).split_at_mut(count);
                remaining = rest;
                (batch, output)
            })
            .collect();
        jobs.into_par_iter().for_each(|(batch, output)| {
            let mut written = 0;
            for range in batch {
                let group = &minimizers[range.clone()];
                for (i, left) in group.iter().enumerate() {
                    for right in &group[i + 1..] {
                        if left.rid() == right.rid() {
                            continue;
                        }
                        let rev = left.rev() ^ right.rev();
                        let (source, target) = if left.rid() < right.rid() {
                            (left, right)
                        } else {
                            (right, left)
                        };
                        let target_pos = if rev == 1 {
                            lengths[target.rid() as usize] - (target.pos() + 1 - k as u64) - 1
                        } else {
                            target.pos()
                        };
                        output[written].write(make_anchor(
                            source.rid(),
                            source.pos(),
                            target.rid(),
                            target_pos,
                            rev,
                        ));
                        written += 1;
                    }
                }
            }
            assert_eq!(
                written,
                output.len(),
                "anchor batch count changed during generation"
            );
        });
        // SAFETY: safe, disjoint spare-capacity slices cover the first `total`
        // slots. Each job initializes its entire slice and checks its count.
        // Rayon joins all jobs before this point. A is Copy, so a panic before
        // set_len neither exposes uninitialized values nor leaks destructors.
        unsafe { anchors.set_len(total) };
        log::info!(
            "Alleles timing: anchor generation wall={:.3}s",
            generation_start.elapsed().as_secs_f64(),
        );
        anchors
    }

    fn generate_bucketed_anchors<M, A, F>(
        minimizers: &[M],
        ranges: &[Range<usize>],
        lengths: &[u64],
        k: usize,
        make_anchor: F,
    ) -> (Vec<A>, Vec<usize>)
    where
        M: MinimizerRecord,
        A: Copy + Send,
        F: Fn(u32, u64, u32, u64, u8) -> A + Send + Sync,
    {
        if ranges.len() < 4096 {
            let anchors = Self::generate_canonical_anchors(minimizers, ranges, lengths, k, make_anchor);
            let sizes = vec![anchors.len()];
            return (anchors, sizes);
        }
        let count_start = Instant::now();
        let source_bits = usize::BITS - lengths.len().saturating_sub(1).leading_zeros();
        let source_shift = source_bits.saturating_sub(ANCHOR_SOURCE_BUCKET_BITS);
        let bucket_count = lengths.len().div_ceil(1usize << source_shift);
        // At most 4096 rows of at most 1024 bucket counts (32 MiB), independent
        // of the number of anchors. Keep enough records per scatter job to
        // amortize flushing partial buffers and scheduling.
        let batch_size = ranges.len().div_ceil(4096).max(1024);
        let mut offsets: Vec<Vec<usize>> = ranges.par_chunks(batch_size).map_init(
            Vec::<u32>::new,
            |ids, batch| {
                let mut counts = vec![0usize; bucket_count];
                for range in batch {
                    ids.clear();
                    ids.extend(minimizers[range.clone()].iter().map(MinimizerRecord::rid));
                    ids.sort_unstable();
                    let mut start = 0;
                    while start < ids.len() {
                        let rid = ids[start];
                        let mut end = start + 1;
                        while end < ids.len() && ids[end] == rid {
                            end += 1;
                        }
                        // All partners after this run have larger contig IDs.
                        // Same-contig pairs are excluded, without enumeration.
                        let pairs = (end - start).checked_mul(ids.len() - end)
                            .expect("anchor count exceeds addressable memory");
                        let count = &mut counts[rid as usize >> source_shift];
                        *count = count.checked_add(pairs)
                            .expect("anchor count exceeds addressable memory");
                        start = end;
                    }
                }
                counts
            },
        ).collect();
        let mut sizes = vec![0usize; bucket_count];
        let mut ends = vec![0usize; bucket_count];
        let mut total = 0usize;
        for bucket in 0..bucket_count {
            let start = total;
            for row in &mut offsets {
                let count = row[bucket];
                row[bucket] = total;
                total = total.checked_add(count)
                    .expect("anchor count exceeds addressable memory");
            }
            sizes[bucket] = total - start;
            ends[bucket] = total;
        }
        log::info!("Alleles timing: anchor counting wall={:.3}s", count_start.elapsed().as_secs_f64());
        if total == 0 {
            log::info!("Alleles timing: anchor generation wall=0.000s (no anchors)");
            return (Vec::new(), Vec::new());
        }
        let generation_start = Instant::now();
        let mut anchors = Vec::<A>::with_capacity(total);
        let output_address = anchors.as_mut_ptr() as usize;
        (0..offsets.len()).into_par_iter().for_each_init(
            || (0..bucket_count).map(|_| Vec::<A>::with_capacity(ANCHOR_SCATTER_BUFFER)).collect::<Vec<_>>(),
            |buffers, batch| {
                let mut cursors = offsets[batch].clone();
                let output_ends = offsets.get(batch + 1).unwrap_or(&ends);
                let mut flush = |bucket: usize, buffer: &mut Vec<A>| {
                    let next = cursors[bucket].checked_add(buffer.len())
                        .expect("anchor write offset exceeds addressable memory");
                    assert!(next <= output_ends[bucket], "anchor bucket count changed during generation");
                    // SAFETY: the count prefix sums give each (batch, bucket)
                    // an exclusive subrange in anchors' spare capacity. The
                    // bound check precedes writes; buffers are disjoint owned
                    // allocations. Rayon joins before anchors becomes visible.
                    unsafe {
                        std::ptr::copy_nonoverlapping(
                            buffer.as_ptr(),
                            (output_address as *mut A).add(cursors[bucket]),
                            buffer.len(),
                        );
                    }
                    cursors[bucket] = next;
                    buffer.clear();
                };
                let start = batch * batch_size;
                for range in &ranges[start..(start + batch_size).min(ranges.len())] {
                    let group = &minimizers[range.clone()];
                    for (i, left) in group.iter().enumerate() {
                        for right in &group[i + 1..] {
                            if left.rid() == right.rid() {
                                continue;
                            }
                            let rev = left.rev() ^ right.rev();
                            let (source, target) = if left.rid() < right.rid() { (left, right) } else { (right, left) };
                            let target_pos = if rev == 1 {
                                lengths[target.rid() as usize] - (target.pos() + 1 - k as u64) - 1
                            } else {
                                target.pos()
                            };
                            let bucket = source.rid() as usize >> source_shift;
                            let buffer = &mut buffers[bucket];
                            buffer.push(make_anchor(source.rid(), source.pos(), target.rid(), target_pos, rev));
                            if buffer.len() == ANCHOR_SCATTER_BUFFER {
                                flush(bucket, buffer);
                            }
                        }
                    }
                }
                for (bucket, buffer) in buffers.iter_mut().enumerate() {
                    flush(bucket, buffer);
                }
                drop(flush);
                assert_eq!(&cursors, output_ends, "anchor bucket count changed during generation");
            },
        );
        // SAFETY: every exclusive bucket segment has been filled exactly, and
        // all workers have joined. A is Copy; on panic the vector stays empty.
        unsafe { anchors.set_len(total) };
        log::info!("Alleles timing: anchor generation wall={:.3}s", generation_start.elapsed().as_secs_f64());
        log::info!("Partitioned anchors into {} source buckets (largest {} anchors).", sizes.len(), sizes.iter().max().unwrap_or(&0));
        (anchors, sizes)
    }

    fn collect_anchors_for<M: MinimizerRecord>(
        &self,
        minimizers: Vec<M>,
        max_occurrence: usize,
        k: usize,
    ) -> anyResult<(AnchorStorage, Vec<usize>, Vec<usize>)> {
        let group_start = Instant::now();
        let MinimizerGroups {
            ranges,
            unique_counts,
            considered_counts,
        } = group_minimizers(&minimizers, self.contigs.len(), max_occurrence);
        log::info!(
            "Alleles timing: minimizer grouping wall={:.3}s",
            group_start.elapsed().as_secs_f64(),
        );

        log::info!(
            "Collected {} non-repetitive minimizer groups.",
            ranges.len()
        );
        let lengths = self
            .contigs
            .iter()
            .map(|name| self.contig_lengths[name])
            .collect::<Vec<_>>();
        let (mut anchor, bucket_sizes) = if use_32bit_anchor_coordinates(&lengths) {
            log::info!("Use 32-bit anchor coordinates.");
            let (anchors, sizes) = Self::generate_bucketed_anchors(
                &minimizers, &ranges, &lengths, k, Anchor32::new,
            );
            (AnchorStorage::U32(anchors), sizes)
        } else {
            log::info!("Use 64-bit anchor coordinates.");
            let (anchors, sizes) = Self::generate_bucketed_anchors(
                &minimizers, &ranges, &lengths, k, Anchor::new,
            );
            (AnchorStorage::U64(anchors), sizes)
        };
        let release_start = Instant::now();
        drop(minimizers);
        log::info!(
            "Alleles timing: minimizer release wall={:.3}s",
            release_start.elapsed().as_secs_f64(),
        );

        let sort_start = Instant::now();
        match &mut anchor {
            AnchorStorage::U32(values) => sort_bucketed_anchor_keys(values, &bucket_sizes, lengths.len()),
            AnchorStorage::U64(values) => sort_bucketed_anchor_keys(values, &bucket_sizes, lengths.len()),
        }
        log::info!(
            "Alleles timing: anchor sort wall={:.3}s",
            sort_start.elapsed().as_secs_f64(),
        );
        log::info!("Collected {} canonical anchors.", anchor.len());
        Ok((anchor, unique_counts, considered_counts))
    }

    fn collect_anchors(
        &self,
        minimizers: MinimizerStorage,
        max_occurrence: usize,
        k: usize,
    ) -> anyResult<(AnchorStorage, Vec<usize>, Vec<usize>)> {
        match minimizers {
            MinimizerStorage::U32(minimizers) => {
                self.collect_anchors_for(minimizers, max_occurrence, k)
            }
            MinimizerStorage::U64(minimizers) => {
                self.collect_anchors_for(minimizers, max_occurrence, k)
            }
        }
    }

    // longest increasing sequences
    pub fn lis<'a>(&'a self, anchor: &'a Vec<&Anchor>) -> usize {
        let n = anchor.len();
        let mut dp: Vec<usize> = vec![1; n];
        for i in 0..n {
            for j in 0..i {
                if anchor[i].pos2 > anchor[j].pos2 {
                    dp[i] = dp[i].max(dp[j] + 1);
                }
            }
        }

        dp.into_iter().max().unwrap()
    }

    // https://rosettacode.org/wiki/Longest_increasing_subsequence
    fn lis_optimized<P: MatchPosition>(positions: &[P], tails: &mut Vec<u64>) -> usize {
        tails.clear();
        if tails.capacity() < positions.len() {
            tails.reserve(positions.len() - tails.capacity());
        }
        for &point in positions {
            let position = point.target();
            let mut lo = 0;
            let mut hi = tails.len();
            while lo < hi {
                let mid = (lo + hi) / 2;
                if tails[mid] < position {
                    lo = mid + 1;
                } else {
                    hi = mid;
                }
            }
            if lo == tails.len() {
                tails.push(position);
            } else {
                tails[lo] = position;
            }
        }
        tails.len()
    }

    fn calculate_simularity<A: AnchorRecord>(
        &self,
        anchor: &[A],
        contig_minimizer_counts: &[usize],
        k: usize,
        min_chain: usize,
        min_sim: f64,
    ) -> Vec<MatchRecord> {
        let scan_start = Instant::now();
        let ranges = candidate_anchor_ranges(anchor, contig_minimizer_counts, k, min_chain, min_sim);
        log::info!(
            "Alleles timing: candidate scan wall={:.3}s, candidates={}",
            scan_start.elapsed().as_secs_f64(),
            ranges.iter().map(Vec::len).sum::<usize>(),
        );
        let matching_start = Instant::now();
        let detailed_timing = std::env::var_os("CPHASING_ALLELES_TIMING")
            .is_some_and(|value| value == "1");
        let timing_totals = MatchTimingTotals::default();

        let lengths = self
            .contigs
            .iter()
            .map(|name| self.contig_lengths[name])
            .collect::<Vec<_>>();
        let res = ranges
            .par_iter()
            .flat_map(|batch| batch.par_iter())
            .map_init(
                || (
                    Vec::<A::Position>::new(),
                    Vec::<u64>::new(),
                    LocalMatchTiming::new(detailed_timing.then_some(&timing_totals)),
                ),
                |(positions, tails, timing), range| {
                    let phase_start = timing.start();
                    positions.clear();
                    positions.extend(
                        anchor[range.clone()]
                            .iter()
                            .map(|item| A::Position::from_positions(item.pos1(), item.pos2())),
                    );
                    timing.record(MatchPhase::CoordinateCopy, phase_start);
                    let phase_start = timing.start();
                    positions.sort_unstable();
                    timing.record(MatchPhase::ForwardSort, phase_start);
                    let phase_start = timing.start();
                    let forward_m = Self::lis_optimized(positions, tails);
                    timing.record(MatchPhase::ForwardLis, phase_start);
                    let first = &anchor[range.start];
                    let rid1 = key_rid1(first.key());
                    let rid2 = key_rid2(first.key());
                    let rev = key_rev(first.key());
                    let n1 = contig_minimizer_counts[rid1 as usize];
                    let n2 = contig_minimizer_counts[rid2 as usize];

                    let forward_similarity =
                        (2.0 * forward_m as f64 / (n1 + n2) as f64).powf(1.0 / k as f64);
                    let forward = if forward_m >= min_chain && forward_similarity >= min_sim {
                        MatchRecord {
                            rid1,
                            rid2,
                            rev,
                            mz1: n1 as u32,
                            mz2: n2 as u32,
                            mz_shared: forward_m as u32,
                            similarity: forward_similarity,
                        }
                    } else {
                        // The legacy symmetry pass discarded a directional
                        // match unless its reverse direction also passed.
                        return [None, None];
                    };

                    let phase_start = timing.start();
                    if rev == 0 {
                        for point in positions.iter_mut() {
                            *point = A::Position::from_positions(point.target(), point.source());
                        }
                    } else {
                        let length1 = lengths[rid1 as usize];
                        let length2 = lengths[rid2 as usize];
                        let span = k as u64;
                        for point in positions.iter_mut() {
                            let target = length2 - (point.target() + 1 - span) - 1;
                            let reverse_source = length1 - (point.source() + 1 - span) - 1;
                            *point = A::Position::from_positions(target, reverse_source);
                        }
                    }
                    timing.record(MatchPhase::ReverseCoordinates, phase_start);
                    let phase_start = timing.start();
                    positions.sort_unstable();
                    timing.record(MatchPhase::ReverseSort, phase_start);
                    let phase_start = timing.start();
                    let reverse_m = Self::lis_optimized(positions, tails);
                    timing.record(MatchPhase::ReverseLis, phase_start);
                    let reverse_similarity =
                        (2.0 * reverse_m as f64 / (n1 + n2) as f64).powf(1.0 / k as f64);
                    if reverse_m >= min_chain && reverse_similarity >= min_sim {
                        [
                            Some(forward),
                            Some(MatchRecord {
                                rid1: rid2,
                                rid2: rid1,
                                rev,
                                mz1: n2 as u32,
                                mz2: n1 as u32,
                                mz_shared: reverse_m as u32,
                                similarity: reverse_similarity,
                            }),
                        ]
                    } else {
                        [None, None]
                    }
                },
            )
            .flat_map_iter(|records| records.into_iter().flatten())
            .collect::<Vec<MatchRecord>>();

        log::info!(
            "Alleles timing: matching wall={:.3}s",
            matching_start.elapsed().as_secs_f64(),
        );
        if detailed_timing {
            timing_totals.log();
        }
        log::info!("Collected {} matches.", res.len());

        res
    }

    fn filter_matches(matches: &mut Vec<MatchRecord>, min_chain: usize, diff_threshold: f64) {
        matches.par_sort_unstable();
        let mut keep = vec![false; matches.len()];
        let mut rid_ranges = matches
            .last()
            .map(|record| vec![0..0; record.rid1 as usize + 1])
            .unwrap_or_default();
        let mut start = 0;
        while start < matches.len() {
            let rid = matches[start].rid1;
            let mut end = start + 1;
            while end < matches.len() && matches[end].rid1 == rid {
                end += 1;
            }
            let max_shared = matches[start..end]
                .iter()
                .map(|record| record.mz_shared)
                .max()
                .unwrap_or(0);
            for index in start..end {
                let shared = matches[index].mz_shared;
                keep[index] = f64::from(shared) >= f64::from(max_shared) * diff_threshold
                    || shared.saturating_add(min_chain as u32) >= max_shared;
            }
            let mut index = start + 1;
            while index < end {
                if matches[index].rid2 == matches[index - 1].rid2 {
                    if matches[index].mz_shared > matches[index - 1].mz_shared {
                        keep[index - 1] = false;
                    } else {
                        keep[index] = false;
                    }
                }
                index += 1;
            }
            rid_ranges[rid as usize] = start..end;
            start = end;
        }

        for i in 0..matches.len() {
            if !keep[i] {
                continue;
            }
            let record = matches[i];
            let Some(range) = rid_ranges.get(record.rid2 as usize) else {
                keep[i] = false;
                continue;
            };
            let reverse = matches[range.clone()].binary_search_by(|candidate| {
                candidate
                    .rid2
                    .cmp(&record.rid1)
                    .then(candidate.rev.cmp(&record.rev))
            });
            if let Ok(offset) = reverse {
                keep[range.start + offset] = true;
            } else {
                // Preserve the old final symmetry pass defensively if a
                // caller ever provides an unpaired input.
                keep[i] = false;
            }
        }
        let mut cursor = 0;
        matches.retain(|_| {
            let retain = keep[cursor];
            cursor += 1;
            retain
        });
    }

    pub fn run(&mut self, k: usize, w: usize, m: f64, output: &String) {
        let options = AllelesOptions {
            k,
            w,
            min_similarity: m,
            ..AllelesOptions::default()
        };
        self.run_with_options(options, output).unwrap();
    }

    pub fn run_with_options(&mut self, options: AllelesOptions, output: &str) -> anyResult<()> {
        anyhow::ensure!(
            (1..=63).contains(&options.k),
            "k-mer size must be between 1 and 63"
        );
        anyhow::ensure!(
            (1..256).contains(&options.w),
            "window size must be between 1 and 255"
        );
        anyhow::ensure!(
            options.max_occurrence >= 2,
            "maximum occurrence must be at least 2"
        );
        anyhow::ensure!(
            options.min_chain > 0,
            "minimum chain length must be positive"
        );
        anyhow::ensure!(
            (0.0..=1.0).contains(&options.min_similarity),
            "minimum similarity must be between 0 and 1"
        );
        anyhow::ensure!(
            (0.0..=1.0).contains(&options.diff_threshold),
            "difference threshold must be between 0 and 1"
        );

        let start = std::time::Instant::now();
        let minimizers = self.collect_minimizers(options.k, options.w, options.trim_length)?;

        let (anchor, unique_counts, considered_counts) =
            self.collect_anchors(minimizers, options.max_occurrence, options.k)?;

        let mut matches = match &anchor {
            AnchorStorage::U32(anchor) => self.calculate_simularity(
                anchor,
                &considered_counts,
                options.k,
                options.min_chain,
                options.min_similarity,
            ),
            AnchorStorage::U64(anchor) => self.calculate_simularity(
                anchor,
                &considered_counts,
                options.k,
                options.min_chain,
                options.min_similarity,
            ),
        };
        drop(anchor);
        Self::filter_matches(&mut matches, options.min_chain, options.diff_threshold);
        matches.par_sort_unstable();

        let mut writer = common_writer(output);

        for (rid, contig) in self.contigs.iter().enumerate() {
            writeln!(
                writer,
                "#{} {} {} {}",
                contig, self.contig_lengths[contig], considered_counts[rid], unique_counts[rid]
            )?;
        }

        for (i, record) in matches.iter().enumerate() {
            let contig1 = self.contigs.get(record.rid1 as usize).unwrap();
            let contig2 = self.contigs.get(record.rid2 as usize).unwrap();
            let strand = if record.rev == 1 { "-1" } else { "1" };
            let similarity = Self::format_allele_table_similarity(record);
            writer.write_all(
                format!(
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                    i + 1,
                    i + 1,
                    contig1,
                    contig2,
                    record.mz1,
                    record.mz2,
                    record.mz_shared,
                    similarity,
                    strand
                )
                .as_bytes(),
            )?;
        }
        writer.flush()?;
        log::info!("Successful output allele table to `{}`.", output);
        log::info!(
            "Allele detection finished in {:.3}s.",
            start.elapsed().as_secs_f64()
        );
        Ok(())
    }
}

#[cfg(test)]
mod compact_alleles_tests {
    use super::*;

    #[test]
    fn linear_pair_count_matches_enumeration_and_reuses_counters() {
        fn check<M: MinimizerRecord>(offset: u64) {
            let mut occurrences = vec![0; 257];
            for length in [0, 1, 2, 3, 17, 64, 257] {
                for distinct in [1, 2, 7, 257] {
                    let group: Vec<M> = (0..length)
                        .map(|i| M::from_parts(7, (i * 31 % distinct) as u32,
                            offset + i as u64 + 19, (i % 2) as u8, 19))
                        .collect();
                    let expected: usize = group.iter().enumerate()
                        .map(|(i, left)| group[i + 1..].iter()
                            .filter(|right| left.rid() != right.rid()).count())
                        .sum();
                    assert_eq!(count_cross_contig_pairs(&group, &mut occurrences), expected);
                    assert!(occurrences.iter().all(|&count| count == 0));
                }
            }
            let group: Vec<M> = (0..200_000)
                .map(|i| M::from_parts(7, (i % 2) as u32,
                    offset + i as u64 + 19, 0, 19))
                .collect();
            assert_eq!(count_cross_contig_pairs(&group, &mut occurrences), 10_000_000_000);
            assert!(occurrences.iter().all(|&count| count == 0));
        }
        check::<MinimizerData32>(0);
        check::<MinimizerData>(u64::from(u32::MAX) + 1);
    }

    #[test]
    fn parallel_minimizer_groups_match_serial_boundaries_and_counts() {
        fn check<M: MinimizerRecord>(offset: u64) {
            let sizes = [1, MINIMIZER_SCAN_CHUNK - 2, 3, 1,
                2 * MINIMIZER_SCAN_CHUNK + 5, 2, 3, 4, 1];
            let mut records = Vec::<M>::new();
            for (hash, length) in sizes.into_iter().enumerate() {
                records.extend((0..length).map(|i| M::from_parts(
                    hash as u64, ((i * 7 + hash) % 11) as u32,
                    offset + i as u64 + 19, (i % 2) as u8, 19)));
            }
            for threads in [1, 4] {
                rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap()
                    .install(|| {
                        for max_occurrence in [2, 3, 4, MINIMIZER_SCAN_CHUNK, usize::MAX] {
                            // Independent serial reference retains the original
                            // group scan and inclusive occurrence threshold.
                            let mut ranges = Vec::new();
                            let mut unique = vec![0; 11];
                            let mut considered = vec![0; 11];
                            let mut start = 0;
                            while start < records.len() {
                                let mut end = start + 1;
                                while end < records.len() &&
                                    records[end].minimizer() == records[start].minimizer() {
                                    end += 1;
                                }
                                if end - start == 1 {
                                    unique[records[start].rid() as usize] += 1;
                                } else if end - start <= max_occurrence {
                                    ranges.push(start..end);
                                    for record in &records[start..end] {
                                        considered[record.rid() as usize] += 1;
                                    }
                                }
                                start = end;
                            }
                            let actual = group_minimizers(&records, 11, max_occurrence);
                            assert_eq!(actual.ranges, ranges);
                            assert_eq!(actual.unique_counts, unique);
                            assert_eq!(actual.considered_counts, considered);
                        }
                        let empty = group_minimizers::<M>(&[], 0, 2);
                        assert!(empty.ranges.is_empty());
                        assert!(empty.unique_counts.is_empty());
                        assert!(empty.considered_counts.is_empty());
                        let whole = vec![M::from_parts(1, 0, offset + 19, 0, 19);
                            2 * MINIMIZER_SCAN_CHUNK];
                        let actual = group_minimizers(&whole, 1, whole.len());
                        assert_eq!(actual.ranges, vec![0..whole.len()]);
                        assert_eq!(actual.considered_counts, vec![whole.len()]);
                        assert_eq!(actual.unique_counts, vec![0]);
                        let rejected = group_minimizers(&whole, 1, whole.len() - 1);
                        assert!(rejected.ranges.is_empty());
                        assert_eq!(rejected.considered_counts, vec![0]);
                    });
            }
        }
        check::<MinimizerData32>(0);
        check::<MinimizerData>(u64::from(u32::MAX) + 1);
    }

    #[test]
    fn parallel_candidate_ranges_preserve_cross_chunk_groups_and_thresholds() {
        let sizes = [1, ANCHOR_SCAN_CHUNK - 2, 3, 2 * ANCHOR_SCAN_CHUNK + 7, 17];
        let mut anchors = Vec::new();
        let mut expected = Vec::new();
        for (i, len) in sizes.into_iter().enumerate() {
            let start = anchors.len();
            anchors.extend(std::iter::repeat_n(
                Anchor32 {
                    key: anchor_key(0, i as u32 + 1, 0),
                    pos1: 0,
                    pos2: 0,
                },
                len,
            ));
            expected.push(start..anchors.len());
        }
        let counts = vec![100; 6];
        for threads in [1, 4] {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| {
                    let actual: Vec<_> = candidate_anchor_ranges(&anchors, &counts, 19, 1, 0.0)
                        .into_iter()
                        .flatten()
                        .collect();
                    assert_eq!(actual, expected);
                    let actual: Vec<_> = candidate_anchor_ranges(&anchors, &counts, 19, 3, 0.0)
                        .into_iter()
                        .flatten()
                        .collect();
                    assert_eq!(
                        actual,
                        expected
                            .iter()
                            .filter(|r| r.len() >= 3)
                            .cloned()
                            .collect::<Vec<_>>()
                    );
                    assert!(candidate_anchor_ranges::<Anchor32>(&[], &[], 19, 1, 0.0).is_empty());
                });
        }
        let wide = vec![
            Anchor {
                key: anchor_key(0, 1, 1),
                pos1: u32::MAX as u64 + 5,
                pos2: u32::MAX as u64 + 9
            };
            10
        ];
        let boundary = (2.0_f64 * 10.0 / 200.0).powf(1.0 / 19.0);
        for (threshold, keep) in [
            (0.0, true),
            (boundary, true),
            (f64::from_bits(boundary.to_bits() + 1), false),
            (1.0, false),
        ] {
            let actual: Vec<_> = candidate_anchor_ranges(&wide, &[100, 100], 19, 5, threshold)
                .into_iter()
                .flatten()
                .collect();
            assert_eq!(actual, if keep { vec![0..10] } else { vec![] });
        }
        let whole = vec![
            Anchor32 {
                key: anchor_key(0, 1, 0),
                pos1: 0,
                pos2: 0
            };
            2 * ANCHOR_SCAN_CHUNK
        ];
        assert_eq!(
            candidate_anchor_ranges(&whole, &[100, 100], 19, 1, 0.0)
                .into_iter()
                .flatten()
                .collect::<Vec<_>>(),
            vec![0..whole.len()]
        );
    }

    #[test]
    fn minimizer_bucket_sort_preserves_hash_order_and_payloads() {
        for threads in [1, 4] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            pool.install(|| {
                for len in [
                    0,
                    1,
                    RADIX_MIN_LENGTH - 1,
                    RADIX_MIN_LENGTH,
                    RADIX_MIN_LENGTH + 17,
                ] {
                    for mode in 0..5 {
                        let keys: Vec<u64> = (0..len)
                            .map(|i| match mode {
                                0 => 17,
                                1 => (i % 7) as u64,
                                2 => (i as u64).wrapping_mul(0x9e3779b97f4a7c15),
                                3 => {
                                    if i % 100 == 0 {
                                        u64::MAX
                                    } else {
                                        i as u64 % 3
                                    }
                                }
                                _ => u64::MAX - i as u64,
                            })
                            .collect();
                        fn check<M: MinimizerRecord>(keys: &[u64], offset: u64) {
                            let mut values: Vec<M> = keys
                                .iter()
                                .enumerate()
                                .map(|(i, &h)| {
                                    M::from_parts(h, i as u32, offset + i as u64, (i % 2) as u8, 19)
                                })
                                .collect();
                            let payload = |v: &M| (v.minimizer(), v.rid(), v.pos(), v.rev());
                            let mut expected: Vec<_> = values.iter().map(payload).collect();
                            expected.sort_unstable();
                            sort_minimizer_buckets(&mut values);
                            assert!(
                                values
                                    .windows(2)
                                    .all(|w| w[0].minimizer() <= w[1].minimizer())
                            );
                            let mut actual: Vec<_> = values.iter().map(payload).collect();
                            actual.sort_unstable();
                            assert_eq!(actual, expected);
                        }
                        check::<MinimizerData32>(&keys, 0);
                        check::<MinimizerData>(&keys, u32::MAX as u64 + 1);
                    }
                }
            });
        }
    }

    fn check_anchor_sort_reference<A: AnchorRecord>(mut values: Vec<A>) {
        let mut expected = values.clone();
        expected.sort_by_key(AnchorRecord::key);
        parallel_sort_anchor_keys(&mut values);
        let snapshot = |items: &[A]| {
            items
                .iter()
                .map(|a| (a.key(), a.pos1(), a.pos2()))
                .collect::<Vec<_>>()
        };
        assert!(values.windows(2).all(|pair| pair[0].key() <= pair[1].key()));
        let mut actual = snapshot(&values);
        let mut expected = snapshot(&expected);
        actual.sort_unstable();
        expected.sort_unstable();
        assert_eq!(actual, expected);
    }

    #[test]
    fn anchor_sort_preserves_keys_and_payloads() {
        // Zero through six active digits, nonadjacent digits, the top bit,
        // nonzero constant digits, and duplicate keys with distinct positions.
        let masks = [
            0,
            1,
            1 << 11,
            1 << 63,
            1 | (1 << 55),
            1 | (1 << 22) | (1 << 55),
            1 | (1 << 11) | (1 << 33) | (1 << 55),
            1 | (1 << 11) | (1 << 22) | (1 << 44) | (1 << 55),
            u64::MAX,
        ];
        for threads in [1, 4] {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| {
                    for mask in masks {
                        let mut state = 20260912u64;
                        let keys = (0..RADIX_MIN_LENGTH + 17)
                            .map(|_| {
                                state ^= state << 13;
                                state ^= state >> 7;
                                state ^= state << 17;
                                (state & mask) | !mask
                            })
                            .collect::<Vec<_>>();
                        check_anchor_sort_reference(
                            keys.iter()
                                .enumerate()
                                .map(|(i, &key)| Anchor32 {
                                    key,
                                    pos1: i as u32,
                                    pos2: (i * 3) as u32,
                                })
                                .collect(),
                        );
                        check_anchor_sort_reference(
                            keys.iter()
                                .enumerate()
                                .map(|(i, &key)| Anchor {
                                    key,
                                    pos1: u64::from(u32::MAX) + i as u64,
                                    pos2: u64::MAX - i as u64,
                                })
                                .collect(),
                        );
                    }
                });
        }
    }

    #[test]
    fn anchor_sort_boundaries_preserve_all_records() {
        for length in [
            0,
            1,
            RADIX_MIN_LENGTH - 1,
            RADIX_MIN_LENGTH,
            RADIX_MIN_LENGTH + 1,
        ] {
            check_anchor_sort_reference(
                (0..length)
                    .map(|i| Anchor32 {
                        key: ((length - i) % 97) as u64,
                        pos1: i as u32,
                        pos2: (length - i) as u32,
                    })
                    .collect(),
            );
        }
    }

    #[test]
    fn packed_match_positions_preserve_tuple_sort_and_lis() {
        fn reference_lis(positions: &[(u64, u64)]) -> usize {
            let mut lengths = vec![1; positions.len()];
            for i in 0..positions.len() {
                for j in 0..i {
                    if positions[j].1 < positions[i].1 {
                        lengths[i] = lengths[i].max(lengths[j] + 1);
                    }
                }
            }
            lengths.into_iter().max().unwrap_or(0)
        }
        let max = u64::from(u32::MAX);
        let mut tuples = vec![(0, 0), (max, max), (0, max), (max, 0),
            (7, 3), (7, 2), (7, 3), (2, 7), (3, 7)];
        let mut state = 20260914u64;
        for _ in 0..257 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            tuples.push((state >> 32, state & max));
        }
        let mut packed: Vec<_> = tuples.iter().map(|&(x, y)| u64::from_positions(x, y)).collect();
        tuples.sort_unstable();
        packed.sort_unstable();
        assert_eq!(packed.iter().map(|&p| (p.source(), p.target())).collect::<Vec<_>>(), tuples);
        let mut tails = Vec::new();
        assert_eq!(AllelesFasta::lis_optimized(&packed, &mut tails), reference_lis(&tuples));
        assert_eq!(AllelesFasta::lis_optimized(&tuples, &mut tails), reference_lis(&tuples));
        assert_eq!(AllelesFasta::lis_optimized::<u64>(&[], &mut tails), 0);
        // Compare forward and reverse-coordinate transformations, including
        // equal source coordinates, repeated points and boundary coordinates.
        let input = [(0, 0), (max - 1, max - 1), (0, max - 1), (max - 1, 0),
            (19, 23), (19, 23), (19, 24), (23, 19)];
        for rev in [false, true] {
            let mut expected: Vec<_> = input.iter().map(|&(x, y)| {
                if rev { (max - y - 1, max - x - 1) } else { (y, x) }
            }).collect();
            let mut packed: Vec<_> = input.iter().map(|&(x, y)| {
                let p = u64::from_positions(x, y);
                if rev {
                    u64::from_positions(max - p.target() - 1, max - p.source() - 1)
                } else {
                    u64::from_positions(p.target(), p.source())
                }
            }).collect();
            expected.sort_unstable();
            packed.sort_unstable();
            assert_eq!(packed.iter().map(|&p| (p.source(), p.target())).collect::<Vec<_>>(), expected);
            assert_eq!(AllelesFasta::lis_optimized(&packed, &mut tails), reference_lis(&expected));
        }
        let mut wide = vec![<(u64, u64)>::from_positions(max + 7, max + 3),
            <(u64, u64)>::from_positions(7, u64::MAX),
            <(u64, u64)>::from_positions(u64::MAX, u64::MAX)];
        wide.sort_unstable();
        assert_eq!(wide[0], (7, u64::MAX));
        assert_eq!(wide[1], (max + 7, max + 3));
        assert_eq!(AllelesFasta::lis_optimized(&wide, &mut tails), reference_lis(&wide));
    }

    #[test]
    fn bounded_anchor_radix_sort_preserves_keys_and_payloads() {
        fn check<A: AnchorRecord>(mut values: Vec<A>, target_bits: u32, limit: usize) {
            let payload = |v: &A| (v.key(), v.pos1(), v.pos2());
            let mut expected: Vec<_> = values.iter().map(payload).collect();
            expected.sort_unstable();
            sort_anchor_bucket(&mut values, target_bits, limit);
            assert!(values.windows(2).all(|w| w[0].key() <= w[1].key()));
            let mut actual: Vec<_> = values.iter().map(payload).collect();
            actual.sort_unstable();
            assert_eq!(actual, expected);
        }
        for target_bits in [1, 5, 15, 32] {
            let mask = (1u64 << (target_bits - 1)) - 1;
            for length in [0, 1, RADIX_MIN_LENGTH + 37, 4 * RADIX_MIN_LENGTH + 37] {
                for mode in 0..3 {
                    let mut state = 20260914u64;
                    let keys: Vec<_> = (0..length).map(|i| {
                        state ^= state << 13;
                        state ^= state >> 7;
                        state ^= state << 17;
                        let (source, target, rev) = match mode {
                            0 => (mask, mask, 1),
                            1 => (state & mask, (state >> 32) & mask, (i % 2) as u8),
                            _ => (mask, (i % 7) as u64 & mask, 0),
                        };
                        anchor_key(source as u32, target as u32, rev)
                    }).collect();
                    for limit in [0, ANCHOR_SORT_SCRATCH_BYTES] {
                        check(keys.iter().enumerate().map(|(i, &key)| Anchor32 {
                            key, pos1: i as u32, pos2: (length - i) as u32,
                        }).collect(), target_bits, limit);
                        check(keys.iter().enumerate().map(|(i, &key)| Anchor {
                            key, pos1: u64::from(u32::MAX) + i as u64,
                            pos2: u64::MAX - i as u64,
                        }).collect(), target_bits, limit);
                    }
                }
            }
        }
    }

    #[test]
    fn bucketed_anchor_generation_matches_unbucketed_pairs() {
        fn check<M, A, F>(offset: u64, make_anchor: F)
        where
            M: MinimizerRecord,
            A: AnchorRecord,
            F: Fn(u32, u64, u32, u64, u8) -> A + Send + Sync + Copy,
        {
            let lengths = vec![offset + 10000; 2049];
            let mut records = Vec::<M>::new();
            let mut ranges = Vec::new();
            for hash in 0..5000u64 {
                let start = records.len();
                for (i, rid) in [0, 0, 3, 17, 1024, 2048].into_iter().enumerate() {
                    let rid = if hash % 13 == 0 { 17 } else { rid };
                    records.push(M::from_parts(hash, rid, offset + 30 + i as u64,
                        (i % 2) as u8, 19));
                }
                ranges.push(start..records.len());
            }
            let payload = |v: &A| (v.key(), v.pos1(), v.pos2());
            let expected = AllelesFasta::generate_canonical_anchors(
                &records, &ranges, &lengths, 19, make_anchor,
            );
            let mut expected: Vec<_> = expected.iter().map(payload).collect();
            expected.sort_unstable();
            for threads in [1, 4] {
                rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap().install(|| {
                    let (mut anchors, sizes) = AllelesFasta::generate_bucketed_anchors(
                        &records, &ranges, &lengths, 19, make_anchor,
                    );
                    assert_eq!(sizes.iter().sum::<usize>(), anchors.len());
                    assert!(sizes.iter().any(|&size| size == 0));
                    sort_bucketed_anchor_keys(&mut anchors, &sizes, lengths.len());
                    assert!(anchors.windows(2).all(|w| w[0].key() <= w[1].key()));
                    let mut actual: Vec<_> = anchors.iter().map(payload).collect();
                    actual.sort_unstable();
                    assert_eq!(actual, expected);
                    let self_only = vec![0..2; 4096];
                    let (empty, sizes) = AllelesFasta::generate_bucketed_anchors(
                        &records, &self_only, &lengths, 19, make_anchor,
                    );
                    assert!(empty.is_empty());
                    assert!(sizes.is_empty());
                    let (empty, sizes) = AllelesFasta::generate_bucketed_anchors::<M, A, F>(
                        &[], &[], &lengths, 19, make_anchor,
                    );
                    assert!(empty.is_empty());
                    assert_eq!(sizes, vec![0]);
                });
            }
        }
        check::<MinimizerData32, Anchor32, _>(0, Anchor32::new);
        check::<MinimizerData, Anchor, _>(u64::from(u32::MAX) + 1, Anchor::new);
    }

    #[test]
    fn preallocated_anchors_match_serial_pairs_across_batches() {
        let k = 19usize;
        let lengths = vec![10_000u64; 8];
        let mut minimizers = Vec::new();
        let mut ranges = Vec::new();
        for hash in 0..2300u64 {
            let start = minimizers.len();
            let size = if hash % 31 == 0 {
                100
            } else {
                (hash % 9) as usize
            };
            for i in 0..size {
                let rid = if hash % 7 == 0 {
                    0
                } else {
                    ((i * 3 + hash as usize) % 8) as u32
                };
                minimizers.push(MinimizerData32::from_parts(
                    hash,
                    rid,
                    30 + i as u64 * 7,
                    (i % 2) as u8,
                    k as u8,
                ));
            }
            ranges.push(start..minimizers.len());
        }
        let reference = |lengths: &[u64]| {
            let mut expected = Vec::new();
            for range in &ranges {
                for i in range.clone() {
                    for j in i + 1..range.end {
                        let a = minimizers[i];
                        let b = minimizers[j];
                        if a.rid() == b.rid() {
                            continue;
                        }
                        let (a, b) = if a.rid() < b.rid() { (a, b) } else { (b, a) };
                        let rev = a.rev() ^ b.rev();
                        let pos2 = if rev == 0 {
                            b.pos()
                        } else {
                            lengths[b.rid() as usize] - b.pos() + k as u64 - 2
                        };
                        expected.push((anchor_key(a.rid(), b.rid(), rev), a.pos(), pos2));
                    }
                }
            }
            expected
        };
        for threads in [1, 4] {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| {
                    let anchors = AllelesFasta::generate_canonical_anchors(
                        &minimizers,
                        &ranges,
                        &lengths,
                        k,
                        Anchor32::new,
                    );
                    assert_eq!(
                        anchors
                            .iter()
                            .map(|a| (a.key, a.pos1 as u64, a.pos2 as u64))
                            .collect::<Vec<_>>(),
                        reference(&lengths)
                    );
                    let wide_lengths = vec![u64::from(u32::MAX) + 20_000; 8];
                    let anchors = AllelesFasta::generate_canonical_anchors(
                        &minimizers,
                        &ranges,
                        &wide_lengths,
                        k,
                        Anchor::new,
                    );
                    assert_eq!(
                        anchors
                            .iter()
                            .map(|a| (a.key, a.pos1, a.pos2))
                            .collect::<Vec<_>>(),
                        reference(&wide_lengths)
                    );
                    let empty: Vec<Anchor32> = AllelesFasta::generate_canonical_anchors(
                        &minimizers,
                        &[],
                        &lengths,
                        k,
                        Anchor32::new,
                    );
                    assert!(empty.is_empty());
                    let self_only = &ranges[31 * 7..31 * 7 + 1];
                    let empty: Vec<Anchor32> = AllelesFasta::generate_canonical_anchors(
                        &minimizers,
                        self_only,
                        &lengths,
                        k,
                        Anchor32::new,
                    );
                    assert!(empty.is_empty());
                });
        }
    }

    #[test]
    fn concatenated_minimizers_preserve_batches_and_wide_coordinates() {
        for threads in [1, 4] {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| {
                    let compact = || {
                        (0..2300)
                            .map(|batch| {
                                MinimizerStorage::U32(
                                    (0..batch % 13)
                                        .map(|i| {
                                            MinimizerData32::from_parts(
                                                (batch * 17 + i) as u64,
                                                batch as u32,
                                                i as u64 + 50,
                                                (i % 2) as u8,
                                                19,
                                            )
                                        })
                                        .collect(),
                                )
                            })
                            .collect::<Vec<_>>()
                    };
                    let logical = |batches: &[MinimizerStorage]| {
                        batches
                            .iter()
                            .flat_map(|batch| match batch {
                                MinimizerStorage::U32(v) => v
                                    .iter()
                                    .map(|x| (x.minimizer(), x.rid(), x.pos(), x.rev()))
                                    .collect::<Vec<_>>(),
                                MinimizerStorage::U64(v) => v
                                    .iter()
                                    .map(|x| (x.minimizer(), x.rid(), x.pos(), x.rev()))
                                    .collect::<Vec<_>>(),
                            })
                            .collect::<Vec<_>>()
                    };
                    let batches = compact();
                    let expected = logical(&batches);
                    let output = MinimizerStorage::concatenate(batches, 19);
                    assert!(output.is_compact());
                    assert_eq!(logical(&[output]), expected);
                    for wide_first in [false, true] {
                        let mut batches = compact();
                        let wide = MinimizerStorage::U64(vec![MinimizerData::from_parts(
                            17,
                            2500,
                            u64::from(u32::MAX) + 99,
                            1,
                            7,
                        )]);
                        batches.insert(if wide_first { 0 } else { batches.len() }, wide);
                        let expected = logical(&batches);
                        let output = MinimizerStorage::concatenate(batches, 19);
                        assert!(!output.is_compact());
                        if let MinimizerStorage::U64(values) = &output {
                            let wide = values.iter().find(|x| x.rid() == 2500).unwrap();
                            assert_eq!(
                                *wide,
                                MinimizerData::from_parts(17, 2500, u64::from(u32::MAX) + 99, 1, 7)
                            );
                        }
                        assert_eq!(logical(&[output]), expected);
                    }
                    assert_eq!(MinimizerStorage::concatenate(Vec::new(), 19).len(), 0);
                    let empty_wide = MinimizerStorage::concatenate(
                        vec![
                            MinimizerStorage::U32(Vec::new()),
                            MinimizerStorage::U64(Vec::new()),
                        ],
                        19,
                    );
                    assert!(!empty_wide.is_compact());
                    assert_eq!(empty_wide.len(), 0);
                });
        }
    }

    #[test]
    fn sketch_blocks_flush_at_target_and_keep_partial_wide_batch() {
        let record = |rid, minimizers| SketchedSequence {
            metadata: SequenceMetadata {
                rid,
                name: format!("s{rid}"),
                length: 100,
            },
            minimizers,
        };
        let item = MinimizerData32::from_parts(17, 0, 30, 0, 19);
        let mut left = SketchBlocks::default();
        left.push(
            record(
                0,
                MinimizerStorage::U32(vec![item; MINIMIZERS_PER_BLOCK - 1]),
            ),
            19,
        );
        assert!(left.batches.is_empty());
        left.push(record(1, MinimizerStorage::U32(vec![item])), 19);
        assert_eq!(left.batches.len(), 1);
        assert_eq!(left.batches[0].len(), MINIMIZERS_PER_BLOCK);
        assert!(left.pending.minimizers.is_none());
        let mut right = SketchBlocks::default();
        let wide = MinimizerData::from_parts(29, 2, u64::from(u32::MAX) + 50, 1, 19);
        right.push(record(2, MinimizerStorage::U64(vec![wide])), 19);
        let (mut metadata, batches) = left.merge(right).finish();
        metadata.sort_by_key(|record| record.rid);
        assert_eq!(
            metadata.iter().map(|r| r.name.as_str()).collect::<Vec<_>>(),
            ["s0", "s1", "s2"]
        );
        assert_eq!(batches.len(), 2);
        let output = MinimizerStorage::concatenate(batches, 19);
        let MinimizerStorage::U64(values) = output else {
            panic!("wide batch must promote result");
        };
        assert_eq!(values.len(), MINIMIZERS_PER_BLOCK + 1);
        assert_eq!(values.iter().filter(|x| **x == wide).count(), 1);
        assert_eq!(
            values.iter().filter(|x| x.minimizer() == 17).count(),
            MINIMIZERS_PER_BLOCK
        );
        let (metadata, batches) = SketchBlocks::default().finish();
        assert!(metadata.is_empty() && batches.is_empty());
    }

    fn alleles_with_lengths(lengths: &[u64]) -> AllelesFasta {
        let contigs = (0..lengths.len())
            .map(|index| format!("s{index}"))
            .collect::<Vec<_>>();
        let contig_lengths = contigs
            .iter()
            .cloned()
            .zip(lengths.iter().copied())
            .collect();
        AllelesFasta {
            file: String::new(),
            contigs,
            contig_lengths,
            split_regions: None,
        }
    }

    fn match_record(rid1: u32, rid2: u32, rev: u8, shared: u32) -> MatchRecord {
        MatchRecord {
            rid1,
            rid2,
            rev,
            mz1: 20,
            mz2: 20,
            mz_shared: shared,
            similarity: f64::from(shared) / 20.0,
        }
    }

    fn assert_symmetric(matches: &[MatchRecord]) {
        let keys = matches
            .iter()
            .map(|record| (record.rid1, record.rid2, record.rev))
            .collect::<HashSet<_>>();
        assert!(matches.iter().all(|record| keys.contains(&(
            record.rid2,
            record.rid1,
            record.rev
        ))));
    }

    #[test]
    fn compact_selector_and_wide_reverse_coordinate_preserve_boundaries() {
        let compact_limit = u64::from(u32::MAX) + 1;
        assert!(use_32bit_minimizer_coordinates(
            &[compact_limit],
            MAX_PACKED_CONTIGS
        ));
        assert!(!use_32bit_minimizer_coordinates(
            &[compact_limit],
            MAX_PACKED_CONTIGS + 1
        ));
        assert!(!use_32bit_minimizer_coordinates(&[compact_limit + 1], 1));

        let lengths = [100, compact_limit + 1];
        let alleles = alleles_with_lengths(&lengths);
        let minimizers = vec![
            MinimizerData::from_parts(7, 0, 18, 0, 19),
            MinimizerData::from_parts(7, 1, 18, 1, 19),
        ];
        let (anchors, _, considered) = alleles.collect_anchors_for(minimizers, 5, 19).unwrap();
        assert_eq!(considered, [1, 1]);
        let AnchorStorage::U64(anchors) = anchors else {
            panic!("a contig longer than 4 GiB must use wide anchors");
        };
        assert_eq!(anchors.len(), 1);
        assert_eq!(anchors[0].pos1, 18);
        assert_eq!(anchors[0].pos2, compact_limit);

        let boundary_alleles = alleles_with_lengths(&[100, compact_limit]);
        let compact = vec![
            MinimizerData32::from_parts(7, 0, 6, 0, 7),
            MinimizerData32::from_parts(7, 1, 6, 1, 7),
            MinimizerData32::from_parts(9, 0, 10, 0, 7),
            MinimizerData32::from_parts(9, 1, u32::MAX.into(), 1, 7),
        ];
        let (anchors, _, _) = boundary_alleles.collect_anchors_for(compact, 5, 7).unwrap();
        let AnchorStorage::U64(anchors) = anchors else {
            panic!("a 4 GiB contig requires wide anchors");
        };
        let positions = anchors
            .iter()
            .map(|anchor| (anchor.pos1, anchor.pos2))
            .collect::<HashSet<_>>();
        assert_eq!(
            positions,
            HashSet::from([(6, u64::from(u32::MAX)), (10, 6)])
        );
    }

    #[test]
    fn compact_batches_promote_losslessly_in_either_merge_order() {
        let compact = vec![
            MinimizerData32::from_parts(7, 0, 6, 0, 7),
            MinimizerData32::from_parts(11, 1, 9, 1, 7),
        ];
        let wide = vec![MinimizerData::from_parts(
            13,
            2,
            u64::from(u32::MAX) + 1,
            1,
            7,
        )];
        let snapshot = |storage: MinimizerStorage| {
            let MinimizerStorage::U64(values) = storage else {
                panic!("a mixed compact/wide merge must promote to wide storage");
            };
            let mut records = values
                .into_iter()
                .map(|item| {
                    assert_eq!(item.info.span, 7);
                    (item.minimizer(), item.rid(), item.pos(), item.rev())
                })
                .collect::<Vec<_>>();
            records.sort_unstable();
            records
        };
        let compact_first = snapshot(
            MinimizerStorage::U32(compact.clone()).merge(MinimizerStorage::U64(wide.clone()), 7),
        );
        let wide_first =
            snapshot(MinimizerStorage::U64(wide).merge(MinimizerStorage::U32(compact), 7));
        assert_eq!(compact_first, wide_first);
        assert_eq!(
            compact_first,
            [
                (7, 0, 6, 0),
                (11, 1, 9, 1),
                (13, 2, u64::from(u32::MAX) + 1, 1),
            ]
        );
    }

    #[test]
    fn compact_and_wide_minimizers_generate_identical_anchors() {
        let alleles = alleles_with_lengths(&[200, 200, 200]);
        let logical = [
            (7, 0, 20, 0),
            (7, 1, 22, 1),
            (9, 0, 40, 1),
            (9, 1, 42, 1),
            (9, 2, 44, 0),
        ];
        let wide = logical
            .iter()
            .map(|&(hash, rid, pos, rev)| MinimizerData::from_parts(hash, rid, pos, rev, 7))
            .collect();
        let compact = logical
            .iter()
            .map(|&(hash, rid, pos, rev)| MinimizerData32::from_parts(hash, rid, pos, rev, 7))
            .collect();

        let (wide_anchors, wide_unique, wide_considered) =
            alleles.collect_anchors_for(wide, 5, 7).unwrap();
        let (compact_anchors, compact_unique, compact_considered) =
            alleles.collect_anchors_for(compact, 5, 7).unwrap();
        assert_eq!(wide_unique, compact_unique);
        assert_eq!(wide_considered, compact_considered);

        let (AnchorStorage::U32(mut wide_anchors), AnchorStorage::U32(mut compact_anchors)) =
            (wide_anchors, compact_anchors)
        else {
            panic!("small coordinates must use compact anchors");
        };
        let order = |left: &Anchor32, right: &Anchor32| {
            left.key
                .cmp(&right.key)
                .then(left.pos1.cmp(&right.pos1))
                .then(left.pos2.cmp(&right.pos2))
        };
        wide_anchors.sort_unstable_by(order);
        compact_anchors.sort_unstable_by(order);
        assert_eq!(wide_anchors, compact_anchors);

        let snapshot = |matches: Vec<MatchRecord>| {
            matches
                .into_iter()
                .map(|record| {
                    (
                        record.rid1,
                        record.rid2,
                        record.rev,
                        record.mz1,
                        record.mz2,
                        record.mz_shared,
                        record.similarity.to_bits(),
                    )
                })
                .collect::<Vec<_>>()
        };
        let wide_matches = alleles.calculate_simularity(&wide_anchors, &wide_considered, 7, 1, 0.0);
        let compact_matches =
            alleles.calculate_simularity(&compact_anchors, &compact_considered, 7, 1, 0.0);
        assert_eq!(snapshot(wide_matches), snapshot(compact_matches));
    }

    #[test]
    fn asymmetric_directional_candidate_is_not_emitted() {
        let alleles = alleles_with_lengths(&[100, 100]);
        let key = anchor_key(0, 1, 0);
        let one_way = [
            Anchor32 {
                key,
                pos1: 0,
                pos2: 0,
            },
            Anchor32 {
                key,
                pos1: 0,
                pos2: 1,
            },
        ];
        assert!(
            alleles
                .calculate_simularity(&one_way, &[2, 2], 19, 2, 0.0)
                .is_empty()
        );

        let both_ways = [
            Anchor32 {
                key,
                pos1: 0,
                pos2: 0,
            },
            Anchor32 {
                key,
                pos1: 1,
                pos2: 1,
            },
        ];
        let matches = alleles.calculate_simularity(&both_ways, &[2, 2], 19, 2, 0.0);
        assert_eq!(matches.len(), 2);
        assert_eq!((matches[0].rid1, matches[0].rid2), (0, 1));
        assert_eq!((matches[1].rid1, matches[1].rid2), (1, 0));
    }

    #[test]
    fn filtering_propagates_keep_decisions_to_reverse_matches() {
        let weak_pair = [match_record(0, 1, 0, 5), match_record(1, 0, 0, 5)];
        let strong_pair = [match_record(0, 2, 0, 10), match_record(2, 0, 0, 10)];
        let mut one_direction_passes = weak_pair.into_iter().chain(strong_pair).collect::<Vec<_>>();
        AllelesFasta::filter_matches(&mut one_direction_passes, 1, 0.8);
        assert_eq!(one_direction_passes.len(), 4);
        assert_symmetric(&one_direction_passes);

        let other_strong_pair = [match_record(1, 3, 0, 10), match_record(3, 1, 0, 10)];
        let mut neither_direction_passes = weak_pair
            .into_iter()
            .chain(strong_pair)
            .chain(other_strong_pair)
            .collect::<Vec<_>>();
        AllelesFasta::filter_matches(&mut neither_direction_passes, 1, 0.8);
        assert_eq!(neither_direction_passes.len(), 4);
        assert_symmetric(&neither_direction_passes);
        assert!(
            neither_direction_passes
                .iter()
                .all(|record| (record.rid1, record.rid2) != (0, 1)
                    && (record.rid1, record.rid2) != (1, 0))
        );
    }

    #[test]
    fn filtering_preserves_cross_direction_strand_winners_and_ties() {
        let mut orphan = vec![match_record(0, 1, 0, 10)];
        AllelesFasta::filter_matches(&mut orphan, 1, 0.0);
        assert!(orphan.is_empty());

        let mut wrong_strand_reverse = vec![match_record(0, 1, 0, 10), match_record(1, 0, 1, 10)];
        AllelesFasta::filter_matches(&mut wrong_strand_reverse, 1, 0.0);
        assert!(wrong_strand_reverse.is_empty());

        let mut cross_winners = vec![
            match_record(0, 1, 0, 100),
            match_record(0, 1, 1, 90),
            match_record(1, 0, 0, 80),
            match_record(1, 0, 1, 110),
        ];
        AllelesFasta::filter_matches(&mut cross_winners, 1, 0.0);
        assert_eq!(cross_winners.len(), 4);
        assert_symmetric(&cross_winners);

        let mut ties = vec![
            match_record(0, 1, 0, 100),
            match_record(0, 1, 1, 100),
            match_record(1, 0, 0, 100),
            match_record(1, 0, 1, 100),
        ];
        AllelesFasta::filter_matches(&mut ties, 1, 0.0);
        assert_eq!(ties.len(), 2);
        assert!(ties.iter().all(|record| record.rev == 0));
        assert_symmetric(&ties);
    }
}

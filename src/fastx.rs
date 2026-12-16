#[allow(dead_code)]
use anyhow::Result as AnyResult;
use bio::io::fastq::{Reader, Record, Writer};
// use bio::io::fasta::{Reader as FastaReader,
//                     Writer as FastaReader}
use bio::pattern_matching::horspool::Horspool;
use crossbeam_channel::{Receiver, Sender, bounded, unbounded};
use hashbrown::HashMap as hashHashMap;
use indexmap::IndexMap;
use needletail::{Sequence, parse_fastx_file};
use rayon::prelude::*;
use std::borrow::Cow;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::error::Error;
use std::fs::File;
use std::io;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::ops::AddAssign;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::thread;

use crate::core::BaseTable;
use crate::core::{common_reader, common_writer};
use crate::sketch::hash;

#[derive(Debug, Clone)]
enum FileType {
    Fasta,
    Fastq,
    Unknown,
}

fn get_file_type(filename: &str) -> io::Result<FileType> {
    let reader = common_reader(&filename);
    let mut lines = reader.lines();
    let first_line = match lines.next() {
        Some(line) => line?,
        None => return Ok(FileType::Unknown),
    };

    if first_line.starts_with(">") {
        Ok(FileType::Fasta)
    } else if first_line.starts_with("@") {
        Ok(FileType::Fastq)
    } else {
        Ok(FileType::Unknown)
    }
}

pub struct Fastx {
    pub file: String,
}

impl BaseTable for Fastx {
    fn new(name: &String) -> Fastx {
        Fastx { file: name.clone() }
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

impl Fastx {
    pub fn get_chrom_size(&self) -> AnyResult<HashMap<String, u64>> {
        if self.file != "-" {
            let path = Path::new(&self.file);
            if let Some(fai_path) = find_fresh_fai(path) {
                if let Some(sizes) = read_chrom_size_from_fai(&fai_path) {
                    return Ok(sizes);
                }
            }
            if let Some(sizes) = read_chrom_size_plain_fasta(path)? {
                return Ok(sizes);
            }
        }

        let mut reader =
            needletail::parse_fastx_file(&self.file).map_err(|e| anyhow::anyhow!(e.to_string()))?;

        let mut chrom_size = HashMap::new();
        while let Some(record) = reader.next() {
            let seq_rec = record.map_err(|e| anyhow::anyhow!(e.to_string()))?;
            let id_full = std::str::from_utf8(seq_rec.id())?;
            let id = id_full
                .split_whitespace()
                .next()
                .unwrap_or(id_full)
                .to_string();

            chrom_size.insert(id, seq_rec.num_bases() as u64);
        }
        Ok(chrom_size)
    }

    pub fn get_chrom_seqs(&self) -> AnyResult<HashMap<String, String>> {
        let mut reader =
            needletail::parse_fastx_file(&self.file).map_err(|e| anyhow::anyhow!(e.to_string()))?;
        let mut chrom_seqs = HashMap::new();

        while let Some(record) = reader.next() {
            let seq_rec = record.map_err(|e| anyhow::anyhow!(e.to_string()))?;
            let id_full = std::str::from_utf8(seq_rec.id())?;
            let id = id_full
                .split_whitespace()
                .next()
                .unwrap_or(id_full)
                .to_string();
            let seq = String::from_utf8(seq_rec.seq().to_vec())?;
            chrom_seqs.insert(id, seq);
        }
        Ok(chrom_seqs)
    }

    pub fn count_re(
        &self,
        patterns: &String,
    ) -> AnyResult<(hashHashMap<String, u64>, hashHashMap<String, u64>)> {
        use aho_corasick::AhoCorasick;
        use rayon::iter::{ParallelBridge, ParallelIterator};

        let pattern_vec: Vec<String> = patterns
            .split(',')
            .map(|s| s.trim().to_uppercase())
            .filter(|s| !s.is_empty())
            .collect();
        let ac = AhoCorasick::new(&pattern_vec).unwrap();

        let reader = common_reader(&self.file);
        let fasta_reader = bio::io::fasta::Reader::new(reader);

        let (final_count, final_len) = fasta_reader
            .records()
            .par_bridge()
            .fold(
                || (hashHashMap::new(), hashHashMap::new()),
                |(mut local_count_map, mut local_len_map), result| {
                    if let Ok(record) = result {
                        let id = record.id().to_owned();
                        let mut seq = record.seq().to_vec();
                        seq.make_ascii_uppercase();

                        let mut local_count = 0u64;
                        for _ in ac.find_iter(&seq) {
                            local_count += 1;
                        }

                        let seq_len = seq.len() as u64;

                        local_count_map
                            .entry(id.clone())
                            .or_insert(0)
                            .add_assign(local_count);
                        local_len_map.entry(id).or_insert(0).add_assign(seq_len);
                    }
                    (local_count_map, local_len_map)
                },
            )
            .reduce(
                || (hashHashMap::new(), hashHashMap::new()),
                |(mut map_a1, mut map_a2), (map_b1, map_b2)| {
                    for (k, v) in map_b1 {
                        map_a1.entry(k).or_insert(0).add_assign(v);
                    }
                    for (k, v) in map_b2 {
                        map_a2.entry(k).or_insert(0).add_assign(v);
                    }
                    (map_a1, map_a2)
                },
            );

        Ok((final_count, final_len))
    }

    pub fn digest(
        &self,
        patterns: &String,
        slope: i64,
    ) -> AnyResult<HashMap<String, Vec<Vec<i64>>>> {
        let pattern_vec = patterns.split(",").collect::<Vec<&str>>();

        let mut positions: HashMap<String, Vec<Vec<i64>>> = HashMap::new();

        for pattern in pattern_vec {
            let mut pattern_uppercase = pattern.to_owned();
            pattern_uppercase.make_ascii_uppercase();
            log::info!(
                "Identifing restriction site positions `{}` in `{}`",
                pattern_uppercase,
                self.file
            );
            let horspool = Horspool::new(pattern_uppercase.as_bytes());
            let reader = common_reader(&self.file);
            let reader = bio::io::fasta::Reader::new(reader);
            for result in reader.records() {
                let record = result?;
                let name = record.id().to_owned();
                let seq = record.seq();
                // seq uppercase

                let mut seq = seq.to_owned();
                seq.make_ascii_uppercase();
                let seq_length = seq.len();
                let seq_str = std::str::from_utf8(&seq).unwrap();
                let occ: Vec<usize> = horspool.find_all(&seq).collect();
                let len_vec = vec![seq_length];

                if occ.len() >= 1 {
                    let end_pos = seq_length;
                    for (i, pos) in occ.into_iter().enumerate() {
                        let pos_mid = if pos >= seq_length {
                            pos as i64
                        } else {
                            (pos + pattern.len() / 2) as i64
                        };
                        let mut pos_start = pos_mid - slope;
                        let mut pos_end = pos_mid + slope;
                        if pos_start < 0 {
                            pos_start = 0
                        }
                        if pos_end > end_pos as i64 {
                            pos_end = end_pos as i64
                        }

                        positions
                            .entry(name.clone())
                            .or_insert(Vec::new())
                            .push(vec![pos_start, pos_end]);
                    }
                }
            }
        }

        Ok(positions)
    }

    pub fn slidefasta(&self, output: &String, window: u64, step: u64) -> AnyResult<()> {
        use itoa;
        use std::io::Write as _;

        let window = window as usize;
        let step = if step == 0 { window } else { step as usize };

        let num_workers = rayon::current_num_threads().max(4).min(32);
        let writer_capacity = 64;
        let pool_size = writer_capacity + num_workers + 8;

        let (tx_writer, rx_writer) = bounded::<Vec<u8>>(writer_capacity);
        let (tx_free, rx_free) = unbounded::<Vec<u8>>();
        for _ in 0..pool_size {
            tx_free.send(Vec::with_capacity(16 * 1024 * 1024)).unwrap();
        }

        let output_clone = output.clone();
        let tx_free_clone = tx_free.clone();
        let writer_handle = thread::spawn(move || {
            let mut writer = common_writer(&output_clone);
            while let Ok(mut data) = rx_writer.recv() {
                let _ = writer.write_all(&data);
                data.clear();
                let _ = tx_free_clone.send(data);
            }
        });

        let (tx_worker, rx_worker) = bounded::<(String, Arc<Vec<u8>>, usize, usize)>(200);
        let mut worker_handles = Vec::new();
        let num_workers = rayon::current_num_threads().max(4);

        for _ in 0..num_workers {
            let rx = rx_worker.clone();
            let tx_w = tx_writer.clone();
            let rx_f = rx_free.clone();
            worker_handles.push(thread::spawn(move || {
                let mut itoa_b = itoa::Buffer::new();
                let mut batch_buffer = rx_f.recv().unwrap();

                while let Ok((id, seq, start_bound, end_bound)) = rx.recv() {
                    let mut curr = start_bound;
                    while curr < end_bound {
                        let end = (curr + window).min(seq.len());

                        batch_buffer.push(b'>');
                        batch_buffer.extend_from_slice(id.as_bytes());
                        batch_buffer.push(b':');
                        batch_buffer.extend_from_slice(itoa_b.format(curr).as_bytes());
                        batch_buffer.push(b'-');
                        batch_buffer.extend_from_slice(itoa_b.format(end).as_bytes());
                        batch_buffer.push(b'\n');
                        batch_buffer.extend_from_slice(&seq[curr..end]);
                        batch_buffer.push(b'\n');

                        if batch_buffer.len() > 14 * 1024 * 1024 {
                            if tx_w.send(batch_buffer).is_err() {
                                return;
                            }
                            batch_buffer = rx_f.recv().unwrap();
                        }

                        if end == seq.len() || curr + step >= end_bound {
                            break;
                        }
                        curr += step;
                    }
                }
                if !batch_buffer.is_empty() {
                    let _ = tx_w.send(batch_buffer);
                }
            }));
        }

        let mut reader =
            needletail::parse_fastx_file(&self.file).map_err(|e| anyhow::anyhow!(e.to_string()))?;

        while let Some(record) = reader.next() {
            let seq_rec = record.map_err(|e| anyhow::anyhow!(e.to_string()))?;
            let id_full = std::str::from_utf8(seq_rec.id())?;
            let id = id_full
                .split_whitespace()
                .next()
                .unwrap_or(id_full)
                .to_string();
            let seq = Arc::new(seq_rec.normalize(false).into_owned());

            let seq_len = seq.len();
            let chunk_size = 5000 * step;
            let mut chunk_start = 0;
            while chunk_start < seq_len {
                let chunk_end = (chunk_start + chunk_size).min(seq_len);
                tx_worker.send((id.clone(), Arc::clone(&seq), chunk_start, chunk_end))?;
                chunk_start += chunk_size;
            }
        }

        drop(tx_worker);
        drop(tx_writer);
        for h in worker_handles {
            h.join().unwrap();
        }

        writer_handle.join().unwrap();
        Ok(())
    }

    pub fn slide(
        &self,
        output: &String,
        window: u64,
        step: u64,
        min_length: u64,
        filetype: &str,
        coordinate_suffix: bool,
    ) -> AnyResult<()> {
        let window = window as usize;
        let step = step as usize;
        let min_length = min_length as usize;
        let step = if step == 0 { window } else { step };
        let total_reads = 0;
        let file_type = match filetype {
            "fasta" => FileType::Fasta,
            "fastq" => FileType::Fastq,
            _ => get_file_type(&self.file).unwrap(),
        };

        let reader = common_reader(&self.file);
        match file_type {
            FileType::Fastq => {
                let reader = Reader::with_capacity(100000, reader);
                let writer = common_writer(output);
                let mut wtr = Writer::new(writer);
                let mut output_counts = 0;
                let mut slided_counts = 0;
                let mut filter_counts = 0;
                for result in reader.records() {
                    let record = match result {
                        Ok(record) => record,
                        Err(e) => {
                            log::error!("Error reading record: {}", e);
                            continue;
                        }
                    };
                    let seq = record.seq();
                    let seq_length = seq.len();

                    if seq_length < min_length {
                        filter_counts += 1;
                        continue;
                    }
                    output_counts += 1;

                    let qual = record.qual();

                    let mut start = 0;
                    let mut end = window;
                    let mut i = 0;
                    if end >= seq_length {
                        end = seq_length;
                    }

                    while start < seq_length {
                        let seq_window = &seq[start..end as usize];
                        let qual_window = &qual[start..end as usize];
                        let record = match coordinate_suffix {
                            false => Record::with_attrs(
                                format!("{}_{}", record.id(), i).as_str(),
                                None,
                                seq_window,
                                qual_window,
                            ),
                            true => Record::with_attrs(
                                format!("{}:{}-{}", record.id(), start, end).as_str(),
                                None,
                                seq_window,
                                qual_window,
                            ),
                        };
                        match wtr.write_record(&record) {
                            Ok(_) => {}
                            Err(e) => {
                                log::error!("Error writing record: {}", e);
                            }
                        };
                        start += step;
                        end += step;
                        if end >= seq_length {
                            end = seq_length;
                        }

                        i += 1;
                    }

                    slided_counts += i;
                }
                log::info!("Filtered {} reads.", filter_counts);
                log::info!("Slide {} reads into {} reads", output_counts, slided_counts);
            }
            FileType::Fasta => {
                let reader = bio::io::fasta::Reader::with_capacity(1024, reader);
                let writer = common_writer(output);
                let mut wtr = bio::io::fasta::Writer::new(writer);

                let mut output_counts = 0;
                let mut slided_counts = 0;
                let mut filter_counts = 0;
                for result in reader.records() {
                    let record = match result {
                        Ok(record) => record,
                        Err(e) => {
                            log::error!("Error reading record: {}", e);
                            continue;
                        }
                    };
                    let seq = record.seq();
                    let seq_length = seq.len();

                    if seq_length < min_length {
                        filter_counts += 1;
                        continue;
                    }
                    output_counts += 1;

                    let mut start = 0;
                    let mut end = window;
                    let mut i = 0;
                    if end >= seq_length {
                        end = seq_length;
                    }

                    while start < seq_length {
                        let seq_window = &seq[start..end as usize];

                        let record = match coordinate_suffix {
                            false => bio::io::fasta::Record::with_attrs(
                                format!("{}_{}", record.id(), i).as_str(),
                                None,
                                seq_window,
                            ),
                            true => bio::io::fasta::Record::with_attrs(
                                format!("{}:{}-{}", record.id(), start, end).as_str(),
                                None,
                                seq_window,
                            ),
                        };
                        match wtr.write_record(&record) {
                            Ok(_) => {}
                            Err(e) => {
                                log::error!("Error writing record: {}", e);
                            }
                        };
                        start += step;
                        end += step;
                        if end >= seq_length {
                            end = seq_length;
                        }

                        i += 1;
                    }

                    slided_counts += i;
                }
                log::info!("Filtered {} reads.", filter_counts);
                log::info!("Slide {} reads into {} reads", output_counts, slided_counts);
            }
            FileType::Unknown => {
                log::error!("Unknown type of input file. must a fastq or a fasta.");
            }
        }

        Ok(())
    }

    pub fn kmer_count(&self, k: usize) -> AnyResult<HashMap<String, u64>> {
        let reader = common_reader(&self.file);
        let reader = bio::io::fasta::Reader::new(reader);
        log::info!("Counting kmers of length {}", k);
        let mut kmer_count: HashMap<String, u64> = HashMap::new();
        for result in reader.records() {
            let record = match result {
                Ok(record) => record,
                Err(e) => {
                    log::error!("Error reading record: {}", e);
                    continue;
                }
            };
            let seq = record.seq();
            let seq_length = seq.len();
            let seq_str = std::str::from_utf8(&seq).unwrap();
            for i in 0..(seq_length - k + 1) {
                let kmer = &seq_str[i..(i + k)];
                *kmer_count.entry(kmer.to_string()).or_insert(0) += 1;

                let rev_kmer = bio::alphabets::dna::revcomp(kmer.bytes());
                *kmer_count
                    .entry(String::from_utf8(rev_kmer).unwrap())
                    .or_insert(0) += 1;
            }
        }

        log::info!("{} kmers counted", kmer_count.len());
        Ok(kmer_count)
    }

    pub fn kmer_positions(&self, k: usize, kmer_list: &String, output: &String) -> AnyResult<()> {
        let reader = common_reader(kmer_list);
        let reader = BufReader::new(reader);
        let mut kmer_set = HashSet::new();
        for line in reader.lines() {
            let line = line?;
            let kmer_list = line.split("\t").collect::<Vec<&str>>();
            kmer_set.insert(kmer_list[0].to_string());
        }

        let reader = common_reader(&self.file);
        let reader = bio::io::fasta::Reader::new(reader);
        let mut writer = common_writer(output);

        for result in reader.records() {
            let record = match result {
                Ok(record) => record,
                Err(e) => {
                    log::error!("Error reading record: {}", e);
                    continue;
                }
            };
            let seq = record.seq();
            let seq_length = seq.len();
            let seq_str = std::str::from_utf8(&seq).unwrap();
            for i in 0..(seq_length - k + 1) {
                let kmer = &seq_str[i..(i + k)];
                if kmer_set.contains(kmer) {
                    let _ =
                        writer.write_all(format!("{}\t{}\t{}\n", record.id(), i, i + k).as_bytes());
                } else {
                    let rev_kmer =
                        String::from_utf8(bio::alphabets::dna::revcomp(kmer.bytes())).unwrap();
                    if kmer_set.contains(&rev_kmer) {
                        let _ = writer
                            .write_all(format!("{}\t{}\t{}\n", record.id(), i, i + k).as_bytes());
                    }
                }
            }
        }

        Ok(())
    }

    pub fn mask_high_frequency_kmer(
        &self,
        k: usize,
        threshold: u64,
        output: &String,
    ) -> AnyResult<()> {
        let kmer_count = self.kmer_count(k)?;
        let mut high_freq_kmer: Vec<&String> = Vec::new();
        for (kmer, count) in kmer_count.iter() {
            if *count > threshold {
                high_freq_kmer.push(kmer);
            }
        }

        // k number of "N"
        let mut n = String::new();
        for _ in 0..k {
            n.push('N');
        }

        let reader = common_reader(&self.file);
        let reader = bio::io::fasta::Reader::new(reader);
        let mut writer = common_writer(output);
        for result in reader.records() {
            let record = match result {
                Ok(record) => record,
                Err(e) => {
                    log::error!("Error reading record: {}", e);
                    continue;
                }
            };

            let seq = record.seq();
            let seq_length = seq.len();

            let seq_str = std::str::from_utf8(&seq).unwrap();
            let mut masked_seq = seq_str.to_string();
            for kmer in &high_freq_kmer {
                let re = regex::Regex::new(kmer).unwrap();
                masked_seq = re.replace_all(&masked_seq, n.clone()).to_string();
            }
            let _ = writer.write_all(format!(">{}\n{}\n", record.id(), masked_seq).as_bytes());
        }
        Ok(())
    }

    pub fn split_by_cluster(&self, cluster_file: &String, trim_length: usize) -> AnyResult<()> {
        let reader = common_reader(cluster_file);

        let mut cluster_map: HashMap<String, Vec<(String, usize, usize)>> = HashMap::new();
        let mut groups = HashSet::new();

        for line in reader.lines() {
            let line = line?;
            let line = line.trim();
            if line.is_empty() {
                continue;
            }
            let parts = line.split('\t').collect::<Vec<&str>>();
            if parts.len() < 3 {
                continue;
            }

            let group = parts[0].to_string();
            groups.insert(group.clone());

            let contigs = parts[2].split(' ').collect::<Vec<&str>>();
            for contig in contigs {
                if let Some(idx) = contig.rfind('|') {
                    let raw_id = &contig[..idx];
                    let range_part = &contig[idx + 1..];
                    if let Some(sep_idx) = range_part.find('_') {
                        let start_str = &range_part[..sep_idx];
                        let end_str = &range_part[sep_idx + 1..];
                        if let (Ok(start), Ok(end)) =
                            (start_str.parse::<usize>(), end_str.parse::<usize>())
                        {
                            cluster_map
                                .entry(raw_id.to_string())
                                .or_insert_with(Vec::new)
                                .push((group.clone(), start, end));
                        }
                    }
                } else {
                    cluster_map
                        .entry(contig.to_string())
                        .or_insert_with(Vec::new)
                        .push((group.clone(), 0, usize::MAX));
                }
            }
        }

        let cluster_map = Arc::new(cluster_map);
        let mut writer_map: HashMap<String, Box<dyn Write + Send>> = HashMap::new();
        for group in groups {
            let writer = common_writer(&format!("{}.contigs.fasta", group));
            writer_map.insert(group, writer);
        }

        let trim_threshold = trim_length * 3;

        let (tx, rx) = bounded::<(String, String)>(2000);

        let writer_handle = thread::spawn(move || {
            let mut writer_map = writer_map;
            while let Ok((group, content)) = rx.recv() {
                if let Some(writer) = writer_map.get_mut(&group) {
                    let _ = writer.write_all(content.as_bytes());
                }
            }
        });

        let reader = common_reader(&self.file);
        let fasta_reader = bio::io::fasta::Reader::new(reader);

        fasta_reader
            .records()
            .par_bridge()
            .for_each_with(tx, |tx, result| {
                if let Ok(record) = result {
                    let id = record.id();

                    if let Some(targets) = cluster_map.get(id) {
                        let full_seq = record.seq();
                        let full_len = full_seq.len();

                        for (group, req_start, req_end) in targets {
                            let mut start = *req_start;
                            let mut end = *req_end;

                            if end == usize::MAX {
                                end = full_len;
                            }
                            if start >= full_len {
                                continue;
                            }
                            if end > full_len {
                                end = full_len;
                            }
                            if start >= end {
                                continue;
                            }

                            let slice_len = end - start;
                            if slice_len > trim_threshold {
                                if start < trim_length {
                                    start += trim_length;
                                }

                                if (end - start) > trim_threshold {
                                    end -= trim_length;
                                }
                            }
                            if start >= end {
                                continue;
                            }

                            let seq_slice = &full_seq[start..end];
                            let seq_str = String::from_utf8_lossy(seq_slice);

                            let header = if *req_end == usize::MAX {
                                id.to_string()
                            } else {
                                format!("{}|{}_{}", id, start, end)
                            };

                            let output = format!(">{}\n{}\n", header, seq_str);
                            let _ = tx.send((group.clone(), output));
                        }
                    }
                }
            });

        writer_handle.join().unwrap();

        Ok(())
    }
}

// split fastq into several files by record number
pub fn split_fastq(
    input_fastq: &String,
    output_prefix: &String,
    record_num: usize,
) -> Result<(), Box<dyn std::error::Error>> {
    let buf = common_reader(input_fastq);
    let fastq = Reader::from_bufread(buf);
    let mut i = 0;
    let mut j = 0;
    log::info!(
        "write {} records to {}",
        &record_num,
        format!("{}_{}.fastq.gz", output_prefix, j)
    );
    let writer = common_writer(&format!("{}_{}.fastq.gz", output_prefix, j));
    let mut wtr = Writer::new(writer);
    for r in fastq.records() {
        let record = r?;
        wtr.write_record(&record)?;
        i += 1;
        if i == record_num {
            j += 1;
            let writer = common_writer(&format!("{}_{}.fastq.gz", output_prefix, j));
            wtr = Writer::new(writer);
            log::info!(
                "write {} records to {}",
                i,
                format!("{}_{}.fastq.gz", output_prefix, j)
            );
            i = 0;
        }
    }

    Ok(())
}

const FASTA_IO_BUF_SIZE: usize = 4 * 1024 * 1024;

const fn build_revcomp_lut() -> [u8; 256] {
    let mut t = [0u8; 256];
    let mut i = 0usize;
    while i < 256 {
        t[i] = i as u8;
        i += 1;
    }
    let pairs: &[(u8, u8)] = &[
        (b'A', b'T'),
        (b'T', b'A'),
        (b'U', b'A'),
        (b'C', b'G'),
        (b'G', b'C'),
        (b'R', b'Y'),
        (b'Y', b'R'),
        (b'S', b'S'),
        (b'W', b'W'),
        (b'K', b'M'),
        (b'M', b'K'),
        (b'B', b'V'),
        (b'V', b'B'),
        (b'D', b'H'),
        (b'H', b'D'),
        (b'N', b'N'),
        (b'a', b't'),
        (b't', b'a'),
        (b'u', b'a'),
        (b'c', b'g'),
        (b'g', b'c'),
        (b'r', b'y'),
        (b'y', b'r'),
        (b's', b's'),
        (b'w', b'w'),
        (b'k', b'm'),
        (b'm', b'k'),
        (b'b', b'v'),
        (b'v', b'b'),
        (b'd', b'h'),
        (b'h', b'd'),
        (b'n', b'n'),
    ];
    let mut j = 0usize;
    while j < pairs.len() {
        t[pairs[j].0 as usize] = pairs[j].1;
        j += 1;
    }
    t
}

static REVCOMP_LUT: [u8; 256] = build_revcomp_lut();

#[inline]
fn reverse_complement_in_place(seq: &mut [u8]) {
    seq.reverse();
    for b in seq.iter_mut() {
        *b = REVCOMP_LUT[*b as usize];
    }
}

fn find_fresh_fai(fasta_path: &Path) -> Option<PathBuf> {
    let fasta_meta = std::fs::metadata(fasta_path).ok()?;
    let fasta_mtime = fasta_meta.modified().ok()?;
    let mut candidates = Vec::with_capacity(2);
    candidates.push(PathBuf::from(format!("{}.fai", fasta_path.display())));
    if fasta_path
        .symlink_metadata()
        .map(|m| m.file_type().is_symlink())
        .unwrap_or(false)
    {
        if let Ok(resolved) = std::fs::canonicalize(fasta_path) {
            let cand = PathBuf::from(format!("{}.fai", resolved.display()));
            if cand != candidates[0] {
                candidates.push(cand);
            }
        }
    }
    for cand in candidates {
        if let Ok(meta) = std::fs::metadata(&cand) {
            if meta.is_file() {
                if let Ok(fai_mtime) = meta.modified() {
                    if fai_mtime >= fasta_mtime {
                        return Some(cand);
                    }
                }
            }
        }
    }
    None
}

fn read_chrom_size_from_fai(fai_path: &Path) -> Option<HashMap<String, u64>> {
    let file = File::open(fai_path).ok()?;
    let reader = BufReader::with_capacity(256 * 1024, file);
    let mut sizes = HashMap::new();
    for line in reader.lines() {
        let line = line.ok()?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let mut cols = trimmed.split_whitespace();
        let name = cols.next()?;
        let len: u64 = cols.next()?.parse().ok()?;
        sizes.insert(name.to_string(), len);
    }
    if sizes.is_empty() {
        None
    } else {
        Some(sizes)
    }
}

fn parse_fasta_header_id(header_bytes: &[u8]) -> AnyResult<String> {
    let s = std::str::from_utf8(header_bytes)?;
    let trimmed = s.trim_end_matches('\r');
    Ok(trimmed
        .split_whitespace()
        .next()
        .unwrap_or(trimmed)
        .to_string())
}

fn is_plain_fasta(path: &Path) -> AnyResult<bool> {
    let mut file = File::open(path)?;
    let mut first = [0u8; 1];
    Ok(file.read(&mut first)? == 1 && first[0] == b'>')
}

fn read_chrom_size_plain_fasta(path: &Path) -> AnyResult<Option<HashMap<String, u64>>> {
    let mut file = File::open(path)?;
    let mut first = [0u8; 1];
    if file.read(&mut first)? == 0 || first[0] != b'>' {
        return Ok(None);
    }
    file.seek(SeekFrom::Start(0))?;
    let mut reader = BufReader::with_capacity(FASTA_IO_BUF_SIZE, file);

    #[derive(Clone, Copy, PartialEq, Eq)]
    enum State {
        AtLineStart,
        InHeader,
        InSeq,
    }

    let mut sizes = HashMap::new();
    let mut state = State::AtLineStart;
    let mut has_record = false;
    let mut cur_header: Vec<u8> = Vec::with_capacity(256);
    let mut cur_len: u64 = 0;

    loop {
        let buf = reader.fill_buf()?;
        if buf.is_empty() {
            break;
        }
        let mut i = 0usize;
        let n = buf.len();
        while i < n {
            match state {
                State::AtLineStart => {
                    let b = buf[i];
                    if b == b'>' {
                        if has_record {
                            let id = parse_fasta_header_id(&cur_header)?;
                            sizes.insert(id, cur_len);
                        }
                        cur_header.clear();
                        cur_len = 0;
                        has_record = true;
                        state = State::InHeader;
                        i += 1;
                    } else if b == b'\n' || b == b'\r' {
                        i += 1;
                    } else {
                        state = State::InSeq;
                    }
                }
                State::InHeader => {
                    let slice = &buf[i..];
                    if let Some(nl) = slice.iter().position(|&b| b == b'\n') {
                        cur_header.extend_from_slice(&slice[..nl]);
                        i += nl + 1;
                        state = State::AtLineStart;
                    } else {
                        cur_header.extend_from_slice(slice);
                        i = n;
                    }
                }
                State::InSeq => {
                    let slice = &buf[i..];
                    if let Some(nl) = slice.iter().position(|&b| b == b'\n') {
                        let seg = &slice[..nl];
                        if seg.contains(&b'\r') {
                            cur_len += seg.iter().filter(|&&c| c != b'\r').count() as u64;
                        } else {
                            cur_len += seg.len() as u64;
                        }
                        i += nl + 1;
                        state = State::AtLineStart;
                    } else {
                        if slice.contains(&b'\r') {
                            cur_len += slice.iter().filter(|&&c| c != b'\r').count() as u64;
                        } else {
                            cur_len += slice.len() as u64;
                        }
                        i = n;
                    }
                }
            }
        }
        reader.consume(n);
    }

    if has_record {
        let id = parse_fasta_header_id(&cur_header)?;
        sizes.insert(id, cur_len);
    }
    Ok(Some(sizes))
}

#[derive(Clone, Debug)]
struct FastaIndexEntry {
    base_len: u64,
    seq_start: u64,
    seq_end: u64,
    line_bases: u64,
    line_bytes: u64,
    uniform: bool,
}

fn load_fai_index(fai_path: &Path) -> Option<HashMap<String, FastaIndexEntry>> {
    let file = File::open(fai_path).ok()?;
    let reader = BufReader::with_capacity(256 * 1024, file);
    let mut index = HashMap::new();
    for line in reader.lines() {
        let line = line.ok()?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let mut cols = trimmed.split_whitespace();
        let name = cols.next()?;
        let base_len: u64 = cols.next()?.parse().ok()?;
        let seq_start: u64 = cols.next()?.parse().ok()?;
        let line_bases: u64 = cols.next()?.parse().ok()?;
        let line_bytes: u64 = cols.next()?.parse().ok()?;
        if line_bases == 0 || line_bytes < line_bases {
            return None;
        }
        index.insert(
            name.to_string(),
            FastaIndexEntry {
                base_len,
                seq_start,
                seq_end: seq_start,
                line_bases,
                line_bytes,
                uniform: true,
            },
        );
    }
    if index.is_empty() {
        None
    } else {
        Some(index)
    }
}

fn index_plain_fasta(path: &Path) -> AnyResult<Option<HashMap<String, FastaIndexEntry>>> {
    let mut file = File::open(path)?;
    let mut first = [0u8; 1];
    if file.read(&mut first)? == 0 || first[0] != b'>' {
        return Ok(None);
    }
    file.seek(SeekFrom::Start(0))?;
    let mut reader = BufReader::with_capacity(FASTA_IO_BUF_SIZE, file);

    #[derive(Clone, Copy, PartialEq, Eq)]
    enum State {
        AtLineStart,
        InHeader,
        InSeq,
    }

    let mut index = HashMap::new();
    let mut state = State::AtLineStart;
    let mut has_record = false;
    let mut cur_header: Vec<u8> = Vec::with_capacity(256);
    let mut base_len: u64 = 0;
    let mut seq_start: Option<u64> = None;
    let mut seq_end: u64 = 0;
    let mut line_bases: u64 = 0;
    let mut line_bytes: u64 = 0;
    let mut uniform = true;
    let mut first_seq_line = true;
    let mut saw_short_line = false;

    let mut cur_line_start: u64 = 0;
    let mut cur_line_bases: u64 = 0;
    let mut cur_line_bytes: u64 = 0;
    let mut prev_was_cr = false;
    let mut cr_inside_line = false;
    let mut pos: u64 = 0;

    let finish_seq_line = |ended_with_nl: bool,
                           end_pos: u64,
                           cur_line_start: u64,
                           cur_line_bases: u64,
                           cur_line_bytes: u64,
                           cr_inside_line: bool,
                           seq_start: &mut Option<u64>,
                           seq_end: &mut u64,
                           base_len: &mut u64,
                           line_bases: &mut u64,
                           line_bytes: &mut u64,
                           uniform: &mut bool,
                           first_seq_line: &mut bool,
                           saw_short_line: &mut bool| {
        if seq_start.is_none() {
            *seq_start = Some(cur_line_start);
        }
        *seq_end = end_pos;
        *base_len += cur_line_bases;
        if cr_inside_line {
            *uniform = false;
        }
        if *first_seq_line {
            if cur_line_bases == 0 {
                *uniform = false;
            } else {
                *line_bases = cur_line_bases;
                *line_bytes = cur_line_bytes;
                if !ended_with_nl {
                    *saw_short_line = true;
                }
            }
            *first_seq_line = false;
        } else if *saw_short_line {
            *uniform = false;
        } else if cur_line_bases == *line_bases && cur_line_bytes == *line_bytes && ended_with_nl {
            // stays uniform
        } else if cur_line_bases > 0 && cur_line_bases <= *line_bases {
            *saw_short_line = true;
        } else {
            *uniform = false;
        }
    };

    loop {
        let buf = reader.fill_buf()?;
        if buf.is_empty() {
            break;
        }
        let mut i = 0usize;
        let n = buf.len();
        while i < n {
            match state {
                State::AtLineStart => {
                    let b = buf[i];
                    if b == b'>' {
                        if has_record {
                            let id = parse_fasta_header_id(&cur_header)?;
                            let st = seq_start.unwrap_or(pos);
                            index.insert(
                                id,
                                FastaIndexEntry {
                                    base_len,
                                    seq_start: st,
                                    seq_end: seq_end.max(st),
                                    line_bases,
                                    line_bytes,
                                    uniform: uniform && line_bases > 0 && line_bytes >= line_bases,
                                },
                            );
                        }
                        cur_header.clear();
                        base_len = 0;
                        seq_start = None;
                        seq_end = 0;
                        line_bases = 0;
                        line_bytes = 0;
                        uniform = true;
                        first_seq_line = true;
                        saw_short_line = false;
                        prev_was_cr = false;
                        cr_inside_line = false;
                        has_record = true;
                        state = State::InHeader;
                        i += 1;
                        pos += 1;
                    } else {
                        cur_line_start = pos;
                        cur_line_bases = 0;
                        cur_line_bytes = 0;
                        prev_was_cr = false;
                        cr_inside_line = false;
                        if b == b'\n' {
                            i += 1;
                            pos += 1;
                            cur_line_bytes = 1;
                            finish_seq_line(
                                true,
                                pos,
                                cur_line_start,
                                0,
                                1,
                                false,
                                &mut seq_start,
                                &mut seq_end,
                                &mut base_len,
                                &mut line_bases,
                                &mut line_bytes,
                                &mut uniform,
                                &mut first_seq_line,
                                &mut saw_short_line,
                            );
                        } else {
                            state = State::InSeq;
                        }
                    }
                }
                State::InHeader => {
                    let slice = &buf[i..];
                    if let Some(nl) = slice.iter().position(|&b| b == b'\n') {
                        cur_header.extend_from_slice(&slice[..nl]);
                        i += nl + 1;
                        pos += (nl + 1) as u64;
                        state = State::AtLineStart;
                    } else {
                        cur_header.extend_from_slice(slice);
                        pos += slice.len() as u64;
                        i = n;
                    }
                }
                State::InSeq => {
                    let slice = &buf[i..];
                    if let Some(nl) = slice.iter().position(|&b| b == b'\n') {
                        if nl == 0 {
                            prev_was_cr = false;
                            cur_line_bytes += 1;
                        } else {
                            if prev_was_cr {
                                cr_inside_line = true;
                                prev_was_cr = false;
                            }
                            let seg = &slice[..nl];
                            let trailing_cr = seg[nl - 1] == b'\r';
                            let body = if trailing_cr { &seg[..nl - 1] } else { seg };
                            if body.contains(&b'\r') {
                                cr_inside_line = true;
                                cur_line_bases +=
                                    body.iter().filter(|&&c| c != b'\r').count() as u64;
                            } else {
                                cur_line_bases += body.len() as u64;
                            }
                            cur_line_bytes += (nl + 1) as u64;
                        }
                        i += nl + 1;
                        pos += (nl + 1) as u64;
                        finish_seq_line(
                            true,
                            pos,
                            cur_line_start,
                            cur_line_bases,
                            cur_line_bytes,
                            cr_inside_line,
                            &mut seq_start,
                            &mut seq_end,
                            &mut base_len,
                            &mut line_bases,
                            &mut line_bytes,
                            &mut uniform,
                            &mut first_seq_line,
                            &mut saw_short_line,
                        );
                        state = State::AtLineStart;
                    } else {
                        if prev_was_cr {
                            cr_inside_line = true;
                            prev_was_cr = false;
                        }
                        let trailing_cr = slice[slice.len() - 1] == b'\r';
                        let body = if trailing_cr {
                            prev_was_cr = true;
                            &slice[..slice.len() - 1]
                        } else {
                            slice
                        };
                        if body.contains(&b'\r') {
                            cr_inside_line = true;
                            cur_line_bases += body.iter().filter(|&&c| c != b'\r').count() as u64;
                        } else {
                            cur_line_bases += body.len() as u64;
                        }
                        cur_line_bytes += slice.len() as u64;
                        pos += slice.len() as u64;
                        i = n;
                    }
                }
            }
        }
        reader.consume(n);
    }

    if state == State::InSeq {
        finish_seq_line(
            false,
            pos,
            cur_line_start,
            cur_line_bases,
            cur_line_bytes,
            cr_inside_line,
            &mut seq_start,
            &mut seq_end,
            &mut base_len,
            &mut line_bases,
            &mut line_bytes,
            &mut uniform,
            &mut first_seq_line,
            &mut saw_short_line,
        );
    }
    if has_record {
        let id = parse_fasta_header_id(&cur_header)?;
        let st = seq_start.unwrap_or(pos);
        index.insert(
            id,
            FastaIndexEntry {
                base_len,
                seq_start: st,
                seq_end: seq_end.max(st),
                line_bases,
                line_bytes,
                uniform: uniform && line_bases > 0 && line_bytes >= line_bases,
            },
        );
    }
    Ok(Some(index))
}

fn strip_dup_suffix(name: &str) -> Option<&str> {
    let idx = name.rfind("_d")?;
    let suffix = &name[idx + 2..];
    if !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()) {
        Some(&name[..idx])
    } else {
        None
    }
}

enum AgpItem {
    Component {
        contig: String,
        start: u64,
        end: u64,
        rev: bool,
    },
    Gap(u64),
}

fn parse_agp_groups(agp_path: &Path) -> AnyResult<BTreeMap<String, Vec<AgpItem>>> {
    let file = File::open(agp_path)?;
    let reader = BufReader::with_capacity(256 * 1024, file);
    let mut groups: BTreeMap<String, Vec<AgpItem>> = BTreeMap::new();
    for (line_no, line) in reader.lines().enumerate() {
        let line = line?;
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 6 {
            anyhow::bail!(
                "invalid AGP line {} in {}: expected at least 6 tab-separated fields",
                line_no + 1,
                agp_path.display()
            );
        }
        let chrom = cols[0].to_string();
        let comp_type = cols[4];
        match comp_type {
            "W" | "D" | "F" => {
                if cols.len() < 9 {
                    anyhow::bail!(
                        "invalid AGP component line {} in {}: expected 9 fields",
                        line_no + 1,
                        agp_path.display()
                    );
                }
                let contig = cols[5].to_string();
                let start: u64 = cols[6].parse()?;
                let end: u64 = cols[7].parse()?;
                let rev = cols[8].trim() == "-";
                groups.entry(chrom).or_default().push(AgpItem::Component {
                    contig,
                    start,
                    end,
                    rev,
                });
            }
            "N" | "U" => {
                let gap_len: u64 = cols[5].parse()?;
                groups.entry(chrom).or_default().push(AgpItem::Gap(gap_len));
            }
            _ => {}
        }
    }
    Ok(groups)
}

fn read_indexed_slice(
    file: &mut File,
    entry: &FastaIndexEntry,
    start_1based: u64,
    end_1based: u64,
    buf: &mut Vec<u8>,
) -> AnyResult<()> {
    buf.clear();
    let s0 = start_1based.saturating_sub(1).min(entry.base_len);
    let e0 = end_1based.min(entry.base_len);
    if s0 >= e0 {
        return Ok(());
    }
    if entry.uniform {
        let start_row = s0 / entry.line_bases;
        let start_col = s0 % entry.line_bases;
        let end_row = (e0 - 1) / entry.line_bases;
        let end_col = (e0 - 1) % entry.line_bases;
        let seek_pos = entry.seq_start + start_row * entry.line_bytes + start_col;
        let end_pos = entry.seq_start + end_row * entry.line_bytes + end_col + 1;
        let raw_len = (end_pos - seek_pos) as usize;
        buf.resize(raw_len, 0);
        file.seek(SeekFrom::Start(seek_pos))?;
        file.read_exact(buf)?;
        if start_row != end_row || entry.line_bytes != entry.line_bases {
            buf.retain(|&b| b != b'\n' && b != b'\r');
        }
    } else {
        let raw_len = entry.seq_end.saturating_sub(entry.seq_start) as usize;
        buf.resize(raw_len, 0);
        file.seek(SeekFrom::Start(entry.seq_start))?;
        file.read_exact(buf)?;
        buf.retain(|&b| b != b'\n' && b != b'\r');
        let s = (s0 as usize).min(buf.len());
        let e = (e0 as usize).min(buf.len());
        if s > 0 {
            buf.copy_within(s..e, 0);
        }
        buf.truncate(e - s);
    }
    Ok(())
}

fn write_gap_ns<W: Write>(writer: &mut W, mut gap_len: u64) -> io::Result<()> {
    const CHUNK: [u8; 65536] = [b'N'; 65536];
    while gap_len > 0 {
        let take = (gap_len as usize).min(CHUNK.len());
        writer.write_all(&CHUNK[..take])?;
        gap_len -= take as u64;
    }
    Ok(())
}

pub fn agp2fasta(
    agp_path: &Path,
    fasta_path: &Path,
    output_path: &str,
    skip_gap: bool,
) -> AnyResult<()> {
    let groups = parse_agp_groups(agp_path)?;

    // Only seek uncompressed plain FASTAs via .fai or in-memory byte-offset index.
    // BGZF-compressed .fa.gz files may have a sibling .fai whose offsets are uncompressed.
    let plain_index = if is_plain_fasta(fasta_path)? {
        if let Some(fai) = find_fresh_fai(fasta_path) {
            if let Some(idx) = load_fai_index(&fai) {
                Some(idx)
            } else {
                index_plain_fasta(fasta_path)?
            }
        } else {
            index_plain_fasta(fasta_path)?
        }
    } else {
        None
    };

    if let Some(index) = plain_index {
        let mut fasta_file = File::open(fasta_path)?;
        let stdout_handle;
        let mut writer: Box<dyn Write> = if output_path == "-" {
            stdout_handle = io::stdout();
            Box::new(BufWriter::with_capacity(
                FASTA_IO_BUF_SIZE,
                stdout_handle.lock(),
            ))
        } else {
            Box::new(BufWriter::with_capacity(
                FASTA_IO_BUF_SIZE,
                File::create(output_path)?,
            ))
        };
        let mut buf: Vec<u8> = Vec::with_capacity(1024 * 1024);

        let resolve = |contig: &str| -> Option<&FastaIndexEntry> {
            index
                .get(contig)
                .or_else(|| strip_dup_suffix(contig).and_then(|base| index.get(base)))
        };

        for (chrom, items) in &groups {
            let mut has_output = false;
            for item in items {
                match item {
                    AgpItem::Component { contig, .. } => {
                        if resolve(contig).is_some() {
                            has_output = true;
                            break;
                        }
                    }
                    AgpItem::Gap(n) => {
                        if !skip_gap && *n > 0 {
                            has_output = true;
                            break;
                        }
                    }
                }
            }
            if !has_output {
                for item in items {
                    if let AgpItem::Component { contig, .. } = item {
                        if resolve(contig).is_none() {
                            log::warn!("Could not found `{contig}`, skipped.");
                        }
                    }
                }
                continue;
            }
            writer.write_all(b">")?;
            writer.write_all(chrom.as_bytes())?;
            writer.write_all(b"\n")?;
            for item in items {
                match item {
                    AgpItem::Component {
                        contig,
                        start,
                        end,
                        rev,
                    } => {
                        let Some(entry) = resolve(contig) else {
                            log::warn!("Could not found `{contig}`, skipped.");
                            continue;
                        };
                        read_indexed_slice(&mut fasta_file, entry, *start, *end, &mut buf)?;
                        if *rev {
                            reverse_complement_in_place(&mut buf);
                        }
                        writer.write_all(&buf)?;
                    }
                    AgpItem::Gap(gap_len) => {
                        if !skip_gap && *gap_len > 0 {
                            write_gap_ns(&mut writer, *gap_len)?;
                        }
                    }
                }
            }
            writer.write_all(b"\n")?;
        }
        writer.flush()?;
    } else {
        // Compressed FASTA fallback: open and load only referenced contigs before creating output.
        let mut needed: HashSet<String> = HashSet::new();
        for items in groups.values() {
            for item in items {
                if let AgpItem::Component { contig, .. } = item {
                    needed.insert(contig.clone());
                    if let Some(base) = strip_dup_suffix(contig) {
                        needed.insert(base.to_string());
                    }
                }
            }
        }
        let mut seq_db: HashMap<String, Vec<u8>> = HashMap::with_capacity(needed.len());
        let mut reader = needletail::parse_fastx_file(fasta_path)
            .map_err(|e| anyhow::anyhow!(e.to_string()))?;
        while let Some(record) = reader.next() {
            let seq_rec = record.map_err(|e| anyhow::anyhow!(e.to_string()))?;
            let id_full = std::str::from_utf8(seq_rec.id())?;
            let id = id_full.split_whitespace().next().unwrap_or(id_full);
            if needed.contains(id) {
                let clean: Vec<u8> = seq_rec
                    .seq()
                    .iter()
                    .copied()
                    .filter(|&b| b != b'\n' && b != b'\r')
                    .collect();
                seq_db.insert(id.to_string(), clean);
            }
        }
        let stdout_handle;
        let mut writer: Box<dyn Write> = if output_path == "-" {
            stdout_handle = io::stdout();
            Box::new(BufWriter::with_capacity(
                FASTA_IO_BUF_SIZE,
                stdout_handle.lock(),
            ))
        } else {
            Box::new(BufWriter::with_capacity(
                FASTA_IO_BUF_SIZE,
                File::create(output_path)?,
            ))
        };
        let mut rev_buf: Vec<u8> = Vec::new();
        let resolve = |contig: &str| -> Option<&[u8]> {
            seq_db
                .get(contig)
                .or_else(|| strip_dup_suffix(contig).and_then(|base| seq_db.get(base)))
                .map(|v| v.as_slice())
        };
        for (chrom, items) in &groups {
            let mut has_output = false;
            for item in items {
                match item {
                    AgpItem::Component { contig, .. } => {
                        if resolve(contig).is_some() {
                            has_output = true;
                            break;
                        }
                    }
                    AgpItem::Gap(n) => {
                        if !skip_gap && *n > 0 {
                            has_output = true;
                            break;
                        }
                    }
                }
            }
            if !has_output {
                for item in items {
                    if let AgpItem::Component { contig, .. } = item {
                        if resolve(contig).is_none() {
                            log::warn!("Could not found `{contig}`, skipped.");
                        }
                    }
                }
                continue;
            }
            writer.write_all(b">")?;
            writer.write_all(chrom.as_bytes())?;
            writer.write_all(b"\n")?;
            for item in items {
                match item {
                    AgpItem::Component {
                        contig,
                        start,
                        end,
                        rev,
                    } => {
                        let Some(seq) = resolve(contig) else {
                            log::warn!("Could not found `{contig}`, skipped.");
                            continue;
                        };
                        let s0 = (start.saturating_sub(1) as usize).min(seq.len());
                        let e0 = (*end as usize).min(seq.len());
                        if s0 >= e0 {
                            continue;
                        }
                        if *rev {
                            rev_buf.clear();
                            rev_buf.extend_from_slice(&seq[s0..e0]);
                            reverse_complement_in_place(&mut rev_buf);
                            writer.write_all(&rev_buf)?;
                        } else {
                            writer.write_all(&seq[s0..e0])?;
                        }
                    }
                    AgpItem::Gap(gap_len) => {
                        if !skip_gap && *gap_len > 0 {
                            write_gap_ns(&mut writer, *gap_len)?;
                        }
                    }
                }
            }
            writer.write_all(b"\n")?;
        }
        writer.flush()?;
    }

    Ok(())
}

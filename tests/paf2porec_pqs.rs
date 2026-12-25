use std::fs::{self, File};
use std::io::Write;
use std::process::{Command, Stdio};
use std::thread;
use std::time::Duration;

use flate2::Compression;
use flate2::write::GzEncoder;
use polars::prelude::*;

fn run_paf2concat(paf: &std::path::Path, output: &std::path::Path) {
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("paf2concat")
        .arg(paf)
        .arg("--output")
        .arg(output)
        .arg("--threads")
        .arg("1")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
}

#[test]
fn porec_chr2ctg_preserves_zero_based_target_start() {
    let directory = tempfile::Builder::new()
        .prefix("porec-chr2ctg-zero-start-")
        .tempdir_in(env!("CARGO_MANIFEST_DIR"))
        .unwrap();
    let paf = directory.path().join("input.paf");
    fs::write(
        &paf,
        "read1\t1000\t0\t300\t+\tA\t1000\t0\t300\t290\t300\t60\ttp:A:P\n\
read1\t1000\t310\t610\t+\tB\t1000\t100\t400\t290\t300\t60\ttp:A:P\n",
    )
    .unwrap();
    let mapping = directory.path().join("mapping.bed");
    fs::write(&mapping, "A\t0\t500\tA1\nA\t500\t1000\tA2\nB\t0\t500\tB1\n").unwrap();

    let text_input = directory.path().join("input.concat");
    let text_output = directory.path().join("converted.concat");
    run_paf2concat(&paf, &text_input);
    let text_result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec-chr2ctg")
        .arg("--input")
        .arg(&text_input)
        .arg("--bed")
        .arg(&mapping)
        .arg("--output")
        .arg(&text_output)
        .arg("--threads")
        .arg("2")
        .output()
        .unwrap();
    assert!(
        text_result.status.success(),
        "{}",
        String::from_utf8_lossy(&text_result.stderr)
    );
    let text = fs::read_to_string(&text_output).unwrap();
    let records = text
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .collect::<Vec<_>>();
    assert_eq!(records.len(), 2);
    assert_eq!(&records[0][5..8], &["A1", "0", "300"]);

    let boundary_input = directory.path().join("boundary.concat");
    let boundary_output = directory.path().join("boundary-converted.concat");
    fs::write(
        &boundary_input,
        "0\t1000\t0\t1\t+\tA\t500\t501\t60\t1\tPASS\n",
    )
    .unwrap();
    let boundary_result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec-chr2ctg")
        .arg("--input")
        .arg(&boundary_input)
        .arg("--bed")
        .arg(&mapping)
        .arg("--output")
        .arg(&boundary_output)
        .arg("--threads")
        .arg("1")
        .output()
        .unwrap();
    assert!(
        boundary_result.status.success(),
        "{}",
        String::from_utf8_lossy(&boundary_result.stderr)
    );
    let boundary = fs::read_to_string(&boundary_output).unwrap();
    let boundary_fields = boundary.trim_end().split('\t').collect::<Vec<_>>();
    assert_eq!(&boundary_fields[5..8], &["A2", "0", "1"]);

    let pqs_input = directory.path().join("input.concat.pqs");
    let pqs_output = directory.path().join("converted.concat.pqs");
    run_paf2concat(&paf, &pqs_input);
    let pqs_result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec-chr2ctg")
        .arg("--input")
        .arg(&pqs_input)
        .arg("--bed")
        .arg(&mapping)
        .arg("--output")
        .arg(&pqs_output)
        .arg("--threads")
        .arg("2")
        .output()
        .unwrap();
    assert!(
        pqs_result.status.success(),
        "{}",
        String::from_utf8_lossy(&pqs_result.stderr)
    );
    let frame = ParquetReader::new(File::open(pqs_output.join("q0/0.parquet")).unwrap())
        .finish()
        .unwrap();
    assert_eq!(frame.height(), 2);
    assert_eq!(
        frame.column("start").unwrap().u64().unwrap().get(0),
        Some(0)
    );
    let chrom = frame
        .column("chrom")
        .unwrap()
        .cast(&DataType::String)
        .unwrap();
    assert_eq!(chrom.str().unwrap().get(0), Some("A1"));
}

#[test]
fn paf2porec_suffixes_and_downstream_reader_support_text_and_concat_pqs() {
    let directory = tempfile::Builder::new()
        .prefix("paf2porec-pqs-")
        .tempdir_in(env!("CARGO_MANIFEST_DIR"))
        .unwrap();
    let paf = directory.path().join("input.paf");
    fs::write(
        &paf,
        "read1\t1000\t0\t300\t+\tA\t1000\t10\t310\t290\t300\t60\ttp:A:P\n\
read1\t1000\t310\t610\t-\tB\t2000\t20\t320\t285\t300\t50\ttp:A:P\n\
read2\t900\t0\t250\t+\tA\t1000\t100\t350\t240\t250\t40\ttp:A:P\n\
read2\t900\t260\t560\t+\tC\t3000\t200\t500\t290\t300\t30\ttp:A:P\n",
    )
    .unwrap();

    let plain_text = directory.path().join("output.concat");
    let text = directory.path().join("output.concat.gz");
    let concat_pqs = directory.path().join("output.concat.pqs");
    let porec_pqs = directory.path().join("alias.porec.pqs");
    run_paf2concat(&paf, &plain_text);
    run_paf2concat(&paf, &text);
    run_paf2concat(&paf, &concat_pqs);
    run_paf2concat(&paf, &porec_pqs);
    assert_eq!(fs::read_to_string(&plain_text).unwrap().lines().count(), 4);

    for output in [&concat_pqs, &porec_pqs] {
        assert!(output.join("_metadata").is_file());
        assert!(output.join("_contigsizes").is_file());
        assert!(!std::path::Path::new(&format!("{}.tmp.porec.gz", output.display())).exists());
        assert!(
            fs::read_to_string(output.join("_metadata"))
                .unwrap()
                .contains("'format': 'concat'")
        );
        let frame = ParquetReader::new(File::open(output.join("q0/0.parquet")).unwrap())
            .finish()
            .unwrap();
        assert_eq!(frame.height(), 4);
        assert_eq!(frame.column("read_idx").unwrap().dtype(), &DataType::UInt64);
        assert_eq!(frame.column("start").unwrap().dtype(), &DataType::UInt64);
    }
    assert_eq!(
        fs::read_to_string(concat_pqs.join("_contigsizes")).unwrap(),
        "A\t1000\nB\t2000\nC\t3000\n"
    );
    let cloned_pqs = directory.path().join("cloned.concat.pqs");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec2pqs")
        .arg(&concat_pqs)
        .arg(concat_pqs.join("_contigsizes"))
        .arg("--output")
        .arg(&cloned_pqs)
        .arg("--threads")
        .arg("2")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(
        fs::read_to_string(concat_pqs.join("_metadata_counts")).unwrap(),
        fs::read_to_string(cloned_pqs.join("_metadata_counts")).unwrap()
    );
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        assert_eq!(
            fs::metadata(concat_pqs.join("q0/0.parquet")).unwrap().ino(),
            fs::metadata(cloned_pqs.join("q0/0.parquet")).unwrap().ino()
        );
    }

    let text_depth = directory.path().join("text.depth");
    let pqs_depth = directory.path().join("pqs.depth");
    for (input, output) in [(&text, &text_depth), (&concat_pqs, &pqs_depth)] {
        let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
            .arg("porec2depth")
            .arg(input)
            .arg(concat_pqs.join("_contigsizes"))
            .arg("--winsize")
            .arg("100")
            .arg("--stepsize")
            .arg("50")
            .arg("--threads")
            .arg("2")
            .arg("--output")
            .arg(output)
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
    }
    assert_eq!(
        fs::read_to_string(&text_depth).unwrap(),
        fs::read_to_string(&pqs_depth).unwrap()
    );
    assert_eq!(
        fs::read_to_string(&pqs_depth)
            .unwrap()
            .lines()
            .take(8)
            .collect::<Vec<_>>(),
        vec![
            "A\t0\t100\t0.900",
            "A\t50\t150\t1.500",
            "A\t100\t200\t2.000",
            "A\t150\t250\t2.000",
            "A\t200\t300\t2.000",
            "A\t250\t350\t1.600",
            "A\t300\t400\t0.600",
            "A\t350\t450\t0.000",
        ]
    );
    let filtered_depth = directory.path().join("pqs.q45.depth");
    let filtered_result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec2depth")
        .arg(&concat_pqs)
        .arg(concat_pqs.join("_contigsizes"))
        .arg("--winsize")
        .arg("100")
        .arg("--stepsize")
        .arg("50")
        .arg("--min-mapq")
        .arg("45")
        .arg("--threads")
        .arg("2")
        .arg("--output")
        .arg(&filtered_depth)
        .output()
        .unwrap();
    assert!(
        filtered_result.status.success(),
        "{}",
        String::from_utf8_lossy(&filtered_result.stderr)
    );
    assert_eq!(
        fs::read_to_string(&filtered_depth)
            .unwrap()
            .lines()
            .take(8)
            .collect::<Vec<_>>(),
        vec![
            "A\t0\t100\t0.900",
            "A\t50\t150\t1.000",
            "A\t100\t200\t1.000",
            "A\t150\t250\t1.000",
            "A\t200\t300\t1.000",
            "A\t250\t350\t0.600",
            "A\t300\t400\t0.100",
            "A\t350\t450\t0.000",
        ]
    );
    let porec_metadata_path = porec_pqs.join("_metadata");
    let porec_metadata = fs::read_to_string(&porec_metadata_path)
        .unwrap()
        .replace("'format': 'concat'", "'format': 'porec'");
    fs::write(&porec_metadata_path, porec_metadata).unwrap();

    let text_pairs = directory.path().join("text.pairs");
    let pqs_pairs = directory.path().join("pqs.pairs");
    for (input, output) in [(&text, &text_pairs), (&concat_pqs, &pqs_pairs)] {
        let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
            .arg("porec2pairs")
            .arg(input)
            .arg(concat_pqs.join("_contigsizes"))
            .arg("--output")
            .arg(output)
            .arg("--threads")
            .arg("1")
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
    }
    assert_eq!(
        fs::read_to_string(&text_pairs).unwrap(),
        fs::read_to_string(&pqs_pairs).unwrap()
    );

    let pairs_pqs = directory.path().join("from-concat.pairs.pqs");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec2pairs")
        .arg(&porec_pqs)
        .arg(concat_pqs.join("_contigsizes"))
        .arg("--output")
        .arg(&pairs_pqs)
        .arg("--threads")
        .arg("1")
        .arg("--chunksize")
        .arg("2")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(
        fs::read_to_string(pairs_pqs.join("_metadata"))
            .unwrap()
            .contains("'format': 'pairs'")
    );
    assert!(pairs_pqs.join("q0/0.parquet").is_file());
    assert!(
        fs::read_to_string(pairs_pqs.join("_metadata_counts"))
            .unwrap()
            .contains("q0_records\t2\n")
    );

    let break_bed = directory.path().join("break.bed");
    fs::write(concat_pqs.join("cn.info"), "A\t3\nB\t2\n").unwrap();
    fs::write(&break_bed, "A\t0\t500\tA_1\n").unwrap();
    let broken_pqs = directory.path().join("broken.concat.pqs");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec-break")
        .arg(&concat_pqs)
        .arg(&break_bed)
        .arg("--output")
        .arg(&broken_pqs)
        .arg("--chunksize")
        .arg("1")
        .arg("--threads")
        .arg("2")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(
        fs::read_to_string(broken_pqs.join("_contigsizes"))
            .unwrap()
            .contains("A_1\t501\n")
    );
    assert_eq!(
        fs::read_to_string(concat_pqs.join("_metadata_counts")).unwrap(),
        fs::read_to_string(broken_pqs.join("_metadata_counts")).unwrap()
    );
    assert_eq!(
        fs::read_to_string(broken_pqs.join("cn.info")).unwrap(),
        "A_1\t3\nB\t2\n"
    );

    let collapsed = directory.path().join("collapsed.tsv");
    fs::write(&collapsed, "C\tC_d2\n").unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec-dup")
        .arg(&broken_pqs)
        .arg(&collapsed)
        .arg("--threads")
        .arg("2")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(result.stdout.is_empty());
    assert_eq!(
        fs::read_to_string(broken_pqs.join("cn.info")).unwrap(),
        "A_1\t3\nB\t2\nC\t2\n"
    );
    let duplicated_pqs = directory.path().join("duplicated.porec.pqs");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec-dup")
        .arg(&broken_pqs)
        .arg(&collapsed)
        .arg("--output")
        .arg(&duplicated_pqs)
        .arg("--chunksize")
        .arg("1")
        .arg("--threads")
        .arg("2")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(
        fs::read_to_string(duplicated_pqs.join("_contigsizes"))
            .unwrap()
            .contains("C_d2\t3000\n")
    );
    assert_eq!(
        fs::read_to_string(broken_pqs.join("_metadata")).unwrap(),
        fs::read_to_string(duplicated_pqs.join("_metadata")).unwrap()
    );
    assert_eq!(
        fs::read_to_string(duplicated_pqs.join("cn.info")).unwrap(),
        "A_1\t3\nB\t2\nC\t1\nC_d2\t1\n"
    );
    let mut seen_reads = std::collections::HashSet::new();
    let mut record_count = 0;
    for entry in fs::read_dir(duplicated_pqs.join("q0")).unwrap() {
        let frame = ParquetReader::new(File::open(entry.unwrap().path()).unwrap())
            .finish()
            .unwrap();
        record_count += frame.height();
        let shard_reads = frame
            .column("read_idx")
            .unwrap()
            .u64()
            .unwrap()
            .into_no_null_iter()
            .collect::<std::collections::HashSet<_>>();
        assert!(
            shard_reads
                .iter()
                .all(|read_idx| seen_reads.insert(*read_idx))
        );
    }
    assert_eq!(record_count, 4);
    assert_eq!(seen_reads.len(), 2);
    let duplicated_q0 =
        ParquetReader::new(File::open(duplicated_pqs.join("q0/0.parquet")).unwrap())
            .finish()
            .unwrap();
    let duplicated_q1 =
        ParquetReader::new(File::open(duplicated_pqs.join("q1/0.parquet")).unwrap())
            .finish()
            .unwrap();
    assert_eq!(
        duplicated_q0.column("chrom").unwrap(),
        duplicated_q1.column("chrom").unwrap()
    );

    let native_merge = directory.path().join("native-merge.concat.pqs");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec-merge")
        .arg(&concat_pqs)
        .arg(&porec_pqs)
        .arg("--output")
        .arg(&native_merge)
        .arg("--threads")
        .arg("2")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let counts = fs::read_to_string(native_merge.join("_metadata_counts")).unwrap();
    assert!(counts.contains("q0_records\t8"));
    assert!(counts.contains("q0_concats\t4"));
    assert!(
        fs::read_to_string(native_merge.join("_metadata"))
            .unwrap()
            .contains("'read_idx_scope': 'shard'")
    );
    assert_eq!(
        fs::read_to_string(native_merge.join("cn.info")).unwrap(),
        "A\t3\nB\t2\n"
    );
    let mut native_q0 = fs::read_dir(native_merge.join("q0"))
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .collect::<Vec<_>>();
    native_q0.sort();
    assert_eq!(native_q0.len(), 2);
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        assert_eq!(
            fs::metadata(concat_pqs.join("q0/0.parquet")).unwrap().ino(),
            fs::metadata(&native_q0[0]).unwrap().ino()
        );
        assert_eq!(
            fs::metadata(porec_pqs.join("q0/0.parquet")).unwrap().ino(),
            fs::metadata(&native_q0[1]).unwrap().ino()
        );
    }

    let linked_pairs = directory.path().join("linked-merge.pairs");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec2pairs")
        .arg(&native_merge)
        .arg(native_merge.join("_contigsizes"))
        .arg("--output")
        .arg(&linked_pairs)
        .arg("--threads")
        .arg("1")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let linked_materialized = directory.path().join("linked-remapped.porec");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec-merge")
        .arg(&native_merge)
        .arg("--output")
        .arg(&linked_materialized)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let linked_materialized = fs::read_to_string(linked_materialized).unwrap();
    assert_eq!(linked_materialized.lines().count(), 8);
    assert_eq!(
        linked_materialized
            .lines()
            .map(|line| line.split('\t').next().unwrap())
            .collect::<std::collections::HashSet<_>>()
            .len(),
        4
    );

    let merged = directory.path().join("merged.porec");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec-merge")
        .arg(&text)
        .arg(&porec_pqs)
        .arg("--output")
        .arg(&merged)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(fs::read_to_string(merged).unwrap().lines().count(), 8);
}

#[test]
fn native_concat_pqs_transform_commands_preserve_complete_reads() {
    let directory = tempfile::Builder::new()
        .prefix("porec-pqs-transforms-")
        .tempdir_in(env!("CARGO_MANIFEST_DIR"))
        .unwrap();
    let paf = directory.path().join("input.paf");
    fs::write(
        &paf,
        "read1\t1000\t0\t300\t+\tA\t1000\t10\t310\t290\t300\t60\ttp:A:P\n\
read1\t1000\t310\t610\t-\tB\t2000\t20\t320\t285\t300\t50\ttp:A:P\n\
read2\t900\t0\t250\t+\tA\t1000\t100\t350\t240\t250\t40\ttp:A:P\n\
read2\t900\t260\t560\t+\tC\t3000\t200\t500\t290\t300\t30\ttp:A:P\n",
    )
    .unwrap();
    let input = directory.path().join("input.concat.pqs");
    run_paf2concat(&paf, &input);
    fs::write(input.join("cn.info"), "A\t2\n").unwrap();

    let split = directory.path().join("split.concat.pqs");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec-split")
        .arg(&input)
        .arg("--output")
        .arg(&split)
        .arg("--chunksize")
        .arg("1")
        .arg("--threads")
        .arg("2")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(
        fs::read_to_string(input.join("_metadata_counts")).unwrap(),
        fs::read_to_string(split.join("_metadata_counts")).unwrap()
    );
    assert_eq!(fs::read_to_string(split.join("cn.info")).unwrap(), "A\t2\n");
    let mut split_reads = std::collections::HashSet::new();
    let split_shards = fs::read_dir(split.join("q0")).unwrap().collect::<Vec<_>>();
    assert_eq!(split_shards.len(), 2);
    for shard in split_shards {
        let frame = ParquetReader::new(File::open(shard.unwrap().path()).unwrap())
            .finish()
            .unwrap();
        let reads = frame
            .column("read_idx")
            .unwrap()
            .u64()
            .unwrap()
            .into_no_null_iter()
            .collect::<std::collections::HashSet<_>>();
        assert_eq!(reads.len(), 1);
        assert!(split_reads.insert(*reads.iter().next().unwrap()));
    }

    let regions = directory.path().join("regions.bed");
    fs::write(&regions, "A\t0\t400\n").unwrap();
    let intersected = directory.path().join("intersected.concat.pqs");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec-intersect")
        .arg(&input)
        .arg(&regions)
        .arg("--output")
        .arg(&intersected)
        .arg("--threads")
        .arg("2")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let counts = fs::read_to_string(intersected.join("_metadata_counts")).unwrap();
    assert!(counts.contains("q0_records\t2\n"));
    assert!(counts.contains("q0_concats\t2\n"));
    assert_eq!(
        fs::read_to_string(intersected.join("cn.info")).unwrap(),
        "A\t2\n"
    );

    let mapping = directory.path().join("mapping.bed");
    fs::write(
        &mapping,
        "A\t0\t500\tA1\nA\t500\t1000\tA2\nB\t0\t1000\tB1\nC\t0\t1000\tC1\n",
    )
    .unwrap();
    let converted = directory.path().join("converted.porec.pqs");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec-chr2ctg")
        .arg("--input")
        .arg(&input)
        .arg("--bed")
        .arg(&mapping)
        .arg("--output")
        .arg(&converted)
        .arg("--threads")
        .arg("2")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(
        fs::read_to_string(converted.join("_contigsizes")).unwrap(),
        "A1\t500\nA2\t500\nB1\t1000\nC1\t1000\n"
    );
    let converted_frame = ParquetReader::new(File::open(converted.join("q0/0.parquet")).unwrap())
        .finish()
        .unwrap();
    assert_eq!(converted_frame.height(), 4);
    assert_eq!(
        fs::read_to_string(converted.join("cn.info")).unwrap(),
        "A1\t2\nA2\t2\n"
    );

    let downsampled = directory.path().join("downsampled.concat.pqs");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec-downsample")
        .arg(&input)
        .arg("--mode")
        .arg("reads")
        .arg("--reads")
        .arg("1")
        .arg("--output")
        .arg(&downsampled)
        .arg("--threads")
        .arg("2")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let counts = fs::read_to_string(downsampled.join("_metadata_counts")).unwrap();
    assert!(counts.contains("q0_records\t2\n"));
    assert!(counts.contains("q0_concats\t1\n"));
    assert_eq!(
        fs::read_to_string(downsampled.join("cn.info")).unwrap(),
        "A\t2\n"
    );

    let linked = directory.path().join("linked.concat.pqs");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec-merge")
        .arg(&input)
        .arg(&input)
        .arg("--output")
        .arg(&linked)
        .arg("--threads")
        .arg("2")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(
        fs::read_to_string(linked.join("cn.info")).unwrap(),
        "A\t2\n"
    );
    let linked_split = directory.path().join("linked-split.concat.pqs");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec-split")
        .arg(&linked)
        .arg("--output")
        .arg(&linked_split)
        .arg("--chunksize")
        .arg("100")
        .arg("--threads")
        .arg("2")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(fs::read_dir(linked_split.join("q0")).unwrap().count(), 2);
    assert!(
        fs::read_to_string(linked_split.join("_metadata"))
            .unwrap()
            .contains("'read_idx_scope': 'shard'")
    );
    let linked_downsampled = directory.path().join("linked-downsampled.concat.pqs");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec-downsample")
        .arg(&linked)
        .arg("--mode")
        .arg("reads")
        .arg("--reads")
        .arg("1")
        .arg("--output")
        .arg(&linked_downsampled)
        .arg("--threads")
        .arg("2")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let counts = fs::read_to_string(linked_downsampled.join("_metadata_counts")).unwrap();
    assert!(counts.contains("q0_records\t2\n"));
    assert!(counts.contains("q0_concats\t1\n"));

    let fasta = directory.path().join("reference.fa");
    fs::write(
        &fasta,
        format!(
            ">A\n{}\n>B\n{}\n>C\n{}\n",
            "A".repeat(1000),
            "C".repeat(2000),
            "G".repeat(3000)
        ),
    )
    .unwrap();
    let reads_prefix = directory.path().join("reads");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec2reads")
        .arg(&input)
        .arg(&fasta)
        .arg("--output")
        .arg(&reads_prefix)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(
        directory
            .path()
            .join("reads_R1.fa.gz")
            .metadata()
            .unwrap()
            .len()
            > 0
    );
    assert!(
        directory
            .path()
            .join("reads_R2.fa.gz")
            .metadata()
            .unwrap()
            .len()
            > 0
    );
}

#[test]
fn paf2porec_short_stdin_reads_preserve_complete_read_groups() {
    let directory = tempfile::Builder::new()
        .prefix("paf2porec-short-stdin-")
        .tempdir_in(env!("CARGO_MANIFEST_DIR"))
        .unwrap();
    let records = [
        "read1\t1000\t0\t300\t+\tA\t1000\t10\t310\t290\t300\t60\ttp:A:P\n",
        "read1\t1000\t310\t610\t-\tB\t2000\t20\t320\t285\t300\t50\ttp:A:P\n",
        "read2\t900\t0\t250\t+\tA\t1000\t100\t350\t240\t250\t40\ttp:A:P\n",
        "read2\t900\t260\t560\t+\tC\t3000\t200\t500\t290\t300\t30\ttp:A:P\n",
    ];

    let regular_paf = directory.path().join("regular.paf");
    fs::write(&regular_paf, records.concat()).unwrap();
    let regular_output = directory.path().join("regular.concat");
    run_paf2concat(&regular_paf, &regular_output);

    let streamed_output = directory.path().join("streamed.concat");
    let mut child = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("paf2porec")
        .arg("-")
        .arg("--output")
        .arg(&streamed_output)
        .arg("--threads")
        .arg("4")
        .stdin(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    for record in records {
        stdin.write_all(record.as_bytes()).unwrap();
        stdin.flush().unwrap();
        thread::sleep(Duration::from_millis(20));
    }
    drop(stdin);
    let result = child.wait_with_output().unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );

    assert_eq!(
        fs::read_to_string(&streamed_output).unwrap(),
        fs::read_to_string(&regular_output).unwrap()
    );
    assert_eq!(
        fs::read_to_string(directory.path().join("streamed.read.summary")).unwrap(),
        fs::read_to_string(directory.path().join("regular.read.summary")).unwrap()
    );
}

#[test]
fn paf2porec_keeps_a_read_group_crossing_the_target_batch_boundary() {
    let directory = tempfile::Builder::new()
        .prefix("paf2porec-batch-boundary-")
        .tempdir_in(env!("CARGO_MANIFEST_DIR"))
        .unwrap();
    let target_boundary = 2 * 1024 * 1024;
    let mut paf_text = String::with_capacity(target_boundary + 1024);
    let mut filler_index = 0usize;
    while paf_text.len() + 160 < target_boundary {
        paf_text.push_str(&format!(
            "filler{filler_index}\t300\t0\t300\t+\tA\t1000\t10\t310\t290\t300\t60\ttp:A:P\n"
        ));
        filler_index += 1;
    }

    let crossing_qname = "x".repeat(target_boundary - paf_text.len() + 16);
    paf_text.push_str(&format!(
        "{crossing_qname}\t1000\t0\t300\t+\tA\t1000\t10\t310\t290\t300\t60\ttp:A:P\n"
    ));
    paf_text.push_str(&format!(
        "{crossing_qname}\t1000\t310\t610\t-\tB\t2000\t20\t320\t285\t300\t50\ttp:A:P\n"
    ));
    paf_text.push_str("sentinel\t300\t0\t300\t+\tC\t3000\t30\t330\t290\t300\t60\ttp:A:P\n");
    assert!(paf_text.len() > target_boundary);
    let paf_text = paf_text.repeat(3);

    let paf = directory.path().join("input.paf");
    fs::write(&paf, &paf_text).unwrap();
    let output = directory.path().join("output.concat");
    run_paf2concat(&paf, &output);

    let regular_text = fs::read_to_string(&output).unwrap();
    let rows = regular_text.lines().collect::<Vec<_>>();
    assert_eq!(rows.len(), 6);
    assert_eq!(
        rows[0].split('\t').next().unwrap(),
        rows[1].split('\t').next().unwrap()
    );

    let streamed_output = directory.path().join("streamed.concat");
    let mut child = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("paf2porec")
        .arg("-")
        .arg("--output")
        .arg(&streamed_output)
        .arg("--threads")
        .arg("4")
        .stdin(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(paf_text.as_bytes())
        .unwrap();
    let result = child.wait_with_output().unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let streamed_text = fs::read_to_string(streamed_output).unwrap();
    let mut regular_fields = regular_text
        .lines()
        .map(|line| line.split_once('\t').unwrap().1)
        .collect::<Vec<_>>();
    let mut streamed_fields = streamed_text
        .lines()
        .map(|line| line.split_once('\t').unwrap().1)
        .collect::<Vec<_>>();
    regular_fields.sort_unstable();
    streamed_fields.sort_unstable();
    assert_eq!(streamed_fields, regular_fields);
    assert_eq!(
        fs::read_to_string(directory.path().join("streamed.read.summary")).unwrap(),
        fs::read_to_string(directory.path().join("output.read.summary")).unwrap()
    );

    #[cfg(unix)]
    {
        let fifo = directory.path().join("input-fifo.paf");
        let mkfifo = Command::new("mkfifo").arg(&fifo).output().unwrap();
        assert!(
            mkfifo.status.success(),
            "{}",
            String::from_utf8_lossy(&mkfifo.stderr)
        );
        let fifo_output = directory.path().join("fifo.concat");
        let child = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
            .arg("paf2porec")
            .arg(&fifo)
            .arg("--output")
            .arg(&fifo_output)
            .arg("--threads")
            .arg("4")
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        let mut fifo_writer = fs::OpenOptions::new().write(true).open(&fifo).unwrap();
        fifo_writer.write_all(paf_text.as_bytes()).unwrap();
        drop(fifo_writer);
        let result = child.wait_with_output().unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        let fifo_text = fs::read_to_string(fifo_output).unwrap();
        let mut fifo_fields = fifo_text
            .lines()
            .map(|line| line.split_once('\t').unwrap().1)
            .collect::<Vec<_>>();
        fifo_fields.sort_unstable();
        assert_eq!(fifo_fields, regular_fields);
        assert_eq!(
            fs::read_to_string(directory.path().join("fifo.read.summary")).unwrap(),
            fs::read_to_string(directory.path().join("output.read.summary")).unwrap()
        );
    }
}

#[test]
fn paf2porec_rapidgzip_backend_matches_flate2_for_ordinary_gzip() {
    let rapidgzip_available = Command::new("rapidgzip").arg("--version").output().is_ok();

    let directory = tempfile::Builder::new()
        .prefix("paf2porec-rapidgzip-")
        .tempdir_in(env!("CARGO_MANIFEST_DIR"))
        .unwrap();
    let records = "read1\t1000\t0\t300\t+\tA\t1000\t10\t310\t290\t300\t60\ttp:A:P\n\
read1\t1000\t310\t610\t-\tB\t2000\t20\t320\t285\t300\t50\ttp:A:P\n\
read2\t900\t0\t250\t+\tA\t1000\t100\t350\t240\t250\t40\ttp:A:P\n\
read2\t900\t260\t560\t+\tC\t3000\t200\t500\t290\t300\t30\ttp:A:P\n";
    let gzip_path = directory.path().join("input.paf.gz");
    let mut encoder = GzEncoder::new(File::create(&gzip_path).unwrap(), Compression::default());
    encoder.write_all(records.as_bytes()).unwrap();
    encoder.finish().unwrap();

    let run_backend = |backend: &str, output: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
            .arg("paf2porec")
            .arg(&gzip_path)
            .arg("--output")
            .arg(output)
            .arg("--threads")
            .arg("2")
            .env("CPHASING_GZIP_BACKEND", backend)
            .env("CPHASING_IO_THREADS", "2")
            .output()
            .unwrap()
    };

    let flate2_output = directory.path().join("flate2.concat");
    let flate2_result = run_backend("flate2", &flate2_output);
    assert!(
        flate2_result.status.success(),
        "{}",
        String::from_utf8_lossy(&flate2_result.stderr)
    );

    let fallback_output = directory.path().join("fallback.concat");
    let fallback_result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("paf2porec")
        .arg(&gzip_path)
        .arg("--output")
        .arg(&fallback_output)
        .arg("--threads")
        .arg("2")
        .env("CPHASING_GZIP_BACKEND", "rapidgzip")
        .env(
            "CPHASING_RAPIDGZIP",
            directory.path().join("missing-rapidgzip"),
        )
        .env("CPHASING_IO_THREADS", "2")
        .env("PATH", "")
        .output()
        .unwrap();
    assert!(
        fallback_result.status.success(),
        "{}",
        String::from_utf8_lossy(&fallback_result.stderr)
    );
    assert!(String::from_utf8_lossy(&fallback_result.stderr).contains("was not found"));
    assert_eq!(
        fs::read_to_string(&fallback_output).unwrap(),
        fs::read_to_string(&flate2_output).unwrap()
    );
    assert_eq!(
        fs::read_to_string(directory.path().join("fallback.read.summary")).unwrap(),
        fs::read_to_string(directory.path().join("flate2.read.summary")).unwrap()
    );

    if !rapidgzip_available {
        return;
    }

    let rapidgzip_output = directory.path().join("rapidgzip.concat");
    let rapidgzip_result = run_backend("rapidgzip", &rapidgzip_output);
    assert!(
        rapidgzip_result.status.success(),
        "{}",
        String::from_utf8_lossy(&rapidgzip_result.stderr)
    );
    assert!(String::from_utf8_lossy(&rapidgzip_result.stderr).contains("using rapidgzip"));
    assert_eq!(
        fs::read_to_string(&rapidgzip_output).unwrap(),
        fs::read_to_string(&flate2_output).unwrap()
    );
    assert_eq!(
        fs::read_to_string(directory.path().join("rapidgzip.read.summary")).unwrap(),
        fs::read_to_string(directory.path().join("flate2.read.summary")).unwrap()
    );
}

#[test]
fn concat2pairs_and_porec2pairs_compact_parser_preserve_pair_fields() {
    let directory = tempfile::Builder::new()
        .prefix("porec2pairs-compact-")
        .tempdir_in(env!("CARGO_MANIFEST_DIR"))
        .unwrap();
    let porec = directory.path().join("input.porec");
    fs::write(
        &porec,
        "1\tbad-length\tbad-start\tbad-end\t+\tB\t10\t30\t60\tbad-identity\tignored\n\
1\tbad-length\tbad-start\tbad-end\t-\tA\t40\t60\t50\tbad-identity\tignored\n\
2\tbad-length\tbad-start\tbad-end\t+\tA\t0\t10\t0\tbad-identity\tignored\n",
    )
    .unwrap();
    let chromsizes = directory.path().join("contigsizes");
    fs::write(&chromsizes, "A\t100\nB\t100\n").unwrap();
    let concat_pairs = directory.path().join("concat2pairs.pairs");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("concat2pairs")
        .arg(&porec)
        .arg(&chromsizes)
        .arg("--output")
        .arg(&concat_pairs)
        .arg("--threads")
        .arg("1")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let data_lines = fs::read_to_string(&concat_pairs)
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(str::to_string)
        .collect::<Vec<_>>();
    assert_eq!(data_lines, ["1\tA\t50\tB\t20\t-\t+\t50"]);
    assert_eq!(
        fs::read_to_string(directory.path().join("concat2pairs.concatemer.summary")).unwrap(),
        "2\t1"
    );

    let porec_pairs = directory.path().join("porec2pairs.pairs");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec2pairs")
        .arg(&porec)
        .arg(&chromsizes)
        .arg("--output")
        .arg(&porec_pairs)
        .arg("--threads")
        .arg("1")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(
        fs::read_to_string(&concat_pairs).unwrap(),
        fs::read_to_string(&porec_pairs).unwrap()
    );
}

#[test]
fn porec2pairs_pqs_compact_parser_keeps_complete_chunks_and_unique_pair_ids() {
    let directory = tempfile::Builder::new()
        .prefix("porec2pairs-pqs-compact-")
        .tempdir_in(env!("CARGO_MANIFEST_DIR"))
        .unwrap();
    let porec = directory.path().join("input.porec");
    fs::write(
        &porec,
        "1\tbad-length\tbad-start\tbad-end\t+\tD\t30\t50\t60\tbad-identity\tignored\n\
1\tbad-length\tbad-start\tbad-end\t-\tA\t0\t20\t60\tbad-identity\tignored\n\
1\tbad-length\tbad-start\tbad-end\t+\tC\t20\t40\t60\tbad-identity\tignored\n\
1\tbad-length\tbad-start\tbad-end\t-\tB\t10\t30\t60\tbad-identity\tignored\n\
2\tbad-length\tbad-start\tbad-end\t+\tC\t50\t70\t0\tbad-identity\tignored\n\
2\tbad-length\tbad-start\tbad-end\t-\tA\t40\t60\t50\tbad-identity\tignored\n\
2\tbad-length\tbad-start\tbad-end\t+\tB\t45\t65\t40\tbad-identity\tignored\n",
    )
    .unwrap();
    let chromsizes = directory.path().join("contigsizes");
    fs::write(&chromsizes, "A\t100\nB\t100\nC\t100\nD\t100\n").unwrap();
    let pairs_pqs = directory.path().join("output.pairs.pqs");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec2pairs")
        .arg(&porec)
        .arg(&chromsizes)
        .arg("--output")
        .arg(&pairs_pqs)
        .arg("--chunksize")
        .arg("2")
        .arg("--threads")
        .arg("2")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );

    assert_eq!(
        fs::read_to_string(pairs_pqs.join("_metadata_counts")).unwrap(),
        "q0_records\t9\nq1_records\t7\n"
    );
    let summary =
        fs::read_to_string(directory.path().join("output.pairs.concatemer.summary")).unwrap();
    assert!(summary.lines().any(|line| line == "3\t1"));
    assert!(summary.lines().any(|line| line == "4\t1"));

    let mut q0_files = fs::read_dir(pairs_pqs.join("q0"))
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.extension().and_then(|value| value.to_str()) == Some("parquet"))
        .collect::<Vec<_>>();
    q0_files.sort();
    assert_eq!(q0_files.len(), 2);

    let mut pair_ids = Vec::new();
    for path in q0_files {
        let frame = ParquetReader::new(File::open(path).unwrap())
            .finish()
            .unwrap();
        pair_ids.extend(
            frame
                .column("read_idx")
                .unwrap()
                .as_materialized_series()
                .str()
                .unwrap()
                .into_no_null_iter()
                .map(|value| value.parse::<u64>().unwrap()),
        );
    }
    pair_ids.sort_unstable();
    assert_eq!(pair_ids, (1..=9).collect::<Vec<_>>());
}

#[test]
fn porec2pairs_native_multi_shard_order2_unsorted_and_all_q1_link_parity() {
    let directory = tempfile::Builder::new()
        .prefix("porec2pairs-native-opt-")
        .tempdir_in(std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("target"))
        .unwrap();
    let concat_pqs = directory.path().join("input.concat.pqs");
    fs::create_dir_all(concat_pqs.join("q0")).unwrap();
    fs::create_dir_all(concat_pqs.join("q1")).unwrap();
    fs::write(
        concat_pqs.join("_contigsizes"),
        "A\t1000\nB\t1000\nC\t1000\nD\t1000\n",
    )
    .unwrap();
    fs::write(
        concat_pqs.join("_metadata"),
        "{'format-version': '0.2.0', 'is_pqs': True, 'format': 'concat'}\n",
    )
    .unwrap();

    // Shard 0: mixed q0/q1 with order==2 reversed read_start + order==3 unsorted read_start
    let mut df0 = DataFrame::new(vec![
        Series::new("read_idx".into(), &[1u64, 1, 2, 2, 2]).into(),
        Series::new("read_start".into(), &[50u32, 10, 80, 20, 40]).into(),
        Series::new("strand".into(), &["-", "+", "+", "-", "+"] as &[&str])
            .cast(&DataType::Categorical(None, CategoricalOrdering::Physical))
            .unwrap()
            .into(),
        Series::new("chrom".into(), &["B", "A", "C", "A", "B"] as &[&str])
            .cast(&DataType::Categorical(None, CategoricalOrdering::Physical))
            .unwrap()
            .into(),
        Series::new("start".into(), &[100u32, 200, 300, 400, 500]).into(),
        Series::new("end".into(), &[120u32, 240, 320, 440, 520]).into(),
        Series::new("mapping_quality".into(), &[60u8, 60, 0, 50, 40]).into(),
    ])
    .unwrap();
    ParquetWriter::new(File::create(concat_pqs.join("q0/0.parquet")).unwrap())
        .finish(&mut df0)
        .unwrap();

    // Shard 1: all mapq >= 1 (exercises hardlink fast path) with order==2 sorted + order==3 sorted
    let mut df1 = DataFrame::new(vec![
        Series::new("read_idx".into(), &[10u64, 10, 11, 11, 11]).into(),
        Series::new("read_start".into(), &[10u32, 50, 5, 25, 65]).into(),
        Series::new("strand".into(), &["+", "-", "+", "+", "-"] as &[&str])
            .cast(&DataType::Categorical(None, CategoricalOrdering::Physical))
            .unwrap()
            .into(),
        Series::new("chrom".into(), &["A", "D", "B", "C", "D"] as &[&str])
            .cast(&DataType::Categorical(None, CategoricalOrdering::Physical))
            .unwrap()
            .into(),
        Series::new("start".into(), &[10u32, 30, 50, 70, 90]).into(),
        Series::new("end".into(), &[30u32, 50, 70, 90, 110]).into(),
        Series::new("mapping_quality".into(), &[30u8, 40, 50, 60, 20]).into(),
    ])
    .unwrap();
    ParquetWriter::new(File::create(concat_pqs.join("q0/1.parquet")).unwrap())
        .finish(&mut df1)
        .unwrap();

    let out_pqs = directory.path().join("out.pairs.pqs");
    let res = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("porec2pairs")
        .arg(&concat_pqs)
        .arg(concat_pqs.join("_contigsizes"))
        .arg("--output")
        .arg(&out_pqs)
        .arg("--threads")
        .arg("2")
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "porec2pairs failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );

    // Shard 0: read 1 -> 1 pair (A:220 + -> B:110 -, mq=60); read 2 -> 3 pairs (A:420 -, B:510 +, C:310 + with mq 40,0,0) => q0=4, q1=2
    // Shard 1: read 10 -> 1 pair (all mq>=1); read 11 -> 3 pairs (all mq>=1) => q0=4, q1=4
    assert_eq!(
        fs::read_to_string(out_pqs.join("_metadata_counts")).unwrap(),
        "q0_records\t8\nq1_records\t6\n"
    );
    let summary =
        fs::read_to_string(directory.path().join("out.pairs.concatemer.summary")).unwrap();
    assert!(summary.lines().any(|l| l == "2\t2"));
    assert!(summary.lines().any(|l| l == "3\t2"));

    let s0 = ParquetReader::new(File::open(out_pqs.join("q0/0.parquet")).unwrap())
        .finish()
        .unwrap();
    let s0_rids: Vec<&str> = s0
        .column("read_idx")
        .unwrap()
        .str()
        .unwrap()
        .into_no_null_iter()
        .collect();
    assert_eq!(s0_rids, vec!["1", "2", "3", "4"]);
    let s0_c1: Vec<String> = s0
        .column("chrom1")
        .unwrap()
        .cast(&DataType::String)
        .unwrap()
        .str()
        .unwrap()
        .into_no_null_iter()
        .map(str::to_string)
        .collect();
    let s0_c2: Vec<String> = s0
        .column("chrom2")
        .unwrap()
        .cast(&DataType::String)
        .unwrap()
        .str()
        .unwrap()
        .into_no_null_iter()
        .map(str::to_string)
        .collect();
    let s0_p1: Vec<u32> = s0
        .column("pos1")
        .unwrap()
        .u32()
        .unwrap()
        .into_no_null_iter()
        .collect();
    let s0_p2: Vec<u32> = s0
        .column("pos2")
        .unwrap()
        .u32()
        .unwrap()
        .into_no_null_iter()
        .collect();
    let s0_mq: Vec<u8> = s0
        .column("mapq")
        .unwrap()
        .u8()
        .unwrap()
        .into_no_null_iter()
        .collect();
    assert_eq!(s0_c1, vec!["A", "A", "A", "B"]);
    assert_eq!(s0_c2, vec!["B", "B", "C", "C"]);
    assert_eq!(s0_p1, vec![220, 420, 420, 510]);
    assert_eq!(s0_p2, vec![110, 510, 310, 310]);
    assert_eq!(s0_mq, vec![60, 40, 0, 0]);

    let s1_q0 = ParquetReader::new(File::open(out_pqs.join("q0/1.parquet")).unwrap())
        .finish()
        .unwrap();
    let s1_q1 = ParquetReader::new(File::open(out_pqs.join("q1/1.parquet")).unwrap())
        .finish()
        .unwrap();
    assert_eq!(s1_q0, s1_q1);
    let expected_s1_rids: Vec<String> = (1..=4u64)
        .map(|k| ((1u64 << 48) | k).to_string())
        .collect();
    let s1_rids: Vec<String> = s1_q0
        .column("read_idx")
        .unwrap()
        .str()
        .unwrap()
        .into_no_null_iter()
        .map(str::to_string)
        .collect();
    assert_eq!(s1_rids, expected_s1_rids);
}

#[test]
fn native_concat_pqs_transforms_handle_multi_row_group_string_chrom_and_unchanged_shards() {
    let directory = tempfile::Builder::new()
        .prefix("porec-native-string-rg-")
        .tempdir_in(std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("target"))
        .unwrap();
    let input = directory.path().join("input.concat.pqs");
    fs::create_dir_all(input.join("q0")).unwrap();
    fs::create_dir_all(input.join("q1")).unwrap();
    fs::write(input.join("_contigsizes"), "A\t1000\nB\t1000\n").unwrap();
    fs::write(
        input.join("_metadata"),
        "{'format-version': '0.2.0', 'is_pqs': True, 'format': 'concat'}\n",
    )
    .unwrap();
    fs::write(
        input.join("_metadata_counts"),
        "q0_records\t6\nq1_records\t4\nq0_concats\t3\nq1_concats\t2\n",
    )
    .unwrap();

    // Shard 0: multi-row-group with String-typed chrom (triggers align_frame_for_chrom)
    let mut df0 = DataFrame::new(vec![
        Series::new("read_idx".into(), &[1u64, 1, 2, 2]).into(),
        Series::new("read_length".into(), &[500u32, 500, 500, 500]).into(),
        Series::new("read_start".into(), &[10u32, 100, 20, 200]).into(),
        Series::new("read_end".into(), &[90u32, 190, 110, 290]).into(),
        Series::new("strand".into(), &["+", "-", "+", "+"] as &[&str])
            .cast(&DataType::Categorical(None, CategoricalOrdering::Physical))
            .unwrap()
            .into(),
        Series::new("chrom".into(), &["A", "A", "A", "A"] as &[&str]).into(),
        Series::new("start".into(), &[100u32, 600, 150, 700]).into(),
        Series::new("end".into(), &[200u32, 700, 250, 800]).into(),
        Series::new("mapping_quality".into(), &[60u8, 60, 0, 0]).into(),
    ])
    .unwrap();
    ParquetWriter::new(File::create(input.join("q0/0.parquet")).unwrap())
        .with_row_group_size(Some(2))
        .finish(&mut df0)
        .unwrap();
    let mut df0_q1 = df0.head(Some(2));
    ParquetWriter::new(File::create(input.join("q1/0.parquet")).unwrap())
        .finish(&mut df0_q1)
        .unwrap();

    // Shard 1: only contig B (unchanged by A-only break/dup/invert-intersect)
    let mut df1 = DataFrame::new(vec![
        Series::new("read_idx".into(), &[3u64, 3]).into(),
        Series::new("read_length".into(), &[500u32, 500]).into(),
        Series::new("read_start".into(), &[10u32, 100]).into(),
        Series::new("read_end".into(), &[90u32, 190]).into(),
        Series::new("strand".into(), &["+", "-"] as &[&str])
            .cast(&DataType::Categorical(None, CategoricalOrdering::Physical))
            .unwrap()
            .into(),
        Series::new("chrom".into(), &["B", "B"] as &[&str]).into(),
        Series::new("start".into(), &[100u32, 600]).into(),
        Series::new("end".into(), &[200u32, 700]).into(),
        Series::new("mapping_quality".into(), &[50u8, 50]).into(),
    ])
    .unwrap();
    ParquetWriter::new(File::create(input.join("q0/1.parquet")).unwrap())
        .finish(&mut df1)
        .unwrap();
    ParquetWriter::new(File::create(input.join("q1/1.parquet")).unwrap())
        .finish(&mut df1)
        .unwrap();

    let bin = env!("CARGO_BIN_EXE_cphasing-rs");

    // 1. porec-intersect on multi-RG String chrom
    let bed = directory.path().join("reg.bed");
    fs::write(&bed, "A\t0\t300\n").unwrap();
    let out_int = directory.path().join("int.concat.pqs");
    let r = Command::new(bin)
        .args(["porec-intersect"])
        .arg(&input)
        .arg(&bed)
        .args(["-t", "2", "-o"])
        .arg(&out_int)
        .output()
        .unwrap();
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    assert_eq!(
        fs::read_to_string(out_int.join("_metadata_counts")).unwrap(),
        "q0_records\t2\nq1_records\t1\nq0_concats\t2\nq1_concats\t1\n"
    );

    // 2. porec-chr2ctg on multi-RG String chrom
    let map_bed = directory.path().join("map.bed");
    fs::write(&map_bed, "A\t0\t500\tA1\nA\t500\t1000\tA2\nB\t0\t1000\tB1\n").unwrap();
    let out_c2c = directory.path().join("c2c.concat.pqs");
    let r = Command::new(bin)
        .args(["porec-chr2ctg", "-i"])
        .arg(&input)
        .args(["-b"])
        .arg(&map_bed)
        .args(["-t", "2", "-o"])
        .arg(&out_c2c)
        .output()
        .unwrap();
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    assert_eq!(
        fs::read_to_string(out_c2c.join("_metadata_counts")).unwrap(),
        "q0_records\t6\nq1_records\t4\nq0_concats\t3\nq1_concats\t2\n"
    );

    // 3. porec-dup on multi-RG String chrom + unchanged shard 1
    let dup_tsv = directory.path().join("dup.tsv");
    fs::write(&dup_tsv, "A\tA_d2\n").unwrap();
    let out_dup = directory.path().join("dup.concat.pqs");
    let r = Command::new(bin)
        .args(["porec-dup"])
        .arg(&input)
        .arg(&dup_tsv)
        .args(["-t", "2", "-o"])
        .arg(&out_dup)
        .output()
        .unwrap();
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    assert_eq!(
        fs::read_to_string(out_dup.join("_metadata_counts")).unwrap(),
        "q0_records\t6\nq1_records\t4\nq0_concats\t3\nq1_concats\t2\n"
    );

    // 4. porec-break on multi-RG String chrom + unchanged shard 1
    let brk_bed = directory.path().join("brk.bed");
    fs::write(&brk_bed, "A\t0\t500\tA_L\nA\t500\t1000\tA_R\n").unwrap();
    let out_brk = directory.path().join("brk.concat.pqs");
    let r = Command::new(bin)
        .args(["porec-break"])
        .arg(&input)
        .arg(&brk_bed)
        .args(["-t", "2", "-o"])
        .arg(&out_brk)
        .output()
        .unwrap();
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    let s0 = ParquetReader::new(File::open(out_brk.join("q0/0.parquet")).unwrap())
        .finish()
        .unwrap();
    let s0_chroms: Vec<String> = s0
        .column("chrom")
        .unwrap()
        .cast(&DataType::String)
        .unwrap()
        .str()
        .unwrap()
        .into_no_null_iter()
        .map(str::to_string)
        .collect();
    assert_eq!(s0_chroms, vec!["A_L", "A_R", "A_L", "A_R"]);
    let s1 = ParquetReader::new(File::open(out_brk.join("q0/1.parquet")).unwrap())
        .finish()
        .unwrap();
    assert_eq!(s1.height(), 2);
}

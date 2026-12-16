use flate2::{Compression, write::GzEncoder};
use polars::prelude::*;
use std::{
    fs,
    io::Write,
    path::Path,
    process::{Command, Output},
};

fn convert(input: &Path, output: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("pairs2cool")
        .arg(input)
        .arg("-o")
        .arg(output)
        .args(["-b", "20k", "-t", "2", "--chunk-size", "1"])
        .args(args)
        .env("POLARS_MAX_THREADS", "2")
        .output()
        .unwrap()
}

fn check_pixels(output: &Path, expected: [&[i64]; 3]) {
    let file = hdf5::File::open(output).unwrap();
    for (name, values) in ["bin1_id", "bin2_id", "count"].iter().zip(expected) {
        assert_eq!(
            file.dataset(&format!("pixels/{name}"))
                .unwrap()
                .read_raw::<i64>()
                .unwrap(),
            values
        );
    }
    let sum: i64 = expected[2].iter().sum();
    assert_eq!(file.attr("sum").unwrap().read_scalar::<i64>().unwrap(), sum);
}

#[test]
fn no_arguments_shows_pairs2cool_help() {
    let output = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("pairs2cool")
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(2));
    let help = String::from_utf8(output.stderr).unwrap();
    assert!(help.contains("Usage: cphasing-rs pairs2cool"));
    assert!(help.contains("--bin-size") && help.contains("--min-mapq"));
}

#[test]
fn gzip_pairs_uses_one_based_coordinates_and_minimum_end_quality() {
    let temp = tempfile::tempdir().unwrap();
    let source = temp.path().join("input.pairs.gz");
    let output = temp.path().join("text.cool");
    let mut gzip = GzEncoder::new(fs::File::create(&source).unwrap(), Compression::fast());
    gzip.write_all(b"#chromsize: a 40000\n#chromsize: b 5\n#columns: chrom1 pos1 chrom2 pos2 mapq1 mapq2\nb\t1\ta\t20000\t1\t60\na\t20000\tb\t1\t1\t2\na\t40000\ta\t20001\t60\t1\na\t1\tb\t5\t60\t0\n").unwrap();
    gzip.finish().unwrap();
    let result = convert(&source, &output, &[]);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    check_pixels(&output, [&[0, 1], &[2, 1], &[2, 1]]);
    assert!(convert(&source, &output, &["-q", "0"]).status.success());
    check_pixels(&output, [&[0, 1], &[2, 1], &[3, 1]]);
    let previous = fs::read(&output).unwrap();
    fs::write(&source, "malformed record").unwrap();
    assert!(!convert(&source, &output, &[]).status.success());
    assert_eq!(fs::read(&output).unwrap(), previous);
}

#[test]
fn pqs_sorts_contigs_uses_cphasing_boundaries_and_only_reads_q0() {
    let temp = tempfile::tempdir().unwrap();
    let source = temp.path().join("pairs.pqs");
    fs::create_dir_all(source.join("q0")).unwrap();
    fs::create_dir(source.join("q1")).unwrap();
    fs::write(source.join("_metadata"), "{'format': 'pairs'}").unwrap();
    fs::write(source.join("_contigsizes"), "b\t5\na\t40000\n").unwrap();
    let mut frame = df!("chrom1" => ["b", "a", "a", "a"], "pos1" => [0u32, 20000, 40000, 1],
                        "chrom2" => ["a", "b", "a", "b"], "pos2" => [20000u32, 1, 20001, 5],
                        "mapq" => [1u8, 2, 60, 0])
    .unwrap();
    let shard = source.join("q0/0.parquet");
    ParquetWriter::new(fs::File::create(&shard).unwrap())
        .with_row_group_size(Some(2))
        .finish(&mut frame)
        .unwrap();
    fs::hard_link(&shard, source.join("q1/0.parquet")).unwrap();
    for (name, args) in [
        ("default.cool", &[][..]),
        ("q1.cool", &["-q", "1"][..]),
        ("no-cn-info.cool", &["--use-cn"][..]),
    ] {
        let output = temp.path().join(name);
        let result = convert(&source, &output, args);
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        check_pixels(&output, [&[1, 1], &[1, 2], &[1, 2]]);
    }
    let output = temp.path().join("q0.cool");
    let result = convert(&source, &output, &["-q", "0"]);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    check_pixels(&output, [&[0, 1, 1], &[2, 1, 2], &[1, 1, 2]]);
}

#[test]
fn packed_pqs_keeps_wide_positions_and_aggregates_an_oversized_bucket() {
    let temp = tempfile::tempdir().unwrap();
    let source = temp.path().join("wide.pqs");
    fs::create_dir_all(source.join("q0")).unwrap();
    fs::write(source.join("_metadata"), "{'format':'pairs'}").unwrap();
    fs::write(source.join("_contigsizes"), "a 6000000000\n").unwrap();
    // With one worker the bucket exceeds the 65,536-key read budget.
    let n = 65_537;
    let mut frame = df!("chrom1" => vec!["a"; n], "pos1" => vec![5_000_000_000u64; n],
                        "chrom2" => vec!["a"; n], "pos2" => vec![4_000_000_000u32; n],
                        "mapq" => vec![1u8; n])
    .unwrap();
    ParquetWriter::new(fs::File::create(source.join("q0/0.parquet")).unwrap())
        .finish(&mut frame)
        .unwrap();
    let output = temp.path().join("wide.cool");
    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("pairs2cool")
        .arg(&source)
        .arg("-o")
        .arg(&output)
        .args(["-b", "1000000000", "-t", "1", "--chunk-size", "32768"])
        .env("POLARS_MAX_THREADS", "1")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    check_pixels(&output, [&[4], &[5], &[n as i64]]);
}

#[test]
fn headerless_text_uses_external_sizes_and_cleans_up_on_error() {
    let temp = tempfile::tempdir().unwrap();
    let source = temp.path().join("input.pairs");
    let output = temp.path().join("output.cool");
    let sizes = temp.path().join("sizes");
    fs::write(&sizes, "a\t40000\n").unwrap();
    fs::write(&source, "r\ta\t1\ta\t40000\t+\t-\n").unwrap();
    let args = ["--contigsizes", sizes.to_str().unwrap()];
    let failed = convert(&source, &output, &args);
    assert!(!failed.status.success());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("requires mapq"));
    assert_eq!(fs::read_dir(temp.path()).unwrap().count(), 2);
    let result = convert(&source, &output, &[args[0], args[1], "-q", "0"]);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    check_pixels(&output, [&[0], &[1], &[1]]);
}

#[test]
fn pqs_without_mapq_accepts_unfiltered_conversion_and_empty_matrices() {
    let temp = tempfile::tempdir().unwrap();
    let source = temp.path().join("empty.pqs");
    fs::create_dir_all(source.join("q0")).unwrap();
    fs::write(source.join("_metadata"), r#"{"format":"pairs"}"#).unwrap();
    fs::write(source.join("_contigsizes"), "a\t5\n").unwrap();
    let empty = temp.path().join("empty.cool");
    let result = convert(&source, &empty, &[]);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    check_pixels(&empty, [&[], &[], &[]]);
    let file = hdf5::File::open(&empty).unwrap();
    assert_eq!(
        file.dataset("indexes/bin1_offset")
            .unwrap()
            .read_raw::<i64>()
            .unwrap(),
        [0, 0]
    );

    let mut frame = df!("chrom1" => ["a"], "pos1" => [0u32],
                        "chrom2" => ["a"], "pos2" => [2u32])
    .unwrap();
    ParquetWriter::new(fs::File::create(source.join("q0/input.pq")).unwrap())
        .finish(&mut frame)
        .unwrap();
    let one = temp.path().join("one.cool");
    let result = convert(&source, &one, &["-q", "0"]);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    check_pixels(&one, [&[0], &[0], &[1]]);
    let filtered = temp.path().join("filtered.cool");
    let result = convert(&source, &filtered, &[]);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("requires a mapq column"));
    assert!(!filtered.exists());
}

#[test]
fn cn_distributes_global_counts_like_python() {
    let temp = tempfile::tempdir().unwrap();
    let source = temp.path().join("input.pqs");
    fs::create_dir_all(source.join("q0")).unwrap();
    fs::write(source.join("_metadata"), "{'format':'pairs'}").unwrap();
    fs::write(source.join("_contigsizes"), "B\t20005\nA\t40005\n").unwrap();
    fs::write(source.join("cn.info"), "A 2\nB 3\n").unwrap();
    // Eight inter-contig contacts in both orientations and across two shards.
    for i in 0..2 {
        let (first, second) = if i == 0 { ("A", "B") } else { ("B", "A") };
        let mut frame = df!("chrom1" => [first, first, first, first, "A", "B"],
            "pos1" => [20001u32, 20001, 20001, 20001, 5, 1],
            "chrom2" => [second, second, second, second, "A", "B"],
            "pos2" => [20001u32, 20001, 20001, 20001, 40001, 5],
            "mapq" => [1u8, 1, 1, 1, i, 1])
        .unwrap();
        ParquetWriter::new(fs::File::create(source.join(format!("q0/{i}.parquet"))).unwrap())
            .finish(&mut frame)
            .unwrap();
    }
    let raw = temp.path().join("raw.cool");
    let result = convert(&source, &raw, &[]);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    check_pixels(&raw, [&[0, 1, 3], &[2, 4, 3], &[1, 8, 2]]);
    let output = temp.path().join("copies.cool");
    let result = convert(&source, &output, &["--use-cn"]);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    // Python's personalized BLAKE2b rotation for raw pixel (1,4) is 2 mod 6.
    check_pixels(
        &output,
        [
            &[1, 1, 1, 3, 4, 4, 4, 8, 10],
            &[7, 9, 11, 5, 7, 9, 11, 8, 10],
            &[1, 1, 2, 1, 2, 1, 1, 1, 1],
        ],
    );
    let file = hdf5::File::open(&output).unwrap();
    assert_eq!(
        file.dataset("indexes/chrom_offset")
            .unwrap()
            .read_raw::<i64>()
            .unwrap(),
        [0, 3, 6, 8, 10, 12]
    );
}

#[test]
fn cn_rejects_invalid_dictionaries_and_text_input() {
    let temp = tempfile::tempdir().unwrap();
    let source = temp.path().join("input.pqs");
    fs::create_dir_all(source.join("q0")).unwrap();
    fs::write(source.join("_metadata"), "{'format':'pairs'}").unwrap();
    fs::write(source.join("_contigsizes"), "A 5\nA_d2 5\n").unwrap();
    let output = temp.path().join("invalid.cool");
    for (info, expected) in [
        ("X 1", "absent"),
        ("A 2", "conflicts"),
        ("A 0", "at least 1"),
        ("A 1\nA 2", "duplicate"),
    ] {
        fs::write(source.join("cn.info"), info).unwrap();
        let result = convert(&source, &output, &["--use-cn"]);
        assert!(!result.status.success());
        assert!(String::from_utf8_lossy(&result.stderr).contains(expected));
        assert!(!output.exists());
    }
    let text = temp.path().join("input.pairs");
    fs::write(&text, "#chromsize: A 5\n").unwrap();
    let result = convert(&text, &output, &["--use-cn"]);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("requires a pairs PQS"));
    assert!(!output.exists());
}

#[test]
fn concat_pqs_matches_concat2pairs_and_respects_mapq_and_max_order() {
    let temp = tempfile::tempdir().unwrap();
    let concat_dir = temp.path().join("input.concat.pqs");
    fs::create_dir_all(concat_dir.join("q0")).unwrap();
    fs::create_dir_all(concat_dir.join("q1")).unwrap();
    fs::write(
        concat_dir.join("_metadata"),
        "{'is_pqs': True, 'format': 'concat', 'is_with_mapq': True}",
    )
    .unwrap();
    let contigsizes = concat_dir.join("_contigsizes");
    fs::write(&contigsizes, "b\t40000\na\t40000\n").unwrap();

    // Read 1 (order 3): (a, 1000..2000 mq=60), (a, 21000..22000 mq=60), (b, 5000..6000 mq=0)
    // Read 2 (order 2): (a, 25000..26000 mq=10), (b, 25000..26000 mq=20)
    // Read 3 (order 4): 2 high-MAPQ + 2 MAPQ=0 fragments (q0 order=4 >= max_order=4, q1 order=2 < 4)
    // Must be excluded by --max-order 4 identically to concat2pairs -> pairs2cool!
    let mut frame_q0 = df!(
        "read_idx" => [1u64, 1, 1, 2, 2, 3, 3, 3, 3],
        "read_start" => [0u32, 100, 200, 0, 100, 0, 100, 200, 300],
        "chrom" => ["a", "a", "b", "a", "b", "a", "a", "b", "b"],
        "start" => [1000u32, 21000, 5000, 25000, 25000, 100, 20100, 100, 20100],
        "end" => [2000u32, 22000, 6000, 26000, 26000, 500, 20500, 500, 20500],
        "strand" => ["+", "+", "+", "+", "+", "+", "+", "+", "+"],
        "mapping_quality" => [60u8, 60, 0, 10, 20, 60, 60, 0, 0],
    )
    .unwrap();
    let mq_mask = frame_q0.column("mapping_quality").unwrap().u8().unwrap().gt_eq(1);
    let mut frame_q1 = frame_q0.filter(&mq_mask).unwrap();
    ParquetWriter::new(fs::File::create(concat_dir.join("q0/0.parquet")).unwrap())
        .finish(&mut frame_q0)
        .unwrap();
    ParquetWriter::new(fs::File::create(concat_dir.join("q1/0.parquet")).unwrap())
        .finish(&mut frame_q1)
        .unwrap();
    fs::write(
        concat_dir.join("_metadata_counts"),
        format!("q0_records {}\nq1_records {}\n", frame_q0.height(), frame_q1.height()),
    )
    .unwrap();

    // Reference: concat2pairs -> pairs2cool
    let pairs_dir = temp.path().join("ref.pairs.pqs");
    let c2p = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .args(["concat2pairs", concat_dir.to_str().unwrap(), contigsizes.to_str().unwrap()])
        .args(["-o", pairs_dir.to_str().unwrap(), "-q", "0", "-t", "2"])
        .output()
        .unwrap();
    assert!(c2p.status.success(), "{}", String::from_utf8_lossy(&c2p.stderr));

    for (tag, args) in [("q1", &["-q", "1"][..]), ("q0", &["-q", "0"][..])] {
        let ref_cool = temp.path().join(format!("ref_{tag}.cool"));
        let direct_cool = temp.path().join(format!("direct_{tag}.cool"));
        let r1 = convert(&pairs_dir, &ref_cool, args);
        assert!(r1.status.success(), "{}", String::from_utf8_lossy(&r1.stderr));
        let r2 = convert(&concat_dir, &direct_cool, args);
        assert!(r2.status.success(), "{}", String::from_utf8_lossy(&r2.stderr));

        let f_ref = hdf5::File::open(&ref_cool).unwrap();
        let f_dir = hdf5::File::open(&direct_cool).unwrap();
        for ds in ["pixels/bin1_id", "pixels/bin2_id", "pixels/count"] {
            assert_eq!(
                f_ref.dataset(ds).unwrap().read_raw::<i64>().unwrap(),
                f_dir.dataset(ds).unwrap().read_raw::<i64>().unwrap(),
                "dataset {ds} mismatch for {tag}"
            );
        }
        assert_eq!(
            f_ref.attr("sum").unwrap().read_scalar::<i64>().unwrap(),
            f_dir.attr("sum").unwrap().read_scalar::<i64>().unwrap(),
            "sum mismatch for {tag}"
        );
    }

    // --max-order 4 excludes Read 3 (q0 order 4 even though q1 order is 2),
    // leaving Read 1 (a0-a1) + Read 2 (a1-b1) at q>=1.
    // Sorted contigs: a=[0,1], b=[2,3] -> pixels (0,1):1 and (1,3):1.
    let capped_cool = temp.path().join("capped.cool");
    let r_cap = convert(&concat_dir, &capped_cool, &["-q", "1", "--max-order", "4"]);
    assert!(r_cap.status.success(), "{}", String::from_utf8_lossy(&r_cap.stderr));
    check_pixels(&capped_cool, [&[0, 1], &[1, 3], &[1, 1]]);
}

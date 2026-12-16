use std::fs;
use std::process::Command;

use cphasing::clm::{ClmbReader, ClmbWriter, encode_endpoint};

fn clmb_as_text(path: impl AsRef<std::path::Path>) -> String {
    let mut reader = ClmbReader::open(path).unwrap();
    let contigs = reader.header.contigs.clone();
    let mut output = String::new();
    while let Some(block) = reader.next_block().unwrap() {
        for record in block {
            let orientation1 = if record.orientation1() == 0 { '+' } else { '-' };
            let orientation2 = if record.orientation2() == 0 { '+' } else { '-' };
            let distances = record
                .distances
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(" ");
            output.push_str(&format!(
                "{}{} {}{}\t{}\t{}\n",
                contigs[record.contig1() as usize],
                orientation1,
                contigs[record.contig2() as usize],
                orientation2,
                record.distances.len(),
                distances
            ));
        }
    }
    output
}

#[test]
fn gfa_contacts_cli_aggregates_end_evidence() {
    let directory = tempfile::tempdir().unwrap();
    let segments = directory.path().join("segments.tsv");
    let contacts = directory.path().join("contacts.tsv");
    let links = directory.path().join("links.tsv");
    let output = directory.path().join("output.tsv");
    fs::write(&segments, "A\t100\nB\t200\nC\t100\n").unwrap();
    fs::write(
        &contacts,
        "A_1\tB_0\t2\nB_0\tA_1\t3\nA_1\tC_0\t10\nC_1\tB_0\t8\n",
    )
    .unwrap();
    fs::write(&links, "A\tR\tB\tL\n").unwrap();

    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("gfa")
        .arg("aggregate-contacts")
        .arg("--segments")
        .arg(&segments)
        .arg("--contacts")
        .arg(&contacts)
        .arg("--gfa-links")
        .arg(&links)
        .arg("--output")
        .arg(&output)
        .output()
        .unwrap();

    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(
        fs::read_to_string(output).unwrap(),
        "#Segment1\tEnd1\tSegment2\tEnd2\tCount\tScore\tCompetitor1\tCompetitor2\nA\tR\tB\tL\t5\t0.001\t0.004\t0.0016\n"
    );
}

#[test]
fn gfa_contract_inputs_cli_updates_block_distances() {
    let directory = tempfile::tempdir().unwrap();
    let mapping = directory.path().join("mapping.tsv");
    let contacts = directory.path().join("input.contacts");
    let clm = directory.path().join("input.clm");
    let output_contacts = directory.path().join("output.contacts");
    let output_clm = directory.path().join("output.clmb");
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

    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("gfa")
        .arg("contract-inputs")
        .arg("--mapping")
        .arg(&mapping)
        .arg("--contacts")
        .arg(&contacts)
        .arg("--contacts-output")
        .arg(&output_contacts)
        .arg("--clm")
        .arg(&clm)
        .arg("--clm-output")
        .arg(&output_clm)
        .arg("--tmp-dir")
        .arg(directory.path())
        .arg("--sort-buffer")
        .arg("1M")
        .arg("--threads")
        .arg("4")
        .output()
        .unwrap();

    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(
        String::from_utf8_lossy(&result.stderr)
            .contains("GFA preprocessing timing: output sorting:")
    );
    assert_eq!(
        fs::read_to_string(output_contacts).unwrap(),
        "C_1\tblock_0\t6\n"
    );
    assert_eq!(
        clmb_as_text(output_clm),
        "block+ C+\t2\t152 162\nblock+ C-\t1\t156\nblock- C+\t1\t132\nblock- C-\t1\t136\n"
    );
}

#[test]
fn gfa_contract_inputs_cli_routes_clm_directly_to_cluster_files() {
    let directory = tempfile::tempdir().unwrap();
    let mapping = directory.path().join("mapping.tsv");
    let contacts = directory.path().join("input.contacts");
    let clm = directory.path().join("input.clm");
    let clusters = directory.path().join("clusters.txt");
    let output_contacts = directory.path().join("output.contacts");
    let output_dir = directory.path().join("split-clm");
    fs::write(
        &mapping,
        "A\tblock\tblock_0\tblock_0\t+\t135\t100\t-\t100\t135\n\
B\tblock\tblock_1\tblock_1\t+\t0\t95\t-\t95\t0\n\
C\tC\tC_0\tC_1\t+\t0\t7\t-\t0\t11\n\
D\tD\tD_0\tD_1\t+\t0\t0\t-\t0\t0\n",
    )
    .unwrap();
    fs::write(&contacts, "A_0\tC_1\t2\n").unwrap();
    fs::write(
        &clm,
        "A+ C+\t2\t10 20\nB- C+\t1\t30\nA+ D+\t1\t99\nA+ B+\t1\t5\n",
    )
    .unwrap();
    fs::write(
        &clusters,
        "group1\t2\tblock C\ngroup2\t2\tblock D\ngroup3\t0\n",
    )
    .unwrap();

    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("gfa")
        .arg("contract-inputs")
        .arg("--mapping")
        .arg(&mapping)
        .arg("--contacts")
        .arg(&contacts)
        .arg("--contacts-output")
        .arg(&output_contacts)
        .arg("--clm")
        .arg(&clm)
        .arg("--clusters")
        .arg(&clusters)
        .arg("--clm-output-dir")
        .arg(&output_dir)
        .arg("--tmp-dir")
        .arg(directory.path())
        .arg("--sort-buffer")
        .arg("1M")
        .arg("--threads")
        .arg("4")
        .output()
        .unwrap();

    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let group1_reader = ClmbReader::open(output_dir.join("group1.clmb")).unwrap();
    assert_eq!(group1_reader.header.target_block_size, 256 * 1024);
    assert_eq!(
        clmb_as_text(output_dir.join("group1.clmb")),
        "block+ C+\t2\t152 162\nblock- C+\t1\t132\n"
    );
    assert_eq!(
        clmb_as_text(output_dir.join("group2.clmb")),
        "block+ D+\t1\t234\n"
    );
    assert_eq!(clmb_as_text(output_dir.join("group3.clmb")), "");
}

#[test]
fn gfa_contract_inputs_cli_remaps_clmb_blocks_in_parallel() {
    let directory = tempfile::tempdir().unwrap();
    let mapping = directory.path().join("mapping.tsv");
    let contacts = directory.path().join("input.contacts");
    let clmb = directory.path().join("input.clmb");
    let clusters = directory.path().join("clusters.txt");
    let output_contacts = directory.path().join("output.contacts");
    let output_dir = directory.path().join("split-clm");
    fs::write(
        &mapping,
        "A\tblock\tblock_0\tblock_0\t+\t135\t100\t-\t100\t135\n\
B\tblock\tblock_1\tblock_1\t+\t0\t95\t-\t95\t0\n\
C\tC\tC_0\tC_1\t+\t0\t7\t-\t0\t11\n\
D\tD\tD_0\tD_1\t+\t0\t0\t-\t0\t0\n",
    )
    .unwrap();
    fs::write(&contacts, "A_0\tC_1\t2\n").unwrap();
    fs::write(
        &clusters,
        "group1\t2\tblock C\ngroup2\t2\tblock D\ngroup3\t0\n",
    )
    .unwrap();
    let contigs = vec!["A".into(), "B".into(), "C".into(), "D".into()];
    let mut writer = ClmbWriter::create_synchronous(&clmb, &contigs, 20, None, None).unwrap();
    writer
        .write_record(
            encode_endpoint(0, 0).unwrap(),
            encode_endpoint(2, 0).unwrap(),
            &[10, 20],
        )
        .unwrap();
    writer
        .write_record(
            encode_endpoint(1, 1).unwrap(),
            encode_endpoint(2, 0).unwrap(),
            &[30],
        )
        .unwrap();
    writer
        .write_record(
            encode_endpoint(0, 0).unwrap(),
            encode_endpoint(3, 0).unwrap(),
            &[99],
        )
        .unwrap();
    writer
        .write_record(
            encode_endpoint(0, 0).unwrap(),
            encode_endpoint(1, 0).unwrap(),
            &[5],
        )
        .unwrap();
    writer.finish().unwrap();

    let result = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
        .arg("gfa")
        .arg("contract-inputs")
        .arg("--mapping")
        .arg(&mapping)
        .arg("--contacts")
        .arg(&contacts)
        .arg("--contacts-output")
        .arg(&output_contacts)
        .arg("--clm")
        .arg(&clmb)
        .arg("--clusters")
        .arg(&clusters)
        .arg("--clm-output-dir")
        .arg(&output_dir)
        .arg("--threads")
        .arg("4")
        .output()
        .unwrap();

    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(
        String::from_utf8_lossy(&result.stderr).contains("GFA preprocessing timing: contract CLM:")
    );
    assert_eq!(
        clmb_as_text(output_dir.join("group1.clmb")),
        "block+ C+\t2\t152 162\nblock- C+\t1\t132\n"
    );
    assert_eq!(
        clmb_as_text(output_dir.join("group2.clmb")),
        "block+ D+\t1\t234\n"
    );
    assert_eq!(clmb_as_text(output_dir.join("group3.clmb")), "");
}

#[test]
fn grouped_contacts_use_last_common_group_and_preserve_sorted_counts() {
    use std::io::Read;

    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let mapping = dir.join("map");
    let clusters = dir.join("clusters");
    let contacts = dir.join("contacts");
    let groups = dir.join("groups");
    fs::write(&mapping, ["A", "B", "C", "D"].map(|s|
        format!("{s}\t{s}\t{s}_0\t{s}_1\t+\t0\t0\t-\t0\t0\n")).concat()).unwrap();
    fs::write(&clusters, "first A A B\nlast A B C\nempty\n").unwrap();
    for (input, first, last) in [
        ("C_0\tB_0\t1\nA_0\tB_1\t1.25\nB_1\tA_0\t2.5\n", "", "A_0\tB_1\t3.75\nB_0\tC_0\t1\n"),
        ("D_0\tC_1\t1\n", "", ""),
        ("", "A_0\tA_1\t0\n", ""),
    ] {
        fs::write(&contacts, input).unwrap();
        let run = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
            .args(["gfa", "contract-inputs", "--contacts"]).arg(&contacts)
            .arg("--mapping").arg(&mapping).arg("--clusters").arg(&clusters)
            .arg("--contacts-output-dir").arg(&groups).args(["-t", "2"]).output().unwrap();
        assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
        for (group, expected) in [("first", first), ("last", last), ("empty", "")] {
            let file = fs::File::open(groups.join(format!("{group}.split.contacts.gz"))).unwrap();
            let mut actual = String::new();
            flate2::read::GzDecoder::new(file).read_to_string(&mut actual).unwrap();
            assert_eq!(actual, expected);
        }
    }
}

#[test]
fn grouped_gzip_matches_splitcontacts_across_compression_blocks() {
    use std::io::Write;

    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let mapping = dir.join("mapping.tsv");
    let clusters = dir.join("clusters.txt");
    let contacts = dir.join("contacts.tsv");
    let grouped = dir.join("grouped");
    let baseline = dir.join("baseline");
    fs::create_dir(&baseline).unwrap();
    let names: Vec<_> = (0..160).map(|i| format!("segment{i:03}")).collect();
    fs::write(&clusters, format!("chr {}\n", names.join(" "))).unwrap();
    let mut map = fs::File::create(&mapping).unwrap();
    let mut rows = std::io::BufWriter::new(fs::File::create(&contacts).unwrap());
    for (i, a) in names.iter().enumerate() {
        writeln!(map, "{a}\t{a}\t{a}_0\t{a}_1\t+\t0\t0\t-\t0\t0").unwrap();
        for (j, b) in names.iter().enumerate().skip(i + 1) {
            writeln!(rows, "{a}_0\t{b}_1\t{}", (i * j) % 997).unwrap();
        }
    }
    rows.flush().unwrap();
    let binary = env!("CARGO_BIN_EXE_cphasing-rs");
    let split = Command::new(binary)
        .current_dir(&baseline)
        .arg("splitcontacts").arg(&contacts).arg(&clusters)
        .output().unwrap();
    assert!(split.status.success(), "{}", String::from_utf8_lossy(&split.stderr));
    let contract = Command::new(binary)
        .args(["gfa", "contract-inputs", "--mapping"]).arg(&mapping)
        .arg("--contacts").arg(&contacts).arg("--clusters").arg(&clusters)
        .arg("--contacts-output-dir").arg(&grouped).args(["-t", "2"])
        .output().unwrap();
    assert!(contract.status.success(), "{}", String::from_utf8_lossy(&contract.stderr));
    let name = "chr.split.contacts.gz";
    assert!(fs::read(grouped.join(name)).unwrap() == fs::read(baseline.join(name)).unwrap());
}

#[test]
fn query_contacts_preserves_order_zero_and_missing_values() {
    use std::io::Write;
    use std::process::Stdio;

    let dir = tempfile::tempdir().unwrap();
    let contacts = dir.path().join("input.tsv");
    let run = |text: &str| {
        fs::write(&contacts, text).unwrap();
        let mut child = Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
            .args(["gfa", "query-contacts"])
            .arg(&contacts)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        let mut stdin = child.stdin.take().unwrap();
        stdin.write_all(b"A_0\tB_1\nA_1\tB_1\nC_0\tB_1\n").unwrap();
        drop(stdin);
        child.wait_with_output().unwrap()
    };
    let output = run("B_1\tA_0\t1e16\nA_0\tB_1\t1\nB_1\tA_0\t1\nB_1\tA_1\t0");
    assert!(output.status.success());
    assert_eq!(output.stdout.len(), 24);
    let values: Vec<_> = output.stdout.chunks_exact(8)
        .map(|v| f64::from_le_bytes(v.try_into().unwrap())).collect();
    assert_eq!(&values[..2], &[1e16, 0.0]);
    assert!(values[2].is_nan());

    let unsupported = run("A_0\tB_1\t1\nunrequested_0\tX_1\t-1\n");
    assert_eq!(unsupported.status.code(), Some(3));
    assert!(unsupported.stdout.is_empty());
}

#[test]
fn gfa_strip_seq_handles_plain_gzip_topology_only_and_long_lines() {
    use flate2::Compression;
    use flate2::write::GzEncoder;
    use std::io::Write;

    let dir = tempfile::tempdir().unwrap();
    let long_seq = "ACGT".repeat(300_000); // 1.2 Mb > 1 MiB streaming buffer
    let raw_gfa = format!(
        "H\tVN:Z:1.0\r\n\
         # comment line\n\
         S\tu1\tACGTACGT\trd:i:28\tKC:i:224\r\n\
         A\tu1\t0\t+\tread1\t0\t1000\n\
         S\tu2\t{long_seq}\tLN:i:1200000\trd:i:32\n\
         S\tu3\t*\tLN:i:500\trd:i:15\n\
         S\tu4\t*\trd:i:12\n\
         S\tu5\tA\n\
         L\tu1\t+\tu2\t+\t100M\tL1:i:50\n\
         P\tp1\tu1+,u2+\t*\n\
         \n\
         S\tu6\tTTGGCC"
    );

    let plain_in = dir.path().join("in.gfa");
    let gz_in = dir.path().join("in.gfa.gz");
    let out_full = dir.path().join("out.full.gfa");
    let out_topo = dir.path().join("out.topo.gfa");
    let out_gz_topo = dir.path().join("out.gz.topo.gfa");
    fs::write(&plain_in, &raw_gfa).unwrap();

    // Multi-member gzip to verify MultiGzDecoder/Mgzip handling too
    let mid = raw_gfa.len() / 2;
    let mut gz_bytes = Vec::new();
    {
        let mut enc1 = GzEncoder::new(&mut gz_bytes, Compression::fast());
        enc1.write_all(&raw_gfa.as_bytes()[..mid]).unwrap();
        enc1.finish().unwrap();
    }
    {
        let mut enc2 = GzEncoder::new(&mut gz_bytes, Compression::fast());
        enc2.write_all(&raw_gfa.as_bytes()[mid..]).unwrap();
        enc2.finish().unwrap();
    }
    fs::write(&gz_in, gz_bytes).unwrap();

    let binary = env!("CARGO_BIN_EXE_cphasing-rs");

    // 1. Plain input, default (preserve non-topology lines, strip S sequences only)
    let r1 = Command::new(binary)
        .args(["gfa", "strip-seq"])
        .arg(&plain_in)
        .args(["-o"])
        .arg(&out_full)
        .output()
        .unwrap();
    assert!(r1.status.success(), "{}", String::from_utf8_lossy(&r1.stderr));
    let full_text = fs::read_to_string(&out_full).unwrap();
    assert!(full_text.contains("# comment line\n"));
    assert!(full_text.contains("A\tu1\t0\t+\tread1\t0\t1000\n"));
    assert!(full_text.contains("P\tp1\tu1+,u2+\t*\n"));
    assert!(full_text.contains("S\tu1\t*\tLN:i:8\trd:i:28\tKC:i:224\n"));
    assert!(full_text.contains("S\tu2\t*\tLN:i:1200000\trd:i:32\n"));
    assert!(full_text.contains("S\tu3\t*\tLN:i:500\trd:i:15\n"));
    assert!(full_text.contains("S\tu4\t*\trd:i:12\n"));
    assert!(full_text.contains("S\tu5\t*\tLN:i:1\n"));
    assert!(full_text.contains("S\tu6\t*\tLN:i:6\n"));
    assert!(!full_text.contains("ACGTACGT"));

    // 2. Plain input with --topology-only
    let r2 = Command::new(binary)
        .args(["gfa", "strip-seq", "--topology-only"])
        .arg(&plain_in)
        .args(["-o"])
        .arg(&out_topo)
        .output()
        .unwrap();
    assert!(r2.status.success(), "{}", String::from_utf8_lossy(&r2.stderr));
    let topo_text = fs::read_to_string(&out_topo).unwrap();
    let expected_topo = "\
H\tVN:Z:1.0\r\n\
S\tu1\t*\tLN:i:8\trd:i:28\tKC:i:224\n\
S\tu2\t*\tLN:i:1200000\trd:i:32\n\
S\tu3\t*\tLN:i:500\trd:i:15\n\
S\tu4\t*\trd:i:12\n\
S\tu5\t*\tLN:i:1\n\
L\tu1\t+\tu2\t+\t100M\tL1:i:50\n\
S\tu6\t*\tLN:i:6\n";
    assert_eq!(topo_text, expected_topo);

    // 3. Multi-member gzip input with --topology-only must match plain byte-for-byte
    let r3 = Command::new(binary)
        .args(["gfa", "strip-seq", "--topology-only", "-t", "2"])
        .arg(&gz_in)
        .args(["-o"])
        .arg(&out_gz_topo)
        .output()
        .unwrap();
    assert!(r3.status.success(), "{}", String::from_utf8_lossy(&r3.stderr));
    assert_eq!(fs::read_to_string(&out_gz_topo).unwrap(), expected_topo);
}

#[test]
fn gfa_strip_seq_rejects_missing_input_and_same_file_overwrite() {
    let dir = tempfile::tempdir().unwrap();
    let missing = dir.path().join("does_not_exist.gfa");
    let out = dir.path().join("should_not_exist.gfa");
    let binary = env!("CARGO_BIN_EXE_cphasing-rs");

    let r1 = Command::new(binary)
        .args(["gfa", "strip-seq"])
        .arg(&missing)
        .args(["-o"])
        .arg(&out)
        .output()
        .unwrap();
    assert!(!r1.status.success());
    assert!(!out.exists(), "output file should not be created on missing input");

    let existing = dir.path().join("same.gfa");
    fs::write(&existing, "S\tu1\tACGT\n").unwrap();
    let r2 = Command::new(binary)
        .args(["gfa", "strip-seq"])
        .arg(&existing)
        .args(["-o"])
        .arg(&existing)
        .output()
        .unwrap();
    assert!(!r2.status.success());
    assert_eq!(fs::read_to_string(&existing).unwrap(), "S\tu1\tACGT\n");

    // Non-gzip bytes with .gz suffix must fail cleanly instead of silently returning empty topology
    let bad_gz = dir.path().join("corrupt.gfa.gz");
    fs::write(&bad_gz, "NOT_GZIP_HEADER\nS\tu1\tACGT\n").unwrap();
    let r3 = Command::new(binary)
        .args(["gfa", "strip-seq", "--topology-only"])
        .arg(&bad_gz)
        .args(["-o", "-"])
        .output()
        .unwrap();
    assert!(!r3.status.success(), "corrupt .gz header must fail");
}

#[test]
fn gfa_strip_seq_supports_plain_and_gzipped_stdin() {
    use flate2::Compression;
    use flate2::write::GzEncoder;
    use std::io::Write;
    use std::process::Stdio;

    let raw = "H\tVN:Z:1.0\nS\tu1\tACGTAC\trd:i:25\nA\tu1\t0\t+\tr1\t0\t6\nL\tu1\t+\tu2\t+\t10M\n";
    let expected = "H\tVN:Z:1.0\nS\tu1\t*\tLN:i:6\trd:i:25\nL\tu1\t+\tu2\t+\t10M\n";
    let mut gz_bytes = Vec::new();
    {
        let mut enc = GzEncoder::new(&mut gz_bytes, Compression::fast());
        enc.write_all(raw.as_bytes()).unwrap();
        enc.finish().unwrap();
    }

    let binary = env!("CARGO_BIN_EXE_cphasing-rs");
    for payload in [raw.as_bytes(), gz_bytes.as_slice()] {
        let mut child = Command::new(binary)
            .args(["gfa", "strip-seq", "--topology-only", "-", "-o", "-"])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        child.stdin.take().unwrap().write_all(payload).unwrap();
        let out = child.wait_with_output().unwrap();
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        assert_eq!(String::from_utf8(out.stdout).unwrap(), expected);
    }
}

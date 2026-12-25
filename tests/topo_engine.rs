use std::fs;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use clap::FromArgMatches;
use cphasing::topo_engine::cli::TopoEngineCommands;

fn test_tempdir() -> tempfile::TempDir {
    let base = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("target")
        .join("test_tmp");
    fs::create_dir_all(&base).expect("create target/test_tmp");
    tempfile::tempdir_in(&base).expect("create temp dir under target/test_tmp")
}

fn cphasing_bin() -> Command {
    Command::new(env!("CARGO_BIN_EXE_cphasing-rs"))
}

fn parse_topo_engine(args: &[&str]) -> TopoEngineCommands {
    let mut full = vec!["cphasing-rs", "topo-engine"];
    full.extend_from_slice(args);
    let matches = cphasing::cli::cli()
        .try_get_matches_from(full)
        .expect("CLI parse should succeed");
    let (name, sub) = matches.subcommand().expect("topo-engine subcommand");
    assert_eq!(name, "topo-engine");
    TopoEngineCommands::from_arg_matches(sub).expect("TopoEngineCommands parse should succeed")
}

#[test]
fn topo_engine_cli_parses_all_nine_subcommands() {
    let cmd = cphasing::topo_engine::cli::cli();
    let names: Vec<&str> = cmd.get_subcommands().map(|s| s.get_name()).collect();
    assert_eq!(
        names,
        vec![
            "evidence",
            "contract-batch",
            "gap-pairs",
            "profile3c",
            "chimera-audit",
            "global-matrix",
            "scaffold-order",
            "gap-engine",
            "dm-engine",
            "strand-vote",
        ]
    );

    let root_help = cphasing::cli::cli().render_help().to_string();
    assert!(root_help.contains("topo-engine"));

    assert_eq!(
        parse_topo_engine(&[
            "evidence",
            "--meta",
            "m.tsv",
            "--out-pairs",
            "p.tsv",
            "--out-exposure",
            "e.tsv",
        ]),
        TopoEngineCommands::Evidence {
            meta: PathBuf::from("m.tsv"),
            pairs_pqs: None,
            pairs_file: None,
            concat_pqs: None,
            concat_file: None,
            min_mapq: 1,
            end_window: 500_000,
            decay_scale: 250_000.0,
            max_order: 64,
            out_pairs: PathBuf::from("p.tsv"),
            out_exposure: PathBuf::from("e.tsv"),
            out_hyperedges: None,
            out_hyperedges_bin: None,
            threads: 4,
        }
    );

    assert_eq!(
        parse_topo_engine(&[
            "contract-batch",
            "--map",
            "map.tsv",
            "--block-sizes",
            "sizes.tsv",
            "--q1-only",
            "-t",
            "4",
        ]),
        TopoEngineCommands::ContractBatch {
            map: PathBuf::from("map.tsv"),
            bridge_routing: None,
            block_sizes: PathBuf::from("sizes.tsv"),
            pairs_input: None,
            pairs_output: None,
            concat_input: None,
            concat_output: None,
            fasta_plan: None,
            source_fasta: None,
            out_fasta: None,
            q1_only: true,
            threads: 4,
        }
    );

    assert_eq!(
        parse_topo_engine(&[
            "gap-pairs",
            "--pairs-list",
            "pl.tsv",
            "--segments",
            "seg.tsv",
            "--output",
            "out.tsv",
        ]),
        TopoEngineCommands::GapPairs {
            pairs_pqs: None,
            concat_pqs: None,
            pairs_list: PathBuf::from("pl.tsv"),
            segments: PathBuf::from("seg.tsv"),
            output: PathBuf::from("out.tsv"),
            end_window: 500_000,
            decay_scale: 250_000.0,
            threads: 8,
        }
    );

    assert_eq!(
        parse_topo_engine(&[
            "profile3c",
            "--segments",
            "seg.tsv",
            "--contigs",
            "ctg.tsv",
            "--output",
            "out.bin",
        ]),
        TopoEngineCommands::Profile3c {
            pairs_pqs: None,
            concat_pqs: None,
            segments: PathBuf::from("seg.tsv"),
            contigs: PathBuf::from("ctg.tsv"),
            output: PathBuf::from("out.bin"),
            min_mapq: 1,
            q0_weight: 0.0,
            threads: 8,
        }
    );

    assert_eq!(
        parse_topo_engine(&[
            "chimera-audit",
            "--uniq-segs",
            "u.tsv",
            "--contigs",
            "c.tsv",
            "--output",
            "o.json",
        ]),
        TopoEngineCommands::ChimeraAudit {
            pairs_pqs: None,
            concat_pqs: None,
            uniq_segs: PathBuf::from("u.tsv"),
            contigs: PathBuf::from("c.tsv"),
            output: PathBuf::from("o.json"),
            min_mapq: 1,
            bin_bp: 500_000,
            threads: 8,
        }
    );

    assert_eq!(
        parse_topo_engine(&[
            "global-matrix",
            "--contigs",
            "c.tsv",
            "--out-pairs",
            "p.tsv",
            "--out-nodes",
            "n.tsv",
            "--same-group",
            "g.tsv",
            "--pairs-4end-bin",
            "p4.bin",
            "--min-mapq",
            "0",
        ]),
        TopoEngineCommands::GlobalMatrix {
            contigs: PathBuf::from("c.tsv"),
            pairs_pqs: None,
            pairs_file: None,
            concat_pqs: None,
            min_mapq: 0,
            end_window: 500_000,
            decay_scale: 250_000.0,
            max_order: 16,
            min_count: 1,
            out_pairs: PathBuf::from("p.tsv"),
            out_nodes: PathBuf::from("n.tsv"),
            bipartite_a: None,
            bipartite_b: None,
            same_group: Some(PathBuf::from("g.tsv")),
            counts_bin: None,
            counts_bin_q1: None,
            q1_min_mapq: 1,
            pairs_4end_bin: Some(PathBuf::from("p4.bin")),
            threads: 8,
        }
    );

    assert_eq!(
        parse_topo_engine(&[
            "global-matrix",
            "--contigs",
            "c.tsv",
            "--out-pairs",
            "p.tsv",
            "--out-nodes",
            "n.tsv",
            "--counts-bin",
            "q0.bin",
            "--counts-bin-q1",
            "q1.bin",
            "--q1-min-mapq",
            "2",
            "--min-mapq",
            "0",
        ]),
        TopoEngineCommands::GlobalMatrix {
            contigs: PathBuf::from("c.tsv"),
            pairs_pqs: None,
            pairs_file: None,
            concat_pqs: None,
            min_mapq: 0,
            end_window: 500_000,
            decay_scale: 250_000.0,
            max_order: 16,
            min_count: 1,
            out_pairs: PathBuf::from("p.tsv"),
            out_nodes: PathBuf::from("n.tsv"),
            bipartite_a: None,
            bipartite_b: None,
            same_group: None,
            counts_bin: Some(PathBuf::from("q0.bin")),
            counts_bin_q1: Some(PathBuf::from("q1.bin")),
            q1_min_mapq: 2,
            pairs_4end_bin: None,
            threads: 8,
        }
    );

    assert_eq!(
        parse_topo_engine(&[
            "scaffold-order",
            "--input",
            "in.json",
            "--output",
            "out.json",
        ]),
        TopoEngineCommands::ScaffoldOrder {
            input: PathBuf::from("in.json"),
            output: PathBuf::from("out.json"),
            threads: 8,
        }
    );

    assert_eq!(
        parse_topo_engine(&["gap-engine", "--init", "init.bin"]),
        TopoEngineCommands::GapEngine {
            init: PathBuf::from("init.bin"),
            threads: 8,
        }
    );

    assert_eq!(
        parse_topo_engine(&["dm-engine", "--init", "dm.bin", "-t", "2"]),
        TopoEngineCommands::DmEngine {
            init: PathBuf::from("dm.bin"),
            threads: 2,
        }
    );
}

#[test]
fn topo_engine_dispatch_rejects_unpaired_contract_batch_args() {
    let err_pairs = cphasing::topo_engine::dispatch(TopoEngineCommands::ContractBatch {
        map: PathBuf::from("map.tsv"),
        bridge_routing: None,
        block_sizes: PathBuf::from("sizes.tsv"),
        pairs_input: Some(PathBuf::from("in.pqs")),
        pairs_output: None,
        concat_input: None,
        concat_output: None,
        fasta_plan: None,
        source_fasta: None,
        out_fasta: None,
        q1_only: false,
        threads: 1,
    })
    .unwrap_err();
    assert!(err_pairs.to_string().contains("--pairs-input"));

    let err_concat = cphasing::topo_engine::dispatch(TopoEngineCommands::ContractBatch {
        map: PathBuf::from("map.tsv"),
        bridge_routing: None,
        block_sizes: PathBuf::from("sizes.tsv"),
        pairs_input: None,
        pairs_output: None,
        concat_input: None,
        concat_output: Some(PathBuf::from("out.pqs")),
        fasta_plan: None,
        source_fasta: None,
        out_fasta: None,
        q1_only: false,
        threads: 1,
    })
    .unwrap_err();
    assert!(err_concat.to_string().contains("--concat-input"));

    let err_fasta = cphasing::topo_engine::dispatch(TopoEngineCommands::ContractBatch {
        map: PathBuf::from("map.tsv"),
        bridge_routing: None,
        block_sizes: PathBuf::from("sizes.tsv"),
        pairs_input: None,
        pairs_output: None,
        concat_input: None,
        concat_output: None,
        fasta_plan: Some(PathBuf::from("plan.tsv")),
        source_fasta: Some(PathBuf::from("src.fa")),
        out_fasta: None,
        q1_only: false,
        threads: 1,
    })
    .unwrap_err();
    assert!(err_fasta.to_string().contains("--fasta-plan"));
}

#[test]
fn topo_engine_help_succeeds_for_group_and_all_subcommands() {
    let group_out = cphasing_bin()
        .args(["topo-engine", "--help"])
        .output()
        .expect("run topo-engine --help");
    assert!(
        group_out.status.success(),
        "{}",
        String::from_utf8_lossy(&group_out.stderr)
    );
    let help_text = String::from_utf8_lossy(&group_out.stdout);
    for sub in [
        "evidence",
        "contract-batch",
        "gap-pairs",
        "profile3c",
        "chimera-audit",
        "global-matrix",
        "scaffold-order",
        "gap-engine",
        "dm-engine",
    ] {
        assert!(help_text.contains(sub), "missing {sub} in topo-engine --help");
        let out = cphasing_bin()
            .args(["topo-engine", sub, "--help"])
            .output()
            .expect("run subcommand --help");
        assert!(
            out.status.success(),
            "subcommand {sub} --help failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
    }
}

#[test]
fn topo_engine_evidence_aggregates_pairs_file() {
    let dir = test_tempdir();
    let meta = dir.path().join("meta.tsv");
    let pairs = dir.path().join("sample.pairs");
    let out_pairs = dir.path().join("pairs.tsv");
    let out_exp = dir.path().join("exp.tsv");

    fs::write(
        &meta,
        "utg1\t10000\t0\t10000\t1\t0\t-1\t0\n\
         utg2\t12000\t0\t12000\t1\t0\t-1\t10000\n",
    )
    .unwrap();
    fs::write(
        &pairs,
        "# header\n\
         r1\tutg1\t9500\tutg2\t500\t+\t+\t60\n\
         r2\tutg1\t9600\tutg2\t400\t+\t+\t60\n\
         r3\tutg1\t9700\tutg2\t300\t+\t+\t0\n",
    )
    .unwrap();

    let res = cphasing_bin()
        .args(["topo-engine", "evidence"])
        .args(["--meta", meta.to_str().unwrap()])
        .args(["--pairs-file", pairs.to_str().unwrap()])
        .args(["--min-mapq", "1"])
        .args(["--out-pairs", out_pairs.to_str().unwrap()])
        .args(["--out-exposure", out_exp.to_str().unwrap()])
        .args(["-t", "2"])
        .output()
        .expect("run evidence");
    assert!(
        res.status.success(),
        "evidence failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );

    let pairs_tsv = fs::read_to_string(&out_pairs).unwrap();
    let data_lines: Vec<&str> = pairs_tsv
        .lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with("u\t") && !l.starts_with('#'))
        .collect();
    assert_eq!(data_lines.len(), 1, "unexpected pairs.tsv:\n{pairs_tsv}");
    let cols: Vec<&str> = data_lines[0].split('\t').collect();
    assert_eq!(cols[0], "utg1");
    assert_eq!(cols[1], "utg2");
    let fit_cnt: u64 = cols[2].parse().unwrap();
    let held_cnt: u64 = cols[3].parse().unwrap();
    assert_eq!(fit_cnt + held_cnt, 2, "MAPQ=0 pair should be filtered");

    let exp_tsv = fs::read_to_string(&out_exp).unwrap();
    assert!(exp_tsv.contains("utg1"));
    assert!(exp_tsv.contains("utg2"));
}

#[test]
fn topo_engine_global_matrix_aggregates_pairs_and_nodes() {
    let dir = test_tempdir();
    let contigs = dir.path().join("contigs.tsv");
    let pairs = dir.path().join("sample.pairs");
    let out_pairs = dir.path().join("global_pairs.tsv");
    let out_nodes = dir.path().join("global_nodes.tsv");

    fs::write(&contigs, "c1\t20000\nc2\t25000\n").unwrap();
    fs::write(
        &pairs,
        "r1\tc1\t100\tc2\t200\t+\t+\t60\t60\n\
         r2\tc1\t19900\tc2\t24900\t+\t+\t60\t60\n\
         r3\tc1\t500\tc1\t600\t+\t+\t60\t60\n\
         r4\tc1\t100\tc2\t200\t+\t+\t0\t60\n",
    )
    .unwrap();

    let res = cphasing_bin()
        .args(["topo-engine", "global-matrix"])
        .args(["--contigs", contigs.to_str().unwrap()])
        .args(["--pairs-file", pairs.to_str().unwrap()])
        .args(["--min-mapq", "1"])
        .args(["--out-pairs", out_pairs.to_str().unwrap()])
        .args(["--out-nodes", out_nodes.to_str().unwrap()])
        .args(["-t", "2"])
        .output()
        .expect("run global-matrix");
    assert!(
        res.status.success(),
        "global-matrix failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );

    let gp = fs::read_to_string(&out_pairs).unwrap();
    let gp_lines: Vec<&str> = gp
        .lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#') && !l.starts_with("u\t"))
        .collect();
    assert_eq!(gp_lines.len(), 1, "unexpected global_pairs.tsv:\n{gp}");
    let cols: Vec<&str> = gp_lines[0].split('\t').collect();
    assert_eq!(cols[0], "c1");
    assert_eq!(cols[1], "c2");
    assert_eq!(cols[2], "2", "raw_cnt should be 2 after MAPQ filtering");

    let gn = fs::read_to_string(&out_nodes).unwrap();
    let c1_row = gn
        .lines()
        .find(|l| l.starts_with("c1\t"))
        .expect("c1 row in global_nodes.tsv");
    let c1_cols: Vec<&str> = c1_row.split('\t').collect();
    assert_eq!(c1_cols[2], "1", "c1 self_cnt should be 1");
    assert_eq!(c1_cols[3], "2", "c1 inter_cnt should be 2");
}

#[test]
fn topo_engine_scaffold_order_orders_three_node_chain() {
    let dir = test_tempdir();
    let input = dir.path().join("in.json");
    let output = dir.path().join("out.json");

    fs::write(
        &input,
        r#"{
  "clusters": [
    {
      "name": "chr1",
      "lengths": [100000.0, 100000.0, 100000.0],
      "x_con": [0.0, 1.0, 2.0],
      "edges": [[0, 1, 50.0], [1, 2, 50.0], [0, 2, 2.0]],
      "t4_edges": [[0, 1, 1.0, 50.0, 1.0, 1.0], [1, 2, 1.0, 50.0, 1.0, 1.0]],
      "gfa_links": [[0, 0, 1, 0], [1, 0, 2, 0]],
      "inits": [[2, 0, 1]],
      "gfa_order_bonus": 10.0,
      "d0": 50000.0,
      "orient_only": false
    }
  ]
}"#,
    )
    .unwrap();

    let res = cphasing_bin()
        .args(["topo-engine", "scaffold-order"])
        .args(["--input", input.to_str().unwrap()])
        .args(["--output", output.to_str().unwrap()])
        .args(["-t", "2"])
        .output()
        .expect("run scaffold-order");
    assert!(
        res.status.success(),
        "scaffold-order failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );

    let parsed: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(&output).unwrap()).unwrap();
    let sols = parsed["solutions"].as_array().unwrap();
    assert_eq!(sols.len(), 1);
    assert_eq!(sols[0]["name"].as_str(), Some("chr1"));
    let order: Vec<u64> = sols[0]["order"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_u64().unwrap())
        .collect();
    assert!(
        order == vec![0, 1, 2] || order == vec![2, 1, 0],
        "expected linear order [0,1,2] or [2,1,0], got {order:?}"
    );
    assert_eq!(sols[0]["orient"].as_array().unwrap().len(), 3);
}

#[test]
fn topo_engine_contract_batch_builds_fasta_and_validates_flag_pairs() {
    let dir = test_tempdir();
    let map = dir.path().join("map.tsv");
    let block_sizes = dir.path().join("block_sizes.tsv");
    let src_fa = dir.path().join("source.fa");
    let src_fai = dir.path().join("source.fa.fai");
    let fasta_plan = dir.path().join("fasta_plan.tsv");
    let out_fa = dir.path().join("blocks.fa");

    let fa_content = ">s1\nACGTACGTAA\n>s2\nGGTTCCAAGG\n";
    fs::write(&src_fa, fa_content).unwrap();
    // ">s1\n" is 4 bytes; "ACGTACGTAA\n" is 11 bytes; ">s2\n" starts at 15, seq at 19.
    fs::write(&src_fai, "s1\t10\t4\t10\t11\ns2\t10\t19\t10\t11\n").unwrap();
    fs::write(
        &map,
        "s1\tblk1\t+\t0\t10\t0\t16\n\
         s2\tblk1\t-\t2\t8\t10\t16\n",
    )
    .unwrap();
    fs::write(&block_sizes, "blk1\t16\n").unwrap();
    fs::write(
        &fasta_plan,
        "blk1\ts1\t+\t0\t10\n\
         blk1\ts2\t-\t2\t8\n",
    )
    .unwrap();

    let res = cphasing_bin()
        .args(["topo-engine", "contract-batch"])
        .args(["--map", map.to_str().unwrap()])
        .args(["--block-sizes", block_sizes.to_str().unwrap()])
        .args(["--fasta-plan", fasta_plan.to_str().unwrap()])
        .args(["--source-fasta", src_fa.to_str().unwrap()])
        .args(["--out-fasta", out_fa.to_str().unwrap()])
        .args(["-t", "2"])
        .output()
        .expect("run contract-batch");
    assert!(
        res.status.success(),
        "contract-batch failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );

    let summary: serde_json::Value =
        serde_json::from_slice(&res.stdout).expect("stdout JSON summary");
    assert_eq!(summary["fasta_written"], serde_json::Value::Bool(true));
    // s1[0..10] = "ACGTACGTAA"; revcomp(s2[2..8] = "TTCCAA") = "TTGGAA"
    assert_eq!(
        fs::read_to_string(&out_fa).unwrap(),
        ">blk1\nACGTACGTAATTGGAA\n"
    );

    // Unpaired --pairs-input without --pairs-output must fail cleanly.
    let bad = cphasing_bin()
        .args(["topo-engine", "contract-batch"])
        .args(["--map", map.to_str().unwrap()])
        .args(["--block-sizes", block_sizes.to_str().unwrap()])
        .args(["--pairs-input", dir.path().to_str().unwrap()])
        .output()
        .expect("run invalid contract-batch");
    assert!(!bad.status.success());
    assert!(
        String::from_utf8_lossy(&bad.stderr).contains("--pairs-input"),
        "stderr: {}",
        String::from_utf8_lossy(&bad.stderr)
    );
}

#[test]
fn topo_engine_pqs_subcommands_handle_empty_inputs_cleanly() {
    let dir = test_tempdir();
    let empty_a = dir.path().join("a.tsv");
    let empty_b = dir.path().join("b.tsv");
    fs::write(&empty_a, "").unwrap();
    fs::write(&empty_b, "").unwrap();

    let out_gp = dir.path().join("gap_pairs.tsv");
    let gp = cphasing_bin()
        .args(["topo-engine", "gap-pairs"])
        .args(["--pairs-list", empty_a.to_str().unwrap()])
        .args(["--segments", empty_b.to_str().unwrap()])
        .args(["--output", out_gp.to_str().unwrap()])
        .output()
        .expect("run gap-pairs");
    assert!(gp.status.success(), "{}", String::from_utf8_lossy(&gp.stderr));
    assert!(out_gp.is_file());

    let out_p3c = dir.path().join("profile3c.bin");
    let p3c = cphasing_bin()
        .args(["topo-engine", "profile3c"])
        .args(["--segments", empty_a.to_str().unwrap()])
        .args(["--contigs", empty_b.to_str().unwrap()])
        .args(["--output", out_p3c.to_str().unwrap()])
        .output()
        .expect("run profile3c");
    assert!(p3c.status.success(), "{}", String::from_utf8_lossy(&p3c.stderr));
    assert!(out_p3c.is_file());

    let out_ca = dir.path().join("chimera.json");
    let ca = cphasing_bin()
        .args(["topo-engine", "chimera-audit"])
        .args(["--uniq-segs", empty_a.to_str().unwrap()])
        .args(["--contigs", empty_b.to_str().unwrap()])
        .args(["--output", out_ca.to_str().unwrap()])
        .output()
        .expect("run chimera-audit");
    assert!(ca.status.success(), "{}", String::from_utf8_lossy(&ca.stderr));
    assert!(out_ca.is_file());
}

fn write_minimal_gap_init(path: &Path) {
    let mut buf = Vec::new();
    // Header: n_segs=2, ploidy=2, max_added_bp=100_000, hap_depth=30.0, hf_min_rd_ratio=1.25
    buf.extend_from_slice(&2u32.to_le_bytes());
    buf.extend_from_slice(&2u32.to_le_bytes());
    buf.extend_from_slice(&100_000i64.to_le_bytes());
    buf.extend_from_slice(&30.0f64.to_le_bytes());
    buf.extend_from_slice(&1.25f64.to_le_bytes());

    // Per-segment metadata (2 segs)
    for _ in 0..2 {
        buf.extend_from_slice(&5_000i64.to_le_bytes()); // seg_len
        buf.extend_from_slice(&1u32.to_le_bytes()); // seg_cn
        buf.extend_from_slice(&0i32.to_le_bytes()); // raw_comp_id
        buf.push(0u8); // is_redundant
        buf.extend_from_slice(&30.0f64.to_le_bytes()); // read_depth
    }

    // raw_adj for 4 handles: h0 -> (h2, ov=500), h1 -> [], h2 -> [], h3 -> (h1, ov=500)
    buf.extend_from_slice(&1u32.to_le_bytes());
    buf.extend_from_slice(&2u32.to_le_bytes());
    buf.extend_from_slice(&500i64.to_le_bytes());
    buf.extend_from_slice(&0u32.to_le_bytes());
    buf.extend_from_slice(&0u32.to_le_bytes());
    buf.extend_from_slice(&1u32.to_le_bytes());
    buf.extend_from_slice(&1u32.to_le_bytes());
    buf.extend_from_slice(&500i64.to_le_bytes());

    // short_red_adj for 4 handles (all empty)
    for _ in 0..4 {
        buf.extend_from_slice(&0u32.to_le_bytes());
    }
    // allelic_nb, allelic_nb_nophys, allelic_nb_strict_nophys (3 * 2 segs, all empty)
    for _ in 0..(3 * 2) {
        buf.extend_from_slice(&0u32.to_le_bytes());
    }

    fs::write(path, buf).unwrap();
}

fn verify_gap_engine_ipc(subcmd: &str) {
    let dir = test_tempdir();
    let init_path = dir.path().join("gap_init.bin");
    write_minimal_gap_init(&init_path);

    let mut child = cphasing_bin()
        .args(["topo-engine", subcmd, "--init"])
        .arg(&init_path)
        .args(["-t", "2"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn gap-engine");

    let mut stdin = child.stdin.take().unwrap();
    let mut stdout = child.stdout.take().unwrap();
    let mut stderr = child.stderr.take().unwrap();

    // 1. Ready handshake byte MUST be 0x01 with zero stdout pollution.
    let mut ack = [0u8; 1];
    if let Err(err) = stdout.read_exact(&mut ack) {
        let _ = child.kill();
        let _ = child.wait();
        let mut err_buf = String::new();
        let _ = stderr.read_to_string(&mut err_buf);
        panic!("read {subcmd} ready byte failed: {err}; stderr: {err_buf}");
    }
    assert_eq!(ack[0], 1, "expected 0x01 ready byte from {subcmd}");

    // 2. CMD_SYNC_STATE (1): 1 placed (seg=0, cnt=1), 1 unplaced (seg=1) -> ack 0x01
    let mut msg = Vec::new();
    msg.push(1u8);
    msg.extend_from_slice(&1u32.to_le_bytes());
    msg.extend_from_slice(&0u32.to_le_bytes());
    msg.extend_from_slice(&1u32.to_le_bytes());
    msg.extend_from_slice(&1u32.to_le_bytes());
    msg.extend_from_slice(&1u32.to_le_bytes());
    stdin.write_all(&msg).unwrap();
    stdin.flush().unwrap();
    if let Err(err) = stdout.read_exact(&mut ack) {
        let _ = child.kill();
        let _ = child.wait();
        let mut err_buf = String::new();
        let _ = stderr.read_to_string(&mut err_buf);
        panic!("read {subcmd} sync ack failed: {err}; stderr: {err_buf}");
    }
    assert_eq!(ack[0], 1);

    // 3. CMD_SET_CHR (2): 1 seg (seg=0) -> ack 0x01
    let mut chr_msg = Vec::new();
    chr_msg.push(2u8);
    chr_msg.extend_from_slice(&1u32.to_le_bytes());
    chr_msg.extend_from_slice(&0u32.to_le_bytes());
    stdin.write_all(&chr_msg).unwrap();
    stdin.flush().unwrap();
    if let Err(err) = stdout.read_exact(&mut ack) {
        let _ = child.kill();
        let _ = child.wait();
        let mut err_buf = String::new();
        let _ = stderr.read_to_string(&mut err_buf);
        panic!("read {subcmd} set_chr ack failed: {err}; stderr: {err_buf}");
    }
    assert_eq!(ack[0], 1);

    // 4. CMD_QUIT (255) -> EOF with no extra stdout/stderr bytes, exit 0.
    stdin.write_all(&[255u8]).unwrap();
    stdin.flush().unwrap();
    drop(stdin);

    let mut trailing = Vec::new();
    stdout.read_to_end(&mut trailing).unwrap();
    assert!(
        trailing.is_empty(),
        "unexpected trailing stdout bytes from {subcmd}: {trailing:?}"
    );

    let mut stderr_text = String::new();
    stderr.read_to_string(&mut stderr_text).unwrap();
    let status = child.wait().unwrap();
    assert!(
        status.success(),
        "{subcmd} exited with {status}; stderr: {stderr_text}"
    );
    assert!(
        stderr_text.is_empty(),
        "unexpected stderr from {subcmd}: {stderr_text}"
    );
}

#[test]
fn topo_engine_gap_engine_binary_ipc() {
    verify_gap_engine_ipc("gap-engine");
}

#[test]
fn topo_engine_dm_engine_binary_ipc() {
    let dir = test_tempdir();
    let init_path = dir.path().join("dm_init.bin");

    let mut buf = Vec::new();
    // Header: n_segs=2, ploidy=2, hap_depth=30.0, rd_min_frac=0.5, has_utg_rd=1
    buf.extend_from_slice(&2u32.to_le_bytes());
    buf.extend_from_slice(&2i32.to_le_bytes());
    buf.extend_from_slice(&30.0f64.to_le_bytes());
    buf.extend_from_slice(&0.5f64.to_le_bytes());
    buf.push(1u8);

    // Per-segment metadata (2 segs)
    for _ in 0..2 {
        buf.extend_from_slice(&5_000i64.to_le_bytes()); // seg_len
        buf.extend_from_slice(&30.0f64.to_le_bytes()); // utg_rd
        buf.extend_from_slice(&1i32.to_le_bytes()); // utg_cn
        buf.extend_from_slice(&1u32.to_le_bytes()); // utg_deg
        buf.push(0u8); // is_red
    }

    // dir_adj_ov for 4 tips: tip0=[], tip1=[(2, 500)], tip2=[(1, 500)], tip3=[]
    buf.extend_from_slice(&0u32.to_le_bytes());
    buf.extend_from_slice(&1u32.to_le_bytes());
    buf.extend_from_slice(&2u32.to_le_bytes());
    buf.extend_from_slice(&500i64.to_le_bytes());
    buf.extend_from_slice(&1u32.to_le_bytes());
    buf.extend_from_slice(&1u32.to_le_bytes());
    buf.extend_from_slice(&500i64.to_le_bytes());
    buf.extend_from_slice(&0u32.to_le_bytes());

    // al_nb_loc for 2 segs (empty)
    buf.extend_from_slice(&0u32.to_le_bytes());
    buf.extend_from_slice(&0u32.to_le_bytes());
    fs::write(&init_path, buf).unwrap();

    let mut child = cphasing_bin()
        .args(["topo-engine", "dm-engine", "--init"])
        .arg(&init_path)
        .args(["-t", "2"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn dm-engine");

    let mut stdin = child.stdin.take().unwrap();
    let mut stdout = child.stdout.take().unwrap();
    let mut stderr = child.stderr.take().unwrap();

    // Ready handshake byte MUST be 0x01 with zero stdout pollution.
    let mut ack = [0u8; 1];
    if let Err(err) = stdout.read_exact(&mut ack) {
        let _ = child.kill();
        let _ = child.wait();
        let mut err_buf = String::new();
        let _ = stderr.read_to_string(&mut err_buf);
        panic!("read dm-engine ready byte failed: {err}; stderr: {err_buf}");
    }
    assert_eq!(ack[0], 1, "expected 0x01 ready byte from dm-engine");

    // CMD_QUIT (255) -> clean EOF, empty stderr, and exit 0.
    stdin.write_all(&[255u8]).unwrap();
    stdin.flush().unwrap();
    drop(stdin);

    let mut trailing = Vec::new();
    stdout.read_to_end(&mut trailing).unwrap();
    assert!(
        trailing.is_empty(),
        "unexpected trailing stdout bytes from dm-engine: {trailing:?}"
    );

    let mut stderr_text = String::new();
    stderr.read_to_string(&mut stderr_text).unwrap();
    let status = child.wait().unwrap();
    assert!(
        status.success(),
        "dm-engine exited with {status}; stderr: {stderr_text}"
    );
    assert!(
        stderr_text.is_empty(),
        "unexpected stderr from dm-engine: {stderr_text}"
    );
}

#[test]
fn topo_engine_evidence_emits_pairs_from_concat_only() {
    use polars::prelude::*;

    let dir = test_tempdir();
    let meta = dir.path().join("meta.tsv");
    let concat_pqs = dir.path().join("sample.concat.pqs");
    let out_pairs = dir.path().join("pairs.tsv");
    let out_exp = dir.path().join("exp.tsv");
    let out_he = dir.path().join("he.tsv");

    fs::write(
        &meta,
        "#segment\tlength\tcore_start\tcore_end\tcn\tcomp_id\tbubble_id\tpos_in_comp\n\
         utg1\t10000\t0\t10000\t1\t0\t-1\t0\n\
         utg2\t10000\t0\t10000\t1\t0\t-1\t10000\n\
         utg3\t10000\t0\t10000\t1\t1\t-1\t0\n",
    )
    .unwrap();

    fs::create_dir_all(concat_pqs.join("q1")).unwrap();
    let mut df = df!(
        "read_idx" => [10u64, 10, 11, 11, 12, 12, 13, 13],
        "chrom" => ["utg1", "utg2", "utg1", "utg2", "utg1", "utg3", "utg1", "utg2"],
        "start" => [100u32, 8000, 9000, 100, 200, 200, 500, 500],
        "end" => [300u32, 8200, 9200, 300, 400, 400, 700, 700],
        "mapping_quality" => [60u8, 60, 60, 60, 60, 60, 0, 60],
    )
    .unwrap();
    ParquetWriter::new(fs::File::create(concat_pqs.join("q1/0.parquet")).unwrap())
        .finish(&mut df)
        .unwrap();

    let res = cphasing_bin()
        .args(["topo-engine", "evidence"])
        .args(["--meta", meta.to_str().unwrap()])
        .args(["--concat-pqs", concat_pqs.to_str().unwrap()])
        .args(["--min-mapq", "1"])
        .args(["--out-pairs", out_pairs.to_str().unwrap()])
        .args(["--out-exposure", out_exp.to_str().unwrap()])
        .args(["--out-hyperedges", out_he.to_str().unwrap()])
        .args(["-t", "2"])
        .output()
        .expect("run concat-only evidence");
    assert!(
        res.status.success(),
        "concat-only evidence failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );

    let pairs_tsv = fs::read_to_string(&out_pairs).unwrap();
    let data_lines: Vec<&str> = pairs_tsv
        .lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
        .collect();
    assert_eq!(data_lines.len(), 1, "expected 1 intra-comp pair:\n{pairs_tsv}");
    let cols: Vec<&str> = data_lines[0].split('\t').collect();
    assert_eq!(cols[0], "utg1");
    assert_eq!(cols[1], "utg2");
    let pair_cnt: u64 = cols[2].parse::<u64>().unwrap() + cols[3].parse::<u64>().unwrap();
    let pair_w: f64 = cols[4].parse::<f64>().unwrap() + cols[5].parse::<f64>().unwrap();
    let pc_w: f64 = cols[14].parse::<f64>().unwrap() + cols[15].parse::<f64>().unwrap();
    assert_eq!(pair_cnt, 2, "MAPQ=0 read 13 must be filtered; expected 2 pairs");
    assert!(pair_w > 0.0, "expected positive pair weight from concat-only mode");
    assert!(pc_w > 0.0, "expected positive pc_w from concat-only mode");

    let exp_tsv = fs::read_to_string(&out_exp).unwrap();
    // Cross-component read 12 (utg1 <-> utg3) must appear in global top end partners
    assert!(
        exp_tsv.contains("utg3:"),
        "expected global end partner utg3 in exp.tsv:\n{exp_tsv}"
    );
    let he_tsv = fs::read_to_string(&out_he).unwrap();
    assert!(
        he_tsv.contains("utg1,utg2"),
        "expected hyperedge utg1,utg2 in he.tsv:\n{he_tsv}"
    );
}

#[test]
fn chromsizes_fast_plain_fasta_fai_and_gzip_parity() {
    use flate2::{Compression, write::GzEncoder};

    let dir = test_tempdir();
    let plain = dir.path().join("draft.fa");
    let gz = dir.path().join("draft.fa.gz");
    // Mix LF, CRLF, multi-line wrapping, short final line, description text, and empty contig.
    let content = b">ctgB desc here\nACGTACGT\r\nTT\n>ctgA\nGGGGCC\n>ctgEmpty\n>ctgC\r\nNNNN";
    fs::write(&plain, content).unwrap();
    {
        let mut enc = GzEncoder::new(fs::File::create(&gz).unwrap(), Compression::fast());
        enc.write_all(content).unwrap();
        enc.finish().unwrap();
    }

    let run_cs = |path: &std::path::Path| -> String {
        let out = cphasing_bin()
            .args(["chromsizes", path.to_str().unwrap()])
            .output()
            .expect("run chromsizes");
        assert!(
            out.status.success(),
            "chromsizes failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        String::from_utf8(out.stdout).unwrap()
    };

    let expected = "ctgA\t6\nctgB\t10\nctgC\t4\nctgEmpty\t0\n";
    let plain_out = run_cs(&plain);
    let gz_out = run_cs(&gz);
    assert_eq!(plain_out, expected);
    assert_eq!(gz_out, expected);

    // Fresh .fai fast path
    let fai = dir.path().join("draft.fa.fai");
    fs::write(&fai, "ctgB\t10\t16\t8\t10\nctgA\t6\t35\t6\t7\nctgEmpty\t0\t52\t0\t0\nctgC\t4\t59\t4\t4\n").unwrap();
    let fai_out = run_cs(&plain);
    assert_eq!(fai_out, expected);
}

#[test]
fn agp2fasta_plain_fai_variable_width_and_gzip_parity() {
    use flate2::{Compression, write::GzEncoder};

    let dir = test_tempdir();
    // Uniform 4-bp wrapped FASTA
    let uniform_fa = dir.path().join("uniform.fa");
    let uniform_bytes = b">u1 extra\nACGT\nTGCA\nAA\n>u2\nRYsw\nKMbd\n";
    fs::write(&uniform_fa, uniform_bytes).unwrap();

    // Variable line-width FASTA with CRLF and blank lines (same sequences)
    let var_fa = dir.path().join("var.fa");
    fs::write(&var_fa, b">u1\r\nAC\r\nGTTGCA\nAA\n\n>u2\nRYs\nwKMbd").unwrap();

    // Gzipped FASTA (same sequences)
    let gz_fa = dir.path().join("uniform.fa.gz");
    {
        let mut enc = GzEncoder::new(fs::File::create(&gz_fa).unwrap(), Compression::fast());
        enc.write_all(uniform_bytes).unwrap();
        enc.finish().unwrap();
    }

    // AGP with unsorted scaffold names (Chr2 before Chr1), trimmed slice, reverse complement,
    // _d2 duplicate suffix fallback, N/U gaps, and missing contig.
    let agp = dir.path().join("asm.agp");
    fs::write(
        &agp,
        "# comment\n\
         Chr2\t1\t6\t1\tW\tu1_d2\t2\t7\t-\n\
         Chr2\t7\t11\t2\tN\t5\tscaffold\tyes\tproximity_ligation\n\
         Chr2\t12\t17\t3\tW\tu2\t1\t6\t-\n\
         Chr1\t1\t4\t1\tW\tu1\t1\t4\t+\n\
         Chr1\t5\t7\t2\tU\t3\tscaffold\tyes\tproximity_ligation\n\
         Chr1\t8\t10\t3\tW\tmissing_tig\t1\t3\t+\n\
         Chr1\t11\t13\t4\tW\tu2\t3\t5\t+\n",
    )
    .unwrap();

    // Expected:
    // Chr1: u1[1..=4](+)="ACGT" + "NNN" + u2[3..=5](+)="swK"
    // Chr2: u1[2..=7](-) = revcomp("CGTTGC") = "GCAACG" + "NNNNN" + u2[1..=6](-) = revcomp("RYswKM") = "KMwsRY"
    let expected = ">Chr1\nACGTNNNswK\n>Chr2\nGCAACGNNNNNKMwsRY\n";
    let expected_skip_gap = ">Chr1\nACGTswK\n>Chr2\nGCAACGKMwsRY\n";

    for fa in [&uniform_fa, &var_fa, &gz_fa] {
        let out_file = dir.path().join(format!("{}.out.fa", fa.file_name().unwrap().to_str().unwrap()));
        let res = cphasing_bin()
            .args(["agp2fasta", agp.to_str().unwrap(), fa.to_str().unwrap(), "-o", out_file.to_str().unwrap()])
            .output()
            .expect("run agp2fasta");
        assert!(res.status.success(), "agp2fasta failed on {}: {}", fa.display(), String::from_utf8_lossy(&res.stderr));
        assert_eq!(fs::read_to_string(&out_file).unwrap(), expected, "mismatch for {}", fa.display());
    }

    // Test stdout (-o -) + --skip-gap + fresh .fai on plain FASTA
    let fai = dir.path().join("uniform.fa.fai");
    fs::write(&fai, "u1\t10\t10\t4\t5\nu2\t8\t27\t4\t5\n").unwrap();
    let res_stdout = cphasing_bin()
        .args(["agp2fasta", agp.to_str().unwrap(), uniform_fa.to_str().unwrap(), "-o", "-", "--skip-gap"])
        .output()
        .expect("run agp2fasta stdout");
    assert!(res_stdout.status.success(), "{}", String::from_utf8_lossy(&res_stdout.stderr));
    assert_eq!(String::from_utf8(res_stdout.stdout).unwrap(), expected_skip_gap);

    // Regression: compressed .fa.gz WITH a fresh sibling .fa.gz.fai (uncompressed offsets)
    // must NOT seek raw compressed bytes; it must decode via the compressed fallback.
    let gz_fai = dir.path().join("uniform.fa.gz.fai");
    fs::write(&gz_fai, "u1\t10\t10\t4\t5\nu2\t8\t27\t4\t5\n").unwrap();
    let gz_with_fai_out = dir.path().join("gz_with_fai.out.fa");
    let res_gz_fai = cphasing_bin()
        .args([
            "agp2fasta",
            agp.to_str().unwrap(),
            gz_fa.to_str().unwrap(),
            "-o",
            gz_with_fai_out.to_str().unwrap(),
        ])
        .output()
        .expect("run agp2fasta on gz with sibling fai");
    assert!(
        res_gz_fai.status.success(),
        "agp2fasta failed on gz+fai: {}",
        String::from_utf8_lossy(&res_gz_fai.stderr)
    );
    assert_eq!(fs::read_to_string(&gz_with_fai_out).unwrap(), expected);
}

#[test]
fn topo_engine_p0_multi_rg_pqs_dual_counts_4end_and_profile3c_parity() {
    use polars::prelude::*;

    let dir = test_tempdir();
    let q0_dir = dir.path().join("p.pairs.pqs").join("q0");
    fs::create_dir_all(&q0_dir).unwrap();
    let cs = dir.path().join("c.contigsizes");
    let set_a = dir.path().join("a.txt");
    let set_b = dir.path().join("b.txt");
    let pf = dir.path().join("all.pairs");
    fs::write(
        &cs,
        "u0\t100000\nu1\t100000\nu2\t100000\nu3\t100000\nu4\t100000\n",
    )
    .unwrap();
    fs::write(&set_a, "u0\nu3\n").unwrap();
    fs::write(&set_b, "u1\nu2\n").unwrap();

    // 3 row groups (row_group_size=40) with Categorical chrom1/chrom2 & full statistics:
    // RG0: u0-u0 pure self (footer-pruned in counts/4end, intra-chr in profile3c)
    // RG1: u0->u1 (25: 15 q0 + 10 q1), u0->u2 (15: 5 q0 + 10 q1)
    // RG2: u2->u0 (20: 8 q0 + 12 q1, reversed order id1>id2), u3->u1 (10 q0), u4->u4 (10 inactive)
    let mut c1s: Vec<&str> = Vec::new();
    let mut p1s: Vec<u32> = Vec::new();
    let mut c2s: Vec<&str> = Vec::new();
    let mut p2s: Vec<u32> = Vec::new();
    let mut mqs: Vec<u8> = Vec::new();
    let mut tsv_lines = String::new();
    let mut rid = 0usize;
    let mut push = |a: &'static str, pa: u32, b: &'static str, pb: u32, mq: u8| {
        c1s.push(a);
        p1s.push(pa);
        c2s.push(b);
        p2s.push(pb);
        mqs.push(mq);
        tsv_lines.push_str(&format!("r{rid}\t{a}\t{pa}\t{b}\t{pb}\t+\t-\t{mq}\t{mq}\n"));
        rid += 1;
    };
    for k in 0..40u32 {
        push("u0", 1000 + k * 10, "u0", 5000 + k * 10, 60);
    }
    for k in 0..25u32 {
        push("u0", 2000 + k * 10, "u1", 92000 - k * 10, if k < 15 { 0 } else { 30 });
    }
    for k in 0..15u32 {
        push("u0", 91000 + k * 10, "u2", 3000 + k * 10, if k < 5 { 0 } else { 40 });
    }
    for k in 0..20u32 {
        push("u2", 4000 + k * 10, "u0", 88000 + k * 10, if k < 8 { 0 } else { 50 });
    }
    for k in 0..10u32 {
        push("u3", 1000 + k * 10, "u1", 2000 + k * 10, 0);
    }
    for k in 0..10u32 {
        push("u4", 1000 + k * 10, "u4", 2000 + k * 10, 60);
    }
    fs::write(&pf, &tsv_lines).unwrap();

    let mut df = df!(
        "chrom1" => Series::new("chrom1".into(), &c1s)
            .cast(&DataType::Categorical(None, CategoricalOrdering::Physical))
            .unwrap(),
        "pos1" => &p1s,
        "chrom2" => Series::new("chrom2".into(), &c2s)
            .cast(&DataType::Categorical(None, CategoricalOrdering::Physical))
            .unwrap(),
        "pos2" => &p2s,
        "mapq" => &mqs,
    )
    .unwrap();
    ParquetWriter::new(fs::File::create(q0_dir.join("0.parquet")).unwrap())
        .with_row_group_size(Some(40))
        .with_statistics(StatisticsOptions::full())
        .finish(&mut df)
        .unwrap();

    let footer = cphasing::topo_engine::pqs_fast::ShardFooter::open(&q0_dir.join("0.parquet"))
        .expect("open ShardFooter");
    assert_eq!(footer.num_row_groups(), 3);

    // 1. Dual counts-bin from PQS vs TSV reference
    let pqs_q0 = dir.path().join("pqs_q0.bin");
    let pqs_q1 = dir.path().join("pqs_q1.bin");
    let tsv_q0 = dir.path().join("tsv_q0.bin");
    let tsv_q1 = dir.path().join("tsv_q1.bin");
    let unused_p = dir.path().join("u.tsv");
    let unused_n = dir.path().join("n.tsv");

    let run_gm = |extra: &[&str]| {
        let out = cphasing_bin()
            .args(["topo-engine", "global-matrix"])
            .args(["--contigs", cs.to_str().unwrap()])
            .args(["--bipartite-a", set_a.to_str().unwrap()])
            .args(["--bipartite-b", set_b.to_str().unwrap()])
            .args(["--min-mapq", "0"])
            .args(["--out-pairs", unused_p.to_str().unwrap()])
            .args(["--out-nodes", unused_n.to_str().unwrap()])
            .args(["-t", "2"])
            .args(extra)
            .output()
            .expect("run global-matrix");
        assert!(
            out.status.success(),
            "global-matrix failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
    };

    run_gm(&[
        "--pairs-pqs",
        dir.path().join("p.pairs.pqs").to_str().unwrap(),
        "--counts-bin",
        pqs_q0.to_str().unwrap(),
        "--counts-bin-q1",
        pqs_q1.to_str().unwrap(),
        "--q1-min-mapq",
        "1",
    ]);
    run_gm(&[
        "--pairs-file",
        pf.to_str().unwrap(),
        "--counts-bin",
        tsv_q0.to_str().unwrap(),
        "--counts-bin-q1",
        tsv_q1.to_str().unwrap(),
        "--q1-min-mapq",
        "1",
    ]);
    assert_eq!(fs::read(&pqs_q0).unwrap(), fs::read(&tsv_q0).unwrap());
    assert_eq!(fs::read(&pqs_q1).unwrap(), fs::read(&tsv_q1).unwrap());

    // 2. 4-end bin from multi-RG PQS vs TSV reference (including id1 > id2 LR/RL swap)
    let pqs_4e = dir.path().join("pqs_4e.bin");
    let tsv_4e = dir.path().join("tsv_4e.bin");
    run_gm(&[
        "--pairs-pqs",
        dir.path().join("p.pairs.pqs").to_str().unwrap(),
        "--pairs-4end-bin",
        pqs_4e.to_str().unwrap(),
    ]);
    run_gm(&[
        "--pairs-file",
        pf.to_str().unwrap(),
        "--pairs-4end-bin",
        tsv_4e.to_str().unwrap(),
    ]);
    let b_pqs = fs::read(&pqs_4e).unwrap();
    let b_tsv = fs::read(&tsv_4e).unwrap();
    assert_eq!(&b_pqs[0..16], &b_tsv[0..16]);
    let n_rec = u64::from_le_bytes(b_pqs[8..16].try_into().unwrap()) as usize;
    assert_eq!(n_rec, 3);
    for i in 0..n_rec {
        let off = 16 + i * 48;
        assert_eq!(&b_pqs[off..off + 8], &b_tsv[off..off + 8]);
        for j in 0..5 {
            let fo = off + 8 + j * 8;
            let va = f64::from_le_bytes(b_pqs[fo..fo + 8].try_into().unwrap());
            let vb = f64::from_le_bytes(b_tsv[fo..fo + 8].try_into().unwrap());
            assert!((va - vb).abs() < 1e-9, "4end mismatch rec {i} field {j}: {va} vs {vb}");
        }
    }

    // 3. profile3c dual q1+q0 scan on multi-RG Categorical PQS succeeds cleanly
    let segs_tsv = dir.path().join("p3c_segs.tsv");
    let ctgs_tsv = dir.path().join("p3c_ctgs.tsv");
    let out_p3c = dir.path().join("p3c_out.bin");
    // segments.tsv: seg, cid, b0, nb, clen, off, sb, se, osign, pc
    fs::write(
        &segs_tsv,
        "u0\t0\t0\t1\t100000\t0\t1\t100000\t1\t1\n\
         u1\t0\t1\t1\t100000\t0\t1\t100000\t1\t1\n\
         u2\t0\t2\t1\t100000\t0\t1\t100000\t1\t1\n",
    )
    .unwrap();
    // contigs.tsv: cid, b0, b1, clen
    fs::write(
        &ctgs_tsv,
        "0\t0\t1\t100000\n\
         0\t1\t2\t100000\n\
         0\t2\t3\t100000\n",
    )
    .unwrap();
    let p3c = cphasing_bin()
        .args(["topo-engine", "profile3c"])
        .args(["--pairs-pqs", dir.path().join("p.pairs.pqs").to_str().unwrap()])
        .args(["--segments", segs_tsv.to_str().unwrap()])
        .args(["--contigs", ctgs_tsv.to_str().unwrap()])
        .args(["--output", out_p3c.to_str().unwrap()])
        .args(["--min-mapq", "1"])
        .args(["--q0-weight", "0.25"])
        .args(["-t", "2"])
        .output()
        .expect("run profile3c");
    assert!(
        p3c.status.success(),
        "profile3c failed: {}",
        String::from_utf8_lossy(&p3c.stderr)
    );
    assert!(out_p3c.is_file());

    // 4. Regression: profile3c dual scan handles Int32 mapq (non-UInt8) and out-of-range cid cleanly
    let q0_i32 = dir.path().join("p_i32.pairs.pqs").join("q0");
    fs::create_dir_all(&q0_i32).unwrap();
    let mqs_i32: Vec<i32> = mqs.iter().map(|&v| v as i32).collect();
    let mut df_i32 = df!(
        "chrom1" => Series::new("chrom1".into(), &c1s)
            .cast(&DataType::Categorical(None, CategoricalOrdering::Physical))
            .unwrap(),
        "pos1" => &p1s,
        "chrom2" => Series::new("chrom2".into(), &c2s)
            .cast(&DataType::Categorical(None, CategoricalOrdering::Physical))
            .unwrap(),
        "pos2" => &p2s,
        "mapq" => &mqs_i32,
    )
    .unwrap();
    ParquetWriter::new(fs::File::create(q0_i32.join("0.parquet")).unwrap())
        .with_row_group_size(Some(40))
        .with_statistics(StatisticsOptions::full())
        .finish(&mut df_i32)
        .unwrap();
    let segs_extra = dir.path().join("p3c_segs_extra.tsv");
    fs::write(
        &segs_extra,
        format!(
            "{}u4\t999\t0\t1\t100000\t0\t1\t100000\t1\t1\n",
            fs::read_to_string(&segs_tsv).unwrap()
        ),
    )
    .unwrap();
    let out_p3c_i32 = dir.path().join("p3c_i32_out.bin");
    let p3c_i32 = cphasing_bin()
        .args(["topo-engine", "profile3c"])
        .args(["--pairs-pqs", dir.path().join("p_i32.pairs.pqs").to_str().unwrap()])
        .args(["--segments", segs_extra.to_str().unwrap()])
        .args(["--contigs", ctgs_tsv.to_str().unwrap()])
        .args(["--output", out_p3c_i32.to_str().unwrap()])
        .args(["--min-mapq", "1"])
        .args(["--q0-weight", "0.25"])
        .args(["-t", "2"])
        .output()
        .expect("run profile3c i32");
    assert!(
        p3c_i32.status.success(),
        "profile3c i32 failed: {}",
        String::from_utf8_lossy(&p3c_i32.stderr)
    );
    assert_eq!(fs::read(&out_p3c).unwrap(), fs::read(&out_p3c_i32).unwrap());
}

#[test]
fn topo_engine_p1_scaffold_order_sweeps_lut_and_stage_c_exactness() {
    cphasing::topo_engine::scaffold_order::verify_p1_optimizations_exactness()
        .expect("P1 scaffold_order exactness check must pass");
}

#[test]
fn topo_engine_pqs_fast_rg_u64_bounds_and_concat_grouper() {
    use cphasing::topo_engine::pqs_fast::{ConcatU64Grouper, ShardFooter};
    use polars::prelude::*;

    let dir = test_tempdir();
    let p_ok = dir.path().join("ok.parquet");
    let mut df_ok = df!(
        "u64_col" => &[1u64, 2, 2, 5, 5, 9],
        "u32_col" => &[10u32, 20, 20, 30, 30, 40],
        "i64_col" => &[0i64, 1, 1, 2, 2, 3],
        "i32_col" => &[7i32, 8, 8, 9, 9, 10],
        "neg_i64" => &[-5i64, -1, 0, 1, 2, 3],
        "overlap_u64" => &[1u64, 10, 5, 12, 12, 20],
    )
    .unwrap();
    ParquetWriter::new(fs::File::create(&p_ok).unwrap())
        .with_row_group_size(Some(2))
        .with_statistics(StatisticsOptions::full())
        .finish(&mut df_ok)
        .unwrap();

    let footer = ShardFooter::open(&p_ok).unwrap();
    assert_eq!(footer.num_row_groups(), 3);
    assert_eq!(
        footer.rgs_non_decreasing_u64(footer.find_rg_col_idx("u64_col").unwrap()),
        Some(vec![(1, 2), (2, 5), (5, 9)])
    );
    assert_eq!(
        footer.rgs_non_decreasing_u64(footer.find_rg_col_idx("u32_col").unwrap()),
        Some(vec![(10, 20), (20, 30), (30, 40)])
    );
    assert_eq!(
        footer.rgs_non_decreasing_u64(footer.find_rg_col_idx("i64_col").unwrap()),
        Some(vec![(0, 1), (1, 2), (2, 3)])
    );
    assert_eq!(
        footer.rgs_non_decreasing_u64(footer.find_rg_col_idx("i32_col").unwrap()),
        Some(vec![(7, 8), (8, 9), (9, 10)])
    );
    assert_eq!(
        footer.rgs_non_decreasing_u64(footer.find_rg_col_idx("neg_i64").unwrap()),
        None
    );
    assert_eq!(
        footer.rgs_non_decreasing_u64(footer.find_rg_col_idx("overlap_u64").unwrap()),
        None
    );

    // Missing statistics (StatisticsOptions::empty()) & all-null RG conservatively return None
    let p_nostat = dir.path().join("nostat.parquet");
    let mut df_nostat = df!(
        "u64_col" => &[1u64, 2, 3, 4],
    )
    .unwrap();
    ParquetWriter::new(fs::File::create(&p_nostat).unwrap())
        .with_row_group_size(Some(2))
        .with_statistics(StatisticsOptions::empty())
        .finish(&mut df_nostat)
        .unwrap();
    let f_nostat = ShardFooter::open(&p_nostat).unwrap();
    let ns_idx = f_nostat.find_rg_col_idx("u64_col").unwrap();
    assert_eq!(f_nostat.rg_u64_bounds(0, ns_idx), None);
    assert_eq!(f_nostat.rgs_non_decreasing_u64(ns_idx), None);

    let p_allnull = dir.path().join("allnull.parquet");
    let mut df_allnull = df!(
        "u64_col" => &[None::<u64>, None, Some(1), Some(2)],
    )
    .unwrap();
    ParquetWriter::new(fs::File::create(&p_allnull).unwrap())
        .with_row_group_size(Some(2))
        .with_statistics(StatisticsOptions::full())
        .finish(&mut df_allnull)
        .unwrap();
    let f_allnull = ShardFooter::open(&p_allnull).unwrap();
    let an_idx = f_allnull.find_rg_col_idx("u64_col").unwrap();
    assert_eq!(f_allnull.rg_u64_bounds(0, an_idx), None);
    assert_eq!(f_allnull.rgs_non_decreasing_u64(an_idx), None);

    // is_u64_col_non_decreasing with nulls at index 0 and middle
    let ca_ok = UInt64Chunked::new("r".into(), &[None, Some(1), None, Some(2), Some(2)]);
    assert!(cphasing::topo_engine::pqs_fast::is_u64_col_non_decreasing(
        &ca_ok, None
    ));
    let ca_bad = UInt64Chunked::new("r".into(), &[Some(1), None, Some(0)]);
    assert!(!cphasing::topo_engine::pqs_fast::is_u64_col_non_decreasing(
        &ca_bad, None
    ));

    // Verify ConcatU64Grouper across monotonic RG, pruned RG, internally non-monotonic RG,
    // and u64::MAX sentinel safety.
    let mut g = ConcatU64Grouper::<u32>::new(Some(vec![
        (1, 10),
        (10, 10),
        (10, 20),
        (20, u64::MAX),
    ]));
    let mut flushed = hashbrown::HashMap::<u64, Vec<u32>>::new();
    let mut record = |rid: u64, hits: &mut Vec<u32>| {
        assert!(
            !flushed.contains_key(&rid),
            "read_idx {rid} flushed more than once"
        );
        flushed.insert(rid, std::mem::take(hits));
    };
    assert!(g.can_stream_rg(true));
    g.push_stream(1, 101, &mut record);
    g.push_stream(1, 102, &mut record);
    g.push_stream(10, 201, &mut record);
    // RG1 pruned
    assert!(!g.can_stream_rg(false));
    g.prepare_non_streaming_rg(2, &mut record);
    g.push_non_streaming(10, 202);
    g.push_non_streaming(15, 301);
    g.push_non_streaming(12, 401);
    g.push_non_streaming(20, 501);
    g.finish_non_streaming_rg(2, &mut record);
    assert!(g.can_stream_rg(true));
    g.push_stream(20, 502, &mut record);
    g.push_stream(u64::MAX, 901, &mut record);
    g.push_stream(u64::MAX, 902, &mut record);
    g.finish(&mut record);

    assert_eq!(flushed.get(&1), Some(&vec![101, 102]));
    assert_eq!(flushed.get(&10), Some(&vec![201, 202]));
    assert_eq!(flushed.get(&12), Some(&vec![401]));
    assert_eq!(flushed.get(&15), Some(&vec![301]));
    assert_eq!(flushed.get(&20), Some(&vec![501, 502]));
    assert_eq!(flushed.get(&u64::MAX), Some(&vec![901, 902]));
}

#[test]
fn topo_engine_multi_rg_concat_and_pairs_pqs_fast_parity() {
    use polars::prelude::*;

    let dir = test_tempdir();

    // Helper: write a concat parquet shard with specified row_group_size (None = 1 RG reference)
    let write_concat_u64 = |pqs_root: &Path,
                            rids: &[u64],
                            chroms: &[&str],
                            starts: &[u32],
                            ends: &[u32],
                            mqs: &[u8],
                            rg_size: Option<usize>| {
        for sub in ["q0", "q1"] {
            let d = pqs_root.join(sub);
            fs::create_dir_all(&d).unwrap();
            let mut df = df!(
                "read_idx" => rids,
                "chrom" => Series::new("chrom".into(), chroms)
                    .cast(&DataType::Categorical(None, CategoricalOrdering::Physical))
                    .unwrap(),
                "start" => starts,
                "end" => ends,
                "mapping_quality" => mqs,
            )
            .unwrap();
            let mut w = ParquetWriter::new(fs::File::create(d.join("0.parquet")).unwrap())
                .with_statistics(StatisticsOptions::full());
            if let Some(sz) = rg_size {
                w = w.with_row_group_size(Some(sz));
            }
            w.finish(&mut df).unwrap();
        }
    };

    let write_concat_str = |pqs_root: &Path,
                            rids: &[&str],
                            chroms: &[&str],
                            starts: &[u32],
                            ends: &[u32],
                            mqs: &[u8],
                            rg_size: Option<usize>| {
        for sub in ["q0", "q1"] {
            let d = pqs_root.join(sub);
            fs::create_dir_all(&d).unwrap();
            let mut df = df!(
                "read_idx" => rids,
                "chrom" => Series::new("chrom".into(), chroms)
                    .cast(&DataType::Categorical(None, CategoricalOrdering::Physical))
                    .unwrap(),
                "start" => starts,
                "end" => ends,
                "mapping_quality" => mqs,
            )
            .unwrap();
            let mut w = ParquetWriter::new(fs::File::create(d.join("0.parquet")).unwrap())
                .with_statistics(StatisticsOptions::full());
            if let Some(sz) = rg_size {
                w = w.with_row_group_size(Some(sz));
            }
            w.finish(&mut df).unwrap();
        }
    };

    // Dataset 1: monotonic numeric read_idx with 4 RGs (rg_size=4):
    // - RG0 (rows 0..4): read 1 (u0,u1,u2), read 2 starts on u0
    // - RG1 (rows 4..8): read 2 continues on u1, read 3 starts on u0, read 3 on u2, read 4 starts on u1
    // - RG2 (rows 8..12): ONLY non-target contig "zzz_skip" (read 4) -> footer-pruned!
    // - RG3 (rows 12..16): read 4 finishes on u2 (spans pruned RG2!), read 5 (u0 q0 + u1 q1 + u2 q1)
    let rids_mono: Vec<u64> = vec![1, 1, 1, 2, 2, 3, 3, 4, 4, 4, 4, 4, 4, 5, 5, 5];
    let chroms_mono: Vec<&str> = vec![
        "u0", "u1", "u2", "u0",
        "u1", "u0", "u2", "u1",
        "zzz_skip", "zzz_skip", "zzz_skip", "zzz_skip",
        "u2", "u0", "u1", "u2",
    ];
    let starts_mono: Vec<u32> = vec![
        1000, 90000, 5000, 88000,
        2000, 3000, 91000, 4000,
        1000, 2000, 3000, 4000,
        85000, 6000, 7000, 8000,
    ];
    let ends_mono: Vec<u32> = starts_mono.iter().map(|&s| s + 500).collect();
    let mqs_mono: Vec<u8> = vec![
        60, 60, 60, 40,
        40, 30, 30, 50,
        60, 60, 60, 60,
        50, 0, 50, 50,
    ];

    let c_mono_ref = dir.path().join("c_mono_ref.concat.pqs");
    let c_mono_mrg = dir.path().join("c_mono_mrg.concat.pqs");
    write_concat_u64(
        &c_mono_ref,
        &rids_mono,
        &chroms_mono,
        &starts_mono,
        &ends_mono,
        &mqs_mono,
        None,
    );
    write_concat_u64(
        &c_mono_mrg,
        &rids_mono,
        &chroms_mono,
        &starts_mono,
        &ends_mono,
        &mqs_mono,
        Some(4),
    );
    let footer_c = cphasing::topo_engine::pqs_fast::ShardFooter::open(
        &c_mono_mrg.join("q0").join("0.parquet"),
    )
    .unwrap();
    assert_eq!(footer_c.num_row_groups(), 4);

    // Dataset 2: overlapping/out-of-order numeric read_idx across RGs (triggers fallback HashMap path)
    let rids_ov: Vec<u64> = vec![10, 5, 10, 2, 5, 10, 2, 1];
    let chroms_ov: Vec<&str> = vec!["u0", "u1", "u1", "u0", "u2", "u2", "u2", "zzz_skip"];
    let starts_ov: Vec<u32> = vec![1000, 2000, 90000, 3000, 85000, 4000, 86000, 1000];
    let ends_ov: Vec<u32> = starts_ov.iter().map(|&s| s + 500).collect();
    let mqs_ov: Vec<u8> = vec![60, 60, 60, 40, 40, 0, 40, 60];
    let c_ov_ref = dir.path().join("c_ov_ref.concat.pqs");
    let c_ov_mrg = dir.path().join("c_ov_mrg.concat.pqs");
    write_concat_u64(&c_ov_ref, &rids_ov, &chroms_ov, &starts_ov, &ends_ov, &mqs_ov, None);
    write_concat_u64(&c_ov_mrg, &rids_ov, &chroms_ov, &starts_ov, &ends_ov, &mqs_ov, Some(3));

    // Dataset 3: String read_idx across RGs
    let rids_str: Vec<&str> = vec!["ra", "rb", "ra", "rc", "zzz", "zzz", "rb", "rc"];
    let chroms_str: Vec<&str> = vec!["u0", "u1", "u1", "u0", "zzz_skip", "zzz_skip", "u2", "u2"];
    let starts_str: Vec<u32> = vec![1000, 2000, 91000, 3000, 1000, 2000, 88000, 87000];
    let ends_str: Vec<u32> = starts_str.iter().map(|&s| s + 500).collect();
    let mqs_str: Vec<u8> = vec![60, 60, 60, 40, 60, 60, 40, 0];
    let c_str_ref = dir.path().join("c_str_ref.concat.pqs");
    let c_str_mrg = dir.path().join("c_str_mrg.concat.pqs");
    write_concat_str(&c_str_ref, &rids_str, &chroms_str, &starts_str, &ends_str, &mqs_str, None);
    write_concat_str(&c_str_mrg, &rids_str, &chroms_str, &starts_str, &ends_str, &mqs_str, Some(2));

    // Dataset 4: multi-RG pairs.pqs (with and without read_idx) for evidence, gap-pairs, chimera-audit
    let write_pairs = |pqs_root: &Path, include_rid: bool, rg_size: Option<usize>| {
        let p_c1 = vec![
            "zzz_skip", "zzz_skip", "zzz_skip", "u0",
            "u0", "u1", "u2", "u0",
            "u1", "u2", "u0", "u1",
        ];
        let p_p1: Vec<u32> = vec![
            1000, 2000, 3000, 2000,
            90000, 3000, 85000, 4000,
            5000, 86000, 88000, 91000,
        ];
        let p_c2 = vec![
            "zzz_skip", "zzz_skip", "zzz_skip", "u1",
            "u2", "u2", "u0", "u1",
            "u0", "u1", "u2", "u2",
        ];
        let p_p2: Vec<u32> = vec![
            4000, 5000, 6000, 91000,
            3000, 88000, 1500, 89000,
            2500, 4500, 6500, 7500,
        ];
        let p_mq: Vec<u8> = vec![60, 60, 60, 50, 0, 40, 30, 60, 50, 40, 20, 10];
        let p_rid: Vec<&str> = (0..p_c1.len())
            .map(|i| match i % 4 {
                0 => "r0",
                1 => "r1",
                2 => "r2",
                _ => "r3",
            })
            .collect();
        for sub in ["q0", "q1"] {
            let d = pqs_root.join(sub);
            fs::create_dir_all(&d).unwrap();
            let mut cols: Vec<Column> = vec![
                Series::new("chrom1".into(), &p_c1)
                    .cast(&DataType::Categorical(None, CategoricalOrdering::Physical))
                    .unwrap()
                    .into(),
                Series::new("pos1".into(), &p_p1).into(),
                Series::new("chrom2".into(), &p_c2)
                    .cast(&DataType::Categorical(None, CategoricalOrdering::Physical))
                    .unwrap()
                    .into(),
                Series::new("pos2".into(), &p_p2).into(),
                Series::new("mapq".into(), &p_mq).into(),
            ];
            if include_rid {
                cols.insert(0, Series::new("read_idx".into(), &p_rid).into());
            }
            let mut df = DataFrame::new(cols).unwrap();
            let mut w = ParquetWriter::new(fs::File::create(d.join("0.parquet")).unwrap())
                .with_statistics(StatisticsOptions::full());
            if let Some(sz) = rg_size {
                w = w.with_row_group_size(Some(sz));
            }
            w.finish(&mut df).unwrap();
        }
    };
    let p_ref = dir.path().join("p_ref.pairs.pqs");
    let p_mrg = dir.path().join("p_mrg.pairs.pqs");
    write_pairs(&p_ref, true, None);
    write_pairs(&p_mrg, true, Some(3));
    let p_norid_ref = dir.path().join("p_norid_ref.pairs.pqs");
    let p_norid_mrg = dir.path().join("p_norid_mrg.pairs.pqs");
    write_pairs(&p_norid_ref, false, None);
    write_pairs(&p_norid_mrg, false, Some(3));

    // Shared metadata files
    let meta = dir.path().join("meta.tsv");
    fs::write(
        &meta,
        "u0\t100000\t0\t100000\t1\t0\t-1\t0\n\
         u1\t100000\t0\t100000\t1\t0\t-1\t100000\n\
         u2\t100000\t0\t100000\t1\t0\t-1\t200000\n",
    )
    .unwrap();
    let cs = dir.path().join("cs.tsv");
    fs::write(&cs, "u0\t100000\nu1\t100000\nu2\t100000\n").unwrap();
    let gap_pairs_list = dir.path().join("gap_pairs.tsv");
    fs::write(&gap_pairs_list, "u0\tu1\nu1\tu2\nu0\tu2\n").unwrap();

    // 1. evidence parity: pairs (with & without read_idx) + concat (mono, overlap, string)
    let run_ev = |tag: &str, flag: &str, src: &Path| -> (String, String, String) {
        let op = dir.path().join(format!("ev_{tag}_p.tsv"));
        let oe = dir.path().join(format!("ev_{tag}_e.tsv"));
        let oh = dir.path().join(format!("ev_{tag}_h.tsv"));
        let out = cphasing_bin()
            .args(["topo-engine", "evidence"])
            .args(["--meta", meta.to_str().unwrap()])
            .args([flag, src.to_str().unwrap()])
            .args(["--min-mapq", "1"])
            .args(["--out-pairs", op.to_str().unwrap()])
            .args(["--out-exposure", oe.to_str().unwrap()])
            .args(["--out-hyperedges", oh.to_str().unwrap()])
            .args(["-t", "2"])
            .output()
            .expect("run evidence");
        assert!(
            out.status.success(),
            "evidence {tag} failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let mut he_lines: Vec<String> = fs::read_to_string(&oh)
            .unwrap()
            .lines()
            .map(String::from)
            .collect();
        if he_lines.len() > 1 {
            he_lines[1..].sort();
        }
        (
            fs::read_to_string(&op).unwrap(),
            fs::read_to_string(&oe).unwrap(),
            he_lines.join("\n"),
        )
    };
    assert_eq!(run_ev("p_ref", "--pairs-pqs", &p_ref), run_ev("p_mrg", "--pairs-pqs", &p_mrg));
    assert_eq!(
        run_ev("pn_ref", "--pairs-pqs", &p_norid_ref),
        run_ev("pn_mrg", "--pairs-pqs", &p_norid_mrg)
    );
    assert_eq!(
        run_ev("cm_ref", "--concat-pqs", &c_mono_ref),
        run_ev("cm_mrg", "--concat-pqs", &c_mono_mrg)
    );
    assert_eq!(
        run_ev("co_ref", "--concat-pqs", &c_ov_ref),
        run_ev("co_mrg", "--concat-pqs", &c_ov_mrg)
    );
    assert_eq!(
        run_ev("cs_ref", "--concat-pqs", &c_str_ref),
        run_ev("cs_mrg", "--concat-pqs", &c_str_mrg)
    );

    // 2. gap-pairs parity: pairs + concat (mono, overlap, string)
    let run_gp = |tag: &str, flag: &str, src: &Path| -> String {
        let out_p = dir.path().join(format!("gp_{tag}.tsv"));
        let out = cphasing_bin()
            .args(["topo-engine", "gap-pairs"])
            .args([flag, src.to_str().unwrap()])
            .args(["--pairs-list", gap_pairs_list.to_str().unwrap()])
            .args(["--segments", cs.to_str().unwrap()])
            .args(["--output", out_p.to_str().unwrap()])
            .args(["-t", "2"])
            .output()
            .expect("run gap-pairs");
        assert!(
            out.status.success(),
            "gap-pairs {tag} failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        fs::read_to_string(&out_p).unwrap()
    };
    assert_eq!(run_gp("p_ref", "--pairs-pqs", &p_ref), run_gp("p_mrg", "--pairs-pqs", &p_mrg));
    assert_eq!(
        run_gp("cm_ref", "--concat-pqs", &c_mono_ref),
        run_gp("cm_mrg", "--concat-pqs", &c_mono_mrg)
    );
    assert_eq!(
        run_gp("co_ref", "--concat-pqs", &c_ov_ref),
        run_gp("co_mrg", "--concat-pqs", &c_ov_mrg)
    );
    assert_eq!(
        run_gp("cs_ref", "--concat-pqs", &c_str_ref),
        run_gp("cs_mrg", "--concat-pqs", &c_str_mrg)
    );

    // 3. global-matrix concat parity (full pairs+nodes AND counts-bin)
    let run_gm_concat = |tag: &str, src: &Path| -> (String, String, Vec<u8>) {
        let op = dir.path().join(format!("gm_{tag}_p.tsv"));
        let on = dir.path().join(format!("gm_{tag}_n.tsv"));
        let cb = dir.path().join(format!("gm_{tag}_c.bin"));
        let out1 = cphasing_bin()
            .args(["topo-engine", "global-matrix"])
            .args(["--contigs", cs.to_str().unwrap()])
            .args(["--concat-pqs", src.to_str().unwrap()])
            .args(["--min-mapq", "1"])
            .args(["--out-pairs", op.to_str().unwrap()])
            .args(["--out-nodes", on.to_str().unwrap()])
            .args(["-t", "2"])
            .output()
            .expect("run global-matrix concat full");
        assert!(
            out1.status.success(),
            "gm full {tag} failed: {}",
            String::from_utf8_lossy(&out1.stderr)
        );
        let out2 = cphasing_bin()
            .args(["topo-engine", "global-matrix"])
            .args(["--contigs", cs.to_str().unwrap()])
            .args(["--concat-pqs", src.to_str().unwrap()])
            .args(["--min-mapq", "1"])
            .args(["--out-pairs", op.to_str().unwrap()])
            .args(["--out-nodes", on.to_str().unwrap()])
            .args(["--counts-bin", cb.to_str().unwrap()])
            .args(["-t", "2"])
            .output()
            .expect("run global-matrix concat counts");
        assert!(
            out2.status.success(),
            "gm counts {tag} failed: {}",
            String::from_utf8_lossy(&out2.stderr)
        );
        (
            fs::read_to_string(&op).unwrap(),
            fs::read_to_string(&on).unwrap(),
            fs::read(&cb).unwrap(),
        )
    };
    assert_eq!(run_gm_concat("cm_ref", &c_mono_ref), run_gm_concat("cm_mrg", &c_mono_mrg));
    assert_eq!(run_gm_concat("co_ref", &c_ov_ref), run_gm_concat("co_mrg", &c_ov_mrg));
    assert_eq!(run_gm_concat("cs_ref", &c_str_ref), run_gm_concat("cs_mrg", &c_str_mrg));

    // 3b. global-matrix `!use_pos` concat path (emit_pairs=false when --pairs-pqs is also given)
    let run_gm_both = |tag: &str, c_src: &Path| -> (String, String) {
        let op = dir.path().join(format!("gmb_{tag}_p.tsv"));
        let on = dir.path().join(format!("gmb_{tag}_n.tsv"));
        let out = cphasing_bin()
            .args(["topo-engine", "global-matrix"])
            .args(["--contigs", cs.to_str().unwrap()])
            .args(["--pairs-pqs", p_mrg.to_str().unwrap()])
            .args(["--concat-pqs", c_src.to_str().unwrap()])
            .args(["--min-mapq", "1"])
            .args(["--out-pairs", op.to_str().unwrap()])
            .args(["--out-nodes", on.to_str().unwrap()])
            .args(["-t", "2"])
            .output()
            .expect("run global-matrix pairs+concat");
        assert!(
            out.status.success(),
            "gm pairs+concat {tag} failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        (fs::read_to_string(&op).unwrap(), fs::read_to_string(&on).unwrap())
    };
    assert_eq!(run_gm_both("cm_ref", &c_mono_ref), run_gm_both("cm_mrg", &c_mono_mrg));
    assert_eq!(run_gm_both("co_ref", &c_ov_ref), run_gm_both("co_mrg", &c_ov_mrg));
    assert_eq!(run_gm_both("cs_ref", &c_str_ref), run_gm_both("cs_mrg", &c_str_mrg));

    // 3c. End-to-end hybrid non-monotonic RG inside globally non-overlapping RGs:
    // RG0 [1,10] monotonic -> RG1 [10,20] internally non-monotonic (10,15,12,20) -> RG2 [20,30] monotonic
    let rids_hyb: Vec<u64> = vec![1, 1, 10, 10, 10, 15, 12, 20, 20, 30, 30, 30];
    let chroms_hyb: Vec<&str> = vec![
        "u0", "u1", "u0", "u1",
        "u2", "u0", "u1", "u0",
        "u2", "u0", "u1", "u2",
    ];
    let starts_hyb: Vec<u32> = vec![
        1000, 2000, 3000, 4000,
        85000, 5000, 6000, 7000,
        88000, 8000, 9000, 91000,
    ];
    let ends_hyb: Vec<u32> = starts_hyb.iter().map(|&s| s + 500).collect();
    let mqs_hyb: Vec<u8> = vec![60; rids_hyb.len()];
    let c_hyb_ref = dir.path().join("c_hyb_ref.concat.pqs");
    let c_hyb_mrg = dir.path().join("c_hyb_mrg.concat.pqs");
    write_concat_u64(&c_hyb_ref, &rids_hyb, &chroms_hyb, &starts_hyb, &ends_hyb, &mqs_hyb, None);
    write_concat_u64(&c_hyb_mrg, &rids_hyb, &chroms_hyb, &starts_hyb, &ends_hyb, &mqs_hyb, Some(4));
    assert_eq!(run_ev("ch_ref", "--concat-pqs", &c_hyb_ref), run_ev("ch_mrg", "--concat-pqs", &c_hyb_mrg));
    assert_eq!(run_gp("ch_ref", "--concat-pqs", &c_hyb_ref), run_gp("ch_mrg", "--concat-pqs", &c_hyb_mrg));
    assert_eq!(run_gm_concat("ch_ref", &c_hyb_ref), run_gm_concat("ch_mrg", &c_hyb_mrg));
    assert_eq!(run_gm_both("ch_ref", &c_hyb_ref), run_gm_both("ch_mrg", &c_hyb_mrg));

    // 4. profile3c concat parity (single channel & dual q1+q0 channel)
    let segs_tsv = dir.path().join("p3c_segs.tsv");
    let ctgs_tsv = dir.path().join("p3c_ctgs.tsv");
    fs::write(
        &segs_tsv,
        "u0\t0\t0\t1\t100000\t0\t1\t100000\t1\t1\n\
         u1\t0\t1\t1\t100000\t0\t1\t100000\t1\t1\n\
         u2\t0\t2\t1\t100000\t0\t1\t100000\t1\t1\n",
    )
    .unwrap();
    fs::write(&ctgs_tsv, "0\t0\t1\t100000\n0\t1\t2\t100000\n0\t2\t3\t100000\n").unwrap();
    let run_p3c = |tag: &str, src: &Path, q0w: &str| -> Vec<u8> {
        let out_p = dir.path().join(format!("p3c_{tag}.bin"));
        let out = cphasing_bin()
            .args(["topo-engine", "profile3c"])
            .args(["--concat-pqs", src.to_str().unwrap()])
            .args(["--segments", segs_tsv.to_str().unwrap()])
            .args(["--contigs", ctgs_tsv.to_str().unwrap()])
            .args(["--output", out_p.to_str().unwrap()])
            .args(["--min-mapq", "1"])
            .args(["--q0-weight", q0w])
            .args(["-t", "2"])
            .output()
            .expect("run profile3c concat");
        assert!(
            out.status.success(),
            "profile3c {tag} failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        fs::read(&out_p).unwrap()
    };
    assert_eq!(run_p3c("s_ref", &c_mono_ref, "0.0"), run_p3c("s_mrg", &c_mono_mrg, "0.0"));
    assert_eq!(run_p3c("d_ref", &c_mono_ref, "0.25"), run_p3c("d_mrg", &c_mono_mrg, "0.25"));
    assert_eq!(run_p3c("do_ref", &c_ov_ref, "0.25"), run_p3c("do_mrg", &c_ov_mrg, "0.25"));
    assert_eq!(run_p3c("ds_ref", &c_str_ref, "0.25"), run_p3c("ds_mrg", &c_str_mrg, "0.25"));
    assert_eq!(run_p3c("dh_ref", &c_hyb_ref, "0.25"), run_p3c("dh_mrg", &c_hyb_mrg, "0.25"));

    // 4b. profile3c dual fallback when q0 concat shard lacks mapping_quality/mapq
    let c_nomq = dir.path().join("c_nomq.concat.pqs");
    fs::create_dir_all(c_nomq.join("q0")).unwrap();
    fs::create_dir_all(c_nomq.join("q1")).unwrap();
    let mut df_nomq = df!(
        "read_idx" => &rids_mono,
        "chrom" => Series::new("chrom".into(), &chroms_mono)
            .cast(&DataType::Categorical(None, CategoricalOrdering::Physical))
            .unwrap(),
        "start" => &starts_mono,
        "end" => &ends_mono,
    )
    .unwrap();
    ParquetWriter::new(fs::File::create(c_nomq.join("q0").join("0.parquet")).unwrap())
        .with_row_group_size(Some(4))
        .with_statistics(StatisticsOptions::full())
        .finish(&mut df_nomq)
        .unwrap();
    fs::copy(
        c_mono_mrg.join("q1").join("0.parquet"),
        c_nomq.join("q1").join("0.parquet"),
    )
    .unwrap();
    assert_eq!(run_p3c("nomq_fb", &c_nomq, "0.25"), run_p3c("s_mrg2", &c_mono_mrg, "0.0"));

    // 5. chimera-audit parity (pairs.pqs & concat.pqs)
    let uniq_tsv = dir.path().join("chim_uniq.tsv");
    let chim_ctgs = dir.path().join("chim_ctgs.tsv");
    fs::write(
        &uniq_tsv,
        "0\tu0\t0\t0\t0\t0\t100000\t0\t100000\t1\n\
         1\tu1\t0\t0\t0\t100000\t200000\t0\t100000\t1\n\
         2\tu2\t1\t1\t0\t0\t100000\t0\t100000\t1\n",
    )
    .unwrap();
    fs::write(&chim_ctgs, "0\t0\t0,0,0,100000;1,1,100000,200000\n").unwrap();
    let run_chim = |tag: &str, flag: &str, src: &Path| -> String {
        let out_p = dir.path().join(format!("chim_{tag}.tsv"));
        let out = cphasing_bin()
            .args(["topo-engine", "chimera-audit"])
            .args([flag, src.to_str().unwrap()])
            .args(["--uniq-segs", uniq_tsv.to_str().unwrap()])
            .args(["--contigs", chim_ctgs.to_str().unwrap()])
            .args(["--output", out_p.to_str().unwrap()])
            .args(["--min-mapq", "1"])
            .args(["-t", "2"])
            .output()
            .expect("run chimera-audit");
        assert!(
            out.status.success(),
            "chimera-audit {tag} failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        fs::read_to_string(&out_p).unwrap()
    };
    assert_eq!(run_chim("p_ref", "--pairs-pqs", &p_ref), run_chim("p_mrg", "--pairs-pqs", &p_mrg));
    assert_eq!(
        run_chim("cm_ref", "--concat-pqs", &c_mono_ref),
        run_chim("cm_mrg", "--concat-pqs", &c_mono_mrg)
    );
    assert_eq!(
        run_chim("co_ref", "--concat-pqs", &c_ov_ref),
        run_chim("co_mrg", "--concat-pqs", &c_ov_mrg)
    );
    assert_eq!(
        run_chim("cs_ref", "--concat-pqs", &c_str_ref),
        run_chim("cs_mrg", "--concat-pqs", &c_str_mrg)
    );
}

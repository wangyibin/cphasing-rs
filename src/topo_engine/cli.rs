use clap::{Command, Subcommand};
use std::path::PathBuf;

#[derive(Debug, Subcommand, PartialEq)]
pub enum TopoEngineCommands {
    /// Extract overlap-masked, distance-weighted pairwise and multi-way local evidence.
    Evidence {
        #[arg(long)]
        meta: PathBuf,
        #[arg(long)]
        pairs_pqs: Option<PathBuf>,
        #[arg(long)]
        pairs_file: Option<PathBuf>,
        #[arg(long)]
        concat_pqs: Option<PathBuf>,
        #[arg(long)]
        concat_file: Option<PathBuf>,
        #[arg(long, default_value_t = 1)]
        min_mapq: u8,
        #[arg(long, default_value_t = 500_000)]
        end_window: u64,
        #[arg(long, default_value_t = 250_000.0)]
        decay_scale: f64,
        #[arg(long, default_value_t = 64)]
        max_order: usize,
        #[arg(long)]
        out_pairs: PathBuf,
        #[arg(long)]
        out_exposure: PathBuf,
        #[arg(long)]
        out_hyperedges: Option<PathBuf>,
        #[arg(long)]
        out_hyperedges_bin: Option<PathBuf>,
        #[arg(short, long, default_value_t = 4)]
        threads: usize,
    },
    /// Unified parallel contraction of pairs + concat PQS archives and .fai-backed FASTA assembly.
    ContractBatch {
        #[arg(long)]
        map: PathBuf,
        #[arg(long)]
        bridge_routing: Option<PathBuf>,
        #[arg(long)]
        block_sizes: PathBuf,
        #[arg(long)]
        pairs_input: Option<PathBuf>,
        #[arg(long)]
        pairs_output: Option<PathBuf>,
        #[arg(long)]
        concat_input: Option<PathBuf>,
        #[arg(long)]
        concat_output: Option<PathBuf>,
        #[arg(long)]
        fasta_plan: Option<PathBuf>,
        #[arg(long)]
        source_fasta: Option<PathBuf>,
        #[arg(long)]
        out_fasta: Option<PathBuf>,
        #[arg(long, default_value_t = false)]
        q1_only: bool,
        #[arg(short, long, default_value_t = 4)]
        threads: usize,
    },
    /// Extract exact 4-quadrant fit/held end-contacts for requested open-gap boundary unitig pairs.
    GapPairs {
        /// Source pairs PQS directory
        #[arg(long)]
        pairs_pqs: Option<PathBuf>,
        /// Source concat PQS directory (fallback when pairs_pqs is absent)
        #[arg(long)]
        concat_pqs: Option<PathBuf>,
        /// TSV of requested canonical (u, v) pairs
        #[arg(long)]
        pairs_list: PathBuf,
        /// TSV of (segment, length)
        #[arg(long)]
        segments: PathBuf,
        /// Output pairs TSV (same schema as evidence pairs.tsv)
        #[arg(long)]
        output: PathBuf,
        #[arg(long, default_value_t = 500_000)]
        end_window: u64,
        #[arg(long, default_value_t = 250_000.0)]
        decay_scale: f64,
        #[arg(short, long, default_value_t = 8)]
        threads: usize,
    },
    /// Build per-chromosome split binned 3C matrices from pairs.pqs or concat.pqs and solve Profile-Poisson 3C repair in parallel.
    Profile3c {
        #[arg(long)]
        pairs_pqs: Option<PathBuf>,
        #[arg(long)]
        concat_pqs: Option<PathBuf>,
        #[arg(long)]
        segments: PathBuf,
        #[arg(long)]
        contigs: PathBuf,
        #[arg(long)]
        output: PathBuf,
        #[arg(long, default_value_t = 1)]
        min_mapq: u8,
        #[arg(long, default_value_t = 0.0)]
        q0_weight: f64,
        #[arg(short, long, default_value_t = 8)]
        threads: usize,
    },
    /// Single-pass 3C/Pore-C seamless-contig chimera audit over pairs.pqs or concat.pqs.
    ChimeraAudit {
        #[arg(long)]
        pairs_pqs: Option<PathBuf>,
        #[arg(long)]
        concat_pqs: Option<PathBuf>,
        #[arg(long)]
        uniq_segs: PathBuf,
        #[arg(long)]
        contigs: PathBuf,
        #[arg(long)]
        output: PathBuf,
        #[arg(long, default_value_t = 1)]
        min_mapq: u8,
        #[arg(long, default_value_t = 500_000)]
        bin_bp: i64,
        #[arg(short, long, default_value_t = 8)]
        threads: usize,
    },
    /// Single-pass global pairwise contact + Pore-C hyperedge + 4-end oriented tensor builder.
    GlobalMatrix {
        #[arg(long)]
        contigs: PathBuf,
        #[arg(long)]
        pairs_pqs: Option<PathBuf>,
        #[arg(long)]
        pairs_file: Option<PathBuf>,
        #[arg(long)]
        concat_pqs: Option<PathBuf>,
        #[arg(long, default_value_t = 1)]
        min_mapq: u8,
        #[arg(long, default_value_t = 500_000)]
        end_window: u64,
        #[arg(long, default_value_t = 250_000.0)]
        decay_scale: f64,
        #[arg(long, default_value_t = 16)]
        max_order: usize,
        #[arg(long, default_value_t = 1)]
        min_count: u64,
        #[arg(long)]
        out_pairs: PathBuf,
        #[arg(long)]
        out_nodes: PathBuf,
        #[arg(long)]
        bipartite_a: Option<PathBuf>,
        #[arg(long)]
        bipartite_b: Option<PathBuf>,
        #[arg(long)]
        same_group: Option<PathBuf>,
        #[arg(long)]
        counts_bin: Option<PathBuf>,
        #[arg(long)]
        counts_bin_q1: Option<PathBuf>,
        #[arg(long, default_value_t = 1)]
        q1_min_mapq: u8,
        #[arg(long)]
        pairs_4end_bin: Option<PathBuf>,
        #[arg(short, long, default_value_t = 8)]
        threads: usize,
    },
    /// Parallel multi-start 1D ordering, banded 4-end Viterbi/ICM orientation, and coupled inversion refinement.
    ScaffoldOrder {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        output: PathBuf,
        #[arg(short, long, default_value_t = 8)]
        threads: usize,
    },
    /// Persistent binary-framed graph query engine for close-gaps window repair, bridge BFS, and path enumeration.
    GapEngine {
        #[arg(long)]
        init: PathBuf,
        #[arg(short, long, default_value_t = 8)]
        threads: usize,
    },
    /// Persistent binary-framed graph engine for dark-matter multi-hop redundant/virtual BFS and L2b gap bridging.
    DmEngine {
        #[arg(long)]
        init: PathBuf,
        #[arg(short, long, default_value_t = 8)]
        threads: usize,
    },
    /// Streaming FracMinHash canonical k-mer homolog strand voter over raw GFA sequences.
    StrandVote {
        #[arg(long)]
        gfa: PathBuf,
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        output: PathBuf,
        #[arg(short, long, default_value_t = 8)]
        threads: usize,
    },
}

pub fn cli() -> Command {
    TopoEngineCommands::augment_subcommands(
        Command::new("topo-engine")
            .about("Topology-aware polyploid phasing, scaffolding, and gap-closing worker")
            .subcommand_required(true)
            .arg_required_else_help(true),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::FromArgMatches;

    fn parse_top(args: &[&str]) -> TopoEngineCommands {
        let mut argv = vec!["cphasing", "topo-engine"];
        argv.extend_from_slice(args);
        let top = crate::cli::cli()
            .try_get_matches_from(argv)
            .expect("top-level cphasing CLI should accept topo-engine command");
        let (name, sub) = top.subcommand().expect("subcommand expected");
        assert_eq!(name, "topo-engine");
        TopoEngineCommands::from_arg_matches(sub).expect("subcommand args should deserialize")
    }

    #[test]
    fn test_topo_engine_subcommands_parse_via_root_cli() {
        assert_eq!(
            parse_top(&[
                "evidence",
                "--meta",
                "m.json",
                "--out-pairs",
                "p.tsv",
                "--out-exposure",
                "e.tsv",
                "-t",
                "6",
            ]),
            TopoEngineCommands::Evidence {
                meta: PathBuf::from("m.json"),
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
                threads: 6,
            }
        );

        assert_eq!(
            parse_top(&[
                "contract-batch",
                "--map",
                "map.tsv",
                "--block-sizes",
                "sizes.tsv",
                "--pairs-input",
                "in.pqs",
                "--pairs-output",
                "out.pqs",
            ]),
            TopoEngineCommands::ContractBatch {
                map: PathBuf::from("map.tsv"),
                bridge_routing: None,
                block_sizes: PathBuf::from("sizes.tsv"),
                pairs_input: Some(PathBuf::from("in.pqs")),
                pairs_output: Some(PathBuf::from("out.pqs")),
                concat_input: None,
                concat_output: None,
                fasta_plan: None,
                source_fasta: None,
                out_fasta: None,
                q1_only: false,
                threads: 4,
            }
        );

        assert_eq!(
            parse_top(&[
                "gap-pairs",
                "--pairs-list",
                "pl.tsv",
                "--segments",
                "segs.tsv",
                "--output",
                "out.tsv",
            ]),
            TopoEngineCommands::GapPairs {
                pairs_pqs: None,
                concat_pqs: None,
                pairs_list: PathBuf::from("pl.tsv"),
                segments: PathBuf::from("segs.tsv"),
                output: PathBuf::from("out.tsv"),
                end_window: 500_000,
                decay_scale: 250_000.0,
                threads: 8,
            }
        );

        assert_eq!(
            parse_top(&[
                "profile3c",
                "--segments",
                "s.tsv",
                "--contigs",
                "c.tsv",
                "--output",
                "o.json",
            ]),
            TopoEngineCommands::Profile3c {
                pairs_pqs: None,
                concat_pqs: None,
                segments: PathBuf::from("s.tsv"),
                contigs: PathBuf::from("c.tsv"),
                output: PathBuf::from("o.json"),
                min_mapq: 1,
                q0_weight: 0.0,
                threads: 8,
            }
        );

        assert_eq!(
            parse_top(&[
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
            parse_top(&[
                "global-matrix",
                "--contigs",
                "c.tsv",
                "--out-pairs",
                "p.tsv",
                "--out-nodes",
                "n.tsv",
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
                counts_bin: None,
                counts_bin_q1: None,
                q1_min_mapq: 1,
                pairs_4end_bin: None,
                threads: 8,
            }
        );

        assert_eq!(
            parse_top(&[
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
            parse_top(&["gap-engine", "--init", "init.json"]),
            TopoEngineCommands::GapEngine {
                init: PathBuf::from("init.json"),
                threads: 8,
            }
        );

        assert_eq!(
            parse_top(&["dm-engine", "--init", "dm.json", "-t", "2"]),
            TopoEngineCommands::DmEngine {
                init: PathBuf::from("dm.json"),
                threads: 2,
            }
        );

        assert_eq!(
            parse_top(&[
                "strand-vote",
                "--gfa",
                "raw.gfa.gz",
                "--input",
                "in.json",
                "--output",
                "out.json",
                "-t",
                "4",
            ]),
            TopoEngineCommands::StrandVote {
                gfa: PathBuf::from("raw.gfa.gz"),
                input: PathBuf::from("in.json"),
                output: PathBuf::from("out.json"),
                threads: 4,
            }
        );
    }

    #[test]
    fn test_topo_engine_subcommand_count_and_help() {
        let cmd = cli();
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
        let root_help = crate::cli::cli().render_help().to_string();
        assert!(root_help.contains("topo-engine"));
    }
}

pub mod cli;
pub mod contract;
pub mod dm_graph;
pub mod evidence;
pub mod gap_graph;
pub mod gap_pairs;
pub mod global_matrix;
pub mod pqs_fast;
pub mod scaffold_order;
pub mod stage3;
pub mod strand_vote;

use anyhow::{Context, Result, ensure};
use clap::FromArgMatches;

use cli::TopoEngineCommands;

pub fn dispatch(command: TopoEngineCommands) -> Result<()> {
    match command {
        TopoEngineCommands::Evidence {
            meta,
            pairs_pqs,
            pairs_file,
            concat_pqs,
            concat_file,
            min_mapq,
            end_window,
            decay_scale,
            max_order,
            out_pairs,
            out_exposure,
            out_hyperedges,
            out_hyperedges_bin,
            threads,
        } => evidence::run(evidence::EvidenceConfig {
            meta_path: meta,
            pairs_pqs,
            pairs_file,
            concat_pqs,
            concat_file,
            min_mapq,
            end_window,
            decay_scale,
            max_order,
            out_pairs,
            out_exposure,
            out_hyperedges,
            out_hyperedges_bin,
            threads: threads.max(1),
        }),
        TopoEngineCommands::ContractBatch {
            map,
            bridge_routing,
            block_sizes,
            pairs_input,
            pairs_output,
            concat_input,
            concat_output,
            fasta_plan,
            source_fasta,
            out_fasta,
            q1_only,
            threads,
        } => {
            ensure!(
                pairs_input.is_some() == pairs_output.is_some(),
                "--pairs-input and --pairs-output must be provided together"
            );
            ensure!(
                concat_input.is_some() == concat_output.is_some(),
                "--concat-input and --concat-output must be provided together"
            );
            let fasta_flags = usize::from(fasta_plan.is_some())
                + usize::from(source_fasta.is_some())
                + usize::from(out_fasta.is_some());
            ensure!(
                fasta_flags == 0 || fasta_flags == 3,
                "--fasta-plan, --source-fasta, and --out-fasta must be provided together"
            );
            contract::run_contract_batch(
                &map,
                bridge_routing.as_deref(),
                &block_sizes,
                pairs_input.as_deref(),
                pairs_output.as_deref(),
                concat_input.as_deref(),
                concat_output.as_deref(),
                fasta_plan.as_deref(),
                source_fasta.as_deref(),
                out_fasta.as_deref(),
                q1_only,
                threads.max(1),
            )
        }
        TopoEngineCommands::GapPairs {
            pairs_pqs,
            concat_pqs,
            pairs_list,
            segments,
            output,
            end_window,
            decay_scale,
            threads,
        } => gap_pairs::run_gap_pairs(
            pairs_pqs.as_deref(),
            concat_pqs.as_deref(),
            &pairs_list,
            &segments,
            &output,
            end_window,
            decay_scale,
            threads.max(1),
        ),
        TopoEngineCommands::Profile3c {
            pairs_pqs,
            concat_pqs,
            segments,
            contigs,
            output,
            min_mapq,
            q0_weight,
            threads,
        } => stage3::run_profile_3c(
            pairs_pqs.as_deref(),
            concat_pqs.as_deref(),
            &segments,
            &contigs,
            &output,
            min_mapq,
            q0_weight,
            threads.max(1),
        ),
        TopoEngineCommands::ChimeraAudit {
            pairs_pqs,
            concat_pqs,
            uniq_segs,
            contigs,
            output,
            min_mapq,
            bin_bp,
            threads,
        } => stage3::run_chimera_audit(
            pairs_pqs.as_deref(),
            concat_pqs.as_deref(),
            &uniq_segs,
            &contigs,
            &output,
            min_mapq,
            bin_bp,
            threads.max(1),
        ),
        TopoEngineCommands::GlobalMatrix {
            contigs,
            pairs_pqs,
            pairs_file,
            concat_pqs,
            min_mapq,
            end_window,
            decay_scale,
            max_order,
            min_count,
            out_pairs,
            out_nodes,
            bipartite_a,
            bipartite_b,
            same_group,
            counts_bin,
            counts_bin_q1,
            q1_min_mapq,
            pairs_4end_bin,
            threads,
        } => global_matrix::run_global_matrix(global_matrix::GlobalMatrixConfig {
            contigs_path: contigs,
            pairs_pqs,
            pairs_file,
            concat_pqs,
            min_mapq,
            end_window,
            decay_scale,
            max_order,
            min_count,
            out_pairs,
            out_nodes,
            bipartite_a,
            bipartite_b,
            same_group,
            counts_bin,
            counts_bin_q1,
            q1_min_mapq,
            pairs_4end_bin,
            threads: threads.max(1),
        }),
        TopoEngineCommands::ScaffoldOrder {
            input,
            output,
            threads,
        } => scaffold_order::run_scaffold_order(&input, &output, threads.max(1)),
        TopoEngineCommands::GapEngine { init, threads } => {
            gap_graph::run_graph_engine(&init, threads.max(1))
        }
        TopoEngineCommands::DmEngine { init, threads } => {
            dm_graph::run_dm_engine(&init, threads.max(1))
        }
        TopoEngineCommands::StrandVote {
            gfa,
            input,
            output,
            threads,
        } => strand_vote::run_strand_vote(&gfa, &input, &output, threads.max(1)),
    }
}

pub fn run(matches: &clap::ArgMatches) -> Result<()> {
    let command = TopoEngineCommands::from_arg_matches(matches)
        .context("failed to parse topo-engine arguments")?;
    dispatch(command)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    #[test]
    fn test_contract_batch_rejects_unpaired_arguments() {
        let err = dispatch(TopoEngineCommands::ContractBatch {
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
        assert!(err.to_string().contains("--pairs-input"));

        let err_fa = dispatch(TopoEngineCommands::ContractBatch {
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
        assert!(err_fa.to_string().contains("--fasta-plan"));
    }
}

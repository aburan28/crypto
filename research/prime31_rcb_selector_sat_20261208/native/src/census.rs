//! Solver-free static census of every ordered complete-RCB topology.

use crate::boolean::{RcbArithmeticCounts, RcbBooleanEncoding};
use crate::fixtures::{
    structural_fixture_control_witness, structural_fixture_relation,
    verify_structural_fixture_amendment, StructuralFixtureAudit,
};
use crate::formula::sha256_hex;
use crate::topology::{ordered_eight_leaf_trees, topology_manifest_sha256, topology_records};
use prime31_selector_sat::circuit::EncodingStatistics;
use prime31_selector_sat::BooleanEncoding;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct TopologyStaticRecord {
    pub topology_index: usize,
    pub candidate_id: String,
    pub canonical_text: String,
    pub topology_sha256: String,
    pub sequential: bool,
    pub semantic_input_bits: usize,
    pub boolean_variables: u32,
    pub and_gates: usize,
    pub xor_gates: usize,
    pub cse_hits: u64,
    pub assertions: usize,
    pub ordinary_cnf_clauses: usize,
    pub cnf_xor_ordinary_clauses: usize,
    pub cnf_xor_rows: usize,
    pub precision_growth_bits: u64,
    pub arithmetic: RcbArithmeticCounts,
    pub network_sha256: String,
    pub gate_replay_passed: bool,
    pub independent_ec_replay_passed: bool,
    pub all_forbidden_counters_zero: bool,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct WidthStaticCensus {
    pub field_bits: u32,
    pub case_id: String,
    pub relation_sha256: String,
    pub baseline: EncodingStatistics,
    pub baseline_gate_replay_passed: bool,
    pub baseline_independent_ec_replay_passed: bool,
    pub topology_count: usize,
    pub unique_static_profiles: usize,
    pub minimum_variable_candidates: Vec<String>,
    pub minimum_clause_candidates: Vec<String>,
    pub records: Vec<TopologyStaticRecord>,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SmallStaticCensusReport {
    pub schema: String,
    pub pcc: String,
    pub amendment: StructuralFixtureAudit,
    pub topology_manifest_sha256: String,
    pub widths: Vec<WidthStaticCensus>,
    pub all_controls_passed: bool,
    pub candidate_solver_invocations: u64,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct StaticProfile {
    pub profile_id: String,
    pub candidate_ids: Vec<String>,
    pub boolean_variables: u32,
    pub and_gates: usize,
    pub xor_gates: usize,
    pub ordinary_cnf_clauses: usize,
    pub cnf_xor_ordinary_clauses: usize,
    pub cnf_xor_rows: usize,
    pub arithmetic: RcbArithmeticCounts,
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct StaticProfileKey {
    boolean_variables: u32,
    and_gates: usize,
    xor_gates: usize,
    ordinary_cnf_clauses: usize,
    cnf_xor_ordinary_clauses: usize,
    cnf_xor_rows: usize,
    field_additions: u64,
    field_negations: u64,
    field_multiplications: u64,
    field_zero_tests: u64,
    word_muxes: u64,
    mixed_rcb_additions: u64,
    full_rcb_additions: u64,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct WidthStaticSummary {
    pub field_bits: u32,
    pub case_id: String,
    pub relation_sha256: String,
    pub baseline: EncodingStatistics,
    pub topology_count: usize,
    pub profile_count: usize,
    pub minimum_variable_candidates: Vec<String>,
    pub minimum_clause_candidates: Vec<String>,
    pub network_manifest_sha256: String,
    pub profiles: Vec<StaticProfile>,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SmallStaticCensusSummary {
    pub schema: String,
    pub pcc: String,
    pub amendment: StructuralFixtureAudit,
    pub topology_manifest_sha256: String,
    pub widths: Vec<WidthStaticSummary>,
    pub all_controls_passed: bool,
    pub candidate_solver_invocations: u64,
}

pub fn run_small_static_census() -> Result<SmallStaticCensusReport, String> {
    let amendment = verify_structural_fixture_amendment()?;
    let witness = structural_fixture_control_witness()?;
    let trees = ordered_eight_leaf_trees();
    let topology_metadata = topology_records();
    if trees.len() != 429 || topology_metadata.len() != trees.len() {
        return Err("topology census does not contain exactly 429 trees".into());
    }
    let mut widths = Vec::new();
    for field_bits in [5, 7, 13] {
        let relation = structural_fixture_relation(field_bits)?;
        let baseline_encoding = BooleanEncoding::from_relation(&relation)?;
        let baseline = baseline_encoding.statistics();
        let baseline_gate_replay_passed = baseline_encoding.evaluate_witness(&witness)?;
        let baseline_independent_ec_replay_passed =
            baseline_encoding.replay_witness(&relation, &witness)?;
        if !baseline_gate_replay_passed || !baseline_independent_ec_replay_passed {
            return Err(format!(
                "F_{} historical baseline control failed",
                relation.curve.p
            ));
        }
        drop(baseline_encoding);

        let mut records = Vec::with_capacity(trees.len());
        for (index, (tree, metadata)) in trees.iter().zip(&topology_metadata).enumerate() {
            let encoding = RcbBooleanEncoding::from_relation(metadata.id.clone(), &relation, tree)?;
            let statistics = encoding.statistics();
            let gate_replay_passed = encoding.evaluate_witness(&witness)?;
            let independent_ec_replay_passed = encoding.replay_witness(&relation, &witness)?;
            if !gate_replay_passed
                || !independent_ec_replay_passed
                || !statistics.forbidden.all_zero()
                || statistics.semantic_input_bits != baseline.semantic_input_bits
                || statistics.precision_growth_bits != 0
            {
                return Err(format!(
                    "F_{} topology {index} failed a static control",
                    relation.curve.p
                ));
            }
            records.push(TopologyStaticRecord {
                topology_index: index,
                candidate_id: metadata.id.clone(),
                canonical_text: metadata.canonical_text.clone(),
                topology_sha256: metadata.sha256.clone(),
                sequential: metadata.sequential,
                semantic_input_bits: statistics.semantic_input_bits,
                boolean_variables: statistics.boolean_variables,
                and_gates: statistics.and_gates,
                xor_gates: statistics.xor_gates,
                cse_hits: statistics.cse_hits,
                assertions: statistics.assertions,
                ordinary_cnf_clauses: statistics.ordinary_cnf_clauses,
                cnf_xor_ordinary_clauses: statistics.cnf_xor_ordinary_clauses,
                cnf_xor_rows: statistics.cnf_xor_rows,
                precision_growth_bits: statistics.precision_growth_bits,
                arithmetic: statistics.arithmetic,
                network_sha256: encoding.network_sha256(),
                gate_replay_passed,
                independent_ec_replay_passed,
                all_forbidden_counters_zero: true,
            });
        }
        let profiles = records
            .iter()
            .map(|record| {
                (
                    record.boolean_variables,
                    record.and_gates,
                    record.xor_gates,
                    record.ordinary_cnf_clauses,
                    record.arithmetic.field_additions,
                    record.arithmetic.field_negations,
                    record.arithmetic.field_multiplications,
                    record.arithmetic.mixed_rcb_additions,
                    record.arithmetic.full_rcb_additions,
                )
            })
            .collect::<BTreeSet<_>>();
        let minimum_variables = records
            .iter()
            .map(|record| record.boolean_variables)
            .min()
            .ok_or("empty topology census")?;
        let minimum_clauses = records
            .iter()
            .map(|record| record.ordinary_cnf_clauses)
            .min()
            .ok_or("empty topology census")?;
        let minimum_variable_candidates = records
            .iter()
            .filter(|record| record.boolean_variables == minimum_variables)
            .map(|record| record.candidate_id.clone())
            .collect();
        let minimum_clause_candidates = records
            .iter()
            .filter(|record| record.ordinary_cnf_clauses == minimum_clauses)
            .map(|record| record.candidate_id.clone())
            .collect();
        widths.push(WidthStaticCensus {
            field_bits,
            case_id: relation.case_id,
            relation_sha256: baseline.relation_sha256.clone(),
            baseline,
            baseline_gate_replay_passed,
            baseline_independent_ec_replay_passed,
            topology_count: records.len(),
            unique_static_profiles: profiles.len(),
            minimum_variable_candidates,
            minimum_clause_candidates,
            records,
        });
    }
    Ok(SmallStaticCensusReport {
        schema: "prime31.rcb-selector-small-static-census/v1".into(),
        pcc: "unverified".into(),
        amendment,
        topology_manifest_sha256: topology_manifest_sha256(),
        all_controls_passed: true,
        widths,
        candidate_solver_invocations: 0,
    })
}

pub fn run_small_static_census_summary() -> Result<SmallStaticCensusSummary, String> {
    let report = run_small_static_census()?;
    let mut widths = Vec::with_capacity(report.widths.len());
    for width in report.widths {
        let mut grouped = BTreeMap::<StaticProfileKey, Vec<String>>::new();
        let mut network_manifest = String::new();
        for record in &width.records {
            grouped
                .entry(StaticProfileKey {
                    boolean_variables: record.boolean_variables,
                    and_gates: record.and_gates,
                    xor_gates: record.xor_gates,
                    ordinary_cnf_clauses: record.ordinary_cnf_clauses,
                    cnf_xor_ordinary_clauses: record.cnf_xor_ordinary_clauses,
                    cnf_xor_rows: record.cnf_xor_rows,
                    field_additions: record.arithmetic.field_additions,
                    field_negations: record.arithmetic.field_negations,
                    field_multiplications: record.arithmetic.field_multiplications,
                    field_zero_tests: record.arithmetic.field_zero_tests,
                    word_muxes: record.arithmetic.word_muxes,
                    mixed_rcb_additions: record.arithmetic.mixed_rcb_additions,
                    full_rcb_additions: record.arithmetic.full_rcb_additions,
                })
                .or_default()
                .push(record.candidate_id.clone());
            network_manifest.push_str(&format!(
                "{}\t{}\t{}\n",
                width.field_bits, record.candidate_id, record.network_sha256
            ));
        }
        let profiles = grouped
            .into_iter()
            .enumerate()
            .map(|(index, (key, candidate_ids))| StaticProfile {
                profile_id: format!("P{index:03}"),
                candidate_ids,
                boolean_variables: key.boolean_variables,
                and_gates: key.and_gates,
                xor_gates: key.xor_gates,
                ordinary_cnf_clauses: key.ordinary_cnf_clauses,
                cnf_xor_ordinary_clauses: key.cnf_xor_ordinary_clauses,
                cnf_xor_rows: key.cnf_xor_rows,
                arithmetic: RcbArithmeticCounts {
                    field_additions: key.field_additions,
                    field_negations: key.field_negations,
                    field_multiplications: key.field_multiplications,
                    field_zero_tests: key.field_zero_tests,
                    word_muxes: key.word_muxes,
                    mixed_rcb_additions: key.mixed_rcb_additions,
                    full_rcb_additions: key.full_rcb_additions,
                },
            })
            .collect::<Vec<_>>();
        widths.push(WidthStaticSummary {
            field_bits: width.field_bits,
            case_id: width.case_id,
            relation_sha256: width.relation_sha256,
            baseline: width.baseline,
            topology_count: width.topology_count,
            profile_count: profiles.len(),
            minimum_variable_candidates: width.minimum_variable_candidates,
            minimum_clause_candidates: width.minimum_clause_candidates,
            network_manifest_sha256: sha256_hex(network_manifest.as_bytes()),
            profiles,
        });
    }
    Ok(SmallStaticCensusSummary {
        schema: "prime31.rcb-selector-small-static-census-summary/v1".into(),
        pcc: report.pcc,
        amendment: report.amendment,
        topology_manifest_sha256: report.topology_manifest_sha256,
        widths,
        all_controls_passed: report.all_controls_passed,
        candidate_solver_invocations: report.candidate_solver_invocations,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn topology_metadata_and_tree_order_are_bound() {
        let trees = ordered_eight_leaf_trees();
        let records = topology_records();
        assert_eq!(trees.len(), 429);
        for (tree, record) in trees.iter().zip(records) {
            assert_eq!(tree.canonical_text(), record.canonical_text);
            assert_eq!(tree.digest(), record.sha256);
        }
    }
}

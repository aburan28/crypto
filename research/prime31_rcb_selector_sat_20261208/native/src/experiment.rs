//! Solver-free static discriminator for the historical B4 baseline and the
//! sequential complete-RCB candidate.

use crate::arithmetic_dag::{ArithmeticDag, ArithmeticDagStructuralMeasurement};
use crate::boolean::{RcbBooleanEncoding, RcbEncodingStatistics};
use crate::elimination::{EliminationOrderSummary, PrimalGraph};
use crate::factor_graph::{BooleanFactorGraph, BooleanFactorGraphStatistics};
use crate::fixtures::{
    structural_fixture_control_witness, structural_fixture_relation,
    verify_structural_fixture_amendment, StructuralFixtureAudit,
};
use crate::formula::sha256_hex;
use crate::topology::{left_sequential_tree, ordered_eight_leaf_trees, topology_records};
use prime31_selector_sat::circuit::EncodingStatistics;
use prime31_selector_sat::panel::{planted_word, prime31_weighted_relation, PanelTarget};
use prime31_selector_sat::{BooleanEncoding, RelationSpec, SelectorWitness};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::cmp::Ordering;
use std::fs::File;
use std::io::{BufReader, Read};
use std::path::{Path, PathBuf};

const BASELINE_RELATION_FILE_SHA256: &str =
    "f6aeba660661484ed85a676fe9f766afc30e81f523780c902ba54792f8033368";
const BASELINE_METADATA_FILE_SHA256: &str =
    "02d3689a4cb174fe05e085733c2c64a751d6de661563175057729a4ff206a8f8";
const BASELINE_XNF_SHA256: &str =
    "7b4533e85eec9303986b0cef9124547859ce75a20b3d4430d9031e0459c5c553";
const BASELINE_CNF_SHA256: &str =
    "9be297b768f2a7f9d904d23d35774df2053b335ef59fc5038f532bc39b7ea561";

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct FilePinCheck {
    pub path: String,
    pub bytes: u64,
    pub expected_sha256: String,
    pub actual_sha256: String,
    pub matched: bool,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct BaselineRegeneration {
    pub source_files: Vec<FilePinCheck>,
    pub archived_artifacts: Vec<FilePinCheck>,
    pub relation_object_equal: bool,
    pub generated_xnf_bytes: usize,
    pub generated_xnf_sha256: String,
    pub generated_cnf_bytes: usize,
    pub generated_cnf_sha256: String,
    pub byte_identical: bool,
    pub statistics: EncodingStatistics,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Ratio {
    pub candidate: u64,
    pub baseline: u64,
    pub parts_per_million: u64,
    pub at_most_seventy_percent: bool,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct StaticB4Report {
    pub schema: String,
    pub pcc: String,
    pub case_id: String,
    pub baseline: BaselineRegeneration,
    pub candidate: RcbEncodingStatistics,
    pub candidate_network_sha256: String,
    pub same_process_rebuild_sha256: String,
    pub same_process_rebuild_identical: bool,
    pub planted_witness_gate_replay: bool,
    pub planted_witness_independent_ec_replay: bool,
    pub semantic_input_count_equal: bool,
    pub all_forbidden_counters_zero: bool,
    pub variable_ratio: Ratio,
    pub ordinary_clause_ratio: Ratio,
    pub size_gate_passed: bool,
    pub structural_gate_pending: bool,
    pub classification: String,
    pub candidate_solver_invocations: u64,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct FactorGraphSmokeRow {
    pub field_bits: u32,
    pub case_id: String,
    pub candidate_id: String,
    pub topology_sha256: String,
    pub network_sha256: String,
    pub circuit: RcbEncodingStatistics,
    pub factor_graph: BooleanFactorGraphStatistics,
    pub circuit_counts_match: bool,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct FactorGraphSmokeReport {
    pub schema: String,
    pub pcc: String,
    pub rows: Vec<FactorGraphSmokeRow>,
    pub all_counts_match: bool,
    pub candidate_solver_invocations: u64,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct EliminationSmokeRow {
    pub field_bits: u32,
    pub case_id: String,
    pub candidate_id: String,
    pub factor_graph_sha256: String,
    pub primal_variables: usize,
    pub primal_edges: usize,
    pub primal_maximum_degree: usize,
    pub minor_min_width_lower_bound: usize,
    pub orders: Vec<EliminationOrderSummary>,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct EliminationSmokeReport {
    pub schema: String,
    pub pcc: String,
    pub rows: Vec<EliminationSmokeRow>,
    pub implemented_orders: Vec<String>,
    pub protocol_orders_pending: Vec<String>,
    pub protocol_metrics_pending: Vec<String>,
    pub classification: String,
    pub candidate_solver_invocations: u64,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ArithmeticDagSmokeRow {
    pub field_bits: u32,
    pub case_id: String,
    pub candidate_id: String,
    pub topology_sha256: Option<String>,
    pub operation_counts_match_boolean_lowering: bool,
    pub measurement: ArithmeticDagStructuralMeasurement,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ArithmeticDagSmokeReport {
    pub schema: String,
    pub pcc: String,
    pub rows: Vec<ArithmeticDagSmokeRow>,
    pub all_operation_counts_match: bool,
    pub classification: String,
    pub candidate_solver_invocations: u64,
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum StructuralWidthSplit {
    Development,
    Holdout,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct StructuralCircuitArithmetic {
    pub field_additions: u64,
    pub field_negations: u64,
    pub field_multiplications: u64,
    pub field_zero_tests: u64,
    pub word_muxes: u64,
    pub historical_mixed_ec_additions: u64,
    pub historical_jacobian_doublings: u64,
    pub mixed_rcb_additions: u64,
    pub full_rcb_additions: u64,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct StructuralCircuitSummary {
    pub semantic_input_bits: usize,
    pub functional_variables: u32,
    pub boolean_variables: u32,
    pub and_gates: usize,
    pub xor_gates: usize,
    pub cse_hits: Option<u64>,
    pub assertions: usize,
    pub ordinary_cnf_clauses: usize,
    pub cnf_xor_ordinary_clauses: usize,
    pub cnf_xor_rows: usize,
    pub precision_growth_bits: u64,
    pub arithmetic: StructuralCircuitArithmetic,
    pub all_forbidden_counters_zero: bool,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct StructuralWidthCandidateRow {
    pub candidate_id: String,
    pub topology_sha256: Option<String>,
    pub network_sha256: String,
    pub circuit: StructuralCircuitSummary,
    pub factor_graph: BooleanFactorGraphStatistics,
    pub circuit_counts_match_factor_graph: bool,
    pub planted_witness_gate_replay: bool,
    pub planted_witness_independent_ec_replay: bool,
    pub elimination: EliminationSmokeRow,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct StructuralWidthComparison {
    pub candidate_id: String,
    pub baseline_best_order: EliminationOrderSummary,
    pub candidate_best_order: EliminationOrderSummary,
    pub candidate_has_no_larger_best_width: bool,
    pub baseline_dominates_all_holdout_components: bool,
    pub variable_ratio_parts_per_million: u64,
    pub ordinary_clause_ratio_parts_per_million: u64,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct StructuralWidthReport {
    pub schema: String,
    pub pcc: String,
    pub split: StructuralWidthSplit,
    pub field_bits: u32,
    pub case_id: String,
    pub relation_sha256: String,
    pub amendment: StructuralFixtureAudit,
    pub control_witness: SelectorWitness,
    pub rows: Vec<StructuralWidthCandidateRow>,
    pub comparisons: Vec<StructuralWidthComparison>,
    pub all_controls_passed: bool,
    pub any_rcb_candidate_has_no_larger_best_width: bool,
    pub classification: String,
    pub candidate_solver_invocations: u64,
}

#[derive(Debug, Deserialize)]
struct HistoricalManifest {
    schema: String,
    source_case: String,
    rendering: String,
    artifact_bytes: usize,
    artifact_sha256: String,
    statistics: EncodingStatistics,
    pcc: String,
}

pub fn run_static_b4_sequential() -> Result<StaticB4Report, String> {
    let historical_root = historical_root();
    let source_files = [
        (
            "native/src/algebra.rs",
            "fb21c12ad2bc4c46f1d4f184cb0d38c900696397b15da01dea75d5d2b20b7aae",
        ),
        (
            "native/src/ir.rs",
            "b4c727b57c5a055cdb6c3302f3dac7b66ba7073ba00fa55e232a88b985375915",
        ),
        (
            "native/src/circuit.rs",
            "9186b228f11cc78876e37ebd457dde99c24b8be1a947257ef781b7ca674caa96",
        ),
        (
            "native/src/panel.rs",
            "e3330d76b51716372e731377297db29606ee16d0767b411be22f0f7c3f5f76c7",
        ),
    ]
    .into_iter()
    .map(|(path, digest)| check_file(&historical_root, path, digest))
    .collect::<Result<Vec<_>, _>>()?;

    let relation_path =
        "results/git-only-20261129/b4-inputs/prime31-w8-b4-planted-00.relation.json";
    let metadata_path = "results/git-only-20261129/b4-cms-xnf-planted-00/prime31-w8-b4-planted-00.cms-xnf.encoding.json";
    let xnf_path =
        "results/git-only-20261129/b4-cms-xnf-planted-00/prime31-w8-b4-planted-00.cms-xnf.xnf";
    let cnf_path = "results/git-only-20261129/b4-cadical-cnf-planted-00/prime31-w8-b4-planted-00.cadical-cnf.cnf";
    let archived_artifacts = [
        (relation_path, BASELINE_RELATION_FILE_SHA256),
        (metadata_path, BASELINE_METADATA_FILE_SHA256),
        (xnf_path, BASELINE_XNF_SHA256),
        (cnf_path, BASELINE_CNF_SHA256),
    ]
    .into_iter()
    .map(|(path, digest)| check_file(&historical_root, path, digest))
    .collect::<Result<Vec<_>, _>>()?;
    if source_files.iter().any(|check| !check.matched)
        || archived_artifacts.iter().any(|check| !check.matched)
    {
        return Err("historical baseline source or artifact pin mismatch".into());
    }

    let relation = prime31_weighted_relation(4, PanelTarget::Planted(0))?;
    let archived_relation: RelationSpec = serde_json::from_reader(
        File::open(historical_root.join(relation_path))
            .map_err(|error| format!("open archived relation: {error}"))?,
    )
    .map_err(|error| format!("parse archived relation: {error}"))?;
    let relation_object_equal = relation == archived_relation;
    if !relation_object_equal {
        return Err("generated B4 relation differs from archived relation object".into());
    }

    let historical_manifest: HistoricalManifest = serde_json::from_reader(
        File::open(historical_root.join(metadata_path))
            .map_err(|error| format!("open archived metadata: {error}"))?,
    )
    .map_err(|error| format!("parse archived metadata: {error}"))?;
    if historical_manifest.schema != "prime31.selector-artifact-manifest/v1"
        || historical_manifest.source_case != relation.case_id
        || historical_manifest.rendering != "cnf_xor"
        || historical_manifest.artifact_sha256 != BASELINE_XNF_SHA256
        || historical_manifest.pcc != "unverified"
    {
        return Err("historical baseline metadata identity mismatch".into());
    }

    let baseline_encoding = BooleanEncoding::from_relation(&relation)?;
    let baseline_statistics = baseline_encoding.statistics();
    if baseline_statistics != historical_manifest.statistics {
        return Err("regenerated baseline statistics differ from archived metadata".into());
    }
    let generated_xnf = baseline_encoding.to_cnf_xor();
    let generated_xnf_bytes = generated_xnf.len();
    let generated_xnf_sha256 = sha256_hex(generated_xnf.as_bytes());
    drop(generated_xnf);
    let generated_cnf = baseline_encoding.to_dimacs();
    let generated_cnf_bytes = generated_cnf.len();
    let generated_cnf_sha256 = sha256_hex(generated_cnf.as_bytes());
    drop(generated_cnf);
    drop(baseline_encoding);
    let byte_identical = generated_xnf_bytes == historical_manifest.artifact_bytes
        && generated_xnf_sha256 == BASELINE_XNF_SHA256
        && generated_cnf_sha256 == BASELINE_CNF_SHA256;
    if !byte_identical {
        return Err("regenerated historical baseline is not byte-identical".into());
    }
    let baseline = BaselineRegeneration {
        source_files,
        archived_artifacts,
        relation_object_equal,
        generated_xnf_bytes,
        generated_xnf_sha256,
        generated_cnf_bytes,
        generated_cnf_sha256,
        byte_identical,
        statistics: baseline_statistics,
    };

    let tree = left_sequential_tree();
    let candidate_encoding = RcbBooleanEncoding::from_relation("RCB-SEQ-MADD", &relation, &tree)?;
    let candidate = candidate_encoding.statistics();
    let candidate_network_sha256 = candidate_encoding.network_sha256();
    let (indices, signs) = planted_word(4, 0);
    let witness = SelectorWitness { indices, signs };
    let planted_witness_gate_replay = candidate_encoding.evaluate_witness(&witness)?;
    let planted_witness_independent_ec_replay =
        candidate_encoding.replay_witness(&relation, &witness)?;
    drop(candidate_encoding);

    let rebuilt = RcbBooleanEncoding::from_relation("RCB-SEQ-MADD", &relation, &tree)?;
    let same_process_rebuild_sha256 = rebuilt.network_sha256();
    let same_process_rebuild_identical = candidate_network_sha256 == same_process_rebuild_sha256
        && candidate == rebuilt.statistics();
    let semantic_input_count_equal =
        candidate.semantic_input_bits == baseline.statistics.semantic_input_bits;
    let all_forbidden_counters_zero = candidate.forbidden.all_zero();
    let variable_ratio = ratio(
        u64::from(candidate.boolean_variables),
        u64::from(baseline.statistics.boolean_variables),
    );
    let ordinary_clause_ratio = ratio(
        candidate.ordinary_cnf_clauses as u64,
        baseline.statistics.ordinary_cnf_clauses as u64,
    );
    let size_gate_passed = semantic_input_count_equal
        && all_forbidden_counters_zero
        && variable_ratio.at_most_seventy_percent
        && ordinary_clause_ratio.at_most_seventy_percent
        && planted_witness_gate_replay
        && planted_witness_independent_ec_replay
        && same_process_rebuild_identical;
    let classification = if size_gate_passed {
        "SIZE_GATE_PASS_STRUCTURAL_PENDING"
    } else {
        "STATIC_GATE_REJECTED_SIZE"
    };
    Ok(StaticB4Report {
        schema: "prime31.rcb-selector-static-b4/v1".into(),
        pcc: "unverified".into(),
        case_id: relation.case_id,
        baseline,
        candidate,
        candidate_network_sha256,
        same_process_rebuild_sha256,
        same_process_rebuild_identical,
        planted_witness_gate_replay,
        planted_witness_independent_ec_replay,
        semantic_input_count_equal,
        all_forbidden_counters_zero,
        variable_ratio,
        ordinary_clause_ratio,
        size_gate_passed,
        structural_gate_pending: size_gate_passed,
        classification: classification.into(),
        candidate_solver_invocations: 0,
    })
}

pub fn run_factor_graph_smoke() -> Result<FactorGraphSmokeReport, String> {
    let trees = ordered_eight_leaf_trees();
    let metadata = topology_records();
    let mut rows = Vec::new();
    for field_bits in [5, 13, 31] {
        let relation = if field_bits == 31 {
            prime31_weighted_relation(4, PanelTarget::Planted(0))?
        } else {
            structural_fixture_relation(field_bits)?
        };
        for topology_index in [148usize, 428] {
            let topology = metadata
                .get(topology_index)
                .ok_or("factor-graph smoke topology index is absent")?;
            let tree = trees
                .get(topology_index)
                .ok_or("factor-graph smoke tree index is absent")?;
            let encoding = RcbBooleanEncoding::from_relation(topology.id.clone(), &relation, tree)?;
            let circuit = encoding.statistics();
            let factor_graph = encoding.factor_graph()?.statistics();
            let circuit_counts_match = factor_graph.boolean_variables == circuit.boolean_variables
                && factor_graph.semantic_inputs == circuit.semantic_input_bits
                && factor_graph.functional_wires == circuit.functional_variables
                && factor_graph.and_factors == circuit.and_gates
                && factor_graph.xor_factors == circuit.xor_gates
                && factor_graph.assertion_factors == circuit.assertions
                && factor_graph.factor_hyperedges
                    == circuit.and_gates + circuit.xor_gates + circuit.assertions
                && factor_graph.maximum_factor_arity == 3
                && factor_graph.precision_growth_bits == 0;
            if !circuit_counts_match {
                return Err(format!(
                    "F_{} {} factor graph differs from its functional circuit",
                    relation.curve.p, topology.id
                ));
            }
            rows.push(FactorGraphSmokeRow {
                field_bits,
                case_id: relation.case_id.clone(),
                candidate_id: topology.id.clone(),
                topology_sha256: topology.sha256.clone(),
                network_sha256: encoding.network_sha256(),
                circuit,
                factor_graph,
                circuit_counts_match,
            });
        }
    }
    Ok(FactorGraphSmokeReport {
        schema: "prime31.rcb-selector-factor-graph-smoke/v1".into(),
        pcc: "unverified".into(),
        rows,
        all_counts_match: true,
        candidate_solver_invocations: 0,
    })
}

pub fn run_arithmetic_dag_smoke() -> Result<ArithmeticDagSmokeReport, String> {
    let relation = structural_fixture_relation(5)?;
    let trees = ordered_eight_leaf_trees();
    let metadata = topology_records();
    let mut rows = Vec::new();

    let baseline_encoding = BooleanEncoding::from_relation(&relation)?;
    let baseline_dag = ArithmeticDag::historical_jacobian(&relation)?;
    let baseline_counts_match =
        baseline_dag.matches_historical_counts(&baseline_encoding.statistics().arithmetic);
    rows.push(ArithmeticDagSmokeRow {
        field_bits: 5,
        case_id: relation.case_id.clone(),
        candidate_id: "JAC-SEQ-V1".into(),
        topology_sha256: None,
        operation_counts_match_boolean_lowering: baseline_counts_match,
        measurement: baseline_dag.structural_measurement()?,
    });

    for topology_index in [148usize, 428] {
        let topology = metadata
            .get(topology_index)
            .ok_or("arithmetic DAG smoke topology index is absent")?;
        let tree = trees
            .get(topology_index)
            .ok_or("arithmetic DAG smoke tree index is absent")?;
        let encoding = RcbBooleanEncoding::from_relation(topology.id.clone(), &relation, tree)?;
        let dag = ArithmeticDag::complete_rcb(topology.id.clone(), &relation, tree)?;
        let counts_match = dag.matches_rcb_counts(&encoding.statistics().arithmetic);
        rows.push(ArithmeticDagSmokeRow {
            field_bits: 5,
            case_id: relation.case_id.clone(),
            candidate_id: topology.id.clone(),
            topology_sha256: Some(topology.sha256.clone()),
            operation_counts_match_boolean_lowering: counts_match,
            measurement: dag.structural_measurement()?,
        });
    }
    let all_operation_counts_match = rows
        .iter()
        .all(|row| row.operation_counts_match_boolean_lowering);
    if !all_operation_counts_match {
        return Err("arithmetic DAG operation counts differ from a Boolean lowering".into());
    }
    Ok(ArithmeticDagSmokeReport {
        schema: "prime31.rcb-selector-arithmetic-dag-smoke/v1".into(),
        pcc: "unverified".into(),
        rows,
        all_operation_counts_match,
        classification: "DIAGNOSTIC_ONLY_DEVELOPMENT_F5".into(),
        candidate_solver_invocations: 0,
    })
}

pub fn run_elimination_smoke() -> Result<EliminationSmokeReport, String> {
    let relation = structural_fixture_relation(5)?;
    let trees = ordered_eight_leaf_trees();
    let metadata = topology_records();
    let mut rows = Vec::new();

    let baseline_encoding = BooleanEncoding::from_relation(&relation)?;
    let baseline_statistics = baseline_encoding.statistics();
    let baseline_xnf = baseline_encoding.to_cnf_xor();
    let baseline_graph = BooleanFactorGraph::from_cnf_xor_rendering(
        &baseline_xnf,
        baseline_statistics.boolean_variables,
        baseline_statistics.semantic_input_bits,
        baseline_statistics.and_gates,
        baseline_statistics.xor_gates,
        baseline_statistics.assertions,
    )?;
    drop(baseline_xnf);
    drop(baseline_encoding);
    rows.push(measure_elimination_smoke_graph(
        5,
        &relation.case_id,
        "JAC-SEQ-V1",
        &baseline_graph,
    )?);

    for topology_index in [148usize, 428] {
        let topology = metadata
            .get(topology_index)
            .ok_or("elimination smoke topology index is absent")?;
        let tree = trees
            .get(topology_index)
            .ok_or("elimination smoke tree index is absent")?;
        let encoding = RcbBooleanEncoding::from_relation(topology.id.clone(), &relation, tree)?;
        let factor_graph = encoding.factor_graph()?;
        rows.push(measure_elimination_smoke_graph(
            5,
            &relation.case_id,
            &topology.id,
            &factor_graph,
        )?);
    }
    Ok(EliminationSmokeReport {
        schema: "prime31.rcb-selector-elimination-smoke/v3".into(),
        pcc: "unverified".into(),
        rows,
        implemented_orders: vec![
            "reverse_topological".into(),
            "minimum_degree".into(),
            "minimum_fill".into(),
            "mcs_m".into(),
        ],
        protocol_orders_pending: Vec::new(),
        protocol_metrics_pending: vec!["arithmetic_dag_contraction_metrics".into()],
        classification: "DIAGNOSTIC_ONLY_PROTOCOL_INCOMPLETE".into(),
        candidate_solver_invocations: 0,
    })
}

pub fn run_structural_width_development(field_bits: u32) -> Result<StructuralWidthReport, String> {
    if !matches!(field_bits, 5 | 7 | 13) {
        return Err(format!(
            "development structural width must be one of 5, 7 or 13; got {field_bits}"
        ));
    }
    run_structural_width(field_bits, StructuralWidthSplit::Development)
}

pub fn run_structural_width_holdout(field_bits: u32) -> Result<StructuralWidthReport, String> {
    if !matches!(field_bits, 17 | 19) {
        return Err(format!(
            "holdout structural width must be 17 or 19; got {field_bits}"
        ));
    }
    run_structural_width(field_bits, StructuralWidthSplit::Holdout)
}

fn run_structural_width(
    field_bits: u32,
    split: StructuralWidthSplit,
) -> Result<StructuralWidthReport, String> {
    let amendment = verify_structural_fixture_amendment()?;
    let control_witness = structural_fixture_control_witness()?;
    let relation = structural_fixture_relation(field_bits)?;
    let relation_sha256 = sha256_hex(
        &serde_json::to_vec(&relation).map_err(|error| format!("serialize relation: {error}"))?,
    );
    let trees = ordered_eight_leaf_trees();
    let metadata = topology_records();
    let mut rows = Vec::with_capacity(3);

    let baseline_encoding = BooleanEncoding::from_relation(&relation)?;
    let baseline_statistics = baseline_encoding.statistics();
    let baseline_gate_replay = baseline_encoding.evaluate_witness(&control_witness)?;
    let baseline_ec_replay = baseline_encoding.replay_witness(&relation, &control_witness)?;
    let baseline_rendering = baseline_encoding.to_cnf_xor();
    let baseline_network_sha256 = sha256_hex(baseline_rendering.as_bytes());
    let baseline_graph = BooleanFactorGraph::from_cnf_xor_rendering(
        &baseline_rendering,
        baseline_statistics.boolean_variables,
        baseline_statistics.semantic_input_bits,
        baseline_statistics.and_gates,
        baseline_statistics.xor_gates,
        baseline_statistics.assertions,
    )?;
    drop(baseline_rendering);
    drop(baseline_encoding);
    let baseline_circuit = summarize_baseline_circuit(&baseline_statistics)?;
    let baseline_factor_statistics = baseline_graph.statistics();
    let baseline_counts_match =
        circuit_matches_factor_graph(&baseline_circuit, &baseline_factor_statistics);
    if baseline_statistics.relation_sha256 != relation_sha256
        || !baseline_gate_replay
        || !baseline_ec_replay
        || !baseline_circuit.all_forbidden_counters_zero
        || !baseline_counts_match
    {
        return Err(format!(
            "F_{} historical baseline failed a structural-width control",
            relation.curve.p
        ));
    }
    rows.push(StructuralWidthCandidateRow {
        candidate_id: "JAC-SEQ-V1".into(),
        topology_sha256: None,
        network_sha256: baseline_network_sha256,
        circuit: baseline_circuit,
        factor_graph: baseline_factor_statistics,
        circuit_counts_match_factor_graph: baseline_counts_match,
        planted_witness_gate_replay: baseline_gate_replay,
        planted_witness_independent_ec_replay: baseline_ec_replay,
        elimination: measure_elimination_smoke_graph(
            field_bits,
            &relation.case_id,
            "JAC-SEQ-V1",
            &baseline_graph,
        )?,
    });
    drop(baseline_graph);

    for topology_index in [148usize, 428] {
        let topology = metadata
            .get(topology_index)
            .ok_or("structural-width topology index is absent")?;
        let tree = trees
            .get(topology_index)
            .ok_or("structural-width tree index is absent")?;
        let encoding = RcbBooleanEncoding::from_relation(topology.id.clone(), &relation, tree)?;
        let statistics = encoding.statistics();
        let gate_replay = encoding.evaluate_witness(&control_witness)?;
        let ec_replay = encoding.replay_witness(&relation, &control_witness)?;
        let network_sha256 = encoding.network_sha256();
        let factor_graph = encoding.factor_graph()?;
        let circuit = summarize_rcb_circuit(&statistics)?;
        let factor_statistics = factor_graph.statistics();
        let counts_match = circuit_matches_factor_graph(&circuit, &factor_statistics);
        if statistics.relation_sha256 != relation_sha256
            || statistics.topology_sha256 != topology.sha256
            || !gate_replay
            || !ec_replay
            || !circuit.all_forbidden_counters_zero
            || !counts_match
        {
            return Err(format!(
                "F_{} {} failed a structural-width control",
                relation.curve.p, topology.id
            ));
        }
        rows.push(StructuralWidthCandidateRow {
            candidate_id: topology.id.clone(),
            topology_sha256: Some(topology.sha256.clone()),
            network_sha256,
            circuit,
            factor_graph: factor_statistics,
            circuit_counts_match_factor_graph: counts_match,
            planted_witness_gate_replay: gate_replay,
            planted_witness_independent_ec_replay: ec_replay,
            elimination: measure_elimination_smoke_graph(
                field_bits,
                &relation.case_id,
                &topology.id,
                &factor_graph,
            )?,
        });
    }

    let baseline = rows
        .first()
        .ok_or("structural-width report has no baseline row")?;
    let baseline_best_order = best_elimination_order(&baseline.elimination.orders)?.clone();
    let mut comparisons = Vec::with_capacity(rows.len().saturating_sub(1));
    for candidate in rows.iter().skip(1) {
        let candidate_best_order = best_elimination_order(&candidate.elimination.orders)?.clone();
        let candidate_has_no_larger_best_width = candidate_best_order.induced_width_upper_bound
            <= baseline_best_order.induced_width_upper_bound;
        let baseline_dominates_all_holdout_components = baseline_best_order
            .induced_width_upper_bound
            <= candidate_best_order.induced_width_upper_bound
            && baseline_best_order.maximum_live_boundary_bits
                <= candidate_best_order.maximum_live_boundary_bits
            && baseline_best_order.maximum_gf2_prefix_cut_rank
                <= candidate_best_order.maximum_gf2_prefix_cut_rank
            && baseline.circuit.boolean_variables <= candidate.circuit.boolean_variables
            && baseline.circuit.ordinary_cnf_clauses <= candidate.circuit.ordinary_cnf_clauses;
        comparisons.push(StructuralWidthComparison {
            candidate_id: candidate.candidate_id.clone(),
            baseline_best_order: baseline_best_order.clone(),
            candidate_best_order,
            candidate_has_no_larger_best_width,
            baseline_dominates_all_holdout_components,
            variable_ratio_parts_per_million: parts_per_million(
                u64::from(candidate.circuit.boolean_variables),
                u64::from(baseline.circuit.boolean_variables),
            )?,
            ordinary_clause_ratio_parts_per_million: parts_per_million(
                candidate.circuit.ordinary_cnf_clauses as u64,
                baseline.circuit.ordinary_cnf_clauses as u64,
            )?,
        });
    }
    let any_rcb_candidate_has_no_larger_best_width = comparisons
        .iter()
        .any(|comparison| comparison.candidate_has_no_larger_best_width);
    let classification = match split {
        StructuralWidthSplit::Development => "DIAGNOSTIC_ONLY_REPRESENTATIVE_DEVELOPMENT",
        StructuralWidthSplit::Holdout => "DIAGNOSTIC_ONLY_REPRESENTATIVE_HOLDOUT",
    };
    Ok(StructuralWidthReport {
        schema: "prime31.rcb-selector-structural-width/v1".into(),
        pcc: "unverified".into(),
        split,
        field_bits,
        case_id: relation.case_id,
        relation_sha256,
        amendment,
        control_witness,
        rows,
        comparisons,
        all_controls_passed: true,
        any_rcb_candidate_has_no_larger_best_width,
        classification: classification.into(),
        candidate_solver_invocations: 0,
    })
}

fn summarize_baseline_circuit(
    statistics: &EncodingStatistics,
) -> Result<StructuralCircuitSummary, String> {
    let functional_variables = statistics
        .boolean_variables
        .checked_sub(
            u32::try_from(statistics.semantic_input_bits)
                .map_err(|_| "baseline semantic input count exceeds u32")?,
        )
        .ok_or("baseline has more semantic inputs than Boolean variables")?;
    Ok(StructuralCircuitSummary {
        semantic_input_bits: statistics.semantic_input_bits,
        functional_variables,
        boolean_variables: statistics.boolean_variables,
        and_gates: statistics.and_gates,
        xor_gates: statistics.xor_gates,
        cse_hits: None,
        assertions: statistics.assertions,
        ordinary_cnf_clauses: statistics.ordinary_cnf_clauses,
        cnf_xor_ordinary_clauses: statistics.cnf_xor_ordinary_clauses,
        cnf_xor_rows: statistics.cnf_xor_rows,
        precision_growth_bits: 0,
        arithmetic: StructuralCircuitArithmetic {
            field_additions: statistics.arithmetic.field_additions,
            field_negations: statistics.arithmetic.field_negations,
            field_multiplications: statistics.arithmetic.field_multiplications,
            field_zero_tests: statistics.arithmetic.field_zero_tests,
            word_muxes: statistics.arithmetic.word_muxes,
            historical_mixed_ec_additions: statistics.arithmetic.mixed_ec_additions,
            historical_jacobian_doublings: statistics.arithmetic.jacobian_doublings,
            mixed_rcb_additions: 0,
            full_rcb_additions: 0,
        },
        all_forbidden_counters_zero: statistics.forbidden.all_zero(),
    })
}

fn summarize_rcb_circuit(
    statistics: &RcbEncodingStatistics,
) -> Result<StructuralCircuitSummary, String> {
    let expected_functional = statistics
        .boolean_variables
        .checked_sub(
            u32::try_from(statistics.semantic_input_bits)
                .map_err(|_| "RCB semantic input count exceeds u32")?,
        )
        .ok_or("RCB circuit has more semantic inputs than Boolean variables")?;
    if statistics.functional_variables != expected_functional {
        return Err("RCB functional-variable count is inconsistent".into());
    }
    Ok(StructuralCircuitSummary {
        semantic_input_bits: statistics.semantic_input_bits,
        functional_variables: statistics.functional_variables,
        boolean_variables: statistics.boolean_variables,
        and_gates: statistics.and_gates,
        xor_gates: statistics.xor_gates,
        cse_hits: Some(statistics.cse_hits),
        assertions: statistics.assertions,
        ordinary_cnf_clauses: statistics.ordinary_cnf_clauses,
        cnf_xor_ordinary_clauses: statistics.cnf_xor_ordinary_clauses,
        cnf_xor_rows: statistics.cnf_xor_rows,
        precision_growth_bits: statistics.precision_growth_bits,
        arithmetic: StructuralCircuitArithmetic {
            field_additions: statistics.arithmetic.field_additions,
            field_negations: statistics.arithmetic.field_negations,
            field_multiplications: statistics.arithmetic.field_multiplications,
            field_zero_tests: statistics.arithmetic.field_zero_tests,
            word_muxes: statistics.arithmetic.word_muxes,
            historical_mixed_ec_additions: 0,
            historical_jacobian_doublings: 0,
            mixed_rcb_additions: statistics.arithmetic.mixed_rcb_additions,
            full_rcb_additions: statistics.arithmetic.full_rcb_additions,
        },
        all_forbidden_counters_zero: statistics.forbidden.all_zero(),
    })
}

fn circuit_matches_factor_graph(
    circuit: &StructuralCircuitSummary,
    graph: &BooleanFactorGraphStatistics,
) -> bool {
    graph.boolean_variables == circuit.boolean_variables
        && graph.semantic_inputs == circuit.semantic_input_bits
        && graph.functional_wires == circuit.functional_variables
        && graph.and_factors == circuit.and_gates
        && graph.xor_factors == circuit.xor_gates
        && graph.assertion_factors == circuit.assertions
        && graph.factor_hyperedges == circuit.and_gates + circuit.xor_gates + circuit.assertions
        && graph.maximum_factor_arity == 3
        && graph.isolated_primal_vertices == 0
        && graph.precision_growth_bits == 0
        && circuit.precision_growth_bits == 0
}

fn best_elimination_order(
    orders: &[EliminationOrderSummary],
) -> Result<&EliminationOrderSummary, String> {
    let mut best = orders
        .first()
        .ok_or("structural measurement contains no elimination order")?;
    for candidate in &orders[1..] {
        if compare_elimination_orders(candidate, best)? == Ordering::Less {
            best = candidate;
        }
    }
    Ok(best)
}

fn compare_elimination_orders(
    left: &EliminationOrderSummary,
    right: &EliminationOrderSummary,
) -> Result<Ordering, String> {
    let left_operations = ranked_exact_operations(left)?;
    let right_operations = ranked_exact_operations(right)?;
    Ok(left
        .induced_width_upper_bound
        .cmp(&right.induced_width_upper_bound)
        .then_with(|| {
            left.maximum_live_boundary_bits
                .cmp(&right.maximum_live_boundary_bits)
        })
        .then_with(|| {
            left.maximum_gf2_prefix_cut_rank
                .cmp(&right.maximum_gf2_prefix_cut_rank)
        })
        .then_with(|| {
            left.factor_table
                .peak_log2_entries
                .cmp(&right.factor_table.peak_log2_entries)
        })
        .then_with(|| {
            left.factor_table
                .operations_censored
                .cmp(&right.factor_table.operations_censored)
        })
        .then_with(|| left_operations.cmp(&right_operations))
        .then_with(|| left.order_sha256.cmp(&right.order_sha256)))
}

fn ranked_exact_operations(order: &EliminationOrderSummary) -> Result<u128, String> {
    match (
        order.factor_table.operations_censored,
        order.factor_table.exact_operations.as_deref(),
    ) {
        (true, None) => Ok(u128::MAX),
        (false, Some(operations)) => operations
            .parse::<u128>()
            .map_err(|error| format!("parse exact table-operation count: {error}")),
        (true, Some(_)) => Err("censored table cost contains an exact operation count".into()),
        (false, None) => Err("uncensored table cost omits its exact operation count".into()),
    }
}

fn parts_per_million(candidate: u64, baseline: u64) -> Result<u64, String> {
    if baseline == 0 {
        return Err("cannot form a ratio against a zero baseline".into());
    }
    u64::try_from(u128::from(candidate) * 1_000_000 / u128::from(baseline))
        .map_err(|_| "parts-per-million ratio exceeds u64".into())
}

fn measure_elimination_smoke_graph(
    field_bits: u32,
    case_id: &str,
    candidate_id: &str,
    factor_graph: &BooleanFactorGraph,
) -> Result<EliminationSmokeRow, String> {
    let primal = PrimalGraph::from_factor_graph(factor_graph);
    let minor_min_width_lower_bound = primal.minor_min_width_lower_bound();
    let orders = vec![
        primal.reverse_topological_order()?,
        primal.minimum_degree_order()?,
        primal.minimum_fill_order()?,
        primal.mcs_m_order()?,
    ];
    if orders
        .iter()
        .any(|order| order.induced_width_upper_bound < minor_min_width_lower_bound)
    {
        return Err(format!(
            "{candidate_id} induced-width upper bound is below its MMW lower bound"
        ));
    }
    Ok(EliminationSmokeRow {
        field_bits,
        case_id: case_id.into(),
        candidate_id: candidate_id.into(),
        factor_graph_sha256: factor_graph.sha256().into(),
        primal_variables: primal.variables(),
        primal_edges: primal.edges(),
        primal_maximum_degree: primal.maximum_degree(),
        minor_min_width_lower_bound,
        orders: orders.into_iter().map(|order| order.summary()).collect(),
    })
}

fn historical_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../prime31_shared_coefficient_membership_20261118")
}

fn check_file(root: &Path, relative: &str, expected: &str) -> Result<FilePinCheck, String> {
    let path = root.join(relative);
    let metadata = path
        .metadata()
        .map_err(|error| format!("stat {}: {error}", path.display()))?;
    let actual = sha256_file(&path)?;
    Ok(FilePinCheck {
        path: relative.into(),
        bytes: metadata.len(),
        expected_sha256: expected.into(),
        matched: actual == expected,
        actual_sha256: actual,
    })
}

fn sha256_file(path: &Path) -> Result<String, String> {
    let file = File::open(path).map_err(|error| format!("open {}: {error}", path.display()))?;
    let mut reader = BufReader::new(file);
    let mut hash = Sha256::new();
    let mut buffer = [0u8; 64 * 1024];
    loop {
        let read = reader
            .read(&mut buffer)
            .map_err(|error| format!("read {}: {error}", path.display()))?;
        if read == 0 {
            break;
        }
        hash.update(&buffer[..read]);
    }
    Ok(hash
        .finalize()
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect())
}

fn ratio(candidate: u64, baseline: u64) -> Ratio {
    Ratio {
        candidate,
        baseline,
        parts_per_million: candidate.saturating_mul(1_000_000) / baseline,
        at_most_seventy_percent: u128::from(candidate) * 10 <= u128::from(baseline) * 7,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elimination::{EliminationHeuristic, FactorTableCostSummary};

    fn synthetic_order(
        heuristic: EliminationHeuristic,
        metrics: (usize, usize, usize, usize),
        table_cost: (bool, Option<&str>),
        digest: &str,
    ) -> EliminationOrderSummary {
        let (width, boundary, cut_rank, peak) = metrics;
        let (censored, exact_operations) = table_cost;
        EliminationOrderSummary {
            heuristic,
            variables: 7,
            induced_width_upper_bound: width,
            maximum_live_boundary_bits: boundary,
            maximum_gf2_prefix_cut_rank: cut_rank,
            factor_table: FactorTableCostSummary {
                peak_log2_entries: peak,
                peak_entries: "128".into(),
                peak_payload_bytes: "128".into(),
                operation_peak_log2_ceiling: 26,
                operations_censored: censored,
                exact_operations: exact_operations.map(str::to_owned),
            },
            order_sha256: digest.into(),
        }
    }

    #[test]
    fn ratio_gate_uses_exact_integer_comparison() {
        assert!(ratio(7, 10).at_most_seventy_percent);
        assert!(!ratio(701, 1000).at_most_seventy_percent);
        assert_eq!(ratio(1, 4).parts_per_million, 250_000);
    }

    #[test]
    fn arithmetic_dag_smoke_is_complete_and_solver_free() {
        let report = run_arithmetic_dag_smoke().unwrap();
        assert_eq!(report.rows.len(), 3);
        assert!(report.all_operation_counts_match);
        assert_eq!(report.candidate_solver_invocations, 0);
        assert!(report.rows.iter().all(|row| {
            row.measurement.orders.len() == 4
                && row.measurement.graph.precision_growth_bits == 0
                && row.operation_counts_match_boolean_lowering
        }));
        assert_eq!(
            report
                .rows
                .iter()
                .map(|row| row.measurement.graph.graph_sha256.as_str())
                .collect::<std::collections::BTreeSet<_>>()
                .len(),
            3
        );
    }

    #[test]
    fn best_order_uses_the_frozen_lexicographic_tuple() {
        let orders = vec![
            synthetic_order(
                EliminationHeuristic::ReverseTopological,
                (9, 20, 18, 10),
                (false, Some("300")),
                "c",
            ),
            synthetic_order(
                EliminationHeuristic::MinimumDegree,
                (8, 21, 19, 9),
                (true, None),
                "b",
            ),
            synthetic_order(
                EliminationHeuristic::MinimumFill,
                (8, 20, 19, 9),
                (true, None),
                "a",
            ),
        ];
        assert_eq!(
            best_elimination_order(&orders).unwrap().heuristic,
            EliminationHeuristic::MinimumFill
        );

        let malformed = synthetic_order(
            EliminationHeuristic::McsM,
            (1, 1, 1, 1),
            (false, None),
            "malformed",
        );
        assert!(ranked_exact_operations(&malformed).is_err());
    }

    #[test]
    fn structural_width_entry_points_keep_holdouts_separate() {
        assert!(run_structural_width_development(17).is_err());
        assert!(run_structural_width_holdout(13).is_err());
        assert_eq!(parts_per_million(u64::MAX, u64::MAX).unwrap(), 1_000_000);
    }
}

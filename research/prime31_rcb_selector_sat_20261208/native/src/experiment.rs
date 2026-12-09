//! Solver-free static discriminator for the historical B4 baseline and the
//! sequential complete-RCB candidate.

use crate::arithmetic_dag::{ArithmeticDag, ArithmeticDagStructuralMeasurement};
use crate::boolean::{RcbBooleanEncoding, RcbEncodingStatistics};
use crate::elimination::{EliminationOrderSummary, PrimalGraph};
use crate::factor_graph::{BooleanFactorGraph, BooleanFactorGraphStatistics};
use crate::fixtures::structural_fixture_relation;
use crate::formula::sha256_hex;
use crate::topology::{left_sequential_tree, ordered_eight_leaf_trees, topology_records};
use prime31_selector_sat::circuit::EncodingStatistics;
use prime31_selector_sat::panel::{planted_word, prime31_weighted_relation, PanelTarget};
use prime31_selector_sat::{BooleanEncoding, RelationSpec, SelectorWitness};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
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
}

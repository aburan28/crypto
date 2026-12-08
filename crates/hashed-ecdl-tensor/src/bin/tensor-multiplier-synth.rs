//! Deterministic SAT synthesis and independent replay for the frozen BTMS1
//! bounded-treewidth integer-multiplier experiment.

use hashed_ecdl_tensor::canonical::{CanonicalNetwork, ExportPolicy, IrProvenance};
use hashed_ecdl_tensor::census::{rank_summary, BoundaryTensor};
use hashed_ecdl_tensor::encoding::Encoder;
use hashed_ecdl_tensor::network::Network;
use hashed_ecdl_tensor::treewidth::{
    eliminate_best_of, eliminate_seeded, mmd_plus_lower_bound, width_of_order, Heuristic,
    PrimalGraph,
};
use hashed_ecdl_tensor::{BigUint, Limits, Meter};
use num_traits::{One, Zero};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Instant;

#[path = "tensor_multiplier_synth/joint_full_adder.rs"]
mod joint_full_adder;

const CANDIDATE_SCHEMA: &str = "isogeny-labs/btms1-candidate/v1";
const BINARY_FACTORIZATION_PANEL_SCHEMA: &str = "isogeny-labs/btms1-binary-factorization-panel/v1";
const CARRY_ALIAS_AUDIT_SCHEMA: &str = "isogeny-labs/btms1-carry-alias-audit/v1";
const CIRCUIT_BLOCKER_SCHEMA: &str = "isogeny-labs/btms1-circuit-blocker/v1";
const ENUMERATION_SCHEMA: &str = "isogeny-labs/btms1-enumeration/v1";
const FORMULA_SCHEMA: &str = "isogeny-labs/btms1-formula/v1";
const HIGH_CARRY_AUDIT_SCHEMA: &str = "isogeny-labs/btms1-high-carry-audit/v1";
const NORMALIZATION_SCHEMA: &str = "isogeny-labs/btms1-semantic-normalization/v1";
const PAYLOAD_RELOCATION_SCHEMA: &str = "isogeny-labs/btms1-payload-relocation-rescue/v1";
const PAYLOAD_SUFFIX_TWO_RELOCATION_SCHEMA: &str =
    "isogeny-labs/btms1-payload-suffix-two-relocation-rescue/v1";
const PROOF_CONTROL_SCHEMA: &str = "isogeny-labs/btms1-proof-control/v3";
const RESUME_PREFIX_SCHEMA: &str = "isogeny-labs/btms1-resume-prefix-verification/v1";
const ROLE_TRANSFER_SCHEMA: &str = "isogeny-labs/btms1-binary-factor-role-transfer/v1";
const STRICT_SCHEMA: &str = "isogeny-labs/btms1-strict-report/v1";
const ROLE_COMPATIBILITY_RESTARTS: usize = 64;
const ROLE_DEEP_RESTARTS: usize = 4_096;
const ROLE_EXHAUSTIVE_RANK_WIDTH: usize = 12;
const PAYLOAD_RELOCATION_OPERAND_BITS: usize = 4;
const PAYLOAD_RELOCATION_BASELINE_WIDTH: usize = 12;
const PAYLOAD_RELOCATION_BASELINE_OPERATIONS: u128 = 72_542;
const PAYLOAD_RELOCATION_BASELINE_ADDITIONS: u128 = 71_582;
const PAYLOAD_RELOCATION_BASELINE_MULTIPLICATIONS: u128 = 117_815;
const PAYLOAD_RELOCATION_BASELINE_MAXIMUM_COEFFICIENT_BITS: usize = 9;
const PAYLOAD_RELOCATION_BASELINE_PEAK_ENTRIES: usize = 6_920;
const PAYLOAD_RELOCATION_BASELINE_PEAK_PAYLOAD_BITS: u128 = 4_680;
const PAYLOAD_RELOCATION_BASELINE_MAXIMUM_CANONICAL_RANK: usize = 18;
const PAYLOAD_RELOCATION_BASELINE_MAXIMUM_BALANCED_RANK: usize = 2;
const PAYLOAD_SUFFIX_START: usize = 153;
const PAYLOAD_SUFFIX_EDGES: [u32; 15] = [
    121, 25, 18, 124, 131, 4, 115, 7, 46, 83, 109, 14, 11, 80, 134,
];
const PAYLOAD_RELOCATION_EVIDENCE_DIRECTORY: &str =
    "research/bounded_treewidth_multiplier_sat_20261208/binary_factor_role_transfer/payload_relocation";
const PAYLOAD_RELOCATION_REPORT_SHA256: &str =
    "835be5c6c4a62c9431ede2b40ccf5f999b938e3fcc1eef99ccc9298cb786afc6";
const PAYLOAD_RELOCATION_STDOUT_SHA256: &str =
    "61488d90fc5b2944a18d9863d90b03e1207040663b187cdaa2cfea6ff05960b6";
const PAYLOAD_RELOCATION_SUMMARY_SHA256: &str =
    "9378b3858c10f33781476e33b47b57352f2c58851a42316d51a2aad725ee7303";
const MAX_OPERAND_BITS: usize = 8;

type AppResult<T> = Result<T, Box<dyn std::error::Error>>;

#[derive(Clone, Copy, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(rename_all = "SCREAMING_SNAKE_CASE")]
enum GateOp {
    Const0,
    Const1,
    Not1,
    And2,
    Or2,
    Xor2,
    Xor3,
    Maj3,
}

impl GateOp {
    const ALL: [Self; 8] = [
        Self::Const0,
        Self::Const1,
        Self::Not1,
        Self::And2,
        Self::Or2,
        Self::Xor2,
        Self::Xor3,
        Self::Maj3,
    ];

    fn arity(self) -> usize {
        match self {
            Self::Const0 | Self::Const1 => 0,
            Self::Not1 => 1,
            Self::And2 | Self::Or2 | Self::Xor2 => 2,
            Self::Xor3 | Self::Maj3 => 3,
        }
    }

    fn is_constant(self) -> bool {
        matches!(self, Self::Const0 | Self::Const1)
    }

    fn is_commutative(self) -> bool {
        !matches!(self, Self::Const0 | Self::Const1 | Self::Not1)
    }

    fn evaluate(self, inputs: &[bool]) -> bool {
        debug_assert_eq!(inputs.len(), self.arity());
        match self {
            Self::Const0 => false,
            Self::Const1 => true,
            Self::Not1 => !inputs[0],
            Self::And2 => inputs[0] & inputs[1],
            Self::Or2 => inputs[0] | inputs[1],
            Self::Xor2 => inputs[0] ^ inputs[1],
            Self::Xor3 => inputs[0] ^ inputs[1] ^ inputs[2],
            Self::Maj3 => {
                usize::from(inputs[0]) + usize::from(inputs[1]) + usize::from(inputs[2]) >= 2
            }
        }
    }

    fn truth_table(self) -> u16 {
        let mut table = 0u16;
        for assignment in 0..(1usize << self.arity()) {
            let inputs = (0..self.arity())
                .map(|bit| assignment & (1usize << bit) != 0)
                .collect::<Vec<_>>();
            if self.evaluate(&inputs) {
                table |= 1u16 << assignment;
            }
        }
        table
    }

    fn name(self) -> &'static str {
        match self {
            Self::Const0 => "CONST0",
            Self::Const1 => "CONST1",
            Self::Not1 => "NOT1",
            Self::And2 => "AND2",
            Self::Or2 => "OR2",
            Self::Xor2 => "XOR2",
            Self::Xor3 => "XOR3",
            Self::Maj3 => "MAJ3",
        }
    }
}

#[derive(Clone, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
enum Source {
    False,
    True,
    Input { index: usize },
    Gate { slot: usize },
}

impl Source {
    fn signal_id(&self, operand_bits: usize) -> usize {
        match self {
            Self::False => 0,
            Self::True => 1,
            Self::Input { index } => 2 + index,
            Self::Gate { slot } => 2 + 2 * operand_bits + slot,
        }
    }

    fn from_signal_id(id: usize, operand_bits: usize) -> Self {
        let first_gate = 2 + 2 * operand_bits;
        match id {
            0 => Self::False,
            1 => Self::True,
            _ if id < first_gate => Self::Input { index: id - 2 },
            _ => Self::Gate {
                slot: id - first_gate,
            },
        }
    }
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
struct Gate {
    op: GateOp,
    inputs: Vec<Source>,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
struct Candidate {
    schema: String,
    operand_bits: usize,
    slots: Vec<Gate>,
    outputs: Vec<Source>,
    shared_order: Vec<u32>,
    constrained_assignments: Vec<u64>,
    cnf_sha256: Option<String>,
    model_literals: Vec<i32>,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
struct Counterexample {
    packed_assignment: u64,
    left: u64,
    right: u64,
    expected_product: u64,
    actual_product: u64,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
struct SemanticDifference {
    packed_assignment: u64,
    source_output: u64,
    normalized_output: u64,
}

#[derive(Clone, Debug, Serialize)]
struct NormalizationStep {
    original_slot: usize,
    original_op: GateOp,
    remapped_inputs: Vec<Source>,
    replacement: Source,
    emitted_op: Option<GateOp>,
}

#[derive(Clone, Debug, Serialize)]
struct NormalizationStats {
    original_slots: usize,
    original_live_nonconstant_gates: usize,
    locally_emitted_gates: usize,
    dead_emitted_gates_removed: usize,
    normalized_live_nonconstant_gates: usize,
    padded_constant_slots: usize,
    direct_replacements: usize,
    operation_rewrites: usize,
    steps: Vec<NormalizationStep>,
}

#[derive(Debug, Serialize)]
struct SemanticNormalizationReport {
    schema: &'static str,
    source_candidate_sha256: String,
    normalized_candidate_sha256: String,
    exhaustive_assignments: u64,
    semantic_equivalent: bool,
    first_semantic_difference: Option<SemanticDifference>,
    normalization: NormalizationStats,
    source_strict_report: StrictReport,
    source_strict_table_operations_exact: String,
    normalized_strict_report: StrictReport,
    normalized_strict_table_operations_exact: String,
    normalized_score_versus_source: &'static str,
}

#[derive(Clone, Debug, Serialize)]
struct AliasReplacement {
    original_slot: usize,
    original_op: GateOp,
    replacement: Source,
    truth_signature_sha256: String,
}

#[derive(Clone, Debug, Serialize)]
struct AliasNormalizationStats {
    assignments: u64,
    signature_words: usize,
    nonconstant_aliases: usize,
    emitted_nonconstant_gates: usize,
    dead_emitted_gates_removed: usize,
    live_nonconstant_gates: usize,
    padded_constant_slots: usize,
    aliases: Vec<AliasReplacement>,
}

#[derive(Debug, Serialize)]
struct CarryAliasAuditReport {
    schema: &'static str,
    operand_bits: usize,
    exhaustive_assignments: u64,
    semantic_equivalent: bool,
    multiplication_replay: bool,
    normalization: AliasNormalizationStats,
    baseline_candidate_sha256: String,
    aliased_candidate_sha256: String,
    baseline_strict_report: StrictReport,
    baseline_strict_table_operations_exact: String,
    aliased_strict_report: StrictReport,
    aliased_strict_table_operations_exact: String,
    aliased_score_versus_baseline: &'static str,
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct CarryCell {
    row: usize,
    column: usize,
    accumulated: Source,
    partial: Source,
    incoming_carry: Source,
    factorized: bool,
}

#[derive(Clone, Debug, Serialize)]
struct ImplicationAudit {
    violations: u64,
    first_violation_assignment: Option<u64>,
}

#[derive(Clone, Debug, Serialize)]
struct HighCarrySiteAudit {
    row: usize,
    column: usize,
    accumulated: Source,
    partial: Source,
    incoming_carry: Source,
    exhaustive_assignments: u64,
    accumulated_implies_top_operand: ImplicationAudit,
    incoming_carry_implies_row_operand: ImplicationAudit,
    accumulated_and_carry_implies_partial: ImplicationAudit,
}

#[derive(Clone, Debug, Serialize)]
struct GuardTruthTableControl {
    assignments: usize,
    guarded_assignments: usize,
    guarded_identity_failures: usize,
    forbidden_assignments: usize,
    forbidden_difference_detected: bool,
}

#[derive(Clone, Debug, Serialize)]
struct HighCarryMutationControl {
    kind: &'static str,
    row: Option<usize>,
    column: Option<usize>,
    invariant_witness_assignment: Option<u64>,
    first_semantic_difference: Option<SemanticDifference>,
    detected: bool,
}

#[derive(Debug, Serialize)]
struct HighCarryAuditReport {
    schema: &'static str,
    operand_bits: usize,
    exhaustive_assignments: u64,
    guard_truth_table_control: GuardTruthTableControl,
    factorized_sites: Vec<HighCarrySiteAudit>,
    all_invariants_hold: bool,
    semantic_equivalent: bool,
    multiplication_replay: bool,
    mutation_control: HighCarryMutationControl,
    raw_baseline_candidate_sha256: String,
    raw_factorized_candidate_sha256: String,
    baseline_candidate_sha256: String,
    factorized_candidate_sha256: String,
    baseline_normalization: NormalizationStats,
    factorized_normalization: NormalizationStats,
    baseline_strict_report: StrictReport,
    baseline_strict_table_operations_exact: String,
    factorized_strict_report: StrictReport,
    factorized_strict_table_operations_exact: String,
    factorized_score_versus_baseline: &'static str,
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(rename_all = "SCREAMING_SNAKE_CASE")]
enum PanelPairChoice {
    AbThenC,
    AcThenB,
    BcThenA,
}

impl PanelPairChoice {
    const ALL: [Self; 3] = [Self::AbThenC, Self::AcThenB, Self::BcThenA];

    fn indices(self) -> ((usize, usize), usize) {
        match self {
            Self::AbThenC => ((0, 1), 2),
            Self::AcThenB => ((0, 2), 1),
            Self::BcThenA => ((1, 2), 0),
        }
    }

    fn label(self) -> &'static str {
        match self {
            Self::AbThenC => "AB_C",
            Self::AcThenB => "AC_B",
            Self::BcThenA => "BC_A",
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(rename_all = "SCREAMING_SNAKE_CASE")]
enum PanelMajorityTemplate {
    Mux,
    SumOfProducts,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
struct PanelXorRewrite {
    site: usize,
    pair: PanelPairChoice,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
struct PanelMajorityRewrite {
    site: usize,
    template: PanelMajorityTemplate,
    association: PanelPairChoice,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
struct PanelConfiguration {
    index: usize,
    label: String,
    xor_rewrites: Vec<PanelXorRewrite>,
    majority_rewrite: Option<PanelMajorityRewrite>,
    added_gates: usize,
}

#[derive(Clone, Debug, Serialize)]
struct PanelTemplateTruthControl {
    template: PanelMajorityTemplate,
    instances: usize,
    assignments_per_instance: usize,
    failures: usize,
}

#[derive(Clone, Debug, Serialize)]
struct PanelXorTruthControl {
    template: &'static str,
    instances: usize,
    assignments_per_instance: usize,
    failures: usize,
}

#[derive(Clone, Debug, Serialize)]
struct PanelMutationControl {
    template: &'static str,
    configuration_index: usize,
    output_gate_slot: usize,
    original_op: GateOp,
    mutant_op: GateOp,
    source_candidate_sha256: String,
    mutant_candidate_sha256: String,
    first_counterexample: Counterexample,
    detected: bool,
    artifact: String,
}

#[derive(Clone, Debug, Serialize)]
struct PanelConfigurationRecord {
    configuration: PanelConfiguration,
    candidate_sha256: String,
    unique_candidate_index: usize,
    semantic_equivalent: bool,
    multiplication_replay: bool,
}

#[derive(Clone, Debug, Serialize)]
struct PanelCandidateRecord {
    candidate_sha256: String,
    configuration_indices: Vec<usize>,
    strict_report: StrictReport,
    strict_table_operations_exact: String,
    score_versus_baseline: &'static str,
}

#[derive(Debug, Serialize)]
struct BinaryFactorizationPanelReport {
    schema: &'static str,
    operand_bits: usize,
    slot_limit: usize,
    labeled_configurations: usize,
    unique_candidates: usize,
    exhaustive_assignments: u64,
    xor_sites: Vec<usize>,
    majority_sites: Vec<usize>,
    xor_truth_control: PanelXorTruthControl,
    majority_truth_controls: Vec<PanelTemplateTruthControl>,
    mutation_controls: Vec<PanelMutationControl>,
    semantic_equivalent_configurations: usize,
    multiplication_replay_configurations: usize,
    baseline_candidate_sha256: String,
    baseline_strict_report: StrictReport,
    baseline_strict_table_operations_exact: String,
    configurations: Vec<PanelConfigurationRecord>,
    candidates: Vec<PanelCandidateRecord>,
    best_candidate_sha256: String,
    best_configuration_indices: Vec<usize>,
    best_strict_report: StrictReport,
    best_strict_table_operations_exact: String,
    best_score_versus_baseline: &'static str,
    verdict: &'static str,
}

#[derive(Clone, Debug)]
struct AppliedPanelRewrite {
    template: &'static str,
    output_gate_slot: usize,
}

#[derive(Clone, Debug)]
struct BuiltPanelCandidate {
    candidate: Candidate,
    applied_rewrites: Vec<AppliedPanelRewrite>,
}

#[derive(Clone, Debug)]
struct PanelBaseline {
    candidate: Candidate,
    core_slots: usize,
    xor_sites: Vec<usize>,
    majority_sites: Vec<usize>,
}

#[derive(Clone, Debug)]
struct PanelMutationEvidence {
    control: PanelMutationControl,
    mutant: Candidate,
}

#[derive(Clone, Debug)]
struct UniquePanelCandidate {
    sha256: String,
    candidate: Candidate,
    configuration_indices: Vec<usize>,
}

#[derive(Clone, Debug, Serialize)]
struct StrictReport {
    schema: &'static str,
    operand_bits: usize,
    gate_slots: usize,
    live_nonconstant_gates: usize,
    shared_variables: usize,
    shared_edges: usize,
    shared_width: usize,
    shared_order: Vec<u32>,
    strict_vertices: usize,
    strict_edges: usize,
    strict_interface_edges: usize,
    strict_maximum_degree: usize,
    strict_lower_bound: usize,
    strict_width: usize,
    strict_log2_table_operations: f64,
    #[serde(skip_serializing)]
    strict_table_operations_exact: u128,
    strict_order: Vec<u32>,
    canonical_bytes: usize,
    canonical_sha256: String,
    canonical_roundtrip: bool,
}

struct StrictInstance {
    network: Network,
    canonical: CanonicalNetwork,
    shared: PrimalGraph,
    strict: PrimalGraph,
    strict_lower_bound: usize,
    canonical_bytes: usize,
    canonical_sha256: String,
    canonical_roundtrip: bool,
}

#[derive(Clone, Debug, Serialize)]
struct OrderScoreHistogramEntry {
    width: usize,
    exact_table_operations: String,
    orders: usize,
}

#[derive(Clone, Debug, Serialize)]
struct OrderChampion {
    heuristic: &'static str,
    restart_index: usize,
    width: usize,
    exact_table_operations: String,
    order: Vec<u32>,
    order_sha256: String,
    #[serde(skip_serializing)]
    exact_table_operations_raw: u128,
}

#[derive(Clone, Debug, Serialize)]
struct HeuristicOrderAudit {
    heuristic: &'static str,
    restarts: usize,
    champion: OrderChampion,
    histogram: Vec<OrderScoreHistogramEntry>,
    distinct_orders: usize,
    distinct_orders_sha256: String,
    seed_scores_sha256: String,
}

#[derive(Clone, Debug, Serialize)]
struct DeterministicOrderAudit {
    restarts_per_heuristic: usize,
    min_fill: HeuristicOrderAudit,
    min_degree: HeuristicOrderAudit,
    pooled_champion: OrderChampion,
}

#[derive(Clone, Debug, Serialize)]
struct SeparatorRankRecord {
    scope_width: usize,
    canonical_rank: usize,
    exhaustive_balanced: bool,
    best_balanced_rank: Option<usize>,
    balanced_splits_examined: usize,
    best_row_positions: Vec<usize>,
    canonical_minor_rows: Vec<usize>,
    canonical_minor_columns: Vec<usize>,
    canonical_minor_determinant: String,
    best_minor_rows: Option<Vec<usize>>,
    best_minor_columns: Option<Vec<usize>>,
    best_minor_determinant: Option<String>,
}

#[derive(Clone, Debug, Serialize)]
struct ResourceStepRecord {
    phase: &'static str,
    sequence: usize,
    eliminated_edge: Option<usize>,
    output_scope: Vec<usize>,
    output_table_entries: usize,
    output_maximum_coefficient_bits: usize,
    allocation_live_table_entries: usize,
    allocation_live_payload_bits: String,
    separator_rank: Option<SeparatorRankRecord>,
}

#[derive(Clone, Debug, Serialize)]
struct ExactResourceAudit {
    final_count: String,
    scalar_additions: String,
    scalar_multiplications: String,
    maximum_coefficient_bits: usize,
    peak_live_table_entries: usize,
    peak_live_payload_bits: String,
    maximum_canonical_separator_rank: usize,
    maximum_width_attaining_best_balanced_rank: usize,
    width_attaining_rank_audit_censored: bool,
    exhaustive_rank_width_cap: usize,
    steps: Vec<ResourceStepRecord>,
    #[serde(skip_serializing)]
    scalar_additions_raw: u128,
    #[serde(skip_serializing)]
    scalar_multiplications_raw: u128,
    #[serde(skip_serializing)]
    peak_live_payload_bits_raw: u128,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
struct ExactResourceScreen {
    final_count: String,
    scalar_additions: String,
    scalar_multiplications: String,
    maximum_coefficient_bits: usize,
    peak_live_table_entries: usize,
    peak_live_payload_bits: String,
    #[serde(skip_serializing)]
    scalar_additions_raw: u128,
    #[serde(skip_serializing)]
    scalar_multiplications_raw: u128,
    #[serde(skip_serializing)]
    peak_live_payload_bits_raw: u128,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
struct ExactResourceSummary {
    final_count: String,
    scalar_additions: String,
    scalar_multiplications: String,
    maximum_coefficient_bits: usize,
    peak_live_table_entries: usize,
    peak_live_payload_bits: String,
    maximum_canonical_separator_rank: usize,
    maximum_width_attaining_best_balanced_rank: usize,
    width_attaining_rank_audit_censored: bool,
}

#[derive(Clone, Copy, Debug)]
struct ExactFactorMutation {
    vertex: usize,
    assignment: usize,
}

#[derive(Clone, Debug)]
struct SingleRelocation {
    from: usize,
    to: usize,
    order: Vec<u32>,
}

#[derive(Clone, Debug, Serialize)]
struct RelocationScoreHistogramEntry {
    width: usize,
    exact_table_operations: String,
    orders: usize,
}

#[derive(Clone, Debug, Serialize)]
struct RelocationResourceRecord {
    from: usize,
    to: usize,
    order_sha256: String,
    width: usize,
    exact_table_operations: String,
    resource: ExactResourceScreen,
    regressions: Vec<&'static str>,
    passes_nonrank_gate: bool,
}

#[derive(Clone, Debug, Serialize)]
struct RelocationRankRecord {
    from: usize,
    to: usize,
    order_sha256: String,
    width: usize,
    exact_table_operations: String,
    resource: ExactResourceSummary,
    full_audit_sha256: String,
    regressions: Vec<&'static str>,
    qualifies: bool,
}

#[derive(Clone, Debug, Serialize)]
struct PayloadRelocationTinyControls {
    operand_bits: usize,
    expected_final_count: String,
    full_final_count: String,
    screen_matches_full: bool,
    malformed_order_rejected: bool,
    mutation_vertex: usize,
    mutation_assignment: usize,
    mutated_final_count: String,
    mutation_detected: bool,
    passed: bool,
}

#[derive(Debug, Serialize)]
struct PayloadRelocationAnchors {
    semantic_equivalent: bool,
    multiplication_replay: bool,
    mutation_control: RoleMutationControl,
    baseline_candidate_sha256: String,
    candidate_sha256: String,
    mutation_sha256: String,
    baseline_canonical_sha256: String,
    candidate_canonical_sha256: String,
    baseline_order_audit_sha256: String,
    candidate_order_audit_sha256: String,
    baseline_order_sha256: String,
    candidate_order_sha256: String,
    baseline_width: usize,
    candidate_width: usize,
    baseline_exact_table_operations: String,
    candidate_exact_table_operations: String,
    baseline_resource: ExactResourceSummary,
    candidate_resource: ExactResourceSummary,
    baseline_resource_audit_sha256: String,
    candidate_resource_audit_sha256: String,
    candidate_resource_regressions: Vec<&'static str>,
    candidate_screen_matches_full: bool,
    passed: bool,
}

#[derive(Debug, Serialize)]
struct PayloadRelocationChampion {
    from: usize,
    to: usize,
    order_sha256: String,
    exact_table_operations: String,
    strict_report: StrictReport,
    resource_audit: ExactResourceAudit,
}

#[derive(Debug, Serialize)]
struct PayloadRelocationReport {
    schema: &'static str,
    operand_bits: usize,
    anchors: PayloadRelocationAnchors,
    tiny_controls: PayloadRelocationTinyControls,
    raw_moves: usize,
    unique_moves: usize,
    relocation_stream_sha256: String,
    structural_histogram: Vec<RelocationScoreHistogramEntry>,
    structurally_eligible_orders: usize,
    resource_stream_sha256: String,
    resource_records: Vec<RelocationResourceRecord>,
    nonrank_survivors: usize,
    rank_records: Vec<RelocationRankRecord>,
    qualified_orders: usize,
    champion: Option<PayloadRelocationChampion>,
    verdict: &'static str,
}

struct PayloadRelocationContext {
    anchors: PayloadRelocationAnchors,
    tiny_controls: PayloadRelocationTinyControls,
    candidate: Candidate,
    candidate_instance: StrictInstance,
    candidate_orders: DeterministicOrderAudit,
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct SuffixTwoRelocation {
    from1: usize,
    to1: usize,
    from2: usize,
    to2: usize,
    suffix: Vec<u32>,
    order: Vec<u32>,
}

#[derive(Clone, Debug)]
struct SuffixTwoRelocationCorpus {
    raw_two_move_tuples: usize,
    unique_one_relocation_suffixes: usize,
    unique_at_most_two_suffixes: usize,
    relocations: Vec<SuffixTwoRelocation>,
}

#[derive(Clone, Debug, Serialize)]
struct SuffixTwoRelocationCorpusControl {
    suffix_start: usize,
    prefix_length: usize,
    suffix: Vec<u32>,
    prefix_sha256: String,
    suffix_sha256: String,
    raw_two_move_tuples: usize,
    unique_one_relocation_suffixes: usize,
    unique_at_most_two_suffixes: usize,
    exact_distance_two_suffixes: usize,
    corpus_stream_sha256: String,
    immutable_prefix: bool,
    smallest_witnesses: bool,
    anchor_and_one_relocation_excluded: bool,
    all_orders_are_permutations: bool,
    passed: bool,
}

#[derive(Clone, Debug, Deserialize)]
struct PriorPassedControl {
    passed: bool,
}

#[derive(Clone, Debug, Deserialize)]
struct PriorResourceScreen {
    final_count: String,
    peak_live_payload_bits: String,
}

#[derive(Clone, Debug, Deserialize)]
struct PriorResourceRecord {
    resource: PriorResourceScreen,
    regressions: Vec<String>,
    passes_nonrank_gate: bool,
}

#[derive(Debug, Deserialize)]
struct PriorPayloadRelocationReport {
    verdict: String,
    anchors: PriorPassedControl,
    tiny_controls: PriorPassedControl,
    raw_moves: usize,
    unique_moves: usize,
    relocation_stream_sha256: String,
    structurally_eligible_orders: usize,
    resource_stream_sha256: String,
    resource_records: Vec<PriorResourceRecord>,
    nonrank_survivors: usize,
    rank_records: Vec<serde_json::Value>,
    qualified_orders: usize,
    champion: Option<serde_json::Value>,
}

#[derive(Debug, Deserialize)]
struct PriorSummaryNeighborhood {
    raw_moves: usize,
    unique_moves: usize,
    relocation_stream_sha256: String,
    structurally_eligible_orders: usize,
    resource_stream_sha256: String,
    nonrank_survivors: usize,
    rank_records: usize,
    qualified_orders: usize,
}

#[derive(Debug, Deserialize)]
struct PriorSummaryResourceRange {
    minimum: usize,
    maximum: usize,
}

#[derive(Debug, Deserialize)]
struct PriorSummaryEligibleRanges {
    peak_live_payload_bits: PriorSummaryResourceRange,
}

#[derive(Debug, Deserialize)]
struct PriorSummaryResourceGate {
    payload_pass_count: usize,
    eligible_ranges: PriorSummaryEligibleRanges,
}

#[derive(Debug, Deserialize)]
struct PriorSummaryClosestPayload {
    tied_orders: usize,
    peak_live_payload_bits: usize,
}

#[derive(Debug, Deserialize)]
struct PriorSummaryArtifacts {
    report_sha256: String,
    stdout_sha256: String,
}

#[derive(Debug, Deserialize)]
struct PriorPayloadRelocationSummary {
    verdict: String,
    neighborhood: PriorSummaryNeighborhood,
    resource_gate: PriorSummaryResourceGate,
    closest_payload: PriorSummaryClosestPayload,
    artifacts: PriorSummaryArtifacts,
}

#[derive(Clone, Debug, Serialize)]
struct PayloadRelocationPredecessorControl {
    evidence_directory: &'static str,
    summary_sha256: String,
    first_stdout_sha256: String,
    repeat_stdout_sha256: String,
    report_sha256: String,
    stdout_byte_identical: bool,
    verdict: String,
    raw_moves: usize,
    unique_moves: usize,
    relocation_stream_sha256: String,
    structurally_eligible_orders: usize,
    resource_stream_sha256: String,
    resource_records: usize,
    nonrank_survivors: usize,
    rank_records: usize,
    qualified_orders: usize,
    universal_payload_failure: bool,
    minimum_payload_bits: usize,
    maximum_payload_bits: usize,
    minimum_payload_tied_orders: usize,
    passed: bool,
}

#[derive(Clone, Debug, Serialize)]
struct SuffixTwoRelocationResourceRecord {
    from1: usize,
    to1: usize,
    from2: usize,
    to2: usize,
    order_sha256: String,
    width: usize,
    exact_table_operations: String,
    resource: ExactResourceScreen,
    regressions: Vec<&'static str>,
    passes_nonrank_gate: bool,
}

#[derive(Clone, Debug, Serialize)]
struct SuffixTwoRelocationRankRecord {
    from1: usize,
    to1: usize,
    from2: usize,
    to2: usize,
    order_sha256: String,
    width: usize,
    exact_table_operations: String,
    resource: ExactResourceSummary,
    full_audit_sha256: String,
    regressions: Vec<&'static str>,
    qualifies: bool,
}

#[derive(Clone, Debug, Serialize)]
struct SuffixResourceHistogramEntry {
    final_count: String,
    scalar_additions: String,
    scalar_multiplications: String,
    maximum_coefficient_bits: usize,
    peak_live_table_entries: usize,
    peak_live_payload_bits: String,
    orders: usize,
}

#[derive(Debug, Serialize)]
struct PayloadSuffixTwoRelocationChampion {
    from1: usize,
    to1: usize,
    from2: usize,
    to2: usize,
    order_sha256: String,
    exact_table_operations: String,
    strict_report: StrictReport,
    resource_audit: ExactResourceAudit,
}

#[derive(Debug, Serialize)]
struct PayloadSuffixTwoRelocationReport {
    schema: &'static str,
    operand_bits: usize,
    anchors: PayloadRelocationAnchors,
    tiny_controls: PayloadRelocationTinyControls,
    predecessor: PayloadRelocationPredecessorControl,
    corpus: SuffixTwoRelocationCorpusControl,
    structural_stream_sha256: String,
    structural_histogram: Vec<RelocationScoreHistogramEntry>,
    structurally_eligible_orders: usize,
    resource_stream_sha256: String,
    resource_histogram: Vec<SuffixResourceHistogramEntry>,
    resource_records: Vec<SuffixTwoRelocationResourceRecord>,
    nonrank_survivors: usize,
    rank_records: Vec<SuffixTwoRelocationRankRecord>,
    qualified_orders: usize,
    champion: Option<PayloadSuffixTwoRelocationChampion>,
    verdict: &'static str,
}

#[derive(Clone, Debug, Serialize)]
struct RoleTruthControl {
    assignments: usize,
    failures: usize,
}

#[derive(Clone, Debug, Serialize)]
struct RoleMutationControl {
    outer_operation: GateOp,
    first_counterexample: Counterexample,
    detected: bool,
}

#[derive(Clone, Debug, Serialize)]
struct SealedWidthThreeControl {
    applied: bool,
    baseline_candidate_sha256: String,
    candidate_sha256: String,
    baseline_canonical_sha256: String,
    candidate_canonical_sha256: String,
    baseline_strict_order_sha256: String,
    candidate_strict_order_sha256: String,
    passed: bool,
}

#[derive(Debug, Serialize)]
struct RoleTransferReport {
    schema: &'static str,
    operand_bits: usize,
    semantic_row: usize,
    semantic_column: usize,
    exhaustive_assignments: u64,
    local_truth_control: RoleTruthControl,
    semantic_equivalent: bool,
    multiplication_replay: bool,
    mutation_control: RoleMutationControl,
    baseline_normalization: NormalizationStats,
    candidate_normalization: NormalizationStats,
    baseline_candidate_sha256: String,
    candidate_sha256: String,
    mutation_sha256: String,
    compatibility_baseline_order_audit: DeterministicOrderAudit,
    compatibility_candidate_order_audit: DeterministicOrderAudit,
    compatibility_baseline_strict_report: StrictReport,
    compatibility_candidate_strict_report: StrictReport,
    sealed_width_three_control: SealedWidthThreeControl,
    deep_baseline_order_audit: DeterministicOrderAudit,
    deep_candidate_order_audit: DeterministicOrderAudit,
    deep_baseline_strict_report: StrictReport,
    deep_candidate_strict_report: StrictReport,
    baseline_resource_audit: ExactResourceAudit,
    candidate_resource_audit: ExactResourceAudit,
    min_fill_order_robust: bool,
    min_degree_order_robust: bool,
    pooled_deep_score: &'static str,
    resource_regressions: Vec<&'static str>,
    resource_gate_pass: bool,
    verdict: &'static str,
}

fn compare_strict_costs(left: &StrictReport, right: &StrictReport) -> Ordering {
    left.strict_width
        .cmp(&right.strict_width)
        .then_with(|| {
            left.strict_table_operations_exact
                .cmp(&right.strict_table_operations_exact)
        })
        .then_with(|| left.strict_edges.cmp(&right.strict_edges))
        .then_with(|| left.strict_maximum_degree.cmp(&right.strict_maximum_degree))
        .then_with(|| {
            left.live_nonconstant_gates
                .cmp(&right.live_nonconstant_gates)
        })
}

fn compare_strict_reports(left: &StrictReport, right: &StrictReport) -> Ordering {
    compare_strict_costs(left, right)
        .then_with(|| left.canonical_sha256.cmp(&right.canonical_sha256))
}

fn best_shared_order(graph: &PrimalGraph) -> Vec<u32> {
    let min_fill = eliminate_best_of(graph, Heuristic::MinFill, 64);
    let min_degree = eliminate_best_of(graph, Heuristic::MinDegree, 64);
    if (min_fill.width, min_fill.log2_cost) <= (min_degree.width, min_degree.log2_cost) {
        min_fill.order
    } else {
        min_degree.order
    }
}

fn exact_table_operations(graph: &PrimalGraph, order: &[u32]) -> Result<u128, String> {
    let power = |exponent: usize| {
        1u128
            .checked_shl(u32::try_from(exponent).map_err(|_| "table exponent range")?)
            .ok_or_else(|| "exact table-operation count exceeds u128".to_owned())
    };
    let mut total = 0u128;
    for &arity in &graph.arities {
        total = total
            .checked_add(power(arity)?)
            .ok_or_else(|| "exact table-operation sum exceeds u128".to_owned())?;
    }
    if order.len() != graph.variable_count() {
        return Err("exact table-operation order length".to_owned());
    }
    let mut adjacency = graph.adjacency.clone();
    let mut seen = vec![false; graph.variable_count()];
    for &variable in order {
        let index = variable as usize;
        if index >= adjacency.len() || seen[index] {
            return Err("exact table-operation order permutation".to_owned());
        }
        seen[index] = true;
        let neighbours = adjacency[index].iter().copied().collect::<Vec<_>>();
        total = total
            .checked_add(power(neighbours.len() + 1)?)
            .ok_or_else(|| "exact table-operation sum exceeds u128".to_owned())?;
        for &neighbour in &neighbours {
            adjacency[neighbour as usize].remove(&variable);
        }
        for (left_index, &left) in neighbours.iter().enumerate() {
            for &right in &neighbours[left_index + 1..] {
                adjacency[left as usize].insert(right);
                adjacency[right as usize].insert(left);
            }
        }
        adjacency[index].clear();
    }
    Ok(total)
}

fn serialized_sha256<T: Serialize>(value: &T) -> Result<String, String> {
    serde_json::to_vec(value)
        .map(|bytes| hex_digest(&bytes))
        .map_err(|error| error.to_string())
}

fn heuristic_rank(name: &str) -> usize {
    match name {
        "min-fill" => 0,
        "min-degree" => 1,
        _ => usize::MAX,
    }
}

fn compare_order_champions(left: &OrderChampion, right: &OrderChampion) -> Ordering {
    left.width
        .cmp(&right.width)
        .then_with(|| {
            left.exact_table_operations_raw
                .cmp(&right.exact_table_operations_raw)
        })
        .then_with(|| left.order.cmp(&right.order))
        .then_with(|| left.restart_index.cmp(&right.restart_index))
}

fn compare_pooled_champions(left: &OrderChampion, right: &OrderChampion) -> Ordering {
    left.width
        .cmp(&right.width)
        .then_with(|| {
            left.exact_table_operations_raw
                .cmp(&right.exact_table_operations_raw)
        })
        .then_with(|| heuristic_rank(left.heuristic).cmp(&heuristic_rank(right.heuristic)))
        .then_with(|| left.order.cmp(&right.order))
        .then_with(|| left.restart_index.cmp(&right.restart_index))
}

fn heuristic_order_audit(
    graph: &PrimalGraph,
    heuristic: Heuristic,
    restarts: usize,
) -> Result<HeuristicOrderAudit, String> {
    if restarts == 0 {
        return Err("order audit requires at least one restart".to_owned());
    }
    let mut histogram = BTreeMap::<(usize, u128), usize>::new();
    let mut distinct_orders = BTreeSet::<Vec<u32>>::new();
    let mut seed_scores = Sha256::new();
    seed_scores.update(b"BTMS1 role transfer seed scores v1\0");
    seed_scores.update(heuristic.name().as_bytes());
    seed_scores.update((restarts as u64).to_le_bytes());
    let mut champion: Option<OrderChampion> = None;
    for restart_index in 0..restarts {
        let elimination = eliminate_seeded(
            graph,
            heuristic,
            (restart_index != 0).then_some(restart_index as u64),
        );
        let exact = exact_table_operations(graph, &elimination.order)?;
        *histogram.entry((elimination.width, exact)).or_default() += 1;
        distinct_orders.insert(elimination.order.clone());
        seed_scores.update((restart_index as u64).to_le_bytes());
        seed_scores.update((elimination.width as u64).to_le_bytes());
        seed_scores.update(exact.to_le_bytes());
        seed_scores.update((elimination.order.len() as u64).to_le_bytes());
        for &variable in &elimination.order {
            seed_scores.update(variable.to_le_bytes());
        }
        let candidate = OrderChampion {
            heuristic: heuristic.name(),
            restart_index,
            width: elimination.width,
            exact_table_operations: exact.to_string(),
            order_sha256: serialized_sha256(&elimination.order)?,
            order: elimination.order,
            exact_table_operations_raw: exact,
        };
        if champion
            .as_ref()
            .is_none_or(|best| compare_order_champions(&candidate, best).is_lt())
        {
            champion = Some(candidate);
        }
    }
    let mut distinct_digest = Sha256::new();
    distinct_digest.update(b"BTMS1 role transfer distinct orders v1\0");
    distinct_digest.update(heuristic.name().as_bytes());
    distinct_digest.update((distinct_orders.len() as u64).to_le_bytes());
    for order in &distinct_orders {
        distinct_digest.update((order.len() as u64).to_le_bytes());
        for &variable in order {
            distinct_digest.update(variable.to_le_bytes());
        }
    }
    Ok(HeuristicOrderAudit {
        heuristic: heuristic.name(),
        restarts,
        champion: champion.ok_or_else(|| "order audit champion".to_owned())?,
        histogram: histogram
            .into_iter()
            .map(|((width, exact), orders)| OrderScoreHistogramEntry {
                width,
                exact_table_operations: exact.to_string(),
                orders,
            })
            .collect(),
        distinct_orders: distinct_orders.len(),
        distinct_orders_sha256: format!("{:x}", distinct_digest.finalize()),
        seed_scores_sha256: format!("{:x}", seed_scores.finalize()),
    })
}

fn deterministic_order_audit(
    graph: &PrimalGraph,
    restarts: usize,
) -> Result<DeterministicOrderAudit, String> {
    let min_fill = heuristic_order_audit(graph, Heuristic::MinFill, restarts)?;
    let min_degree = heuristic_order_audit(graph, Heuristic::MinDegree, restarts)?;
    let pooled_champion =
        if compare_pooled_champions(&min_fill.champion, &min_degree.champion).is_le() {
            min_fill.champion.clone()
        } else {
            min_degree.champion.clone()
        };
    Ok(DeterministicOrderAudit {
        restarts_per_heuristic: restarts,
        min_fill,
        min_degree,
        pooled_champion,
    })
}

#[derive(Debug, Serialize)]
struct ProofPrefixCheck {
    lines: usize,
    bytes: usize,
    accepted: bool,
    rejected: bool,
    call: LimitedOutput,
}

#[derive(Debug, Serialize)]
struct ProofControlReport {
    schema: &'static str,
    formula_sha256: String,
    proof_sha256: String,
    proof_bytes: usize,
    proof_lines: usize,
    full_accepted: bool,
    empty_rejected: bool,
    first_accepted_line_boundary: Option<usize>,
    rejected_immediate_predecessor: Option<usize>,
    admitted: bool,
    checks: Vec<ProofPrefixCheck>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct CircuitBlocker {
    schema: String,
    model_index: usize,
    literals: Vec<Lit>,
    selected_names: Vec<String>,
    sha256: String,
    excludes_current_model: bool,
}

fn gate_slots(operand_bits: usize) -> Result<usize, String> {
    if operand_bits == 0 || operand_bits > MAX_OPERAND_BITS {
        return Err(format!("operand bits must be in 1..={MAX_OPERAND_BITS}"));
    }
    if operand_bits == 1 {
        Ok(1)
    } else {
        3usize
            .checked_mul(operand_bits)
            .and_then(|value| value.checked_mul(operand_bits))
            .and_then(|value| value.checked_sub(2))
            .ok_or_else(|| "gate-slot count overflow".to_owned())
    }
}

fn signal_count(operand_bits: usize) -> Result<usize, String> {
    Ok(2 + 2 * operand_bits + gate_slots(operand_bits)?)
}

fn packed_operands(operand_bits: usize, assignment: u64) -> (u64, u64) {
    let mask = (1u64 << operand_bits) - 1;
    (assignment & mask, (assignment >> operand_bits) & mask)
}

fn initial_assignments(operand_bits: usize) -> Result<Vec<u64>, String> {
    gate_slots(operand_bits)?;
    let width = 2 * operand_bits;
    let all = (1u64 << width) - 1;
    let operand_mask = (1u64 << operand_bits) - 1;
    let mut alternating_low = 0u64;
    for bit in 0..operand_bits {
        if bit % 2 == 0 {
            alternating_low |= 1u64 << bit;
        }
    }
    let alternating_high = operand_mask ^ alternating_low;
    let mut assignments = vec![0, all];
    assignments.extend((0..width).map(|bit| 1u64 << bit));
    assignments.extend([
        alternating_low | (alternating_high << operand_bits),
        alternating_high | (alternating_low << operand_bits),
        alternating_low | (alternating_low << operand_bits),
        alternating_high | (alternating_high << operand_bits),
    ]);
    assignments.sort_unstable();
    assignments.dedup();
    Ok(assignments)
}

fn source_valid(source: &Source, operand_bits: usize, before_slot: usize) -> bool {
    match source {
        Source::False | Source::True => true,
        Source::Input { index } => *index < 2 * operand_bits,
        Source::Gate { slot } => *slot < before_slot,
    }
}

impl Candidate {
    fn validate(&self) -> Result<(), String> {
        if self.schema != CANDIDATE_SCHEMA {
            return Err("candidate schema".to_owned());
        }
        let expected_slots = gate_slots(self.operand_bits)?;
        if self.slots.len() != expected_slots || self.outputs.len() != 2 * self.operand_bits {
            return Err("candidate shape".to_owned());
        }
        let mut live = vec![false; self.slots.len()];
        for (slot, gate) in self.slots.iter().enumerate() {
            if gate.inputs.len() != gate.op.arity()
                || gate
                    .inputs
                    .iter()
                    .any(|source| !source_valid(source, self.operand_bits, slot))
            {
                return Err(format!("gate {slot} shape or topology"));
            }
            if gate.op.is_commutative() && gate.inputs.windows(2).any(|pair| pair[0] > pair[1]) {
                return Err(format!("gate {slot} input order"));
            }
            for source in &gate.inputs {
                if let Source::Gate { slot } = source {
                    live[*slot] = true;
                }
            }
        }
        for source in &self.outputs {
            if !source_valid(source, self.operand_bits, self.slots.len()) {
                return Err("output source".to_owned());
            }
            if let Source::Gate { slot } = source {
                live[*slot] = true;
            }
        }
        for (slot, gate) in self.slots.iter().enumerate() {
            if !gate.op.is_constant() && !live[slot] {
                return Err(format!("dead nonconstant gate {slot}"));
            }
        }
        let variables = signal_count(self.operand_bits)?;
        if self.shared_order.len() != variables
            || width_of_order(&self.shared_graph()?, &self.shared_order).is_none()
        {
            return Err("shared elimination order".to_owned());
        }
        let assignment_limit = 1u64 << (2 * self.operand_bits);
        if self
            .constrained_assignments
            .iter()
            .any(|&assignment| assignment >= assignment_limit)
        {
            return Err("constrained assignment range".to_owned());
        }
        Ok(())
    }

    fn source_value(
        &self,
        source: &Source,
        assignment: u64,
        gates: &[bool],
    ) -> Result<bool, String> {
        match source {
            Source::False => Ok(false),
            Source::True => Ok(true),
            Source::Input { index } if *index < 2 * self.operand_bits => {
                Ok(assignment & (1u64 << index) != 0)
            }
            Source::Gate { slot } if *slot < gates.len() => Ok(gates[*slot]),
            _ => Err("source outside evaluation prefix".to_owned()),
        }
    }

    fn evaluate(&self, assignment: u64) -> Result<u64, String> {
        let limit = 1u64 << (2 * self.operand_bits);
        if assignment >= limit {
            return Err("assignment range".to_owned());
        }
        let mut gates = Vec::with_capacity(self.slots.len());
        for gate in &self.slots {
            let inputs = gate
                .inputs
                .iter()
                .map(|source| self.source_value(source, assignment, &gates))
                .collect::<Result<Vec<_>, _>>()?;
            gates.push(gate.op.evaluate(&inputs));
        }
        let mut output = 0u64;
        for (bit, source) in self.outputs.iter().enumerate() {
            if self.source_value(source, assignment, &gates)? {
                output |= 1u64 << bit;
            }
        }
        Ok(output)
    }

    fn evaluate_all_signals(&self, assignment: u64) -> Result<Vec<bool>, String> {
        let limit = 1u64 << (2 * self.operand_bits);
        if assignment >= limit {
            return Err("assignment range".to_owned());
        }
        let mut signals = vec![false, true];
        signals.extend((0..2 * self.operand_bits).map(|index| assignment & (1u64 << index) != 0));
        for gate in &self.slots {
            let inputs = gate
                .inputs
                .iter()
                .map(|source| {
                    signals
                        .get(source.signal_id(self.operand_bits))
                        .copied()
                        .ok_or_else(|| "signal evaluation order".to_owned())
                })
                .collect::<Result<Vec<_>, _>>()?;
            signals.push(gate.op.evaluate(&inputs));
        }
        Ok(signals)
    }

    fn signal_truth_signatures(&self) -> Result<Vec<Vec<u64>>, String> {
        self.validate()?;
        let assignments = 1u64 << (2 * self.operand_bits);
        let words = usize::try_from((assignments + 63) / 64)
            .map_err(|_| "truth signature word count".to_owned())?;
        let mut signatures = vec![vec![0u64; words]; signal_count(self.operand_bits)?];
        for assignment in 0..assignments {
            let values = self.evaluate_all_signals(assignment)?;
            if values.len() != signatures.len() {
                return Err("truth signature signal count".to_owned());
            }
            let word = usize::try_from(assignment / 64)
                .map_err(|_| "truth signature word index".to_owned())?;
            let bit = u32::try_from(assignment % 64)
                .map_err(|_| "truth signature bit index".to_owned())?;
            for (signal, value) in values.into_iter().enumerate() {
                if value {
                    signatures[signal][word] |= 1u64 << bit;
                }
            }
        }
        Ok(signatures)
    }

    fn first_counterexample(&self) -> Result<Option<Counterexample>, String> {
        self.validate()?;
        let limit = 1u64 << (2 * self.operand_bits);
        for assignment in 0..limit {
            let (left, right) = packed_operands(self.operand_bits, assignment);
            let expected_product = left * right;
            let actual_product = self.evaluate(assignment)?;
            if actual_product != expected_product {
                return Ok(Some(Counterexample {
                    packed_assignment: assignment,
                    left,
                    right,
                    expected_product,
                    actual_product,
                }));
            }
        }
        Ok(None)
    }

    fn first_semantic_difference(
        &self,
        normalized: &Self,
    ) -> Result<Option<SemanticDifference>, String> {
        self.validate()?;
        normalized.validate()?;
        if self.operand_bits != normalized.operand_bits {
            return Err("semantic comparison operand width".to_owned());
        }
        let limit = 1u64 << (2 * self.operand_bits);
        for packed_assignment in 0..limit {
            let source_output = self.evaluate(packed_assignment)?;
            let normalized_output = normalized.evaluate(packed_assignment)?;
            if source_output != normalized_output {
                return Ok(Some(SemanticDifference {
                    packed_assignment,
                    source_output,
                    normalized_output,
                }));
            }
        }
        Ok(None)
    }

    fn semantic_normalization(&self) -> Result<(Self, NormalizationStats), String> {
        self.validate()?;
        let slot_limit = gate_slots(self.operand_bits)?;
        let mut replacements = Vec::with_capacity(self.slots.len());
        let mut emitted = Vec::with_capacity(self.slots.len());
        let mut steps = Vec::with_capacity(self.slots.len());

        for (original_slot, gate) in self.slots.iter().enumerate() {
            let remapped_inputs = gate
                .inputs
                .iter()
                .map(|source| remap_gate_source(source, &replacements))
                .collect::<Result<Vec<_>, _>>()?;
            let before = emitted.len();
            let replacement = normalize_local_gate(gate.op, remapped_inputs.clone(), &mut emitted);
            let emitted_op = (emitted.len() > before).then(|| emitted.last().unwrap().op);
            replacements.push(replacement.clone());
            steps.push(NormalizationStep {
                original_slot,
                original_op: gate.op,
                remapped_inputs,
                replacement,
                emitted_op,
            });
        }

        let remapped_outputs = self
            .outputs
            .iter()
            .map(|source| remap_gate_source(source, &replacements))
            .collect::<Result<Vec<_>, _>>()?;
        let mut live = vec![false; emitted.len()];
        for source in &remapped_outputs {
            if let Source::Gate { slot } = source {
                live[*slot] = true;
            }
        }
        for slot in (0..emitted.len()).rev() {
            if live[slot] {
                for source in &emitted[slot].inputs {
                    if let Source::Gate { slot } = source {
                        live[*slot] = true;
                    }
                }
            }
        }

        let mut compact_replacements = vec![None; emitted.len()];
        let mut compact_slots = Vec::with_capacity(emitted.len());
        for (slot, gate) in emitted.iter().enumerate() {
            if !live[slot] {
                continue;
            }
            let inputs = gate
                .inputs
                .iter()
                .map(|source| remap_compact_source(source, &compact_replacements))
                .collect::<Result<Vec<_>, _>>()?;
            let replacement = push_gate(&mut compact_slots, gate.op, inputs);
            compact_replacements[slot] = Some(replacement);
        }
        let outputs = remapped_outputs
            .iter()
            .map(|source| remap_compact_source(source, &compact_replacements))
            .collect::<Result<Vec<_>, _>>()?;
        if compact_slots.len() > slot_limit {
            return Err("semantic normalization exceeds BTMS1 slot cap".to_owned());
        }
        let normalized_live_nonconstant_gates = compact_slots
            .iter()
            .filter(|gate| !gate.op.is_constant())
            .count();
        let padded_constant_slots = slot_limit - compact_slots.len();
        while compact_slots.len() < slot_limit {
            compact_slots.push(Gate {
                op: GateOp::Const0,
                inputs: Vec::new(),
            });
        }

        let mut normalized = Self {
            schema: CANDIDATE_SCHEMA.to_owned(),
            operand_bits: self.operand_bits,
            slots: compact_slots,
            outputs,
            shared_order: Vec::new(),
            constrained_assignments: self.constrained_assignments.clone(),
            cnf_sha256: None,
            model_literals: Vec::new(),
        };
        let graph = normalized.shared_graph()?;
        normalized.shared_order = best_shared_order(&graph);
        normalized.validate()?;
        if let Some(difference) = self.first_semantic_difference(&normalized)? {
            return Err(format!(
                "semantic normalization changed assignment {} from {} to {}",
                difference.packed_assignment,
                difference.source_output,
                difference.normalized_output
            ));
        }

        let direct_replacements = steps
            .iter()
            .filter(|step| step.emitted_op.is_none())
            .count();
        let operation_rewrites = steps
            .iter()
            .filter(|step| step.emitted_op.is_some_and(|op| op != step.original_op))
            .count();
        let stats = NormalizationStats {
            original_slots: self.slots.len(),
            original_live_nonconstant_gates: self
                .slots
                .iter()
                .filter(|gate| !gate.op.is_constant())
                .count(),
            locally_emitted_gates: emitted.len(),
            dead_emitted_gates_removed: emitted.len() - normalized_live_nonconstant_gates,
            normalized_live_nonconstant_gates,
            padded_constant_slots,
            direct_replacements,
            operation_rewrites,
            steps,
        };
        Ok((normalized, stats))
    }

    fn global_alias_normalization(&self) -> Result<(Self, AliasNormalizationStats), String> {
        self.validate()?;
        let slot_limit = gate_slots(self.operand_bits)?;
        let assignments = 1u64 << (2 * self.operand_bits);
        let signatures = self.signal_truth_signatures()?;
        let first_gate = 2 + 2 * self.operand_bits;
        let mut available = (0..first_gate)
            .map(|signal| {
                (
                    Source::from_signal_id(signal, self.operand_bits),
                    signatures[signal].clone(),
                )
            })
            .collect::<Vec<_>>();
        let mut replacements = Vec::with_capacity(self.slots.len());
        let mut emitted = Vec::with_capacity(self.slots.len());
        let mut aliases = Vec::new();

        for (original_slot, gate) in self.slots.iter().enumerate() {
            if gate.op.is_constant() {
                replacements.push(if gate.op == GateOp::Const0 {
                    Source::False
                } else {
                    Source::True
                });
                continue;
            }
            let target = &signatures[first_gate + original_slot];
            if let Some((replacement, _)) =
                available.iter().find(|(_, signature)| signature == target)
            {
                aliases.push(AliasReplacement {
                    original_slot,
                    original_op: gate.op,
                    replacement: replacement.clone(),
                    truth_signature_sha256: truth_signature_digest(target),
                });
                replacements.push(replacement.clone());
                continue;
            }
            let remapped_inputs = gate
                .inputs
                .iter()
                .map(|source| remap_gate_source(source, &replacements))
                .collect::<Result<Vec<_>, _>>()?;
            let replacement = push_gate(&mut emitted, gate.op, remapped_inputs);
            available.push((replacement.clone(), target.clone()));
            replacements.push(replacement);
        }

        let remapped_outputs = self
            .outputs
            .iter()
            .map(|source| remap_gate_source(source, &replacements))
            .collect::<Result<Vec<_>, _>>()?;
        let mut live = vec![false; emitted.len()];
        for source in &remapped_outputs {
            if let Source::Gate { slot } = source {
                live[*slot] = true;
            }
        }
        for slot in (0..emitted.len()).rev() {
            if live[slot] {
                for source in &emitted[slot].inputs {
                    if let Source::Gate { slot } = source {
                        live[*slot] = true;
                    }
                }
            }
        }
        let live_nonconstant_gates = live.iter().filter(|value| **value).count();
        let mut compact_replacements = vec![None; emitted.len()];
        let mut compact_slots = Vec::with_capacity(live_nonconstant_gates);
        for (slot, gate) in emitted.iter().enumerate() {
            if !live[slot] {
                continue;
            }
            let inputs = gate
                .inputs
                .iter()
                .map(|source| remap_compact_source(source, &compact_replacements))
                .collect::<Result<Vec<_>, _>>()?;
            compact_replacements[slot] = Some(push_gate(&mut compact_slots, gate.op, inputs));
        }
        let outputs = remapped_outputs
            .iter()
            .map(|source| remap_compact_source(source, &compact_replacements))
            .collect::<Result<Vec<_>, _>>()?;
        if compact_slots.len() > slot_limit {
            return Err("global alias normalization exceeds BTMS1 slot cap".to_owned());
        }
        let padded_constant_slots = slot_limit - compact_slots.len();
        while compact_slots.len() < slot_limit {
            compact_slots.push(Gate {
                op: GateOp::Const0,
                inputs: Vec::new(),
            });
        }
        let mut normalized = Self {
            schema: CANDIDATE_SCHEMA.to_owned(),
            operand_bits: self.operand_bits,
            slots: compact_slots,
            outputs,
            shared_order: Vec::new(),
            constrained_assignments: self.constrained_assignments.clone(),
            cnf_sha256: None,
            model_literals: Vec::new(),
        };
        let graph = normalized.shared_graph()?;
        let min_fill = eliminate_best_of(&graph, Heuristic::MinFill, 64);
        let min_degree = eliminate_best_of(&graph, Heuristic::MinDegree, 64);
        normalized.shared_order =
            if (min_fill.width, min_fill.log2_cost) <= (min_degree.width, min_degree.log2_cost) {
                min_fill.order
            } else {
                min_degree.order
            };
        normalized.validate()?;
        if let Some(difference) = self.first_semantic_difference(&normalized)? {
            return Err(format!(
                "global alias normalization changed assignment {} from {} to {}",
                difference.packed_assignment,
                difference.source_output,
                difference.normalized_output
            ));
        }
        let stats = AliasNormalizationStats {
            assignments,
            signature_words: signatures.first().map_or(0, Vec::len),
            nonconstant_aliases: aliases.len(),
            emitted_nonconstant_gates: emitted.len(),
            dead_emitted_gates_removed: emitted.len() - live_nonconstant_gates,
            live_nonconstant_gates,
            padded_constant_slots,
            aliases,
        };
        Ok((normalized, stats))
    }

    fn shared_graph(&self) -> Result<PrimalGraph, String> {
        let variables = signal_count(self.operand_bits)?;
        let mut scopes = (0..(2 + 2 * self.operand_bits))
            .map(|signal| vec![signal as u32])
            .collect::<Vec<_>>();
        for (slot, gate) in self.slots.iter().enumerate() {
            let mut scope = gate
                .inputs
                .iter()
                .map(|source| source.signal_id(self.operand_bits) as u32)
                .collect::<Vec<_>>();
            scope.push((2 + 2 * self.operand_bits + slot) as u32);
            scope.sort_unstable();
            scope.dedup();
            scopes.push(scope);
        }
        scopes.extend(
            self.outputs
                .iter()
                .map(|source| vec![source.signal_id(self.operand_bits) as u32]),
        );
        Ok(PrimalGraph::from_scopes(variables, &scopes))
    }

    fn strict_instance(&self, meter: &mut Meter) -> AppResult<StrictInstance> {
        self.validate().map_err(app_error)?;
        if let Some(counterexample) = self.first_counterexample().map_err(app_error)? {
            return Err(app_error(format!(
                "candidate is not multiplication: assignment {} gives {} instead of {}",
                counterexample.packed_assignment,
                counterexample.actual_product,
                counterexample.expected_product
            )));
        }

        let mut encoder = Encoder::new();
        let false_word = encoder.boolean_function(&[], 0, meter)?;
        let true_word = encoder.boolean_function(&[], 1, meter)?;
        let primary = encoder.input_word(2 * self.operand_bits, meter)?;
        encoder.mark_interface(&primary, meter)?;
        let mut words = vec![false_word, true_word];
        words.extend(
            (0..primary.width()).map(|index| primary.bit(index).expect("input bit is in range")),
        );
        for gate in &self.slots {
            let inputs = gate
                .inputs
                .iter()
                .map(|source| words[source.signal_id(self.operand_bits)].clone())
                .collect::<Vec<_>>();
            let output = encoder.boolean_function(&inputs, gate.op.truth_table(), meter)?;
            words.push(output);
        }
        for source in &self.outputs {
            encoder.mark_interface(&words[source.signal_id(self.operand_bits)], meter)?;
        }
        let network = encoder.finish(meter)?;
        let pins = vec![None; network.edge_count()];
        let canonical = CanonicalNetwork::capture(
            &network,
            &pins,
            IrProvenance {
                source: format!(
                    "BTMS1 {}x{} exact multiplier",
                    self.operand_bits, self.operand_bits
                ),
                generator: "tensor-multiplier-synth".into(),
                revision: "BTMS1-20261208".into(),
            },
            ExportPolicy::RequireTagged,
            meter,
        )?;
        let canonical_bytes = canonical.to_bytes(meter)?;
        let parsed = CanonicalNetwork::from_bytes(&canonical_bytes, meter)?;
        let canonical_roundtrip = parsed.to_bytes(meter)? == canonical_bytes;
        let canonical_sha256 = hex_digest(&canonical_bytes);
        let shared = self.shared_graph().map_err(app_error)?;
        let strict = PrimalGraph::from_network(&network);
        let strict_lower_bound = strict
            .clique_lower_bound()
            .max(mmd_plus_lower_bound(&strict));
        Ok(StrictInstance {
            network,
            canonical,
            shared,
            strict,
            strict_lower_bound,
            canonical_bytes: canonical_bytes.len(),
            canonical_sha256,
            canonical_roundtrip,
        })
    }

    fn strict_report_for_order(
        &self,
        instance: &StrictInstance,
        order: Vec<u32>,
        reported_log2_table_operations: f64,
    ) -> AppResult<StrictReport> {
        let shared_width = width_of_order(&instance.shared, &self.shared_order)
            .ok_or_else(|| app_error("invalid shared order"))?;
        let strict_width = width_of_order(&instance.strict, &order)
            .ok_or_else(|| app_error("invalid strict order"))?;
        let strict_table_operations_exact =
            exact_table_operations(&instance.strict, &order).map_err(app_error)?;
        Ok(StrictReport {
            schema: STRICT_SCHEMA,
            operand_bits: self.operand_bits,
            gate_slots: self.slots.len(),
            live_nonconstant_gates: self
                .slots
                .iter()
                .filter(|gate| !gate.op.is_constant())
                .count(),
            shared_variables: instance.shared.variable_count(),
            shared_edges: instance.shared.edge_count(),
            shared_width,
            shared_order: self.shared_order.clone(),
            strict_vertices: instance.network.vertex_count(),
            strict_edges: instance.network.edge_count(),
            strict_interface_edges: instance.network.interface().len(),
            strict_maximum_degree: instance.network.maximum_degree(),
            strict_lower_bound: instance.strict_lower_bound,
            strict_width,
            strict_log2_table_operations: reported_log2_table_operations,
            strict_table_operations_exact,
            strict_order: order,
            canonical_bytes: instance.canonical_bytes,
            canonical_sha256: instance.canonical_sha256.clone(),
            canonical_roundtrip: instance.canonical_roundtrip,
        })
    }

    fn lower_strict(&self, meter: &mut Meter) -> AppResult<StrictReport> {
        let instance = self.strict_instance(meter)?;
        let min_fill = eliminate_best_of(&instance.strict, Heuristic::MinFill, 64);
        let min_degree = eliminate_best_of(&instance.strict, Heuristic::MinDegree, 64);
        let best =
            if (min_fill.width, min_fill.log2_cost) <= (min_degree.width, min_degree.log2_cost) {
                min_fill
            } else {
                min_degree
            };
        self.strict_report_for_order(&instance, best.order, best.log2_cost)
    }
}

struct ExactFactor {
    scope: Vec<usize>,
    values: Vec<BigUint>,
}

fn exact_factor_cells(width: usize) -> AppResult<usize> {
    1usize
        .checked_shl(u32::try_from(width)?)
        .ok_or_else(|| app_error("exact resource factor width"))
}

fn exact_factor_index(scope: &[usize], assignment: &[bool]) -> usize {
    scope.iter().enumerate().fold(0usize, |index, (bit, edge)| {
        index | (usize::from(assignment[*edge]) << bit)
    })
}

fn set_exact_factor_assignment(scope: &[usize], index: usize, assignment: &mut [bool]) {
    for (bit, &edge) in scope.iter().enumerate() {
        assignment[edge] = index & (1usize << bit) != 0;
    }
}

fn exact_factor_storage(factors: &[ExactFactor]) -> AppResult<usize> {
    factors.iter().try_fold(0usize, |total, factor| {
        total
            .checked_add(factor.values.len())
            .ok_or_else(|| app_error("exact resource table entries"))
    })
}

fn exact_factor_payload_bits(factors: &[ExactFactor]) -> AppResult<u128> {
    factors.iter().try_fold(0u128, |total, factor| {
        factor.values.iter().try_fold(total, |subtotal, value| {
            subtotal
                .checked_add(u128::from(value.bits()))
                .ok_or_else(|| app_error("exact resource payload bits"))
        })
    })
}

fn exact_factor_maximum_bits(factor: &ExactFactor) -> AppResult<usize> {
    Ok(usize::try_from(
        factor.values.iter().map(BigUint::bits).max().unwrap_or(0),
    )?)
}

fn separator_rank_record(
    factor: &ExactFactor,
    exhaustive_balanced: bool,
    meter: &mut Meter,
) -> AppResult<SeparatorRankRecord> {
    let support = factor
        .values
        .iter()
        .filter(|value| !value.is_zero())
        .count();
    let tensor = BoundaryTensor {
        cut_edges: factor.scope.clone(),
        internal_edges: Vec::new(),
        values: factor.values.clone(),
        support,
        assignments_examined: u64::try_from(factor.values.len())?,
    };
    let summary = rank_summary(
        &tensor,
        if exhaustive_balanced {
            ROLE_EXHAUSTIVE_RANK_WIDTH
        } else {
            0
        },
        meter,
    )?;
    Ok(SeparatorRankRecord {
        scope_width: factor.scope.len(),
        canonical_rank: summary.canonical_rank,
        exhaustive_balanced,
        best_balanced_rank: exhaustive_balanced.then_some(summary.best_balanced_rank),
        balanced_splits_examined: summary.balanced_splits_examined,
        best_row_positions: if exhaustive_balanced {
            summary.best_row_positions
        } else {
            Vec::new()
        },
        canonical_minor_rows: summary.canonical_certificate.minor_rows,
        canonical_minor_columns: summary.canonical_certificate.minor_columns,
        canonical_minor_determinant: summary.canonical_certificate.determinant.to_string(),
        best_minor_rows: exhaustive_balanced
            .then(|| summary.best_balanced_certificate.minor_rows.clone()),
        best_minor_columns: exhaustive_balanced
            .then(|| summary.best_balanced_certificate.minor_columns.clone()),
        best_minor_determinant: exhaustive_balanced
            .then(|| summary.best_balanced_certificate.determinant.to_string()),
    })
}

fn exact_resource_audit_inner(
    canonical: &CanonicalNetwork,
    order: &[u32],
    strict_width: usize,
    meter: &mut Meter,
    rank_audit: bool,
    mutation: Option<ExactFactorMutation>,
) -> AppResult<ExactResourceAudit> {
    if canonical.pins.len() != canonical.edges.len() {
        return Err(app_error("exact resource pin shape"));
    }
    let free_edges = canonical
        .pins
        .iter()
        .enumerate()
        .filter_map(|(edge, pin)| pin.is_none().then_some(edge))
        .collect::<BTreeSet<_>>();
    let ordered_edges = order
        .iter()
        .map(|edge| usize::try_from(*edge).map_err(Into::into))
        .collect::<AppResult<Vec<_>>>()?;
    if ordered_edges.len() != free_edges.len()
        || ordered_edges.iter().copied().collect::<BTreeSet<_>>() != free_edges
    {
        return Err(app_error("exact resource order permutation"));
    }

    let mut assignment = canonical
        .pins
        .iter()
        .map(|pin| pin.unwrap_or(false))
        .collect::<Vec<_>>();
    let mut factors = Vec::<ExactFactor>::new();
    let mut steps = Vec::<ResourceStepRecord>::new();
    let mut maximum_coefficient_bits = 0usize;
    let mut peak_live_table_entries = 0usize;
    let mut peak_live_payload_bits = 0u128;
    let mut scalar_additions = 0u128;
    let mut scalar_multiplications = 0u128;
    let mut maximum_canonical_separator_rank = 0usize;
    let mut maximum_width_attaining_best_balanced_rank = 0usize;
    let mut width_attaining_rank_audit_censored = false;
    let mut mutation_applied = false;

    for (sequence, vertex) in canonical.vertices.iter().enumerate() {
        let scope = vertex
            .edges
            .iter()
            .copied()
            .filter(|edge| canonical.pins[*edge].is_none())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        let table_entries = exact_factor_cells(scope.len())?;
        let mut values = Vec::with_capacity(table_entries);
        for index in 0..table_entries {
            set_exact_factor_assignment(&scope, index, &mut assignment);
            let ports = vertex
                .edges
                .iter()
                .map(|edge| assignment[*edge])
                .collect::<Vec<_>>();
            values.push(BigUint::from(u8::from(
                vertex.predicate.evaluate(&ports, meter)?,
            )));
        }
        if let Some(control) = mutation {
            if control.vertex == sequence {
                let value = values
                    .get_mut(control.assignment)
                    .ok_or_else(|| app_error("exact resource mutation assignment"))?;
                *value += BigUint::one();
                mutation_applied = true;
            }
        }
        let factor = ExactFactor { scope, values };
        let old_entries = exact_factor_storage(&factors)?;
        let old_payload = exact_factor_payload_bits(&factors)?;
        let output_payload = exact_factor_payload_bits(std::slice::from_ref(&factor))?;
        let allocation_entries = old_entries
            .checked_add(factor.values.len())
            .ok_or_else(|| app_error("exact resource initial allocation"))?;
        let allocation_payload = old_payload
            .checked_add(output_payload)
            .ok_or_else(|| app_error("exact resource initial payload"))?;
        let output_maximum_bits = exact_factor_maximum_bits(&factor)?;
        maximum_coefficient_bits = maximum_coefficient_bits.max(output_maximum_bits);
        peak_live_table_entries = peak_live_table_entries.max(allocation_entries);
        peak_live_payload_bits = peak_live_payload_bits.max(allocation_payload);
        steps.push(ResourceStepRecord {
            phase: "INITIAL_FACTOR",
            sequence,
            eliminated_edge: None,
            output_scope: factor.scope.clone(),
            output_table_entries: factor.values.len(),
            output_maximum_coefficient_bits: output_maximum_bits,
            allocation_live_table_entries: allocation_entries,
            allocation_live_payload_bits: allocation_payload.to_string(),
            separator_rank: None,
        });
        factors.push(factor);
    }

    for (sequence, &edge) in ordered_edges.iter().enumerate() {
        let mut selected = Vec::new();
        let mut remaining = Vec::new();
        for factor in factors {
            if factor.scope.contains(&edge) {
                selected.push(factor);
            } else {
                remaining.push(factor);
            }
        }
        if selected.is_empty() {
            return Err(app_error("exact resource empty elimination bucket"));
        }
        let scope = selected
            .iter()
            .flat_map(|factor| factor.scope.iter().copied())
            .filter(|candidate| *candidate != edge)
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        let table_entries = exact_factor_cells(scope.len())?;
        let mut values = Vec::with_capacity(table_entries);
        for index in 0..table_entries {
            set_exact_factor_assignment(&scope, index, &mut assignment);
            let mut sum = BigUint::zero();
            for edge_value in [false, true] {
                assignment[edge] = edge_value;
                let mut product = BigUint::one();
                for factor in &selected {
                    product *= &factor.values[exact_factor_index(&factor.scope, &assignment)];
                    scalar_multiplications = scalar_multiplications
                        .checked_add(1)
                        .ok_or_else(|| app_error("exact resource multiplications"))?;
                }
                sum += product;
                scalar_additions = scalar_additions
                    .checked_add(1)
                    .ok_or_else(|| app_error("exact resource additions"))?;
            }
            values.push(sum);
        }
        let factor = ExactFactor { scope, values };
        let old_entries = exact_factor_storage(&selected)?
            .checked_add(exact_factor_storage(&remaining)?)
            .ok_or_else(|| app_error("exact resource elimination entries"))?;
        let old_payload = exact_factor_payload_bits(&selected)?
            .checked_add(exact_factor_payload_bits(&remaining)?)
            .ok_or_else(|| app_error("exact resource elimination payload"))?;
        let output_payload = exact_factor_payload_bits(std::slice::from_ref(&factor))?;
        let allocation_entries = old_entries
            .checked_add(factor.values.len())
            .ok_or_else(|| app_error("exact resource output allocation"))?;
        let allocation_payload = old_payload
            .checked_add(output_payload)
            .ok_or_else(|| app_error("exact resource output payload"))?;
        let output_maximum_bits = exact_factor_maximum_bits(&factor)?;
        maximum_coefficient_bits = maximum_coefficient_bits.max(output_maximum_bits);
        peak_live_table_entries = peak_live_table_entries.max(allocation_entries);
        peak_live_payload_bits = peak_live_payload_bits.max(allocation_payload);

        let width_attaining = factor.scope.len() == strict_width;
        let exhaustive_balanced = width_attaining
            && factor.scope.len() <= ROLE_EXHAUSTIVE_RANK_WIDTH
            && factor.scope.len() >= 2;
        if rank_audit && width_attaining && factor.scope.len() > ROLE_EXHAUSTIVE_RANK_WIDTH {
            width_attaining_rank_audit_censored = true;
        }
        let separator_rank = if rank_audit && factor.scope.len() >= 2 {
            let rank = separator_rank_record(&factor, exhaustive_balanced, meter)?;
            maximum_canonical_separator_rank =
                maximum_canonical_separator_rank.max(rank.canonical_rank);
            if let Some(best) = rank.best_balanced_rank {
                maximum_width_attaining_best_balanced_rank =
                    maximum_width_attaining_best_balanced_rank.max(best);
            }
            Some(rank)
        } else {
            None
        };
        steps.push(ResourceStepRecord {
            phase: "ELIMINATION",
            sequence,
            eliminated_edge: Some(edge),
            output_scope: factor.scope.clone(),
            output_table_entries: factor.values.len(),
            output_maximum_coefficient_bits: output_maximum_bits,
            allocation_live_table_entries: allocation_entries,
            allocation_live_payload_bits: allocation_payload.to_string(),
            separator_rank,
        });
        remaining.push(factor);
        factors = remaining;
    }

    let mut final_count = BigUint::one();
    for factor in &factors {
        if !factor.scope.is_empty() || factor.values.len() != 1 {
            return Err(app_error("exact resource uneliminated factor"));
        }
        final_count *= &factor.values[0];
        scalar_multiplications = scalar_multiplications
            .checked_add(1)
            .ok_or_else(|| app_error("exact resource final multiplications"))?;
    }
    if mutation.is_some() && !mutation_applied {
        return Err(app_error("exact resource mutation was not applied"));
    }
    Ok(ExactResourceAudit {
        final_count: final_count.to_string(),
        scalar_additions: scalar_additions.to_string(),
        scalar_multiplications: scalar_multiplications.to_string(),
        maximum_coefficient_bits,
        peak_live_table_entries,
        peak_live_payload_bits: peak_live_payload_bits.to_string(),
        maximum_canonical_separator_rank,
        maximum_width_attaining_best_balanced_rank,
        width_attaining_rank_audit_censored,
        exhaustive_rank_width_cap: ROLE_EXHAUSTIVE_RANK_WIDTH,
        steps,
        scalar_additions_raw: scalar_additions,
        scalar_multiplications_raw: scalar_multiplications,
        peak_live_payload_bits_raw: peak_live_payload_bits,
    })
}

fn exact_resource_audit(
    canonical: &CanonicalNetwork,
    order: &[u32],
    strict_width: usize,
    meter: &mut Meter,
) -> AppResult<ExactResourceAudit> {
    exact_resource_audit_inner(canonical, order, strict_width, meter, true, None)
}

fn exact_resource_screen(
    canonical: &CanonicalNetwork,
    order: &[u32],
    strict_width: usize,
    meter: &mut Meter,
) -> AppResult<ExactResourceScreen> {
    let audit = exact_resource_audit_inner(canonical, order, strict_width, meter, false, None)?;
    Ok(ExactResourceScreen::from(&audit))
}

impl From<&ExactResourceAudit> for ExactResourceScreen {
    fn from(audit: &ExactResourceAudit) -> Self {
        Self {
            final_count: audit.final_count.clone(),
            scalar_additions: audit.scalar_additions.clone(),
            scalar_multiplications: audit.scalar_multiplications.clone(),
            maximum_coefficient_bits: audit.maximum_coefficient_bits,
            peak_live_table_entries: audit.peak_live_table_entries,
            peak_live_payload_bits: audit.peak_live_payload_bits.clone(),
            scalar_additions_raw: audit.scalar_additions_raw,
            scalar_multiplications_raw: audit.scalar_multiplications_raw,
            peak_live_payload_bits_raw: audit.peak_live_payload_bits_raw,
        }
    }
}

impl From<&ExactResourceAudit> for ExactResourceSummary {
    fn from(audit: &ExactResourceAudit) -> Self {
        Self {
            final_count: audit.final_count.clone(),
            scalar_additions: audit.scalar_additions.clone(),
            scalar_multiplications: audit.scalar_multiplications.clone(),
            maximum_coefficient_bits: audit.maximum_coefficient_bits,
            peak_live_table_entries: audit.peak_live_table_entries,
            peak_live_payload_bits: audit.peak_live_payload_bits.clone(),
            maximum_canonical_separator_rank: audit.maximum_canonical_separator_rank,
            maximum_width_attaining_best_balanced_rank: audit
                .maximum_width_attaining_best_balanced_rank,
            width_attaining_rank_audit_censored: audit.width_attaining_rank_audit_censored,
        }
    }
}

fn remap_gate_source(source: &Source, replacements: &[Source]) -> Result<Source, String> {
    match source {
        Source::Gate { slot } => replacements
            .get(*slot)
            .cloned()
            .ok_or_else(|| "semantic normalization source order".to_owned()),
        _ => Ok(source.clone()),
    }
}

fn remap_compact_source(
    source: &Source,
    replacements: &[Option<Source>],
) -> Result<Source, String> {
    match source {
        Source::Gate { slot } => replacements
            .get(*slot)
            .and_then(Clone::clone)
            .ok_or_else(|| "semantic normalization dead source".to_owned()),
        _ => Ok(source.clone()),
    }
}

fn source_signature(source: &Source, variables: &[Source]) -> u16 {
    let assignment_count = 1usize << variables.len();
    let full = (1u16 << assignment_count) - 1;
    match source {
        Source::False => 0,
        Source::True => full,
        _ => {
            let position = variables
                .iter()
                .position(|variable| variable == source)
                .expect("all nonconstant sources are signature variables");
            let mut signature = 0u16;
            for assignment in 0..assignment_count {
                if assignment & (1usize << position) != 0 {
                    signature |= 1u16 << assignment;
                }
            }
            signature
        }
    }
}

fn operation_signature(op: GateOp, inputs: &[Source], variables: &[Source]) -> u16 {
    let assignment_count = 1usize << variables.len();
    let input_signatures = inputs
        .iter()
        .map(|source| source_signature(source, variables))
        .collect::<Vec<_>>();
    let mut signature = 0u16;
    for assignment in 0..assignment_count {
        let values = input_signatures
            .iter()
            .map(|input| input & (1u16 << assignment) != 0)
            .collect::<Vec<_>>();
        if op.evaluate(&values) {
            signature |= 1u16 << assignment;
        }
    }
    signature
}

fn normalize_local_gate(op: GateOp, inputs: Vec<Source>, slots: &mut Vec<Gate>) -> Source {
    let mut variables = inputs
        .iter()
        .filter(|source| !matches!(source, Source::False | Source::True))
        .cloned()
        .collect::<Vec<_>>();
    variables.sort();
    variables.dedup();
    let target = operation_signature(op, &inputs, &variables);
    let assignment_count = 1usize << variables.len();
    let full = (1u16 << assignment_count) - 1;
    if target == 0 {
        return Source::False;
    }
    if target == full {
        return Source::True;
    }
    for variable in &variables {
        if target == source_signature(variable, &variables) {
            return variable.clone();
        }
    }
    for variable in &variables {
        if target == full ^ source_signature(variable, &variables) {
            return push_gate(slots, GateOp::Not1, vec![variable.clone()]);
        }
    }
    for left in 0..variables.len() {
        for right in left + 1..variables.len() {
            let pair = vec![variables[left].clone(), variables[right].clone()];
            for candidate_op in [GateOp::And2, GateOp::Or2, GateOp::Xor2] {
                if target == operation_signature(candidate_op, &pair, &variables) {
                    return push_gate(slots, candidate_op, pair);
                }
            }
        }
    }
    if variables.len() == 3 {
        for candidate_op in [GateOp::Xor3, GateOp::Maj3] {
            if target == operation_signature(candidate_op, &variables, &variables) {
                return push_gate(slots, candidate_op, variables);
            }
        }
    }
    push_gate(slots, op, inputs)
}

fn sorted_inputs(mut inputs: Vec<Source>) -> Vec<Source> {
    inputs.sort();
    inputs
}

fn push_gate(slots: &mut Vec<Gate>, op: GateOp, inputs: Vec<Source>) -> Source {
    let slot = slots.len();
    slots.push(Gate {
        op,
        inputs: if op.is_commutative() {
            sorted_inputs(inputs)
        } else {
            inputs
        },
    });
    Source::Gate { slot }
}

fn registered_control_with_all_rewrite_sites(
    operand_bits: usize,
    factor_sites: &BTreeSet<(usize, usize)>,
    sum_outer_operations: &BTreeMap<(usize, usize), GateOp>,
    joint_full_adder: Option<&joint_full_adder::JfaGadget>,
) -> Result<(Candidate, Vec<CarryCell>), String> {
    let slot_limit = gate_slots(operand_bits)?;
    if factor_sites
        .iter()
        .any(|&(row, column)| row == 0 || row >= operand_bits || column >= operand_bits)
    {
        return Err("high-carry factorization site range".to_owned());
    }
    if sum_outer_operations
        .iter()
        .any(|(&(row, column), operation)| {
            row == 0
                || row >= operand_bits
                || column >= operand_bits
                || !matches!(operation, GateOp::Xor2 | GateOp::And2)
        })
    {
        return Err("binary-factor role rewrite site or operation".to_owned());
    }
    if let Some(gadget) = joint_full_adder {
        if operand_bits < 3
            || factor_sites.contains(&(1, 1))
            || sum_outer_operations.contains_key(&(1, 1))
        {
            return Err("joint full-adder rewrite site conflict".to_owned());
        }
        gadget
            .validate()
            .map_err(|error| format!("joint full-adder: {error}"))?;
    }
    let left = (0..operand_bits)
        .map(|index| Source::Input { index })
        .collect::<Vec<_>>();
    let right = (0..operand_bits)
        .map(|index| Source::Input {
            index: operand_bits + index,
        })
        .collect::<Vec<_>>();
    let mut slots = Vec::with_capacity(slot_limit);
    let mut partials = vec![vec![Source::False; operand_bits]; operand_bits];
    for row in 0..operand_bits {
        for column in 0..operand_bits {
            partials[row][column] = push_gate(
                &mut slots,
                GateOp::And2,
                vec![left[column].clone(), right[row].clone()],
            );
        }
    }
    let mut accumulated = vec![Source::False; 2 * operand_bits];
    accumulated[..operand_bits].clone_from_slice(&partials[0]);
    let mut carry_cells = Vec::with_capacity(operand_bits.saturating_mul(operand_bits - 1));
    let mut applied_factor_sites = 0usize;
    let mut applied_sum_rewrites = 0usize;
    let mut applied_joint_full_adders = 0usize;
    for row in 1..operand_bits {
        let mut carry = Source::False;
        for column in 0..operand_bits {
            let position = row + column;
            let accumulated_input = accumulated[position].clone();
            let partial = partials[row][column].clone();
            let incoming_carry = carry.clone();
            let inputs = vec![
                accumulated_input.clone(),
                partial.clone(),
                incoming_carry.clone(),
            ];
            let joint = (row == 1 && column == 1)
                .then_some(joint_full_adder)
                .flatten();
            let (sum, next_carry, factorized) = if let Some(gadget) = joint {
                applied_joint_full_adders += 1;
                let (sum, carry) = joint_full_adder::emit_gadget(
                    &mut slots,
                    gadget,
                    accumulated_input.clone(),
                    partial.clone(),
                    incoming_carry.clone(),
                )?;
                (sum, carry, false)
            } else {
                let sum = if let Some(&outer_operation) = sum_outer_operations.get(&(row, column)) {
                    applied_sum_rewrites += 1;
                    let inner = push_gate(
                        &mut slots,
                        GateOp::Xor2,
                        vec![partial.clone(), incoming_carry.clone()],
                    );
                    push_gate(
                        &mut slots,
                        outer_operation,
                        vec![accumulated_input.clone(), inner],
                    )
                } else {
                    push_gate(&mut slots, GateOp::Xor3, inputs.clone())
                };
                let factorized = factor_sites.contains(&(row, column));
                let carry = if factorized {
                    applied_factor_sites += 1;
                    let either = push_gate(
                        &mut slots,
                        GateOp::Or2,
                        vec![accumulated_input.clone(), incoming_carry.clone()],
                    );
                    push_gate(&mut slots, GateOp::And2, vec![partial.clone(), either])
                } else {
                    push_gate(&mut slots, GateOp::Maj3, inputs)
                };
                (sum, carry, factorized)
            };
            carry = next_carry;
            carry_cells.push(CarryCell {
                row,
                column,
                accumulated: accumulated_input,
                partial,
                incoming_carry,
                factorized,
            });
            accumulated[position] = sum;
        }
        accumulated[row + operand_bits] = carry;
    }
    if applied_factor_sites != factor_sites.len() {
        return Err("high-carry factorization site was not applied".to_owned());
    }
    if applied_sum_rewrites != sum_outer_operations.len() {
        return Err("binary-factor role rewrite was not applied".to_owned());
    }
    if applied_joint_full_adders != usize::from(joint_full_adder.is_some()) {
        return Err("joint full-adder rewrite was not applied".to_owned());
    }
    if slots.len() > slot_limit {
        return Err("registered control exceeds BTMS1 slot cap".to_owned());
    }
    while slots.len() < slot_limit {
        slots.push(Gate {
            op: GateOp::Const0,
            inputs: Vec::new(),
        });
    }
    if slots.len() != slot_limit {
        return Err("registered control exceeds BTMS1 slot cap".to_owned());
    }
    let mut candidate = Candidate {
        schema: CANDIDATE_SCHEMA.into(),
        operand_bits,
        slots,
        outputs: accumulated,
        shared_order: Vec::new(),
        constrained_assignments: initial_assignments(operand_bits)?,
        cnf_sha256: None,
        model_literals: Vec::new(),
    };
    let graph = candidate.shared_graph()?;
    candidate.shared_order = eliminate_best_of(&graph, Heuristic::MinFill, 64).order;
    candidate.validate()?;
    Ok((candidate, carry_cells))
}

fn registered_control_with_rewrite_sites(
    operand_bits: usize,
    factor_sites: &BTreeSet<(usize, usize)>,
    sum_outer_operations: &BTreeMap<(usize, usize), GateOp>,
) -> Result<(Candidate, Vec<CarryCell>), String> {
    registered_control_with_all_rewrite_sites(
        operand_bits,
        factor_sites,
        sum_outer_operations,
        None,
    )
}

fn registered_joint_full_adder_control(
    operand_bits: usize,
    gadget: &joint_full_adder::JfaGadget,
) -> Result<Candidate, String> {
    registered_control_with_all_rewrite_sites(
        operand_bits,
        &BTreeSet::new(),
        &BTreeMap::new(),
        Some(gadget),
    )
    .map(|(candidate, _)| candidate)
}

fn registered_control_with_factor_sites(
    operand_bits: usize,
    factor_sites: &BTreeSet<(usize, usize)>,
) -> Result<(Candidate, Vec<CarryCell>), String> {
    registered_control_with_rewrite_sites(operand_bits, factor_sites, &BTreeMap::new())
}

fn registered_role_transfer_control(
    operand_bits: usize,
    outer_operation: GateOp,
) -> Result<Candidate, String> {
    if operand_bits < 3 {
        return Err("binary-factor role transfer requires operand bits >= 3".to_owned());
    }
    let rewrites = [((1usize, 1usize), outer_operation)]
        .into_iter()
        .collect::<BTreeMap<_, _>>();
    registered_control_with_rewrite_sites(operand_bits, &BTreeSet::new(), &rewrites)
        .map(|(candidate, _)| candidate)
}

fn registered_control(operand_bits: usize) -> Result<Candidate, String> {
    registered_control_with_factor_sites(operand_bits, &BTreeSet::new())
        .map(|(candidate, _)| candidate)
}

fn registered_high_carry_control(
    operand_bits: usize,
) -> Result<(Candidate, Vec<CarryCell>), String> {
    let factor_sites = (1..operand_bits)
        .map(|row| (row, operand_bits - 1))
        .collect::<BTreeSet<_>>();
    registered_control_with_factor_sites(operand_bits, &factor_sites)
}

fn panel_configurations() -> Vec<PanelConfiguration> {
    let mut configurations = Vec::with_capacity(163);

    for first in 0..4usize {
        for second in 0..4usize {
            for third in 0..4usize {
                let states = [first, second, third];
                let xor_rewrites = states
                    .iter()
                    .enumerate()
                    .filter_map(|(site, state)| {
                        (*state > 0).then(|| PanelXorRewrite {
                            site,
                            pair: PanelPairChoice::ALL[*state - 1],
                        })
                    })
                    .collect::<Vec<_>>();
                let label = if xor_rewrites.is_empty() {
                    "BASELINE".to_owned()
                } else {
                    xor_rewrites
                        .iter()
                        .map(|rewrite| format!("X{}={}", rewrite.site, rewrite.pair.label()))
                        .collect::<Vec<_>>()
                        .join("+")
                };
                configurations.push(PanelConfiguration {
                    index: configurations.len(),
                    label,
                    added_gates: xor_rewrites.len(),
                    xor_rewrites,
                    majority_rewrite: None,
                });
            }
        }
    }

    for majority_site in 0..3usize {
        for majority_pair in PanelPairChoice::ALL {
            for xor_option in 0..10usize {
                let xor_rewrites = if xor_option == 0 {
                    Vec::new()
                } else {
                    vec![PanelXorRewrite {
                        site: (xor_option - 1) / 3,
                        pair: PanelPairChoice::ALL[(xor_option - 1) % 3],
                    }]
                };
                let majority_rewrite = PanelMajorityRewrite {
                    site: majority_site,
                    template: PanelMajorityTemplate::Mux,
                    association: majority_pair,
                };
                let mut label = format!("M{majority_site}={}", majority_pair.label());
                if let Some(rewrite) = xor_rewrites.first() {
                    label.push_str(&format!("+X{}={}", rewrite.site, rewrite.pair.label()));
                }
                configurations.push(PanelConfiguration {
                    index: configurations.len(),
                    label,
                    added_gates: 3 + xor_rewrites.len(),
                    xor_rewrites,
                    majority_rewrite: Some(majority_rewrite),
                });
            }
        }
    }

    for majority_site in 0..3usize {
        for association in PanelPairChoice::ALL {
            configurations.push(PanelConfiguration {
                index: configurations.len(),
                label: format!("S{majority_site}={}", association.label()),
                xor_rewrites: Vec::new(),
                majority_rewrite: Some(PanelMajorityRewrite {
                    site: majority_site,
                    template: PanelMajorityTemplate::SumOfProducts,
                    association,
                }),
                added_gates: 4,
            });
        }
    }

    debug_assert_eq!(configurations.len(), 163);
    configurations
}

fn panel_truth_controls() -> (PanelXorTruthControl, Vec<PanelTemplateTruthControl>) {
    let mut xor_failures = 0usize;
    let mut mux_failures = 0usize;
    let mut sum_of_products_failures = 0usize;
    for pair in PanelPairChoice::ALL {
        let ((left, right), remaining) = pair.indices();
        for assignment in 0..8usize {
            let inputs = [
                assignment & 1 != 0,
                assignment & 2 != 0,
                assignment & 4 != 0,
            ];
            let xor_expected = inputs[0] ^ inputs[1] ^ inputs[2];
            let xor_actual = (inputs[left] ^ inputs[right]) ^ inputs[remaining];
            xor_failures += usize::from(xor_actual != xor_expected);

            let majority_expected = inputs.iter().filter(|value| **value).count() >= 2;
            let pair_xor = inputs[left] ^ inputs[right];
            let pair_and = inputs[left] & inputs[right];
            let mux_actual = pair_and | (inputs[remaining] & pair_xor);
            mux_failures += usize::from(mux_actual != majority_expected);

            let products = [
                inputs[0] & inputs[1],
                inputs[0] & inputs[2],
                inputs[1] & inputs[2],
            ];
            let sum_of_products_actual = (products[left] | products[right]) | products[remaining];
            sum_of_products_failures += usize::from(sum_of_products_actual != majority_expected);
        }
    }
    (
        PanelXorTruthControl {
            template: "XOR_ASSOCIATION",
            instances: 3,
            assignments_per_instance: 8,
            failures: xor_failures,
        },
        vec![
            PanelTemplateTruthControl {
                template: PanelMajorityTemplate::Mux,
                instances: 3,
                assignments_per_instance: 8,
                failures: mux_failures,
            },
            PanelTemplateTruthControl {
                template: PanelMajorityTemplate::SumOfProducts,
                instances: 3,
                assignments_per_instance: 8,
                failures: sum_of_products_failures,
            },
        ],
    )
}

fn panel_baseline() -> Result<PanelBaseline, String> {
    let raw = registered_control(3)?;
    let (candidate, _) = raw.semantic_normalization()?;
    if candidate.slots.len() != 25 {
        return Err("binary-factor panel slot limit".to_owned());
    }
    let core_slots = candidate
        .slots
        .iter()
        .position(|gate| gate.op.is_constant())
        .unwrap_or(candidate.slots.len());
    if core_slots != 21
        || candidate.slots[..core_slots]
            .iter()
            .any(|gate| gate.op.is_constant())
        || candidate.slots[core_slots..]
            .iter()
            .any(|gate| gate.op != GateOp::Const0 || !gate.inputs.is_empty())
    {
        return Err("binary-factor panel canonical padding".to_owned());
    }
    let xor_sites = candidate.slots[..core_slots]
        .iter()
        .enumerate()
        .filter_map(|(slot, gate)| (gate.op == GateOp::Xor3).then_some(slot))
        .collect::<Vec<_>>();
    let majority_sites = candidate.slots[..core_slots]
        .iter()
        .enumerate()
        .filter_map(|(slot, gate)| (gate.op == GateOp::Maj3).then_some(slot))
        .collect::<Vec<_>>();
    if xor_sites.len() != 3 || majority_sites.len() != 3 {
        return Err("binary-factor panel ternary site count".to_owned());
    }
    if candidate
        .slots
        .iter()
        .filter(|gate| !gate.op.is_constant())
        .count()
        != 21
    {
        return Err("binary-factor panel live gate count".to_owned());
    }
    candidate.validate()?;
    if candidate.first_counterexample()?.is_some() {
        return Err("binary-factor panel baseline multiplication".to_owned());
    }
    Ok(PanelBaseline {
        candidate,
        core_slots,
        xor_sites,
        majority_sites,
    })
}

fn panel_pair_sources(
    inputs: &[Source],
    pair: PanelPairChoice,
) -> Result<(Source, Source, Source), String> {
    if inputs.len() != 3 {
        return Err("binary-factor panel ternary input count".to_owned());
    }
    let ((left, right), remaining) = pair.indices();
    Ok((
        inputs[left].clone(),
        inputs[right].clone(),
        inputs[remaining].clone(),
    ))
}

fn emit_panel_xor(
    slots: &mut Vec<Gate>,
    inputs: &[Source],
    pair: PanelPairChoice,
) -> Result<Source, String> {
    let (left, right, remaining) = panel_pair_sources(inputs, pair)?;
    let inner = push_gate(slots, GateOp::Xor2, vec![left, right]);
    Ok(push_gate(slots, GateOp::Xor2, vec![inner, remaining]))
}

fn emit_panel_mux_majority(
    slots: &mut Vec<Gate>,
    inputs: &[Source],
    pair: PanelPairChoice,
) -> Result<Source, String> {
    let (left, right, remaining) = panel_pair_sources(inputs, pair)?;
    let pair_xor = push_gate(slots, GateOp::Xor2, vec![left.clone(), right.clone()]);
    let pair_and = push_gate(slots, GateOp::And2, vec![left, right]);
    let selected = push_gate(slots, GateOp::And2, vec![remaining, pair_xor]);
    Ok(push_gate(slots, GateOp::Or2, vec![pair_and, selected]))
}

fn emit_panel_sum_of_products_majority(
    slots: &mut Vec<Gate>,
    inputs: &[Source],
    association: PanelPairChoice,
) -> Result<Source, String> {
    if inputs.len() != 3 {
        return Err("binary-factor panel ternary input count".to_owned());
    }
    let products = [
        push_gate(
            slots,
            GateOp::And2,
            vec![inputs[0].clone(), inputs[1].clone()],
        ),
        push_gate(
            slots,
            GateOp::And2,
            vec![inputs[0].clone(), inputs[2].clone()],
        ),
        push_gate(
            slots,
            GateOp::And2,
            vec![inputs[1].clone(), inputs[2].clone()],
        ),
    ];
    let ((left, right), remaining) = association.indices();
    let inner = push_gate(
        slots,
        GateOp::Or2,
        vec![products[left].clone(), products[right].clone()],
    );
    Ok(push_gate(
        slots,
        GateOp::Or2,
        vec![inner, products[remaining].clone()],
    ))
}

fn panel_output_slot(source: &Source) -> Result<usize, String> {
    match source {
        Source::Gate { slot } => Ok(*slot),
        _ => Err("binary-factor panel replacement output".to_owned()),
    }
}

fn build_panel_candidate(
    baseline: &PanelBaseline,
    configuration: &PanelConfiguration,
) -> Result<BuiltPanelCandidate, String> {
    let mut xor_by_slot = BTreeMap::new();
    for rewrite in &configuration.xor_rewrites {
        let original_slot = *baseline
            .xor_sites
            .get(rewrite.site)
            .ok_or_else(|| "binary-factor panel XOR site range".to_owned())?;
        if xor_by_slot.insert(original_slot, rewrite.pair).is_some() {
            return Err("binary-factor panel duplicate XOR site".to_owned());
        }
    }
    let majority_by_slot = configuration
        .majority_rewrite
        .as_ref()
        .map(|rewrite| {
            baseline
                .majority_sites
                .get(rewrite.site)
                .copied()
                .ok_or_else(|| "binary-factor panel majority site range".to_owned())
                .map(|slot| (slot, rewrite))
        })
        .transpose()?;

    let slot_limit = gate_slots(3)?;
    let mut slots = Vec::with_capacity(slot_limit);
    let mut replacements = Vec::with_capacity(baseline.core_slots);
    let mut applied_rewrites = Vec::new();
    for (original_slot, gate) in baseline.candidate.slots[..baseline.core_slots]
        .iter()
        .enumerate()
    {
        let inputs = gate
            .inputs
            .iter()
            .map(|source| remap_gate_source(source, &replacements))
            .collect::<Result<Vec<_>, _>>()?;
        let replacement = if let Some(pair) = xor_by_slot.get(&original_slot) {
            if gate.op != GateOp::Xor3 {
                return Err("binary-factor panel XOR rewrite operation".to_owned());
            }
            let output = emit_panel_xor(&mut slots, &inputs, *pair)?;
            applied_rewrites.push(AppliedPanelRewrite {
                template: "XOR_ASSOCIATION",
                output_gate_slot: panel_output_slot(&output)?,
            });
            output
        } else if let Some((majority_slot, rewrite)) = majority_by_slot {
            if majority_slot == original_slot {
                if gate.op != GateOp::Maj3 {
                    return Err("binary-factor panel majority rewrite operation".to_owned());
                }
                let (template, output) = match rewrite.template {
                    PanelMajorityTemplate::Mux => (
                        "MAJORITY_MUX",
                        emit_panel_mux_majority(&mut slots, &inputs, rewrite.association)?,
                    ),
                    PanelMajorityTemplate::SumOfProducts => (
                        "MAJORITY_SUM_OF_PRODUCTS",
                        emit_panel_sum_of_products_majority(
                            &mut slots,
                            &inputs,
                            rewrite.association,
                        )?,
                    ),
                };
                applied_rewrites.push(AppliedPanelRewrite {
                    template,
                    output_gate_slot: panel_output_slot(&output)?,
                });
                output
            } else {
                push_gate(&mut slots, gate.op, inputs)
            }
        } else {
            push_gate(&mut slots, gate.op, inputs)
        };
        replacements.push(replacement);
    }
    let outputs = baseline
        .candidate
        .outputs
        .iter()
        .map(|source| remap_gate_source(source, &replacements))
        .collect::<Result<Vec<_>, _>>()?;
    let added_gates = slots
        .len()
        .checked_sub(baseline.core_slots)
        .ok_or_else(|| "binary-factor panel gate accounting".to_owned())?;
    if added_gates != configuration.added_gates || slots.len() > slot_limit {
        return Err("binary-factor panel added-gate budget".to_owned());
    }
    while slots.len() < slot_limit {
        slots.push(Gate {
            op: GateOp::Const0,
            inputs: Vec::new(),
        });
    }
    let mut candidate = Candidate {
        schema: CANDIDATE_SCHEMA.into(),
        operand_bits: 3,
        slots,
        outputs,
        shared_order: Vec::new(),
        constrained_assignments: baseline.candidate.constrained_assignments.clone(),
        cnf_sha256: None,
        model_literals: Vec::new(),
    };
    let graph = candidate.shared_graph()?;
    candidate.shared_order = best_shared_order(&graph);
    candidate.validate()?;
    Ok(BuiltPanelCandidate {
        candidate,
        applied_rewrites,
    })
}

fn panel_candidate_bytes(candidate: &Candidate) -> Result<Vec<u8>, String> {
    serde_json::to_vec_pretty(candidate).map_err(|error| error.to_string())
}

fn panel_score_label(candidate: &StrictReport, baseline: &StrictReport) -> &'static str {
    match compare_strict_costs(candidate, baseline) {
        Ordering::Less => "BETTER",
        Ordering::Equal => "EQUAL",
        Ordering::Greater => "WORSE",
    }
}

fn panel_mutation_evidence(
    baseline: &PanelBaseline,
    configurations: &[PanelConfiguration],
) -> Result<Vec<PanelMutationEvidence>, String> {
    let fixed = [
        (
            "XOR_ASSOCIATION",
            configurations.iter().find(|configuration| {
                configuration.majority_rewrite.is_none() && configuration.xor_rewrites.len() == 1
            }),
            "mutations/xor-association-mutant.json",
        ),
        (
            "MAJORITY_MUX",
            configurations.iter().find(|configuration| {
                configuration.xor_rewrites.is_empty()
                    && matches!(
                        configuration.majority_rewrite,
                        Some(PanelMajorityRewrite {
                            template: PanelMajorityTemplate::Mux,
                            ..
                        })
                    )
            }),
            "mutations/majority-mux-mutant.json",
        ),
        (
            "MAJORITY_SUM_OF_PRODUCTS",
            configurations.iter().find(|configuration| {
                configuration.xor_rewrites.is_empty()
                    && matches!(
                        configuration.majority_rewrite,
                        Some(PanelMajorityRewrite {
                            template: PanelMajorityTemplate::SumOfProducts,
                            ..
                        })
                    )
            }),
            "mutations/majority-sum-of-products-mutant.json",
        ),
    ];
    let mut evidence = Vec::with_capacity(fixed.len());
    for (template, configuration, artifact) in fixed {
        let configuration = configuration
            .ok_or_else(|| "binary-factor panel fixed mutation configuration".to_owned())?;
        let built = build_panel_candidate(baseline, configuration)?;
        let applied = built
            .applied_rewrites
            .iter()
            .find(|rewrite| rewrite.template == template)
            .ok_or_else(|| "binary-factor panel mutation rewrite output".to_owned())?;
        let mut mutant = built.candidate.clone();
        let gate = mutant
            .slots
            .get_mut(applied.output_gate_slot)
            .ok_or_else(|| "binary-factor panel mutation gate range".to_owned())?;
        let original_op = gate.op;
        if !matches!(original_op, GateOp::Xor2 | GateOp::Or2) || gate.inputs.len() != 2 {
            return Err("binary-factor panel mutation gate shape".to_owned());
        }
        gate.op = GateOp::And2;
        mutant.validate()?;
        let first_counterexample = mutant
            .first_counterexample()?
            .ok_or_else(|| "binary-factor panel mutation not detected".to_owned())?;
        let source_candidate_sha256 = hex_digest(&panel_candidate_bytes(&built.candidate)?);
        let mutant_candidate_sha256 = hex_digest(&panel_candidate_bytes(&mutant)?);
        evidence.push(PanelMutationEvidence {
            control: PanelMutationControl {
                template,
                configuration_index: configuration.index,
                output_gate_slot: applied.output_gate_slot,
                original_op,
                mutant_op: GateOp::And2,
                source_candidate_sha256,
                mutant_candidate_sha256,
                first_counterexample,
                detected: true,
                artifact: artifact.to_owned(),
            },
            mutant,
        });
    }
    Ok(evidence)
}

fn record_implication_violation(audit: &mut ImplicationAudit, assignment: u64, failed: bool) {
    if failed {
        audit.violations += 1;
        audit.first_violation_assignment.get_or_insert(assignment);
    }
}

fn high_carry_site_audit(
    candidate: &Candidate,
    site: &CarryCell,
) -> Result<HighCarrySiteAudit, String> {
    if !site.factorized || site.column + 1 != candidate.operand_bits {
        return Err("high-carry audit received a non-final factorization site".to_owned());
    }
    let exhaustive_assignments = 1u64 << (2 * candidate.operand_bits);
    let top_operand = Source::Input {
        index: candidate.operand_bits - 1,
    };
    let row_operand = Source::Input {
        index: candidate.operand_bits + site.row,
    };
    let mut accumulated_implies_top_operand = ImplicationAudit {
        violations: 0,
        first_violation_assignment: None,
    };
    let mut incoming_carry_implies_row_operand = ImplicationAudit {
        violations: 0,
        first_violation_assignment: None,
    };
    let mut accumulated_and_carry_implies_partial = ImplicationAudit {
        violations: 0,
        first_violation_assignment: None,
    };

    for assignment in 0..exhaustive_assignments {
        let signals = candidate.evaluate_all_signals(assignment)?;
        let value = |source: &Source| {
            signals
                .get(source.signal_id(candidate.operand_bits))
                .copied()
                .ok_or_else(|| "high-carry audit signal range".to_owned())
        };
        let accumulated = value(&site.accumulated)?;
        let partial = value(&site.partial)?;
        let incoming_carry = value(&site.incoming_carry)?;
        record_implication_violation(
            &mut accumulated_implies_top_operand,
            assignment,
            accumulated && !value(&top_operand)?,
        );
        record_implication_violation(
            &mut incoming_carry_implies_row_operand,
            assignment,
            incoming_carry && !value(&row_operand)?,
        );
        record_implication_violation(
            &mut accumulated_and_carry_implies_partial,
            assignment,
            accumulated && incoming_carry && !partial,
        );
    }

    Ok(HighCarrySiteAudit {
        row: site.row,
        column: site.column,
        accumulated: site.accumulated.clone(),
        partial: site.partial.clone(),
        incoming_carry: site.incoming_carry.clone(),
        exhaustive_assignments,
        accumulated_implies_top_operand,
        incoming_carry_implies_row_operand,
        accumulated_and_carry_implies_partial,
    })
}

fn guard_truth_table_control() -> GuardTruthTableControl {
    let mut guarded_assignments = 0usize;
    let mut guarded_identity_failures = 0usize;
    let mut forbidden_assignments = 0usize;
    let mut forbidden_difference_detected = false;
    for assignment in 0..8usize {
        let x = assignment & 1 != 0;
        let h = assignment & 2 != 0;
        let d = assignment & 4 != 0;
        let majority = GateOp::Maj3.evaluate(&[x, h, d]);
        let factorized = h & (x | d);
        if !x || !d || h {
            guarded_assignments += 1;
            guarded_identity_failures += usize::from(majority != factorized);
        } else {
            forbidden_assignments += 1;
            forbidden_difference_detected |= majority != factorized;
        }
    }
    GuardTruthTableControl {
        assignments: 8,
        guarded_assignments,
        guarded_identity_failures,
        forbidden_assignments,
        forbidden_difference_detected,
    }
}

fn first_nonfinal_invariant_violation(
    candidate: &Candidate,
    carry_cells: &[CarryCell],
) -> Result<Option<(usize, usize, u64)>, String> {
    let assignments = 1u64 << (2 * candidate.operand_bits);
    for site in carry_cells
        .iter()
        .filter(|site| site.column + 1 < candidate.operand_bits)
    {
        for assignment in 0..assignments {
            let signals = candidate.evaluate_all_signals(assignment)?;
            let value = |source: &Source| {
                signals
                    .get(source.signal_id(candidate.operand_bits))
                    .copied()
                    .ok_or_else(|| "high-carry mutation signal range".to_owned())
            };
            if value(&site.accumulated)? && value(&site.incoming_carry)? && !value(&site.partial)? {
                return Ok(Some((site.row, site.column, assignment)));
            }
        }
    }
    Ok(None)
}

fn high_carry_mutation_control(
    operand_bits: usize,
    raw_baseline: &Candidate,
    baseline: &Candidate,
    carry_cells: &[CarryCell],
) -> Result<HighCarryMutationControl, String> {
    if operand_bits == 2 {
        let truth_control = guard_truth_table_control();
        return Ok(HighCarryMutationControl {
            kind: "FORBIDDEN_TRIPLE",
            row: None,
            column: None,
            invariant_witness_assignment: None,
            first_semantic_difference: None,
            detected: truth_control.forbidden_assignments == 1
                && truth_control.forbidden_difference_detected,
        });
    }
    let (row, column, invariant_witness_assignment) =
        first_nonfinal_invariant_violation(raw_baseline, carry_cells)?
            .ok_or_else(|| "no non-final high-carry invariant violation".to_owned())?;
    let factor_sites = BTreeSet::from([(row, column)]);
    let (raw_mutant, _) = registered_control_with_factor_sites(operand_bits, &factor_sites)?;
    let (mutant, _) = raw_mutant.semantic_normalization()?;
    let first_semantic_difference = baseline.first_semantic_difference(&mutant)?;
    let detected = first_semantic_difference.is_some();
    Ok(HighCarryMutationControl {
        kind: "NONFINAL_SITE",
        row: Some(row),
        column: Some(column),
        invariant_witness_assignment: Some(invariant_witness_assignment),
        first_semantic_difference,
        detected,
    })
}

fn app_error(message: impl Into<String>) -> Box<dyn std::error::Error> {
    Box::new(std::io::Error::new(
        std::io::ErrorKind::InvalidData,
        message.into(),
    ))
}

fn hex_bytes(bytes: &[u8]) -> String {
    let mut out = String::with_capacity(64);
    for byte in bytes {
        use std::fmt::Write;
        write!(&mut out, "{byte:02x}").expect("writing to String cannot fail");
    }
    out
}

fn hex_digest(bytes: &[u8]) -> String {
    hex_bytes(&Sha256::digest(bytes))
}

fn truth_signature_digest(signature: &[u64]) -> String {
    let mut bytes = Vec::with_capacity(signature.len() * 8);
    for word in signature {
        bytes.extend_from_slice(&word.to_le_bytes());
    }
    hex_digest(&bytes)
}

type Lit = i32;

#[derive(Clone, Debug)]
struct Cnf {
    names: Vec<String>,
    clauses: Vec<Vec<Lit>>,
}

impl Cnf {
    fn new() -> Self {
        Self {
            names: Vec::new(),
            clauses: Vec::new(),
        }
    }

    fn variable(&mut self, name: impl Into<String>) -> Lit {
        self.names.push(name.into());
        i32::try_from(self.names.len()).expect("BTMS1 variable count fits i32")
    }

    fn clause(&mut self, clause: impl Into<Vec<Lit>>) {
        let clause = clause.into();
        assert!(!clause.is_empty());
        assert!(clause.iter().all(|literal| *literal != 0));
        self.clauses.push(clause);
    }

    fn exactly_one(&mut self, literals: &[Lit]) {
        assert!(!literals.is_empty());
        self.clause(literals.to_vec());
        for left in 0..literals.len() {
            for right in left + 1..literals.len() {
                self.clause(vec![-literals[left], -literals[right]]);
            }
        }
    }

    fn at_most(&mut self, literals: &[Lit], bound: usize, label: &str) {
        if bound >= literals.len() {
            return;
        }
        if bound == 0 {
            for &literal in literals {
                self.clause(vec![-literal]);
            }
            return;
        }
        let mut counters = Vec::with_capacity(literals.len());
        for row in 0..literals.len() {
            let mut values = Vec::with_capacity(bound);
            for column in 0..bound {
                values.push(self.variable(format!("card/{label}/{row}/{column}")));
            }
            counters.push(values);
        }
        for (row, &literal) in literals.iter().enumerate() {
            self.clause(vec![-literal, counters[row][0]]);
            if row == 0 {
                continue;
            }
            for column in 0..bound {
                self.clause(vec![-counters[row - 1][column], counters[row][column]]);
            }
            for column in 1..bound {
                self.clause(vec![
                    -literal,
                    -counters[row - 1][column - 1],
                    counters[row][column],
                ]);
            }
            self.clause(vec![-literal, -counters[row - 1][bound - 1]]);
        }
    }

    fn render(&self) -> Vec<u8> {
        let mut text = String::new();
        use std::fmt::Write;
        writeln!(
            &mut text,
            "p cnf {} {}",
            self.names.len(),
            self.clauses.len()
        )
        .expect("writing to String cannot fail");
        for clause in &self.clauses {
            for literal in clause {
                write!(&mut text, "{literal} ").expect("writing to String cannot fail");
            }
            writeln!(&mut text, "0").expect("writing to String cannot fail");
        }
        text.into_bytes()
    }

    fn satisfied_by(&self, model: &SatModel) -> bool {
        self.clauses.iter().all(|clause| {
            clause
                .iter()
                .any(|literal| model.literal(*literal) == Some(true))
        })
    }
}

#[derive(Clone, Debug, Serialize)]
struct FormulaManifest {
    schema: &'static str,
    operand_bits: usize,
    width_bound: usize,
    constrained_assignments: Vec<u64>,
    variables: usize,
    clauses: usize,
    cnf_sha256: String,
    variable_names: Vec<String>,
}

#[derive(Clone, Debug)]
struct EncodedFormula {
    operand_bits: usize,
    width_bound: usize,
    samples: Vec<u64>,
    cnf: Cnf,
    op: Vec<Vec<Lit>>,
    selectors: Vec<Vec<Vec<Lit>>>,
    outputs: Vec<Vec<Lit>>,
    order: Vec<Vec<Lit>>,
}

#[derive(Clone, Copy)]
enum FormulaValue {
    Constant(bool),
    Variable(Lit),
}

fn pair_variable(matrix: &[Vec<Lit>], left: usize, right: usize) -> Lit {
    assert_ne!(left, right);
    matrix[left][right]
}

fn before_literal(order: &[Vec<Lit>], left: usize, right: usize) -> Lit {
    assert_ne!(left, right);
    if left < right {
        order[left][right]
    } else {
        -order[left][right]
    }
}

fn formula_source_value(
    operand_bits: usize,
    sample: u64,
    source: usize,
    simulation: &[Lit],
) -> FormulaValue {
    let first_gate = 2 + 2 * operand_bits;
    match source {
        0 => FormulaValue::Constant(false),
        1 => FormulaValue::Constant(true),
        _ if source < first_gate => FormulaValue::Constant(sample & (1u64 << (source - 2)) != 0),
        _ => FormulaValue::Variable(simulation[source - first_gate]),
    }
}

fn imply_equal(cnf: &mut Cnf, selector: Lit, target: Lit, source: FormulaValue) {
    match source {
        FormulaValue::Constant(false) => cnf.clause(vec![-selector, -target]),
        FormulaValue::Constant(true) => cnf.clause(vec![-selector, target]),
        FormulaValue::Variable(source) => {
            cnf.clause(vec![-selector, -target, source]);
            cnf.clause(vec![-selector, target, -source]);
        }
    }
}

fn imply_expected(cnf: &mut Cnf, selector: Lit, source: FormulaValue, expected: bool) {
    match source {
        FormulaValue::Constant(value) => {
            if value != expected {
                cnf.clause(vec![-selector]);
            }
        }
        FormulaValue::Variable(value) => {
            cnf.clause(vec![-selector, if expected { value } else { -value }]);
        }
    }
}

impl EncodedFormula {
    fn build(
        operand_bits: usize,
        width_bound: usize,
        mut samples: Vec<u64>,
    ) -> Result<Self, String> {
        let slots = gate_slots(operand_bits)?;
        let variables = signal_count(operand_bits)?;
        if width_bound >= variables {
            return Err("width bound must be below signal count".to_owned());
        }
        let assignment_limit = 1u64 << (2 * operand_bits);
        samples.sort_unstable();
        samples.dedup();
        if samples.is_empty() || samples.iter().any(|&sample| sample >= assignment_limit) {
            return Err("formula sample set".to_owned());
        }

        let first_gate = 2 + 2 * operand_bits;
        let mut cnf = Cnf::new();
        let mut op = Vec::with_capacity(slots);
        let mut selectors = Vec::with_capacity(slots);
        for slot in 0..slots {
            let operations = GateOp::ALL
                .iter()
                .map(|operation| cnf.variable(format!("slot/{slot}/op/{}", operation.name())))
                .collect::<Vec<_>>();
            cnf.exactly_one(&operations);
            op.push(operations);

            let sources = first_gate + slot;
            let mut ports = Vec::with_capacity(3);
            for port in 0..3 {
                let choices = (0..sources)
                    .map(|source| cnf.variable(format!("slot/{slot}/port/{port}/source/{source}")))
                    .collect::<Vec<_>>();
                cnf.exactly_one(&choices);
                ports.push(choices);
            }
            selectors.push(ports);
        }

        let mut outputs = Vec::with_capacity(2 * operand_bits);
        for bit in 0..2 * operand_bits {
            let choices = (0..variables)
                .map(|source| cnf.variable(format!("output/{bit}/source/{source}")))
                .collect::<Vec<_>>();
            cnf.exactly_one(&choices);
            outputs.push(choices);
        }

        for slot in 0..slots {
            for (operation_index, operation) in GateOp::ALL.iter().copied().enumerate() {
                let operation_literal = op[slot][operation_index];
                for port in operation.arity()..3 {
                    cnf.clause(vec![-operation_literal, selectors[slot][port][0]]);
                }
                if operation.is_commutative() {
                    for left_port in 0..operation.arity() {
                        for right_port in left_port + 1..operation.arity() {
                            for left_source in 0..selectors[slot][left_port].len() {
                                for right_source in 0..left_source {
                                    cnf.clause(vec![
                                        -operation_literal,
                                        -selectors[slot][left_port][left_source],
                                        -selectors[slot][right_port][right_source],
                                    ]);
                                }
                            }
                        }
                    }
                }
            }
        }

        for slot in 0..slots {
            let source = first_gate + slot;
            let mut references = Vec::new();
            for choices in &outputs {
                references.push(choices[source]);
            }
            for later in slot + 1..slots {
                for port in 0..3 {
                    references.push(selectors[later][port][source]);
                }
            }
            let mut clause = vec![
                op[slot][GateOp::Const0 as usize],
                op[slot][GateOp::Const1 as usize],
            ];
            clause.extend(references);
            cnf.clause(clause);
        }

        for (sample_index, &sample) in samples.iter().enumerate() {
            let simulation = (0..slots)
                .map(|slot| cnf.variable(format!("sample/{sample_index}/slot/{slot}/value")))
                .collect::<Vec<_>>();
            let mut port_values = Vec::with_capacity(slots);
            for slot in 0..slots {
                let ports = (0..3)
                    .map(|port| {
                        cnf.variable(format!(
                            "sample/{sample_index}/slot/{slot}/port/{port}/value"
                        ))
                    })
                    .collect::<Vec<_>>();
                for (port, &port_value) in ports.iter().enumerate() {
                    for (source, &selector) in selectors[slot][port].iter().enumerate() {
                        imply_equal(
                            &mut cnf,
                            selector,
                            port_value,
                            formula_source_value(operand_bits, sample, source, &simulation),
                        );
                    }
                }
                port_values.push(ports);
            }
            for slot in 0..slots {
                for (operation_index, operation) in GateOp::ALL.iter().copied().enumerate() {
                    let operation_literal = op[slot][operation_index];
                    let arity = operation.arity();
                    for assignment in 0..(1usize << (arity + 1)) {
                        let input_values = (0..arity)
                            .map(|port| assignment & (1usize << port) != 0)
                            .collect::<Vec<_>>();
                        let output_value = assignment & (1usize << arity) != 0;
                        if operation.evaluate(&input_values) == output_value {
                            continue;
                        }
                        let mut clause = vec![-operation_literal];
                        for (port, &value) in input_values.iter().enumerate() {
                            clause.push(if value {
                                -port_values[slot][port]
                            } else {
                                port_values[slot][port]
                            });
                        }
                        clause.push(if output_value {
                            -simulation[slot]
                        } else {
                            simulation[slot]
                        });
                        cnf.clause(clause);
                    }
                }
            }
            let (left, right) = packed_operands(operand_bits, sample);
            let product = left * right;
            for (bit, choices) in outputs.iter().enumerate() {
                let expected = product & (1u64 << bit) != 0;
                for (source, &selector) in choices.iter().enumerate() {
                    imply_expected(
                        &mut cnf,
                        selector,
                        formula_source_value(operand_bits, sample, source, &simulation),
                        expected,
                    );
                }
            }
        }

        let mut fill = vec![vec![0; variables]; variables];
        let mut order = vec![vec![0; variables]; variables];
        for left in 0..variables {
            for right in left + 1..variables {
                let fill_variable = cnf.variable(format!("width/fill/{left}/{right}"));
                fill[left][right] = fill_variable;
                fill[right][left] = fill_variable;
                let order_variable = cnf.variable(format!("width/before/{left}/{right}"));
                order[left][right] = order_variable;
                order[right][left] = order_variable;
            }
        }

        for slot in 0..slots {
            let output_signal = first_gate + slot;
            for (operation_index, operation) in GateOp::ALL.iter().copied().enumerate() {
                let operation_literal = op[slot][operation_index];
                for port in 0..operation.arity() {
                    for source in 0..selectors[slot][port].len() {
                        cnf.clause(vec![
                            -operation_literal,
                            -selectors[slot][port][source],
                            pair_variable(&fill, source, output_signal),
                        ]);
                    }
                }
                for left_port in 0..operation.arity() {
                    for right_port in left_port + 1..operation.arity() {
                        for left_source in 0..selectors[slot][left_port].len() {
                            for right_source in 0..selectors[slot][right_port].len() {
                                if left_source == right_source {
                                    continue;
                                }
                                cnf.clause(vec![
                                    -operation_literal,
                                    -selectors[slot][left_port][left_source],
                                    -selectors[slot][right_port][right_source],
                                    pair_variable(&fill, left_source, right_source),
                                ]);
                            }
                        }
                    }
                }
            }
        }

        for first in 0..variables {
            for second in first + 1..variables {
                for third in second + 1..variables {
                    let first_second = before_literal(&order, first, second);
                    let second_third = before_literal(&order, second, third);
                    let third_first = before_literal(&order, third, first);
                    cnf.clause(vec![-first_second, -second_third, -third_first]);
                    let first_third = before_literal(&order, first, third);
                    let third_second = before_literal(&order, third, second);
                    let second_first = before_literal(&order, second, first);
                    cnf.clause(vec![-first_third, -third_second, -second_first]);
                }
            }
        }

        for eliminated in 0..variables {
            let others = (0..variables)
                .filter(|&variable| variable != eliminated)
                .collect::<Vec<_>>();
            for left_index in 0..others.len() {
                for right_index in left_index + 1..others.len() {
                    let left = others[left_index];
                    let right = others[right_index];
                    cnf.clause(vec![
                        -pair_variable(&fill, eliminated, left),
                        -pair_variable(&fill, eliminated, right),
                        -before_literal(&order, eliminated, left),
                        -before_literal(&order, eliminated, right),
                        pair_variable(&fill, left, right),
                    ]);
                }
            }
        }

        for eliminated in 0..variables {
            let mut later = Vec::with_capacity(variables - 1);
            for neighbour in 0..variables {
                if neighbour == eliminated {
                    continue;
                }
                let later_variable = cnf.variable(format!("width/later/{eliminated}/{neighbour}"));
                let fill_variable = pair_variable(&fill, eliminated, neighbour);
                let before = before_literal(&order, eliminated, neighbour);
                cnf.clause(vec![-later_variable, fill_variable]);
                cnf.clause(vec![-later_variable, before]);
                cnf.clause(vec![-fill_variable, -before, later_variable]);
                later.push(later_variable);
            }
            cnf.at_most(&later, width_bound, &format!("width/{eliminated}"));
        }

        Ok(Self {
            operand_bits,
            width_bound,
            samples,
            cnf,
            op,
            selectors,
            outputs,
            order,
        })
    }

    fn cnf_bytes(&self) -> Vec<u8> {
        self.cnf.render()
    }

    fn circuit_blocking_clause(&self, model: &SatModel) -> Result<Vec<Lit>, String> {
        let selected = |choices: &[Lit]| -> Result<Lit, String> {
            let selected = choices
                .iter()
                .copied()
                .filter(|literal| model.literal(*literal) == Some(true))
                .collect::<Vec<_>>();
            if selected.len() != 1 {
                return Err("blocking-clause one-hot selection".to_owned());
            }
            Ok(selected[0])
        };
        let mut clause = Vec::new();
        for operations in &self.op {
            clause.push(-selected(operations)?);
        }
        for slot in &self.selectors {
            for port in slot {
                clause.push(-selected(port)?);
            }
        }
        for output in &self.outputs {
            clause.push(-selected(output)?);
        }
        if clause
            .iter()
            .any(|literal| model.literal(*literal) != Some(false))
        {
            return Err("blocking clause does not exclude decoded model".to_owned());
        }
        Ok(clause)
    }

    fn manifest(&self) -> FormulaManifest {
        let bytes = self.cnf_bytes();
        FormulaManifest {
            schema: FORMULA_SCHEMA,
            operand_bits: self.operand_bits,
            width_bound: self.width_bound,
            constrained_assignments: self.samples.clone(),
            variables: self.cnf.names.len(),
            clauses: self.cnf.clauses.len(),
            cnf_sha256: hex_digest(&bytes),
            variable_names: self.cnf.names.clone(),
        }
    }

    fn decode(&self, model: &SatModel) -> Result<Candidate, String> {
        if model.values.len() != self.cnf.names.len() + 1 {
            return Err("model variable width".to_owned());
        }
        let selected = |literals: &[Lit]| -> Result<usize, String> {
            let found = literals
                .iter()
                .enumerate()
                .filter(|(_, literal)| model.literal(**literal).unwrap_or(false))
                .map(|(index, _)| index)
                .collect::<Vec<_>>();
            if found.len() != 1 {
                return Err("model one-hot decode".to_owned());
            }
            Ok(found[0])
        };
        let mut slots = Vec::with_capacity(self.op.len());
        for slot in 0..self.op.len() {
            let operation = GateOp::ALL[selected(&self.op[slot])?];
            let mut inputs = Vec::with_capacity(operation.arity());
            for port in 0..operation.arity() {
                inputs.push(Source::from_signal_id(
                    selected(&self.selectors[slot][port])?,
                    self.operand_bits,
                ));
            }
            slots.push(Gate {
                op: operation,
                inputs,
            });
        }
        let outputs = self
            .outputs
            .iter()
            .map(|choices| {
                selected(choices).map(|source| Source::from_signal_id(source, self.operand_bits))
            })
            .collect::<Result<Vec<_>, _>>()?;

        let variables = signal_count(self.operand_bits)?;
        let mut ranked = Vec::with_capacity(variables);
        for variable in 0..variables {
            let predecessors = (0..variables)
                .filter(|&other| {
                    other != variable
                        && model
                            .literal(before_literal(&self.order, other, variable))
                            .unwrap_or(false)
                })
                .count();
            ranked.push((predecessors, variable as u32));
        }
        ranked.sort_unstable();
        if ranked
            .iter()
            .enumerate()
            .any(|(rank, (predecessors, _))| rank != *predecessors)
        {
            return Err("model order is not total and transitive".to_owned());
        }
        let shared_order = ranked.into_iter().map(|(_, variable)| variable).collect();
        let model_literals = (1..=self.cnf.names.len())
            .map(|variable| {
                let variable = i32::try_from(variable).expect("BTMS1 variable count fits i32");
                model
                    .literal(variable)
                    .map(|value| if value { variable } else { -variable })
                    .ok_or_else(|| "partial model".to_owned())
            })
            .collect::<Result<Vec<_>, _>>()?;
        let candidate = Candidate {
            schema: CANDIDATE_SCHEMA.into(),
            operand_bits: self.operand_bits,
            slots,
            outputs,
            shared_order,
            constrained_assignments: self.samples.clone(),
            cnf_sha256: Some(hex_digest(&self.cnf_bytes())),
            model_literals,
        };
        candidate.validate()?;
        let width = width_of_order(&candidate.shared_graph()?, &candidate.shared_order)
            .ok_or_else(|| "decoded shared order".to_owned())?;
        if width > self.width_bound {
            return Err(format!(
                "decoded shared width {width} exceeds {}",
                self.width_bound
            ));
        }
        for &assignment in &self.samples {
            let (left, right) = packed_operands(self.operand_bits, assignment);
            if candidate.evaluate(assignment)? != left * right {
                return Err("decoded candidate violates constrained assignment".to_owned());
            }
        }
        Ok(candidate)
    }
}

#[derive(Clone, Debug)]
struct SatModel {
    values: Vec<Option<bool>>,
}

#[derive(Clone, Debug, Deserialize)]
struct SeedManifest {
    master_seed_hex: String,
}

#[derive(Clone, Debug, Serialize)]
struct DerivedSeed {
    domain: String,
    fields: Vec<u64>,
    digest_hex: String,
    raw_u64_le: u64,
    cadical_seed: u64,
}

#[derive(Clone, Debug, Serialize)]
struct LimitedOutput {
    argv: Vec<String>,
    status_code: Option<i32>,
    wall_milliseconds: u128,
    stdout_sha256: String,
    stderr_sha256: String,
}

fn decode_hex_32(text: &str) -> Result<[u8; 32], String> {
    if text.len() != 64 || !text.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return Err("master seed must be 32 hexadecimal bytes".to_owned());
    }
    let mut bytes = [0u8; 32];
    for (index, byte) in bytes.iter_mut().enumerate() {
        *byte = u8::from_str_radix(&text[2 * index..2 * index + 2], 16)
            .map_err(|_| "master seed hexadecimal syntax".to_owned())?;
    }
    Ok(bytes)
}

fn derive_seed(
    manifest: &SeedManifest,
    domain: &str,
    fields: &[u64],
) -> Result<DerivedSeed, String> {
    if domain.is_empty() {
        return Err("empty seed domain".to_owned());
    }
    let master = decode_hex_32(&manifest.master_seed_hex)?;
    let mut hasher = Sha256::new();
    hasher.update(master);
    hasher.update([0]);
    hasher.update(domain.as_bytes());
    for field in fields {
        hasher.update(field.to_le_bytes());
    }
    let digest: [u8; 32] = hasher.finalize().into();
    let raw_u64_le = u64::from_le_bytes(digest[..8].try_into().expect("eight digest bytes"));
    let cadical_seed = 1 + raw_u64_le % 2_000_000_000;
    Ok(DerivedSeed {
        domain: domain.to_owned(),
        fields: fields.to_vec(),
        digest_hex: hex_bytes(&digest),
        raw_u64_le,
        cadical_seed,
    })
}

fn run_limited(
    program: &Path,
    arguments: &[String],
    stdout_path: &Path,
    stderr_path: &Path,
) -> AppResult<LimitedOutput> {
    let mut argv = vec![program.display().to_string()];
    argv.extend(arguments.iter().cloned());
    let start = Instant::now();
    let output = Command::new("/usr/bin/prlimit")
        .arg("--as=2147483648")
        .arg("--")
        .arg("/usr/bin/timeout")
        .arg("--signal=TERM")
        .arg("--kill-after=5s")
        .arg("120s")
        .arg(program)
        .args(arguments)
        .output()?;
    let wall_milliseconds = start.elapsed().as_millis();
    fs::write(stdout_path, &output.stdout)?;
    fs::write(stderr_path, &output.stderr)?;
    Ok(LimitedOutput {
        argv,
        status_code: output.status.code(),
        wall_milliseconds,
        stdout_sha256: hex_digest(&output.stdout),
        stderr_sha256: hex_digest(&output.stderr),
    })
}

fn checker_accepted(stdout: &[u8], stderr: &[u8], status_code: Option<i32>) -> bool {
    let output = [stdout, stderr].concat();
    status_code == Some(0)
        && output
            .windows(b"s VERIFIED".len())
            .filter(|window| *window == b"s VERIFIED")
            .count()
            == 1
        && output
            .windows(b"s NOT VERIFIED".len())
            .all(|window| window != b"s NOT VERIFIED")
}

fn checker_rejected(stdout: &[u8], stderr: &[u8], status_code: Option<i32>) -> bool {
    let output = [stdout, stderr].concat();
    status_code == Some(1)
        && output
            .windows(b"s NOT VERIFIED".len())
            .filter(|window| *window == b"s NOT VERIFIED")
            .count()
            == 1
        && output
            .windows(b"s VERIFIED".len())
            .all(|window| window != b"s VERIFIED")
}

fn proof_line_boundaries(proof: &[u8]) -> Result<Vec<usize>, String> {
    if proof.is_empty() {
        return Err("empty UNSAT proof".to_owned());
    }
    std::str::from_utf8(proof).map_err(|_| "UNSAT proof is not textual UTF-8".to_owned())?;
    let mut boundaries = proof
        .iter()
        .enumerate()
        .filter_map(|(index, byte)| (*byte == b'\n').then_some(index + 1))
        .collect::<Vec<_>>();
    if boundaries.last().copied() != Some(proof.len()) {
        boundaries.push(proof.len());
    }
    let mut start = 0;
    for end in &boundaries {
        if proof[start..*end]
            .iter()
            .all(|byte| byte.is_ascii_whitespace())
        {
            return Err("UNSAT proof contains an empty line".to_owned());
        }
        start = *end;
    }
    Ok(boundaries)
}

fn run_proof_prefix_check(
    formula_path: &Path,
    proof: &[u8],
    boundaries: &[usize],
    lines: usize,
    drat_trim: &Path,
    output_directory: &Path,
) -> AppResult<ProofPrefixCheck> {
    let bytes = if lines == 0 {
        0
    } else {
        *boundaries
            .get(lines - 1)
            .ok_or_else(|| app_error("proof-prefix line index out of range"))?
    };
    let stem = format!("prefix-{lines:06}");
    let prefix_path = output_directory.join(format!("{stem}.drat"));
    fs::write(&prefix_path, &proof[..bytes])?;
    let arguments = vec![
        formula_path.display().to_string(),
        prefix_path.display().to_string(),
    ];
    let call = run_limited(
        drat_trim,
        &arguments,
        &output_directory.join(format!("{stem}.stdout")),
        &output_directory.join(format!("{stem}.stderr")),
    )?;
    write_json(&output_directory.join(format!("{stem}.call.json")), &call)?;
    let stdout = fs::read(output_directory.join(format!("{stem}.stdout")))?;
    let stderr = fs::read(output_directory.join(format!("{stem}.stderr")))?;
    let accepted = checker_accepted(&stdout, &stderr, call.status_code);
    let rejected = checker_rejected(&stdout, &stderr, call.status_code);
    if accepted == rejected {
        return Err(app_error(
            "proof-prefix checker did not return exactly one explicit verdict",
        ));
    }
    Ok(ProofPrefixCheck {
        lines,
        bytes,
        accepted,
        rejected,
        call,
    })
}

fn run_proof_control(
    formula_path: &Path,
    proof_path: &Path,
    drat_trim: &Path,
    output_directory: &Path,
) -> AppResult<ProofControlReport> {
    fs::create_dir_all(output_directory)?;
    let formula = fs::read(formula_path)?;
    let proof = fs::read(proof_path)?;
    let boundaries = proof_line_boundaries(&proof).map_err(app_error)?;
    let proof_lines = boundaries.len();
    let mut checks = BTreeMap::<usize, ProofPrefixCheck>::new();

    for lines in [0, proof_lines] {
        checks.insert(
            lines,
            run_proof_prefix_check(
                formula_path,
                &proof,
                &boundaries,
                lines,
                drat_trim,
                output_directory,
            )?,
        );
    }
    let full_accepted = checks
        .get(&proof_lines)
        .expect("full proof check inserted")
        .accepted;
    let empty_rejected = checks.get(&0).expect("empty proof check inserted").rejected;

    let mut first_accepted_line_boundary = None;
    let mut rejected_immediate_predecessor = None;
    if full_accepted && empty_rejected {
        // DRAT acceptance is monotone over complete-line prefixes: before a
        // conflict the checker reports NOT VERIFIED; after a conflict,
        // appending valid proof lines cannot restore satisfiability. Locate
        // the exact transition and test both adjacent prefixes.
        let mut rejected = 0usize;
        let mut accepted = proof_lines;
        while accepted - rejected > 1 {
            let middle = rejected + (accepted - rejected) / 2;
            checks.insert(
                middle,
                run_proof_prefix_check(
                    formula_path,
                    &proof,
                    &boundaries,
                    middle,
                    drat_trim,
                    output_directory,
                )?,
            );
            if checks.get(&middle).expect("middle check inserted").accepted {
                accepted = middle;
            } else {
                rejected = middle;
            }
        }
        first_accepted_line_boundary = Some(accepted);
        rejected_immediate_predecessor = Some(rejected);
    }
    let admitted = full_accepted
        && empty_rejected
        && first_accepted_line_boundary
            .zip(rejected_immediate_predecessor)
            .is_some_and(|(accepted, rejected)| accepted == rejected + 1);

    Ok(ProofControlReport {
        schema: PROOF_CONTROL_SCHEMA,
        formula_sha256: hex_digest(&formula),
        proof_sha256: hex_digest(&proof),
        proof_bytes: proof.len(),
        proof_lines,
        full_accepted,
        empty_rejected,
        first_accepted_line_boundary,
        rejected_immediate_predecessor,
        admitted,
        checks: checks.into_values().collect(),
    })
}

impl SatModel {
    fn parse(text: &str, variables: usize) -> Result<Self, String> {
        if text.lines().any(|line| line.trim() == "s UNSATISFIABLE") {
            return Err("cannot decode an UNSAT result".to_owned());
        }
        if !text.lines().any(|line| line.trim() == "s SATISFIABLE") {
            return Err("missing SAT status".to_owned());
        }
        let mut values = vec![None; variables + 1];
        for line in text.lines() {
            let line = line.trim();
            if !line.starts_with('v') {
                continue;
            }
            for token in line[1..].split_whitespace() {
                let literal = token
                    .parse::<i32>()
                    .map_err(|_| "model literal syntax".to_owned())?;
                if literal == 0 {
                    continue;
                }
                let variable = literal.unsigned_abs() as usize;
                if variable == 0 || variable > variables || values[variable].is_some() {
                    return Err("model literal range or duplicate".to_owned());
                }
                values[variable] = Some(literal > 0);
            }
        }
        if values[1..].iter().any(Option::is_none) {
            return Err("partial SAT model".to_owned());
        }
        Ok(Self { values })
    }

    fn literal(&self, literal: Lit) -> Option<bool> {
        let value = self
            .values
            .get(literal.unsigned_abs() as usize)
            .copied()??;
        Some(if literal > 0 { value } else { !value })
    }
}

fn parse_usize(value: Option<&String>, name: &str) -> AppResult<usize> {
    value
        .ok_or_else(|| app_error(format!("missing {name}")))?
        .parse::<usize>()
        .map_err(|_| app_error(format!("invalid {name}")))
}

fn parse_samples(specification: &str, operand_bits: usize) -> AppResult<Vec<u64>> {
    if specification == "initial" {
        return initial_assignments(operand_bits).map_err(app_error);
    }
    let limit = 1u64 << (2 * operand_bits);
    let mut samples = BTreeSet::new();
    for token in specification.split(',') {
        let sample = token
            .parse::<u64>()
            .map_err(|_| app_error("invalid sample assignment"))?;
        if sample >= limit {
            return Err(app_error("sample assignment out of range"));
        }
        samples.insert(sample);
    }
    if samples.is_empty() {
        return Err(app_error("empty sample set"));
    }
    Ok(samples.into_iter().collect())
}

fn write_json(path: &Path, value: &impl Serialize) -> AppResult<()> {
    let bytes = serde_json::to_vec_pretty(value)?;
    fs::write(path, bytes)?;
    Ok(())
}

fn read_candidate(path: &Path) -> AppResult<Candidate> {
    let candidate: Candidate = serde_json::from_slice(&fs::read(path)?)?;
    candidate.validate().map_err(app_error)?;
    Ok(candidate)
}

fn read_json_value(path: &Path) -> AppResult<serde_json::Value> {
    Ok(serde_json::from_slice(&fs::read(path)?)?)
}

fn json_path<'a>(
    value: &'a serde_json::Value,
    path: &[&str],
) -> Result<&'a serde_json::Value, String> {
    let mut current = value;
    for component in path {
        current = current
            .get(*component)
            .ok_or_else(|| format!("missing JSON field {}", path.join(".")))?;
    }
    Ok(current)
}

fn require_json_value(
    value: &serde_json::Value,
    path: &[&str],
    expected: serde_json::Value,
) -> Result<(), String> {
    let actual = json_path(value, path)?;
    if actual != &expected {
        return Err(format!(
            "JSON field {} differs: expected {expected}, found {actual}",
            path.join(".")
        ));
    }
    Ok(())
}

fn json_u64(value: &serde_json::Value, path: &[&str]) -> Result<u64, String> {
    json_path(value, path)?
        .as_u64()
        .ok_or_else(|| format!("JSON field {} is not an unsigned integer", path.join(".")))
}

fn json_string<'a>(value: &'a serde_json::Value, path: &[&str]) -> Result<&'a str, String> {
    json_path(value, path)?
        .as_str()
        .ok_or_else(|| format!("JSON field {} is not a string", path.join(".")))
}

fn require_file_bytes(path: &Path, expected: &[u8], label: &str) -> AppResult<()> {
    let actual = fs::read(path)?;
    if actual != expected {
        return Err(app_error(format!(
            "{label} differs byte-for-byte at {}",
            path.display()
        )));
    }
    Ok(())
}

fn positive_f64_ulp_distance(left: f64, right: f64) -> Option<u64> {
    if !left.is_finite() || !right.is_finite() || left < 0.0 || right < 0.0 {
        return None;
    }
    Some(left.to_bits().abs_diff(right.to_bits()))
}

fn validate_strict_report_compatibility(
    stored: &serde_json::Value,
    reconstructed: &StrictReport,
) -> Result<(), String> {
    let stored_log2 = json_path(stored, &["strict_log2_table_operations"])?
        .as_f64()
        .ok_or_else(|| {
            "stored strict log2 operation count is not finite numeric JSON".to_owned()
        })?;
    let reconstructed_log2 = reconstructed.strict_log2_table_operations;
    let exact_log2 = (reconstructed.strict_table_operations_exact as f64).log2();
    for (label, value) in [
        ("stored", stored_log2),
        ("reconstructed", reconstructed_log2),
    ] {
        let distance = positive_f64_ulp_distance(value, exact_log2)
            .ok_or_else(|| format!("{label} strict log2 operation count is invalid"))?;
        if distance > 2 {
            return Err(format!(
                "{label} strict log2 operation count is {distance} ULP from exact integer count"
            ));
        }
    }
    let mut normalized_stored = stored.clone();
    let mut normalized_reconstructed =
        serde_json::to_value(reconstructed).map_err(|error| error.to_string())?;
    normalized_stored["strict_log2_table_operations"] = serde_json::Value::Null;
    normalized_reconstructed["strict_log2_table_operations"] = serde_json::Value::Null;
    if normalized_stored != normalized_reconstructed {
        return Err("strict report differs outside the legacy floating log2 field".to_owned());
    }
    Ok(())
}

fn validate_model_literals(
    candidate: &Candidate,
    model: &SatModel,
    variables: usize,
) -> Result<(), String> {
    if candidate.model_literals.len() != variables {
        return Err("candidate model-literal count".to_owned());
    }
    for variable in 1..=variables {
        let positive = i32::try_from(variable).map_err(|_| "model variable range")?;
        let expected = if model.literal(positive) == Some(true) {
            positive
        } else if model.literal(positive) == Some(false) {
            -positive
        } else {
            return Err("candidate model is partial".to_owned());
        };
        if candidate.model_literals[variable - 1] != expected {
            return Err(format!("candidate model literal {variable}"));
        }
    }
    Ok(())
}

fn validate_circuit_blocker(
    formula: &EncodedFormula,
    model: &SatModel,
    model_index: usize,
    blocker: &CircuitBlocker,
) -> Result<(), String> {
    if blocker.schema != CIRCUIT_BLOCKER_SCHEMA {
        return Err("circuit-blocker schema".to_owned());
    }
    if blocker.model_index != model_index {
        return Err("circuit-blocker model index".to_owned());
    }
    let expected_length = formula.op.len()
        + formula
            .selectors
            .iter()
            .map(|slot| slot.len())
            .sum::<usize>()
        + formula.outputs.len();
    if blocker.literals.len() != expected_length || blocker.selected_names.len() != expected_length
    {
        return Err("circuit-blocker length".to_owned());
    }
    if blocker.literals.iter().any(|literal| *literal >= 0) {
        return Err("circuit-blocker literals must all be negative".to_owned());
    }
    for (literal, selected_name) in blocker.literals.iter().zip(&blocker.selected_names) {
        let variable = literal.unsigned_abs() as usize;
        let name = formula
            .cnf
            .names
            .get(variable.checked_sub(1).ok_or("zero blocker literal")?)
            .ok_or("circuit-blocker variable range")?;
        if name != selected_name || !(name.starts_with("slot/") || name.starts_with("output/")) {
            return Err("circuit-blocker selected name or scope".to_owned());
        }
    }
    let expected = formula.circuit_blocking_clause(model)?;
    if blocker.literals != expected {
        return Err("circuit-blocker does not match selected circuit".to_owned());
    }
    if blocker.sha256
        != hex_digest(&serde_json::to_vec(&blocker.literals).map_err(|error| error.to_string())?)
    {
        return Err("circuit-blocker digest".to_owned());
    }
    if !blocker.excludes_current_model {
        return Err("circuit-blocker exclusion flag".to_owned());
    }
    Ok(())
}

fn validate_prior_enumeration_shape(
    enumeration: &serde_json::Value,
) -> Result<Vec<serde_json::Value>, String> {
    require_json_value(
        enumeration,
        &["schema"],
        serde_json::json!(ENUMERATION_SCHEMA),
    )?;
    require_json_value(enumeration, &["status"], serde_json::json!("IN_PROGRESS"))?;
    require_json_value(enumeration, &["operand_bits"], serde_json::json!(2))?;
    require_json_value(enumeration, &["width_bound"], serde_json::json!(4))?;
    require_json_value(enumeration, &["model_limit"], serde_json::json!(16))?;
    require_json_value(enumeration, &["models_retained"], serde_json::json!(14))?;
    require_json_value(enumeration, &["termination"], serde_json::Value::Null)?;
    let models = json_path(enumeration, &["models"])?
        .as_array()
        .ok_or_else(|| "enumeration models is not an array".to_owned())?;
    if models.len() != 14 {
        return Err("prior enumeration must retain exactly 14 models".to_owned());
    }
    for (model_index, model) in models.iter().enumerate() {
        require_json_value(model, &["model_index"], serde_json::json!(model_index))?;
    }
    Ok(models.clone())
}

struct ResumePrefix {
    formula: EncodedFormula,
    control_candidate: Candidate,
    control_report: StrictReport,
    models: Vec<serde_json::Value>,
    reports: Vec<StrictReport>,
    verification: serde_json::Value,
}

fn prepare_resume_prefix(
    prior_directory: &Path,
    seed_manifest_path: &Path,
) -> AppResult<ResumePrefix> {
    for model_index in 14..16usize {
        let path = prior_directory.join(format!("model-{model_index:02}"));
        if path.exists() {
            return Err(app_error(format!(
                "prior enumeration unexpectedly contains {}",
                path.display()
            )));
        }
    }

    let infrastructure_path = prior_directory.join("INFRASTRUCTURE_STOP.json");
    let infrastructure = read_json_value(&infrastructure_path)?;
    require_json_value(
        &infrastructure,
        &["schema"],
        serde_json::json!("isogeny-labs/btms1-enumeration-infrastructure-stop/v1"),
    )
    .map_err(app_error)?;
    require_json_value(
        &infrastructure,
        &["classification"],
        serde_json::json!("CENSORED_HOST_STORAGE"),
    )
    .map_err(app_error)?;
    require_json_value(&infrastructure, &["models_retained"], serde_json::json!(14))
        .map_err(app_error)?;
    require_json_value(
        &infrastructure,
        &["model_14_solver_called"],
        serde_json::json!(false),
    )
    .map_err(app_error)?;
    require_json_value(
        &infrastructure,
        &["completed_model_indices"],
        serde_json::json!((0..14usize).collect::<Vec<_>>()),
    )
    .map_err(app_error)?;

    let prior_precall_path = prior_directory.join("precall.json");
    let prior_precall = read_json_value(&prior_precall_path)?;
    for (path, expected) in [
        (
            vec!["schema"],
            serde_json::json!("isogeny-labs/btms1-enumeration-precall/v1"),
        ),
        (vec!["operand_bits"], serde_json::json!(2)),
        (vec!["width_bound"], serde_json::json!(4)),
        (
            vec!["seed_domain"],
            serde_json::json!("btms1/cadical/training"),
        ),
        (
            vec!["seed_fields"],
            serde_json::json!(["operand_bits", "width_bound", 0, "model_index"]),
        ),
        (
            vec!["toolchain", "cadical_sha256"],
            serde_json::json!("dd2eb780dc696539639a80c75e4ce6b7d468e889a62f24232474a307be026dc8"),
        ),
        (
            vec!["toolchain", "drat_trim_sha256"],
            serde_json::json!("11928317347a53f2699a0278c7b2156320057318c9ac5cbc8eb2174383b501ce"),
        ),
        (
            vec!["limits", "command_wall_seconds"],
            serde_json::json!(120),
        ),
        (vec!["limits", "models"], serde_json::json!(16)),
    ] {
        require_json_value(&prior_precall, &path, expected).map_err(app_error)?;
    }
    let prior_source_commit = json_string(&prior_precall, &["source_commit"])
        .map_err(app_error)?
        .to_owned();
    if prior_source_commit.len() != 40
        || !prior_source_commit
            .bytes()
            .all(|byte| byte.is_ascii_hexdigit())
    {
        return Err(app_error("prior enumeration source commit"));
    }
    require_json_value(
        &infrastructure,
        &["source_commit"],
        serde_json::json!(prior_source_commit),
    )
    .map_err(app_error)?;
    require_json_value(
        &infrastructure,
        &["runner_sha256"],
        json_path(&prior_precall, &["runner", "sha256"])
            .map_err(app_error)?
            .clone(),
    )
    .map_err(app_error)?;

    let custody_path = prior_directory.join("TRACE_CUSTODY.json");
    let custody = read_json_value(&custody_path)?;
    require_json_value(
        &custody,
        &["schema"],
        serde_json::json!("isogeny-labs/btms1-sat-trace-custody/v1"),
    )
    .map_err(app_error)?;
    let traces = json_path(&custody, &["traces"])
        .map_err(app_error)?
        .as_array()
        .ok_or_else(|| app_error("trace custody entries are not an array"))?;
    if traces.len() != 14 {
        return Err(app_error("trace custody must contain 14 entries"));
    }
    let mut trace_receipts = Vec::with_capacity(14);
    for (model_index, trace) in traces.iter().enumerate() {
        require_json_value(trace, &["model"], serde_json::json!(model_index)).map_err(app_error)?;
        let compressed_path = prior_directory
            .join(format!("model-{model_index:02}"))
            .join("proof.drat.zst");
        let raw_path = prior_directory
            .join(format!("model-{model_index:02}"))
            .join("proof.drat");
        if raw_path.exists() {
            return Err(app_error(format!(
                "redundant raw trace unexpectedly present at {}",
                raw_path.display()
            )));
        }
        let compressed = fs::read(&compressed_path)?;
        let recorded_bytes = json_u64(trace, &["zstd_bytes"]).map_err(app_error)?;
        let recorded_sha256 = json_string(trace, &["zstd_sha256"]).map_err(app_error)?;
        if compressed.len() as u64 != recorded_bytes || hex_digest(&compressed) != recorded_sha256 {
            return Err(app_error(format!(
                "compressed trace custody mismatch for model {model_index}"
            )));
        }
        trace_receipts.push(serde_json::json!({
            "model_index": model_index,
            "path": compressed_path,
            "bytes": compressed.len(),
            "sha256": recorded_sha256,
            "recorded_raw_bytes": json_u64(trace, &["raw_bytes"]).map_err(app_error)?,
            "recorded_raw_sha256": json_string(trace, &["raw_sha256"]).map_err(app_error)?,
        }));
    }

    let enumeration_path = prior_directory.join("enumeration.json");
    let enumeration = read_json_value(&enumeration_path)?;
    let models = validate_prior_enumeration_shape(&enumeration).map_err(app_error)?;
    let seed_manifest: SeedManifest = serde_json::from_slice(&fs::read(seed_manifest_path)?)?;
    let assignments = (0..16u64).collect::<Vec<_>>();
    let mut formula = EncodedFormula::build(2, 4, assignments.clone()).map_err(app_error)?;
    let control_candidate = registered_control(2).map_err(app_error)?;
    if let Some(counterexample) = control_candidate
        .first_counterexample()
        .map_err(app_error)?
    {
        return Err(app_error(format!(
            "registered control failed exhaustive replay: {}",
            serde_json::to_string(&counterexample)?
        )));
    }
    let mut meter = Meter::new(Limits::default());
    let control_report = control_candidate.lower_strict(&mut meter)?;
    if control_report.shared_width != 4 {
        return Err(app_error("registered control shared width changed"));
    }
    let control_candidate_path = prior_directory.join("registered-control-candidate.json");
    require_file_bytes(
        &control_candidate_path,
        &serde_json::to_vec_pretty(&control_candidate)?,
        "registered control candidate",
    )?;
    let control_report_path = prior_directory.join("registered-control-strict-report.json");
    let stored_control_report = read_json_value(&control_report_path)?;
    validate_strict_report_compatibility(&stored_control_report, &control_report)
        .map_err(app_error)?;
    if json_path(&enumeration, &["registered_control"]).map_err(app_error)?
        != &stored_control_report
    {
        return Err(app_error(
            "enumeration registered control differs from retained control report",
        ));
    }

    let mut reports = Vec::with_capacity(14);
    let mut model_receipts = Vec::with_capacity(14);
    for model_index in 0..14usize {
        let model_directory = prior_directory.join(format!("model-{model_index:02}"));
        let formula_path = model_directory.join("formula.cnf");
        let variable_path = model_directory.join("variables.json");
        let manifest = formula.manifest();
        require_file_bytes(
            &formula_path,
            &formula.cnf_bytes(),
            &format!("model {model_index} formula"),
        )?;
        require_file_bytes(
            &variable_path,
            &serde_json::to_vec_pretty(&manifest)?,
            &format!("model {model_index} variable manifest"),
        )?;

        let expected_seed = derive_seed(
            &seed_manifest,
            "btms1/cadical/training",
            &[2, 4, 0, model_index as u64],
        )
        .map_err(app_error)?;
        let seed_path = model_directory.join("seed.json");
        if read_json_value(&seed_path)? != serde_json::to_value(&expected_seed)? {
            return Err(app_error(format!("model {model_index} seed mismatch")));
        }

        let solver_call_path = model_directory.join("solver-call.json");
        let solver_call = read_json_value(&solver_call_path)?;
        require_json_value(&solver_call, &["status_code"], serde_json::json!(10))
            .map_err(app_error)?;
        let solver_stdout = fs::read(model_directory.join("solver.stdout"))?;
        let solver_stderr = fs::read(model_directory.join("solver.stderr"))?;
        require_json_value(
            &solver_call,
            &["stdout_sha256"],
            serde_json::json!(hex_digest(&solver_stdout)),
        )
        .map_err(app_error)?;
        require_json_value(
            &solver_call,
            &["stderr_sha256"],
            serde_json::json!(hex_digest(&solver_stderr)),
        )
        .map_err(app_error)?;
        let model_text = std::str::from_utf8(&solver_stdout)
            .map_err(|_| app_error(format!("model {model_index} solver stdout is not UTF-8")))?;
        let model = SatModel::parse(model_text, formula.cnf.names.len()).map_err(app_error)?;
        if !formula.cnf.satisfied_by(&model) {
            return Err(app_error(format!(
                "model {model_index} does not satisfy the reconstructed formula"
            )));
        }

        let candidate_path = model_directory.join("candidate.json");
        let candidate = read_candidate(&candidate_path)?;
        validate_model_literals(&candidate, &model, formula.cnf.names.len()).map_err(app_error)?;
        let decoded = formula.decode(&model).map_err(app_error)?;
        if candidate != decoded {
            return Err(app_error(format!(
                "model {model_index} candidate differs from reconstructed decode"
            )));
        }
        require_file_bytes(
            &candidate_path,
            &serde_json::to_vec_pretty(&decoded)?,
            &format!("model {model_index} candidate"),
        )?;
        if let Some(counterexample) = candidate.first_counterexample().map_err(app_error)? {
            return Err(app_error(format!(
                "model {model_index} failed exhaustive replay: {}",
                serde_json::to_string(&counterexample)?
            )));
        }
        let replay_path = model_directory.join("replay.json");
        if read_json_value(&replay_path)?
            != serde_json::json!({"exhaustive_assignments": 16, "counterexample": null})
        {
            return Err(app_error(format!("model {model_index} replay receipt")));
        }

        let mut meter = Meter::new(Limits::default());
        let report = candidate.lower_strict(&mut meter)?;
        let strict_report_path = model_directory.join("strict-report.json");
        let stored_report = read_json_value(&strict_report_path)?;
        validate_strict_report_compatibility(&stored_report, &report).map_err(|error| {
            app_error(format!(
                "model {model_index} strict report reconstruction: {error}"
            ))
        })?;

        let blocker_path = model_directory.join("circuit-blocker.json");
        let blocker: CircuitBlocker = serde_json::from_slice(&fs::read(&blocker_path)?)?;
        validate_circuit_blocker(&formula, &model, model_index, &blocker).map_err(app_error)?;
        if blocker.literals.len() != 44 {
            return Err(app_error(format!(
                "model {model_index} blocker is not the frozen 44-literal width-two blocker"
            )));
        }

        let expected_record = serde_json::json!({
            "model_index": model_index,
            "formula_sha256": manifest.cnf_sha256,
            "solver": solver_call,
            "canonical_sha256": report.canonical_sha256,
            "strict_report": stored_report,
            "blocker_sha256": blocker.sha256,
        });
        if models[model_index] != expected_record {
            return Err(app_error(format!(
                "model {model_index} enumeration record differs from reconstructed artifacts"
            )));
        }
        model_receipts.push(serde_json::json!({
            "model_index": model_index,
            "formula_sha256": manifest.cnf_sha256,
            "candidate_sha256": hex_digest(&fs::read(&candidate_path)?),
            "strict_report_sha256": hex_digest(&fs::read(&strict_report_path)?),
            "blocker_sha256": blocker.sha256,
            "canonical_sha256": report.canonical_sha256,
            "strict_table_operations_exact": report.strict_table_operations_exact.to_string(),
        }));
        reports.push(report);
        formula.cnf.clause(blocker.literals);
    }

    let best_model_index = reports
        .iter()
        .enumerate()
        .min_by(|(_, left), (_, right)| compare_strict_reports(left, right))
        .map(|(index, _)| index)
        .ok_or_else(|| app_error("resume prefix has no strict reports"))?;
    let stored_best_report = json_path(&enumeration, &["best_strict_report"])
        .map_err(app_error)?
        .clone();
    validate_strict_report_compatibility(&stored_best_report, &reports[best_model_index])
        .map_err(app_error)?;
    let mut reconstructed_summary = enumeration_summary(
        "IN_PROGRESS",
        2,
        4,
        &models,
        &reports,
        &control_report,
        serde_json::Value::Null,
    );
    reconstructed_summary["best_strict_report"] = stored_best_report;
    reconstructed_summary["registered_control"] = stored_control_report;
    if enumeration != reconstructed_summary {
        return Err(app_error(
            "prior enumeration summary differs from full reconstruction",
        ));
    }

    let verification = serde_json::json!({
        "schema": RESUME_PREFIX_SCHEMA,
        "operand_bits": 2,
        "width_bound": 4,
        "imported_model_indices": (0..14usize).collect::<Vec<_>>(),
        "imported_models": 14,
        "next_model_index": 14,
        "prior_source_commit": prior_source_commit,
        "registered_control_exact_score": {
            "strict_width": control_report.strict_width,
            "strict_table_operations_exact": control_report.strict_table_operations_exact.to_string(),
            "strict_edges": control_report.strict_edges,
            "strict_maximum_degree": control_report.strict_maximum_degree,
            "live_nonconstant_gates": control_report.live_nonconstant_gates,
            "canonical_sha256": control_report.canonical_sha256,
        },
        "prior_artifacts": {
            "directory": prior_directory,
            "enumeration_sha256": hex_digest(&fs::read(&enumeration_path)?),
            "infrastructure_stop_sha256": hex_digest(&fs::read(&infrastructure_path)?),
            "trace_custody_sha256": hex_digest(&fs::read(&custody_path)?),
            "precall_sha256": hex_digest(&fs::read(&prior_precall_path)?),
            "seed_manifest_sha256": hex_digest(&fs::read(seed_manifest_path)?),
        },
        "checks": {
            "formula_byte_equality": true,
            "variable_manifest_byte_equality": true,
            "solver_receipt_hashes": true,
            "model_satisfies_reconstructed_formula": true,
            "candidate_decode_byte_equality": true,
            "exhaustive_multiplication_replay": true,
            "strict_report_structural_equality": true,
            "legacy_log2_within_two_ulp_of_exact_integer": true,
            "strict_table_operations_recomputed_as_integer": true,
            "complete_circuit_blockers": true,
            "compressed_trace_hashes": true,
            "model_14_prior_artifacts_absent": true,
        },
        "model_receipts": model_receipts,
        "trace_receipts": trace_receipts,
        "model_14_formula": formula.manifest(),
    });

    Ok(ResumePrefix {
        formula,
        control_candidate,
        control_report,
        models,
        reports,
        verification,
    })
}

fn command_verify_resume_prefix(arguments: &[String]) -> AppResult<()> {
    let operand_bits = parse_usize(arguments.get(2), "operand bits")?;
    let width_bound = parse_usize(arguments.get(3), "width bound")?;
    if (operand_bits, width_bound) != (2, 4) {
        return Err(app_error(
            "amendment-004 resume verification is frozen to operand bits 2 and width bound 4",
        ));
    }
    let prior_directory = fs::canonicalize(PathBuf::from(
        arguments
            .get(4)
            .ok_or_else(|| app_error("missing prior enumeration directory"))?,
    ))?;
    let seed_manifest_path = fs::canonicalize(PathBuf::from(
        arguments
            .get(5)
            .ok_or_else(|| app_error("missing seed manifest"))?,
    ))?;
    let report_path = PathBuf::from(
        arguments
            .get(6)
            .ok_or_else(|| app_error("missing verification report path"))?,
    );
    if report_path.exists() {
        return Err(app_error("resume verification report already exists"));
    }
    let prefix = prepare_resume_prefix(&prior_directory, &seed_manifest_path)?;
    write_json(&report_path, &prefix.verification)?;
    println!("{}", serde_json::to_string_pretty(&prefix.verification)?);
    Ok(())
}

fn command_initial(arguments: &[String]) -> AppResult<()> {
    let operand_bits = parse_usize(arguments.get(2), "operand bits")?;
    let assignments = initial_assignments(operand_bits).map_err(app_error)?;
    println!("{}", serde_json::to_string_pretty(&assignments)?);
    Ok(())
}

fn command_control(arguments: &[String]) -> AppResult<()> {
    let operand_bits = parse_usize(arguments.get(2), "operand bits")?;
    let directory = PathBuf::from(
        arguments
            .get(3)
            .ok_or_else(|| app_error("missing output directory"))?,
    );
    fs::create_dir_all(&directory)?;
    let candidate = registered_control(operand_bits).map_err(app_error)?;
    let mut meter = Meter::new(Limits::default());
    let report = candidate.lower_strict(&mut meter)?;
    write_json(&directory.join("candidate.json"), &candidate)?;
    write_json(&directory.join("strict-report.json"), &report)?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

fn command_emit(arguments: &[String]) -> AppResult<()> {
    let operand_bits = parse_usize(arguments.get(2), "operand bits")?;
    let width_bound = parse_usize(arguments.get(3), "width bound")?;
    let sample_specification = arguments
        .get(4)
        .ok_or_else(|| app_error("missing sample specification"))?;
    let directory = PathBuf::from(
        arguments
            .get(5)
            .ok_or_else(|| app_error("missing output directory"))?,
    );
    let samples = parse_samples(sample_specification, operand_bits)?;
    let formula = EncodedFormula::build(operand_bits, width_bound, samples).map_err(app_error)?;
    fs::create_dir_all(&directory)?;
    fs::write(directory.join("formula.cnf"), formula.cnf_bytes())?;
    write_json(&directory.join("variables.json"), &formula.manifest())?;
    println!("{}", serde_json::to_string_pretty(&formula.manifest())?);
    Ok(())
}

fn command_decode(arguments: &[String]) -> AppResult<()> {
    let operand_bits = parse_usize(arguments.get(2), "operand bits")?;
    let width_bound = parse_usize(arguments.get(3), "width bound")?;
    let sample_specification = arguments
        .get(4)
        .ok_or_else(|| app_error("missing sample specification"))?;
    let model_path = PathBuf::from(
        arguments
            .get(5)
            .ok_or_else(|| app_error("missing model path"))?,
    );
    let candidate_path = PathBuf::from(
        arguments
            .get(6)
            .ok_or_else(|| app_error("missing candidate path"))?,
    );
    let samples = parse_samples(sample_specification, operand_bits)?;
    let formula = EncodedFormula::build(operand_bits, width_bound, samples).map_err(app_error)?;
    let model_text = fs::read_to_string(model_path)?;
    let model = SatModel::parse(&model_text, formula.cnf.names.len()).map_err(app_error)?;
    let candidate = formula.decode(&model).map_err(app_error)?;
    let counterexample = candidate.first_counterexample().map_err(app_error)?;
    write_json(&candidate_path, &candidate)?;
    println!(
        "{}",
        serde_json::to_string_pretty(&serde_json::json!({
            "candidate": candidate_path,
            "counterexample": counterexample,
        }))?
    );
    Ok(())
}

fn command_proof_control(arguments: &[String]) -> AppResult<()> {
    let formula_path = fs::canonicalize(PathBuf::from(
        arguments
            .get(2)
            .ok_or_else(|| app_error("missing formula path"))?,
    ))?;
    let proof_path = fs::canonicalize(PathBuf::from(
        arguments
            .get(3)
            .ok_or_else(|| app_error("missing proof path"))?,
    ))?;
    let toolchain_directory = PathBuf::from(
        arguments
            .get(4)
            .ok_or_else(|| app_error("missing toolchain directory"))?,
    );
    let output_directory = PathBuf::from(
        arguments
            .get(5)
            .ok_or_else(|| app_error("missing output directory"))?,
    );
    let source_commit = arguments
        .get(6)
        .ok_or_else(|| app_error("missing source commit"))?
        .clone();
    if source_commit.len() != 40 || !source_commit.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return Err(app_error(
            "source commit must be a full hexadecimal Git hash",
        ));
    }
    if output_directory.exists() && fs::read_dir(&output_directory)?.next().is_some() {
        return Err(app_error("proof-control output directory is not empty"));
    }
    fs::create_dir_all(&output_directory)?;
    let output_directory = fs::canonicalize(output_directory)?;
    let runner = fs::canonicalize(env::current_exe()?)?;
    let runner_bytes = fs::read(&runner)?;
    let drat_trim = fs::canonicalize(toolchain_directory.join("bin/drat-trim"))?;
    let drat_trim_sha256 = hex_digest(&fs::read(&drat_trim)?);
    if drat_trim_sha256 != "11928317347a53f2699a0278c7b2156320057318c9ac5cbc8eb2174383b501ce" {
        return Err(app_error("proof checker executable hash"));
    }
    write_json(
        &output_directory.join("precall.json"),
        &serde_json::json!({
            "schema": "isogeny-labs/btms1-proof-control-precall/v3",
            "source_commit": source_commit,
            "runner": {
                "path": runner,
                "sha256": hex_digest(&runner_bytes),
                "bytes": runner_bytes.len(),
            },
            "formula": formula_path,
            "proof": proof_path,
            "drat_trim": drat_trim,
            "drat_trim_sha256": drat_trim_sha256,
            "limits": {
                "address_space_bytes": 2147483648u64,
                "command_wall_seconds": 120,
            },
        }),
    )?;
    let report = run_proof_control(
        &formula_path,
        &proof_path,
        &drat_trim,
        &output_directory.join("checks"),
    )?;
    write_json(&output_directory.join("proof-control.json"), &report)?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    if !report.admitted {
        return Err(app_error("proof boundary control failed"));
    }
    Ok(())
}

fn enumeration_summary(
    status: &str,
    operand_bits: usize,
    width_bound: usize,
    models: &[serde_json::Value],
    reports: &[StrictReport],
    control: &StrictReport,
    termination: serde_json::Value,
) -> serde_json::Value {
    let best_model_index = reports
        .iter()
        .enumerate()
        .min_by(|(_, left), (_, right)| compare_strict_reports(left, right))
        .map(|(index, _)| index);
    let best_report = best_model_index.map(|index| &reports[index]);
    let best_beats_control = best_report
        .map(|report| compare_strict_reports(report, control) == Ordering::Less)
        .unwrap_or(false);
    serde_json::json!({
        "schema": "isogeny-labs/btms1-enumeration/v1",
        "status": status,
        "operand_bits": operand_bits,
        "width_bound": width_bound,
        "model_limit": 16,
        "models_retained": models.len(),
        "best_model_index": best_model_index,
        "best_strict_report": best_report,
        "registered_control": control,
        "best_beats_control": best_beats_control,
        "models": models,
        "termination": termination,
    })
}

fn command_enumerate_cell(arguments: &[String]) -> AppResult<()> {
    let operand_bits = parse_usize(arguments.get(2), "operand bits")?;
    let width_bound = parse_usize(arguments.get(3), "width bound")?;
    if (operand_bits, width_bound) != (2, 4) {
        return Err(app_error(
            "amendment-003 enumeration is frozen to operand bits 2 and width bound 4",
        ));
    }
    let seed_manifest_path = fs::canonicalize(PathBuf::from(
        arguments
            .get(4)
            .ok_or_else(|| app_error("missing seed manifest"))?,
    ))?;
    let toolchain_directory = PathBuf::from(
        arguments
            .get(5)
            .ok_or_else(|| app_error("missing toolchain directory"))?,
    );
    let output_directory = PathBuf::from(
        arguments
            .get(6)
            .ok_or_else(|| app_error("missing output directory"))?,
    );
    let source_commit = arguments
        .get(7)
        .ok_or_else(|| app_error("missing source commit"))?
        .clone();
    if source_commit.len() != 40 || !source_commit.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return Err(app_error(
            "source commit must be a full hexadecimal Git hash",
        ));
    }
    if output_directory.exists() && fs::read_dir(&output_directory)?.next().is_some() {
        return Err(app_error("enumeration output directory is not empty"));
    }
    fs::create_dir_all(&output_directory)?;
    let output_directory = fs::canonicalize(output_directory)?;
    let runner = fs::canonicalize(env::current_exe()?)?;
    let runner_bytes = fs::read(&runner)?;
    let runner_sha256 = hex_digest(&runner_bytes);
    let seed_manifest: SeedManifest = serde_json::from_slice(&fs::read(&seed_manifest_path)?)?;
    let cadical = fs::canonicalize(toolchain_directory.join("bin/cadical"))?;
    let drat_trim = fs::canonicalize(toolchain_directory.join("bin/drat-trim"))?;
    let cadical_sha256 = hex_digest(&fs::read(&cadical)?);
    let drat_trim_sha256 = hex_digest(&fs::read(&drat_trim)?);
    if cadical_sha256 != "dd2eb780dc696539639a80c75e4ce6b7d468e889a62f24232474a307be026dc8"
        || drat_trim_sha256 != "11928317347a53f2699a0278c7b2156320057318c9ac5cbc8eb2174383b501ce"
    {
        return Err(app_error("toolchain executable hash"));
    }
    let domain = if operand_bits == 4 {
        "btms1/cadical/heldout"
    } else {
        "btms1/cadical/training"
    };
    let assignments = (0..1u64 << (2 * operand_bits)).collect::<Vec<_>>();
    let mut formula =
        EncodedFormula::build(operand_bits, width_bound, assignments.clone()).map_err(app_error)?;
    let control_candidate = registered_control(operand_bits).map_err(app_error)?;
    if let Some(counterexample) = control_candidate
        .first_counterexample()
        .map_err(app_error)?
    {
        return Err(app_error(format!(
            "registered control failed exhaustive replay: {}",
            serde_json::to_string(&counterexample)?
        )));
    }
    let mut meter = Meter::new(Limits::default());
    let control_report = control_candidate.lower_strict(&mut meter)?;
    if control_report.shared_width != width_bound {
        return Err(app_error(
            "enumeration width differs from registered control",
        ));
    }
    write_json(
        &output_directory.join("registered-control-candidate.json"),
        &control_candidate,
    )?;
    write_json(
        &output_directory.join("registered-control-strict-report.json"),
        &control_report,
    )?;
    write_json(
        &output_directory.join("registered-control-exact-score.json"),
        &serde_json::json!({
            "schema": "isogeny-labs/btms1-exact-score/v1",
            "model": "registered-control",
            "strict_width": control_report.strict_width,
            "strict_table_operations_exact": control_report.strict_table_operations_exact.to_string(),
            "strict_edges": control_report.strict_edges,
            "strict_maximum_degree": control_report.strict_maximum_degree,
            "live_nonconstant_gates": control_report.live_nonconstant_gates,
            "canonical_sha256": control_report.canonical_sha256,
        }),
    )?;
    write_json(
        &output_directory.join("precall.json"),
        &serde_json::json!({
            "schema": "isogeny-labs/btms1-enumeration-precall/v1",
            "operand_bits": operand_bits,
            "width_bound": width_bound,
            "source_commit": source_commit,
            "runner": {
                "path": runner,
                "sha256": runner_sha256,
                "bytes": runner_bytes.len(),
            },
            "seed_manifest": seed_manifest_path,
            "seed_domain": domain,
            "seed_fields": ["operand_bits", "width_bound", 0, "model_index"],
            "toolchain": {
                "cadical": cadical,
                "cadical_sha256": cadical_sha256,
                "drat_trim": drat_trim,
                "drat_trim_sha256": drat_trim_sha256,
            },
            "limits": {
                "threads": 1,
                "address_space_bytes": 2147483648u64,
                "command_wall_seconds": 120,
                "models": 16,
            },
            "complete_assignments": assignments,
            "initial_formula": formula.manifest(),
            "blocking_scope": "selected gate operations, all three selected gate sources, and selected outputs; order/fill/simulation auxiliaries excluded",
            "registered_control": control_report,
        }),
    )?;

    let mut models = Vec::<serde_json::Value>::new();
    let mut reports = Vec::<StrictReport>::new();
    for model_index in 0..16usize {
        let model_directory = output_directory.join(format!("model-{model_index:02}"));
        fs::create_dir(&model_directory)?;
        let formula_path = model_directory.join("formula.cnf");
        let variable_path = model_directory.join("variables.json");
        let proof_path = model_directory.join("proof.drat");
        fs::write(&formula_path, formula.cnf_bytes())?;
        let manifest = formula.manifest();
        write_json(&variable_path, &manifest)?;
        let seed = derive_seed(
            &seed_manifest,
            domain,
            &[
                operand_bits as u64,
                width_bound as u64,
                0,
                model_index as u64,
            ],
        )
        .map_err(app_error)?;
        write_json(&model_directory.join("seed.json"), &seed)?;
        let solver_arguments = vec![
            format!("--seed={}", seed.cadical_seed),
            "--no-binary".to_owned(),
            "-t".to_owned(),
            "120".to_owned(),
            formula_path.display().to_string(),
            proof_path.display().to_string(),
        ];
        let solver_call = run_limited(
            &cadical,
            &solver_arguments,
            &model_directory.join("solver.stdout"),
            &model_directory.join("solver.stderr"),
        )?;
        write_json(&model_directory.join("solver-call.json"), &solver_call)?;
        let solver_stdout = fs::read(model_directory.join("solver.stdout"))?;
        let solver_stderr = fs::read(model_directory.join("solver.stderr"))?;

        match solver_call.status_code {
            Some(10) => {
                let model_text = std::str::from_utf8(&solver_stdout)
                    .map_err(|_| app_error("solver stdout is not UTF-8"))?;
                let model =
                    SatModel::parse(model_text, formula.cnf.names.len()).map_err(app_error)?;
                let candidate = formula.decode(&model).map_err(app_error)?;
                if let Some(counterexample) = candidate.first_counterexample().map_err(app_error)? {
                    return Err(app_error(format!(
                        "enumerated candidate failed exhaustive replay: {}",
                        serde_json::to_string(&counterexample)?
                    )));
                }
                write_json(&model_directory.join("candidate.json"), &candidate)?;
                write_json(
                    &model_directory.join("replay.json"),
                    &serde_json::json!({
                        "exhaustive_assignments": assignments.len(),
                        "counterexample": null,
                    }),
                )?;
                let mut meter = Meter::new(Limits::default());
                let report = candidate.lower_strict(&mut meter)?;
                write_json(&model_directory.join("strict-report.json"), &report)?;
                let blocker = formula.circuit_blocking_clause(&model).map_err(app_error)?;
                let blocked_selection_names = blocker
                    .iter()
                    .map(|literal| formula.cnf.names[literal.unsigned_abs() as usize - 1].clone())
                    .collect::<Vec<_>>();
                let blocker_bytes = serde_json::to_vec(&blocker)?;
                write_json(
                    &model_directory.join("circuit-blocker.json"),
                    &serde_json::json!({
                        "schema": "isogeny-labs/btms1-circuit-blocker/v1",
                        "model_index": model_index,
                        "literals": blocker,
                        "selected_names": blocked_selection_names,
                        "sha256": hex_digest(&blocker_bytes),
                        "excludes_current_model": true,
                    }),
                )?;
                models.push(serde_json::json!({
                    "model_index": model_index,
                    "formula_sha256": manifest.cnf_sha256,
                    "solver": solver_call,
                    "canonical_sha256": report.canonical_sha256,
                    "strict_report": report,
                    "blocker_sha256": hex_digest(&blocker_bytes),
                }));
                reports.push(report);
                formula.cnf.clause(blocker);
                let status = if models.len() == 16 {
                    "MODEL_LIMIT"
                } else {
                    "IN_PROGRESS"
                };
                let summary = enumeration_summary(
                    status,
                    operand_bits,
                    width_bound,
                    &models,
                    &reports,
                    &control_report,
                    serde_json::Value::Null,
                );
                write_json(&output_directory.join("enumeration.json"), &summary)?;
                if models.len() == 16 {
                    println!("{}", serde_json::to_string_pretty(&summary)?);
                    return Ok(());
                }
            }
            Some(20) => {
                if !proof_path.is_file() {
                    return Err(app_error("enumeration UNSAT result lacks proof"));
                }
                let proof_control = run_proof_control(
                    &formula_path,
                    &proof_path,
                    &drat_trim,
                    &model_directory.join("proof-control-v3"),
                )?;
                write_json(
                    &model_directory.join("proof-control-v3.json"),
                    &proof_control,
                )?;
                if !proof_control.admitted {
                    return Err(app_error("enumeration proof boundary control failed"));
                }
                let summary = enumeration_summary(
                    "EXHAUSTED",
                    operand_bits,
                    width_bound,
                    &models,
                    &reports,
                    &control_report,
                    serde_json::json!({
                        "model_index": model_index,
                        "formula_sha256": manifest.cnf_sha256,
                        "solver": solver_call,
                        "proof_control": proof_control,
                    }),
                );
                write_json(&output_directory.join("enumeration.json"), &summary)?;
                println!("{}", serde_json::to_string_pretty(&summary)?);
                return Ok(());
            }
            Some(124) | Some(137) | Some(143) => {
                let summary = enumeration_summary(
                    "TIMEOUT_OR_RESOURCE",
                    operand_bits,
                    width_bound,
                    &models,
                    &reports,
                    &control_report,
                    serde_json::json!({
                        "model_index": model_index,
                        "formula_sha256": manifest.cnf_sha256,
                        "solver": solver_call,
                        "stderr_sha256": hex_digest(&solver_stderr),
                    }),
                );
                write_json(&output_directory.join("enumeration.json"), &summary)?;
                println!("{}", serde_json::to_string_pretty(&summary)?);
                return Ok(());
            }
            _ => {
                let summary = enumeration_summary(
                    "INVALID",
                    operand_bits,
                    width_bound,
                    &models,
                    &reports,
                    &control_report,
                    serde_json::json!({
                        "model_index": model_index,
                        "formula_sha256": manifest.cnf_sha256,
                        "solver": solver_call,
                        "stderr_sha256": hex_digest(&solver_stderr),
                    }),
                );
                write_json(&output_directory.join("enumeration.json"), &summary)?;
                return Err(app_error("invalid enumeration solver exit"));
            }
        }
    }
    Err(app_error("enumeration loop ended without terminal status"))
}

fn command_resume_enumeration(arguments: &[String]) -> AppResult<()> {
    let operand_bits = parse_usize(arguments.get(2), "operand bits")?;
    let width_bound = parse_usize(arguments.get(3), "width bound")?;
    if (operand_bits, width_bound) != (2, 4) {
        return Err(app_error(
            "amendment-004 resume is frozen to operand bits 2 and width bound 4",
        ));
    }
    let prior_directory = fs::canonicalize(PathBuf::from(
        arguments
            .get(4)
            .ok_or_else(|| app_error("missing prior enumeration directory"))?,
    ))?;
    let seed_manifest_path = fs::canonicalize(PathBuf::from(
        arguments
            .get(5)
            .ok_or_else(|| app_error("missing seed manifest"))?,
    ))?;
    let toolchain_directory = PathBuf::from(
        arguments
            .get(6)
            .ok_or_else(|| app_error("missing toolchain directory"))?,
    );
    let output_directory = PathBuf::from(
        arguments
            .get(7)
            .ok_or_else(|| app_error("missing output directory"))?,
    );
    let source_commit = arguments
        .get(8)
        .ok_or_else(|| app_error("missing source commit"))?
        .clone();
    if source_commit.len() != 40 || !source_commit.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return Err(app_error(
            "source commit must be a full hexadecimal Git hash",
        ));
    }
    if output_directory.exists() && fs::read_dir(&output_directory)?.next().is_some() {
        return Err(app_error("resume output directory is not empty"));
    }

    let ResumePrefix {
        mut formula,
        control_candidate,
        control_report,
        mut models,
        mut reports,
        verification,
    } = prepare_resume_prefix(&prior_directory, &seed_manifest_path)?;
    if models.len() != 14 || reports.len() != 14 {
        return Err(app_error("resume prefix did not import exactly 14 models"));
    }

    let seed_manifest: SeedManifest = serde_json::from_slice(&fs::read(&seed_manifest_path)?)?;
    let cadical = fs::canonicalize(toolchain_directory.join("bin/cadical"))?;
    let drat_trim = fs::canonicalize(toolchain_directory.join("bin/drat-trim"))?;
    let cadical_sha256 = hex_digest(&fs::read(&cadical)?);
    let drat_trim_sha256 = hex_digest(&fs::read(&drat_trim)?);
    if cadical_sha256 != "dd2eb780dc696539639a80c75e4ce6b7d468e889a62f24232474a307be026dc8"
        || drat_trim_sha256 != "11928317347a53f2699a0278c7b2156320057318c9ac5cbc8eb2174383b501ce"
    {
        return Err(app_error("toolchain executable hash"));
    }
    let runner = fs::canonicalize(env::current_exe()?)?;
    let runner_bytes = fs::read(&runner)?;
    let runner_sha256 = hex_digest(&runner_bytes);

    fs::create_dir_all(&output_directory)?;
    let output_directory = fs::canonicalize(output_directory)?;
    write_json(
        &output_directory.join("registered-control-candidate.json"),
        &control_candidate,
    )?;
    write_json(
        &output_directory.join("registered-control-strict-report.json"),
        &control_report,
    )?;
    write_json(
        &output_directory.join("registered-control-exact-score.json"),
        &serde_json::json!({
            "schema": "isogeny-labs/btms1-exact-score/v1",
            "model": "registered-control",
            "strict_width": control_report.strict_width,
            "strict_table_operations_exact": control_report.strict_table_operations_exact.to_string(),
            "strict_edges": control_report.strict_edges,
            "strict_maximum_degree": control_report.strict_maximum_degree,
            "live_nonconstant_gates": control_report.live_nonconstant_gates,
            "canonical_sha256": control_report.canonical_sha256,
        }),
    )?;
    let verification_path = output_directory.join("resume-prefix-verification.json");
    write_json(&verification_path, &verification)?;
    let verification_sha256 = hex_digest(&fs::read(&verification_path)?);
    write_json(
        &output_directory.join("precall.json"),
        &serde_json::json!({
            "schema": "isogeny-labs/btms1-enumeration-resume-precall/v1",
            "operand_bits": operand_bits,
            "width_bound": width_bound,
            "source_commit": source_commit,
            "runner": {
                "path": runner,
                "sha256": runner_sha256,
                "bytes": runner_bytes.len(),
            },
            "seed_manifest": seed_manifest_path,
            "seed_manifest_sha256": hex_digest(&fs::read(&seed_manifest_path)?),
            "seed_domain": "btms1/cadical/training",
            "seed_fields": ["operand_bits", "width_bound", 0, "model_index"],
            "prior_enumeration_directory": prior_directory,
            "resume_prefix_verification": verification_path,
            "resume_prefix_verification_sha256": verification_sha256,
            "imported_model_indices": (0..14usize).collect::<Vec<_>>(),
            "first_new_model_index": 14,
            "toolchain": {
                "cadical": cadical,
                "cadical_sha256": cadical_sha256,
                "drat_trim": drat_trim,
                "drat_trim_sha256": drat_trim_sha256,
            },
            "limits": {
                "threads": 1,
                "address_space_bytes": 2147483648u64,
                "command_wall_seconds": 120,
                "models": 16,
                "new_solver_calls_maximum": 2,
            },
            "model_14_formula": formula.manifest(),
            "blocking_scope": "selected gate operations, all three selected gate sources, and selected outputs; order/fill/simulation auxiliaries excluded",
            "registered_control": control_report,
            "registered_control_exact_table_operations": control_report.strict_table_operations_exact.to_string(),
        }),
    )?;

    let assignments = (0..16u64).collect::<Vec<_>>();
    for model_index in 14..16usize {
        let model_directory = output_directory.join(format!("model-{model_index:02}"));
        fs::create_dir(&model_directory)?;
        let formula_path = model_directory.join("formula.cnf");
        let variable_path = model_directory.join("variables.json");
        let proof_path = model_directory.join("proof.drat");
        fs::write(&formula_path, formula.cnf_bytes())?;
        let manifest = formula.manifest();
        write_json(&variable_path, &manifest)?;
        let seed = derive_seed(
            &seed_manifest,
            "btms1/cadical/training",
            &[2, 4, 0, model_index as u64],
        )
        .map_err(app_error)?;
        write_json(&model_directory.join("seed.json"), &seed)?;
        let solver_arguments = vec![
            format!("--seed={}", seed.cadical_seed),
            "--no-binary".to_owned(),
            "-t".to_owned(),
            "120".to_owned(),
            formula_path.display().to_string(),
            proof_path.display().to_string(),
        ];
        let solver_call = run_limited(
            &cadical,
            &solver_arguments,
            &model_directory.join("solver.stdout"),
            &model_directory.join("solver.stderr"),
        )?;
        write_json(&model_directory.join("solver-call.json"), &solver_call)?;
        let solver_stdout = fs::read(model_directory.join("solver.stdout"))?;
        let solver_stderr = fs::read(model_directory.join("solver.stderr"))?;

        match solver_call.status_code {
            Some(10) => {
                let model_text = std::str::from_utf8(&solver_stdout)
                    .map_err(|_| app_error("solver stdout is not UTF-8"))?;
                let model =
                    SatModel::parse(model_text, formula.cnf.names.len()).map_err(app_error)?;
                if !formula.cnf.satisfied_by(&model) {
                    return Err(app_error("resumed model does not satisfy emitted formula"));
                }
                let candidate = formula.decode(&model).map_err(app_error)?;
                if let Some(counterexample) = candidate.first_counterexample().map_err(app_error)? {
                    return Err(app_error(format!(
                        "resumed candidate failed exhaustive replay: {}",
                        serde_json::to_string(&counterexample)?
                    )));
                }
                write_json(&model_directory.join("candidate.json"), &candidate)?;
                write_json(
                    &model_directory.join("replay.json"),
                    &serde_json::json!({
                        "exhaustive_assignments": assignments.len(),
                        "counterexample": null,
                    }),
                )?;
                let mut meter = Meter::new(Limits::default());
                let report = candidate.lower_strict(&mut meter)?;
                write_json(&model_directory.join("strict-report.json"), &report)?;
                write_json(
                    &model_directory.join("exact-score.json"),
                    &serde_json::json!({
                        "schema": "isogeny-labs/btms1-exact-score/v1",
                        "model_index": model_index,
                        "strict_width": report.strict_width,
                        "strict_table_operations_exact": report.strict_table_operations_exact.to_string(),
                        "strict_edges": report.strict_edges,
                        "strict_maximum_degree": report.strict_maximum_degree,
                        "live_nonconstant_gates": report.live_nonconstant_gates,
                        "canonical_sha256": report.canonical_sha256,
                    }),
                )?;
                let blocker_literals =
                    formula.circuit_blocking_clause(&model).map_err(app_error)?;
                let blocked_selection_names = blocker_literals
                    .iter()
                    .map(|literal| formula.cnf.names[literal.unsigned_abs() as usize - 1].clone())
                    .collect::<Vec<_>>();
                let blocker_sha256 = hex_digest(&serde_json::to_vec(&blocker_literals)?);
                let blocker = CircuitBlocker {
                    schema: CIRCUIT_BLOCKER_SCHEMA.to_owned(),
                    model_index,
                    literals: blocker_literals,
                    selected_names: blocked_selection_names,
                    sha256: blocker_sha256.clone(),
                    excludes_current_model: true,
                };
                validate_circuit_blocker(&formula, &model, model_index, &blocker)
                    .map_err(app_error)?;
                if blocker.literals.len() != 44 {
                    return Err(app_error("resumed blocker is not 44 literals"));
                }
                write_json(&model_directory.join("circuit-blocker.json"), &blocker)?;
                models.push(serde_json::json!({
                    "model_index": model_index,
                    "formula_sha256": manifest.cnf_sha256,
                    "solver": solver_call,
                    "canonical_sha256": report.canonical_sha256,
                    "strict_report": report,
                    "blocker_sha256": blocker_sha256,
                }));
                reports.push(report);
                formula.cnf.clause(blocker.literals);
                let status = if models.len() == 16 {
                    "MODEL_LIMIT"
                } else {
                    "IN_PROGRESS"
                };
                let summary = enumeration_summary(
                    status,
                    operand_bits,
                    width_bound,
                    &models,
                    &reports,
                    &control_report,
                    serde_json::Value::Null,
                );
                write_json(&output_directory.join("enumeration.json"), &summary)?;
                if models.len() == 16 {
                    println!("{}", serde_json::to_string_pretty(&summary)?);
                    return Ok(());
                }
            }
            Some(20) => {
                if !proof_path.is_file() {
                    return Err(app_error("resumed UNSAT result lacks proof"));
                }
                let proof_control = run_proof_control(
                    &formula_path,
                    &proof_path,
                    &drat_trim,
                    &model_directory.join("proof-control-v3"),
                )?;
                write_json(
                    &model_directory.join("proof-control-v3.json"),
                    &proof_control,
                )?;
                if !proof_control.admitted {
                    return Err(app_error("resumed proof boundary control failed"));
                }
                let summary = enumeration_summary(
                    "EXHAUSTED",
                    operand_bits,
                    width_bound,
                    &models,
                    &reports,
                    &control_report,
                    serde_json::json!({
                        "model_index": model_index,
                        "formula_sha256": manifest.cnf_sha256,
                        "solver": solver_call,
                        "proof_control": proof_control,
                    }),
                );
                write_json(&output_directory.join("enumeration.json"), &summary)?;
                println!("{}", serde_json::to_string_pretty(&summary)?);
                return Ok(());
            }
            Some(124) | Some(137) | Some(143) => {
                let summary = enumeration_summary(
                    "TIMEOUT_OR_RESOURCE",
                    operand_bits,
                    width_bound,
                    &models,
                    &reports,
                    &control_report,
                    serde_json::json!({
                        "model_index": model_index,
                        "formula_sha256": manifest.cnf_sha256,
                        "solver": solver_call,
                        "stderr_sha256": hex_digest(&solver_stderr),
                    }),
                );
                write_json(&output_directory.join("enumeration.json"), &summary)?;
                println!("{}", serde_json::to_string_pretty(&summary)?);
                return Ok(());
            }
            _ => {
                let summary = enumeration_summary(
                    "INVALID",
                    operand_bits,
                    width_bound,
                    &models,
                    &reports,
                    &control_report,
                    serde_json::json!({
                        "model_index": model_index,
                        "formula_sha256": manifest.cnf_sha256,
                        "solver": solver_call,
                        "stderr_sha256": hex_digest(&solver_stderr),
                    }),
                );
                write_json(&output_directory.join("enumeration.json"), &summary)?;
                return Err(app_error("invalid resumed enumeration solver exit"));
            }
        }
    }
    Err(app_error("resume loop ended without terminal status"))
}

fn command_solve_cell(arguments: &[String]) -> AppResult<()> {
    let operand_bits = parse_usize(arguments.get(2), "operand bits")?;
    let width_bound = parse_usize(arguments.get(3), "width bound")?;
    let seed_manifest_path = PathBuf::from(
        arguments
            .get(4)
            .ok_or_else(|| app_error("missing seed manifest"))?,
    );
    let toolchain_directory = PathBuf::from(
        arguments
            .get(5)
            .ok_or_else(|| app_error("missing toolchain directory"))?,
    );
    let output_directory = PathBuf::from(
        arguments
            .get(6)
            .ok_or_else(|| app_error("missing output directory"))?,
    );
    let source_commit = arguments
        .get(7)
        .ok_or_else(|| app_error("missing source commit"))?
        .clone();
    if source_commit.len() != 40 || !source_commit.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return Err(app_error(
            "source commit must be a full hexadecimal Git hash",
        ));
    }
    if output_directory.exists() && fs::read_dir(&output_directory)?.next().is_some() {
        return Err(app_error("solve-cell output directory is not empty"));
    }
    fs::create_dir_all(&output_directory)?;
    let output_directory = fs::canonicalize(output_directory)?;
    let runner = fs::canonicalize(env::current_exe()?)?;
    let runner_bytes = fs::read(&runner)?;
    let runner_sha256 = hex_digest(&runner_bytes);

    let seed_manifest: SeedManifest = serde_json::from_slice(&fs::read(&seed_manifest_path)?)?;
    let cadical = fs::canonicalize(toolchain_directory.join("bin/cadical"))?;
    let drat_trim = fs::canonicalize(toolchain_directory.join("bin/drat-trim"))?;
    let cadical_sha256 = hex_digest(&fs::read(&cadical)?);
    let drat_trim_sha256 = hex_digest(&fs::read(&drat_trim)?);
    if cadical_sha256 != "dd2eb780dc696539639a80c75e4ce6b7d468e889a62f24232474a307be026dc8"
        || drat_trim_sha256 != "11928317347a53f2699a0278c7b2156320057318c9ac5cbc8eb2174383b501ce"
    {
        return Err(app_error("toolchain executable hash"));
    }
    let domain = if operand_bits == 4 {
        "btms1/cadical/heldout"
    } else {
        "btms1/cadical/training"
    };
    let mut samples = initial_assignments(operand_bits).map_err(app_error)?;
    let mut rounds = Vec::new();
    write_json(
        &output_directory.join("precall.json"),
        &serde_json::json!({
            "schema": "isogeny-labs/btms1-precall/v1",
            "operand_bits": operand_bits,
            "width_bound": width_bound,
            "source_commit": source_commit,
            "runner": {
                "path": runner,
                "sha256": runner_sha256,
                "bytes": runner_bytes.len(),
            },
            "seed_manifest": seed_manifest_path,
            "toolchain": {
                "cadical": cadical,
                "cadical_sha256": cadical_sha256,
                "drat_trim": drat_trim,
                "drat_trim_sha256": drat_trim_sha256,
            },
            "limits": {
                "threads": 1,
                "address_space_bytes": 2147483648u64,
                "command_wall_seconds": 120,
                "cegis_rounds": 32,
            },
            "initial_assignments": samples,
        }),
    )?;

    for round in 0..32usize {
        let round_directory = output_directory.join(format!("round-{round:02}"));
        fs::create_dir(&round_directory)?;
        let formula =
            EncodedFormula::build(operand_bits, width_bound, samples.clone()).map_err(app_error)?;
        let formula_path = round_directory.join("formula.cnf");
        let variable_path = round_directory.join("variables.json");
        let proof_path = round_directory.join("proof.drat");
        fs::write(&formula_path, formula.cnf_bytes())?;
        write_json(&variable_path, &formula.manifest())?;
        let seed = derive_seed(
            &seed_manifest,
            domain,
            &[operand_bits as u64, width_bound as u64, round as u64, 0],
        )
        .map_err(app_error)?;
        write_json(&round_directory.join("seed.json"), &seed)?;
        let solver_arguments = vec![
            format!("--seed={}", seed.cadical_seed),
            "--no-binary".to_owned(),
            "-t".to_owned(),
            "120".to_owned(),
            formula_path.display().to_string(),
            proof_path.display().to_string(),
        ];
        let solver_call = run_limited(
            &cadical,
            &solver_arguments,
            &round_directory.join("solver.stdout"),
            &round_directory.join("solver.stderr"),
        )?;
        write_json(&round_directory.join("solver-call.json"), &solver_call)?;
        let solver_stdout = fs::read(round_directory.join("solver.stdout"))?;
        let solver_stderr = fs::read(round_directory.join("solver.stderr"))?;
        let formula_sha256 = formula.manifest().cnf_sha256;

        match solver_call.status_code {
            Some(10) => {
                let model_text = std::str::from_utf8(&solver_stdout)
                    .map_err(|_| app_error("solver stdout is not UTF-8"))?;
                let model =
                    SatModel::parse(model_text, formula.cnf.names.len()).map_err(app_error)?;
                let candidate = formula.decode(&model).map_err(app_error)?;
                write_json(&round_directory.join("candidate.json"), &candidate)?;
                let counterexample = candidate.first_counterexample().map_err(app_error)?;
                write_json(
                    &round_directory.join("replay.json"),
                    &serde_json::json!({
                        "exhaustive_assignments": 1u64 << (2 * operand_bits),
                        "counterexample": counterexample,
                    }),
                )?;
                if let Some(counterexample) = counterexample {
                    if !samples.contains(&counterexample.packed_assignment) {
                        samples.push(counterexample.packed_assignment);
                        samples.sort_unstable();
                    } else {
                        return Err(app_error("repeated CEGIS counterexample"));
                    }
                    rounds.push(serde_json::json!({
                        "round": round,
                        "formula_sha256": formula_sha256,
                        "solver": solver_call,
                        "status": "COUNTEREXAMPLE",
                        "counterexample": counterexample,
                    }));
                    continue;
                }
                let mut meter = Meter::new(Limits::default());
                let report = candidate.lower_strict(&mut meter)?;
                write_json(&round_directory.join("strict-report.json"), &report)?;
                rounds.push(serde_json::json!({
                    "round": round,
                    "formula_sha256": formula_sha256,
                    "solver": solver_call,
                    "status": "SAT_REPLAYED",
                    "strict_report": report,
                }));
                let summary = serde_json::json!({
                    "schema": "isogeny-labs/btms1-cell/v1",
                    "operand_bits": operand_bits,
                    "width_bound": width_bound,
                    "status": "SAT",
                    "rounds": rounds,
                    "final_assignments": samples,
                });
                write_json(&output_directory.join("cell.json"), &summary)?;
                println!("{}", serde_json::to_string_pretty(&summary)?);
                return Ok(());
            }
            Some(20) => {
                if !proof_path.is_file() {
                    return Err(app_error("UNSAT result lacks proof"));
                }
                let proof = fs::read(&proof_path)?;
                let proof_control = run_proof_control(
                    &formula_path,
                    &proof_path,
                    &drat_trim,
                    &round_directory.join("proof-control-v3"),
                )?;
                write_json(
                    &round_directory.join("proof-control-v3.json"),
                    &proof_control,
                )?;
                if !proof_control.admitted {
                    return Err(app_error("proof boundary control failed"));
                }
                rounds.push(serde_json::json!({
                    "round": round,
                    "formula_sha256": formula_sha256,
                    "solver": solver_call,
                    "status": "UNSAT_PROOF_CHECKED",
                    "proof_sha256": hex_digest(&proof),
                    "proof_bytes": proof.len(),
                    "proof_control": proof_control,
                }));
                let summary = serde_json::json!({
                    "schema": "isogeny-labs/btms1-cell/v1",
                    "operand_bits": operand_bits,
                    "width_bound": width_bound,
                    "status": "UNSAT",
                    "rounds": rounds,
                    "final_assignments": samples,
                });
                write_json(&output_directory.join("cell.json"), &summary)?;
                println!("{}", serde_json::to_string_pretty(&summary)?);
                return Ok(());
            }
            Some(124) | Some(137) | Some(143) => {
                rounds.push(serde_json::json!({
                    "round": round,
                    "formula_sha256": formula_sha256,
                    "solver": solver_call,
                    "status": "TIMEOUT_OR_RESOURCE",
                    "stderr_sha256": hex_digest(&solver_stderr),
                }));
                let summary = serde_json::json!({
                    "schema": "isogeny-labs/btms1-cell/v1",
                    "operand_bits": operand_bits,
                    "width_bound": width_bound,
                    "status": "TIMEOUT_OR_RESOURCE",
                    "rounds": rounds,
                    "final_assignments": samples,
                });
                write_json(&output_directory.join("cell.json"), &summary)?;
                println!("{}", serde_json::to_string_pretty(&summary)?);
                return Ok(());
            }
            _ => {
                rounds.push(serde_json::json!({
                    "round": round,
                    "formula_sha256": formula_sha256,
                    "solver": solver_call,
                    "status": "INVALID_SOLVER_EXIT",
                    "stderr_sha256": hex_digest(&solver_stderr),
                }));
                let summary = serde_json::json!({
                    "schema": "isogeny-labs/btms1-cell/v1",
                    "operand_bits": operand_bits,
                    "width_bound": width_bound,
                    "status": "INVALID",
                    "rounds": rounds,
                    "final_assignments": samples,
                });
                write_json(&output_directory.join("cell.json"), &summary)?;
                return Err(app_error("invalid solver exit"));
            }
        }
    }
    let summary = serde_json::json!({
        "schema": "isogeny-labs/btms1-cell/v1",
        "operand_bits": operand_bits,
        "width_bound": width_bound,
        "status": "CEGIS_LIMIT",
        "rounds": rounds,
        "final_assignments": samples,
    });
    write_json(&output_directory.join("cell.json"), &summary)?;
    println!("{}", serde_json::to_string_pretty(&summary)?);
    Ok(())
}

fn command_replay(arguments: &[String]) -> AppResult<()> {
    let candidate_path = PathBuf::from(
        arguments
            .get(2)
            .ok_or_else(|| app_error("missing candidate path"))?,
    );
    let report_path = PathBuf::from(
        arguments
            .get(3)
            .ok_or_else(|| app_error("missing report path"))?,
    );
    let candidate = read_candidate(&candidate_path)?;
    if let Some(counterexample) = candidate.first_counterexample().map_err(app_error)? {
        return Err(app_error(format!(
            "candidate failed exhaustive replay: {}",
            serde_json::to_string(&counterexample)?
        )));
    }
    let mut meter = Meter::new(Limits::default());
    let report = candidate.lower_strict(&mut meter)?;
    write_json(&report_path, &report)?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

fn command_normalize(arguments: &[String]) -> AppResult<()> {
    let candidate_path = PathBuf::from(
        arguments
            .get(2)
            .ok_or_else(|| app_error("missing candidate path"))?,
    );
    let normalized_path = PathBuf::from(
        arguments
            .get(3)
            .ok_or_else(|| app_error("missing normalized candidate path"))?,
    );
    let report_path = PathBuf::from(
        arguments
            .get(4)
            .ok_or_else(|| app_error("missing normalization report path"))?,
    );
    let source_bytes = fs::read(&candidate_path)?;
    let candidate = read_candidate(&candidate_path)?;
    let (normalized, normalization) = candidate.semantic_normalization().map_err(app_error)?;
    let first_semantic_difference = candidate
        .first_semantic_difference(&normalized)
        .map_err(app_error)?;
    if first_semantic_difference.is_some() {
        return Err(app_error(
            "normalized candidate is not semantically equivalent",
        ));
    }
    write_json(&normalized_path, &normalized)?;
    let normalized_bytes = fs::read(&normalized_path)?;

    let mut source_meter = Meter::new(Limits::default());
    let source_strict_report = candidate.lower_strict(&mut source_meter)?;
    let source_strict_table_operations_exact = source_strict_report
        .strict_table_operations_exact
        .to_string();
    let mut normalized_meter = Meter::new(Limits::default());
    let normalized_strict_report = normalized.lower_strict(&mut normalized_meter)?;
    let normalized_strict_table_operations_exact = normalized_strict_report
        .strict_table_operations_exact
        .to_string();
    let normalized_score_versus_source =
        match compare_strict_reports(&normalized_strict_report, &source_strict_report) {
            Ordering::Less => "BETTER",
            Ordering::Equal => "EQUAL",
            Ordering::Greater => "WORSE",
        };
    let report = SemanticNormalizationReport {
        schema: NORMALIZATION_SCHEMA,
        source_candidate_sha256: hex_digest(&source_bytes),
        normalized_candidate_sha256: hex_digest(&normalized_bytes),
        exhaustive_assignments: 1u64 << (2 * candidate.operand_bits),
        semantic_equivalent: true,
        first_semantic_difference,
        normalization,
        source_strict_report,
        source_strict_table_operations_exact,
        normalized_strict_report,
        normalized_strict_table_operations_exact,
        normalized_score_versus_source,
    };
    write_json(&report_path, &report)?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

fn command_carry_alias_audit(arguments: &[String]) -> AppResult<()> {
    let operand_bits = parse_usize(arguments.get(2), "operand bits")?;
    let output_directory = PathBuf::from(
        arguments
            .get(3)
            .ok_or_else(|| app_error("missing carry-alias output directory"))?,
    );
    if output_directory.exists() && fs::read_dir(&output_directory)?.next().is_some() {
        return Err(app_error("carry-alias output directory is not empty"));
    }
    fs::create_dir_all(&output_directory)?;

    let raw_control = registered_control(operand_bits).map_err(app_error)?;
    let (baseline, _) = raw_control.semantic_normalization().map_err(app_error)?;
    let (aliased, normalization) = baseline.global_alias_normalization().map_err(app_error)?;
    let semantic_difference = baseline
        .first_semantic_difference(&aliased)
        .map_err(app_error)?;
    if semantic_difference.is_some() {
        return Err(app_error("carry-alias candidate differs from baseline"));
    }
    if aliased.first_counterexample().map_err(app_error)?.is_some() {
        return Err(app_error("carry-alias candidate is not multiplication"));
    }

    let baseline_path = output_directory.join("baseline-candidate.json");
    let aliased_path = output_directory.join("aliased-candidate.json");
    write_json(&baseline_path, &baseline)?;
    write_json(&aliased_path, &aliased)?;
    let mut baseline_meter = Meter::new(Limits::default());
    let baseline_strict_report = baseline.lower_strict(&mut baseline_meter)?;
    let baseline_strict_table_operations_exact = baseline_strict_report
        .strict_table_operations_exact
        .to_string();
    let mut aliased_meter = Meter::new(Limits::default());
    let aliased_strict_report = aliased.lower_strict(&mut aliased_meter)?;
    let aliased_strict_table_operations_exact = aliased_strict_report
        .strict_table_operations_exact
        .to_string();
    let aliased_score_versus_baseline =
        match compare_strict_reports(&aliased_strict_report, &baseline_strict_report) {
            Ordering::Less => "BETTER",
            Ordering::Equal => "EQUAL",
            Ordering::Greater => "WORSE",
        };
    let report = CarryAliasAuditReport {
        schema: CARRY_ALIAS_AUDIT_SCHEMA,
        operand_bits,
        exhaustive_assignments: 1u64 << (2 * operand_bits),
        semantic_equivalent: true,
        multiplication_replay: true,
        normalization,
        baseline_candidate_sha256: hex_digest(&fs::read(&baseline_path)?),
        aliased_candidate_sha256: hex_digest(&fs::read(&aliased_path)?),
        baseline_strict_report,
        baseline_strict_table_operations_exact,
        aliased_strict_report,
        aliased_strict_table_operations_exact,
        aliased_score_versus_baseline,
    };
    write_json(&output_directory.join("report.json"), &report)?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

fn command_binary_factorization_panel(arguments: &[String]) -> AppResult<()> {
    let output_directory = PathBuf::from(
        arguments
            .get(2)
            .ok_or_else(|| app_error("missing binary-factor panel output directory"))?,
    );
    if output_directory.exists() && fs::read_dir(&output_directory)?.next().is_some() {
        return Err(app_error(
            "binary-factor panel output directory is not empty",
        ));
    }

    let configurations = panel_configurations();
    if configurations.len() != 163
        || configurations
            .iter()
            .enumerate()
            .any(|(index, configuration)| configuration.index != index)
    {
        return Err(app_error("binary-factor panel configuration count"));
    }
    let (xor_truth_control, majority_truth_controls) = panel_truth_controls();
    if xor_truth_control.instances != 3
        || xor_truth_control.assignments_per_instance != 8
        || xor_truth_control.failures != 0
        || majority_truth_controls.len() != 2
        || majority_truth_controls.iter().any(|control| {
            control.instances != 3 || control.assignments_per_instance != 8 || control.failures != 0
        })
    {
        return Err(app_error("binary-factor panel truth-table control"));
    }

    let baseline = panel_baseline().map_err(app_error)?;
    let baseline_bytes = panel_candidate_bytes(&baseline.candidate).map_err(app_error)?;
    let baseline_candidate_sha256 = hex_digest(&baseline_bytes);
    let baseline_rebuilt =
        build_panel_candidate(&baseline, &configurations[0]).map_err(app_error)?;
    if panel_candidate_bytes(&baseline_rebuilt.candidate).map_err(app_error)? != baseline_bytes {
        return Err(app_error("binary-factor panel baseline rebuild"));
    }

    let mut unique_by_hash = BTreeMap::<String, usize>::new();
    let mut unique_candidates = Vec::<UniquePanelCandidate>::new();
    let mut configuration_records = Vec::with_capacity(configurations.len());
    for configuration in &configurations {
        let built = build_panel_candidate(&baseline, configuration).map_err(app_error)?;
        let semantic_equivalent = baseline
            .candidate
            .first_semantic_difference(&built.candidate)
            .map_err(app_error)?
            .is_none();
        let multiplication_replay = built
            .candidate
            .first_counterexample()
            .map_err(app_error)?
            .is_none();
        if !semantic_equivalent || !multiplication_replay {
            return Err(app_error(format!(
                "binary-factor panel semantic failure at configuration {}",
                configuration.index
            )));
        }
        let bytes = panel_candidate_bytes(&built.candidate).map_err(app_error)?;
        let candidate_sha256 = hex_digest(&bytes);
        let unique_candidate_index = if let Some(&index) = unique_by_hash.get(&candidate_sha256) {
            if unique_candidates[index].candidate != built.candidate {
                return Err(app_error("binary-factor panel candidate hash collision"));
            }
            unique_candidates[index]
                .configuration_indices
                .push(configuration.index);
            index
        } else {
            let index = unique_candidates.len();
            unique_by_hash.insert(candidate_sha256.clone(), index);
            unique_candidates.push(UniquePanelCandidate {
                sha256: candidate_sha256.clone(),
                candidate: built.candidate,
                configuration_indices: vec![configuration.index],
            });
            index
        };
        configuration_records.push(PanelConfigurationRecord {
            configuration: configuration.clone(),
            candidate_sha256,
            unique_candidate_index,
            semantic_equivalent,
            multiplication_replay,
        });
    }
    if configuration_records[0].candidate_sha256 != baseline_candidate_sha256 {
        return Err(app_error("binary-factor panel baseline candidate digest"));
    }

    let mutation_evidence =
        panel_mutation_evidence(&baseline, &configurations).map_err(app_error)?;
    if mutation_evidence.len() != 3
        || mutation_evidence
            .iter()
            .any(|evidence| !evidence.control.detected)
    {
        return Err(app_error("binary-factor panel mutation control"));
    }

    let mut baseline_meter = Meter::new(Limits::default());
    let baseline_strict_report = baseline.candidate.lower_strict(&mut baseline_meter)?;
    let baseline_strict_table_operations_exact = baseline_strict_report
        .strict_table_operations_exact
        .to_string();
    if baseline_strict_report.strict_width != 8
        || baseline_strict_report.strict_lower_bound != 6
        || baseline_strict_report.strict_table_operations_exact != 6_482
        || baseline_strict_report.strict_edges != 87
        || baseline_strict_report.strict_maximum_degree != 4
        || baseline_strict_report.live_nonconstant_gates != 21
        || baseline_strict_report.canonical_sha256
            != "ba309879e084aa046693ffa779b8cdbecdb191c80ebcff230c0a703720def370"
        || !baseline_strict_report.canonical_roundtrip
    {
        return Err(app_error("binary-factor panel frozen baseline score"));
    }

    let mut candidate_records = Vec::with_capacity(unique_candidates.len());
    for unique in &unique_candidates {
        let strict_report = if unique.sha256 == baseline_candidate_sha256 {
            baseline_strict_report.clone()
        } else {
            let mut meter = Meter::new(Limits::default());
            unique.candidate.lower_strict(&mut meter)?
        };
        if !strict_report.canonical_roundtrip {
            return Err(app_error("binary-factor panel canonical roundtrip"));
        }
        candidate_records.push(PanelCandidateRecord {
            candidate_sha256: unique.sha256.clone(),
            configuration_indices: unique.configuration_indices.clone(),
            strict_table_operations_exact: strict_report.strict_table_operations_exact.to_string(),
            score_versus_baseline: panel_score_label(&strict_report, &baseline_strict_report),
            strict_report,
        });
    }
    let best_index = candidate_records
        .iter()
        .enumerate()
        .min_by(|(_, left), (_, right)| {
            compare_strict_reports(&left.strict_report, &right.strict_report)
                .then_with(|| left.candidate_sha256.cmp(&right.candidate_sha256))
        })
        .map(|(index, _)| index)
        .ok_or_else(|| app_error("binary-factor panel empty candidate set"))?;
    let best_record = &candidate_records[best_index];
    let best_candidate_sha256 = best_record.candidate_sha256.clone();
    let best_configuration_indices = best_record.configuration_indices.clone();
    let best_strict_report = best_record.strict_report.clone();
    let best_strict_table_operations_exact = best_record
        .strict_report
        .strict_table_operations_exact
        .to_string();
    let best_candidate = unique_candidates
        .iter()
        .find(|candidate| candidate.sha256 == best_candidate_sha256)
        .ok_or_else(|| app_error("binary-factor panel best candidate lookup"))?;
    let best_score_versus_baseline =
        panel_score_label(&best_record.strict_report, &baseline_strict_report);
    let verdict = if best_score_versus_baseline == "BETTER" {
        "BETTER_DISCOVERY"
    } else {
        "PANEL_STOP"
    };

    fs::create_dir_all(output_directory.join("candidates"))?;
    fs::create_dir_all(output_directory.join("mutations"))?;
    write_json(
        &output_directory.join("baseline-candidate.json"),
        &baseline.candidate,
    )?;
    write_json(
        &output_directory.join("best-candidate.json"),
        &best_candidate.candidate,
    )?;
    for unique in &unique_candidates {
        write_json(
            &output_directory
                .join("candidates")
                .join(format!("{}.json", unique.sha256)),
            &unique.candidate,
        )?;
    }
    for evidence in &mutation_evidence {
        write_json(
            &output_directory.join(&evidence.control.artifact),
            &evidence.mutant,
        )?;
    }

    let report = BinaryFactorizationPanelReport {
        schema: BINARY_FACTORIZATION_PANEL_SCHEMA,
        operand_bits: 3,
        slot_limit: gate_slots(3).map_err(app_error)?,
        labeled_configurations: configurations.len(),
        unique_candidates: unique_candidates.len(),
        exhaustive_assignments: 64,
        xor_sites: baseline.xor_sites,
        majority_sites: baseline.majority_sites,
        xor_truth_control,
        majority_truth_controls,
        mutation_controls: mutation_evidence
            .iter()
            .map(|evidence| evidence.control.clone())
            .collect(),
        semantic_equivalent_configurations: configuration_records
            .iter()
            .filter(|record| record.semantic_equivalent)
            .count(),
        multiplication_replay_configurations: configuration_records
            .iter()
            .filter(|record| record.multiplication_replay)
            .count(),
        baseline_candidate_sha256,
        baseline_strict_report: baseline_strict_report.clone(),
        baseline_strict_table_operations_exact,
        configurations: configuration_records,
        candidates: candidate_records,
        best_candidate_sha256,
        best_configuration_indices,
        best_strict_report,
        best_strict_table_operations_exact,
        best_score_versus_baseline,
        verdict,
    };
    write_json(&output_directory.join("report.json"), &report)?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

fn role_truth_control() -> RoleTruthControl {
    let mut failures = 0usize;
    for assignment in 0..8usize {
        let accumulated = assignment & 1 != 0;
        let partial = assignment & 2 != 0;
        let incoming_carry = assignment & 4 != 0;
        let direct = accumulated ^ partial ^ incoming_carry;
        let factorized = accumulated ^ (partial ^ incoming_carry);
        failures += usize::from(direct != factorized);
    }
    RoleTruthControl {
        assignments: 8,
        failures,
    }
}

fn role_audit_meter() -> Meter {
    Meter::new(Limits {
        steps: 100_000_000_000,
        vector: 100_000_000,
        bits: 10_000_000,
    })
}

fn strict_report_from_champion(
    candidate: &Candidate,
    instance: &StrictInstance,
    champion: &OrderChampion,
) -> AppResult<StrictReport> {
    candidate.strict_report_for_order(
        instance,
        champion.order.clone(),
        (champion.exact_table_operations_raw as f64).log2(),
    )
}

fn compare_order_scores(left: &OrderChampion, right: &OrderChampion) -> Ordering {
    left.width.cmp(&right.width).then_with(|| {
        left.exact_table_operations_raw
            .cmp(&right.exact_table_operations_raw)
    })
}

fn role_resource_regressions(
    baseline: &ExactResourceAudit,
    candidate: &ExactResourceAudit,
) -> Vec<&'static str> {
    let mut regressions = Vec::new();
    if candidate.scalar_additions_raw > baseline.scalar_additions_raw {
        regressions.push("SCALAR_ADDITIONS");
    }
    if candidate.scalar_multiplications_raw > baseline.scalar_multiplications_raw {
        regressions.push("SCALAR_MULTIPLICATIONS");
    }
    if candidate.maximum_coefficient_bits > baseline.maximum_coefficient_bits {
        regressions.push("MAXIMUM_COEFFICIENT_BITS");
    }
    if candidate.peak_live_table_entries > baseline.peak_live_table_entries {
        regressions.push("PEAK_LIVE_TABLE_ENTRIES");
    }
    if candidate.peak_live_payload_bits_raw > baseline.peak_live_payload_bits_raw {
        regressions.push("PEAK_LIVE_PAYLOAD_BITS");
    }
    if candidate.maximum_canonical_separator_rank > baseline.maximum_canonical_separator_rank {
        regressions.push("MAXIMUM_CANONICAL_SEPARATOR_RANK");
    }
    if candidate.maximum_width_attaining_best_balanced_rank
        > baseline.maximum_width_attaining_best_balanced_rank
    {
        regressions.push("MAXIMUM_WIDTH_ATTAINING_BEST_BALANCED_RANK");
    }
    regressions
}

fn payload_screen_regressions(screen: &ExactResourceScreen) -> Vec<&'static str> {
    let mut regressions = Vec::new();
    if screen.final_count != "256" {
        regressions.push("FINAL_COUNT");
    }
    if screen.scalar_additions_raw > PAYLOAD_RELOCATION_BASELINE_ADDITIONS {
        regressions.push("SCALAR_ADDITIONS");
    }
    if screen.scalar_multiplications_raw > PAYLOAD_RELOCATION_BASELINE_MULTIPLICATIONS {
        regressions.push("SCALAR_MULTIPLICATIONS");
    }
    if screen.maximum_coefficient_bits > PAYLOAD_RELOCATION_BASELINE_MAXIMUM_COEFFICIENT_BITS {
        regressions.push("MAXIMUM_COEFFICIENT_BITS");
    }
    if screen.peak_live_table_entries > PAYLOAD_RELOCATION_BASELINE_PEAK_ENTRIES {
        regressions.push("PEAK_LIVE_TABLE_ENTRIES");
    }
    if screen.peak_live_payload_bits_raw > PAYLOAD_RELOCATION_BASELINE_PEAK_PAYLOAD_BITS {
        regressions.push("PEAK_LIVE_PAYLOAD_BITS");
    }
    regressions
}

fn payload_full_regressions(audit: &ExactResourceAudit) -> Vec<&'static str> {
    let mut regressions = payload_screen_regressions(&ExactResourceScreen::from(audit));
    if audit.maximum_canonical_separator_rank > PAYLOAD_RELOCATION_BASELINE_MAXIMUM_CANONICAL_RANK {
        regressions.push("MAXIMUM_CANONICAL_SEPARATOR_RANK");
    }
    if audit.maximum_width_attaining_best_balanced_rank
        > PAYLOAD_RELOCATION_BASELINE_MAXIMUM_BALANCED_RANK
    {
        regressions.push("MAXIMUM_WIDTH_ATTAINING_BEST_BALANCED_RANK");
    }
    if audit.width_attaining_rank_audit_censored {
        regressions.push("RANK_AUDIT_CENSORED");
    }
    regressions
}

fn payload_structurally_eligible(width: usize, exact_table_operations: u128) -> bool {
    width < PAYLOAD_RELOCATION_BASELINE_WIDTH
        || (width == PAYLOAD_RELOCATION_BASELINE_WIDTH
            && exact_table_operations < PAYLOAD_RELOCATION_BASELINE_OPERATIONS)
}

fn single_relocations(order: &[u32]) -> Result<(usize, Vec<SingleRelocation>), String> {
    if order.len() < 2 || order.iter().copied().collect::<BTreeSet<_>>().len() != order.len() {
        return Err("single relocation anchor must be a nontrivial permutation".to_owned());
    }
    let raw_moves = order
        .len()
        .checked_mul(order.len() - 1)
        .ok_or_else(|| "single relocation raw count".to_owned())?;
    let mut unique = BTreeMap::<Vec<u32>, (usize, usize)>::new();
    for from in 0..order.len() {
        for to in 0..order.len() {
            if from == to {
                continue;
            }
            let mut relocated = order.to_vec();
            let edge = relocated.remove(from);
            relocated.insert(to, edge);
            if relocated == order {
                return Err("single relocation reproduced anchor".to_owned());
            }
            unique.entry(relocated).or_insert((from, to));
        }
    }
    let expected_unique = (order.len() - 1)
        .checked_mul(order.len() - 1)
        .ok_or_else(|| "single relocation unique count".to_owned())?;
    if unique.len() != expected_unique {
        return Err(format!(
            "single relocation unique count {} != {expected_unique}",
            unique.len()
        ));
    }
    let mut relocations = unique
        .into_iter()
        .map(|(relocated, (from, to))| SingleRelocation {
            from,
            to,
            order: relocated,
        })
        .collect::<Vec<_>>();
    relocations.sort_by_key(|relocation| (relocation.from, relocation.to));
    Ok((raw_moves, relocations))
}

fn relocated_order(order: &[u32], from: usize, to: usize) -> Result<Vec<u32>, String> {
    if from >= order.len() || to >= order.len() || from == to {
        return Err("relocation must use distinct in-range indices".to_owned());
    }
    let mut relocated = order.to_vec();
    let edge = relocated.remove(from);
    relocated.insert(to, edge);
    Ok(relocated)
}

fn two_relocation_witnesses(
    suffix: &[u32],
) -> Result<(usize, BTreeMap<Vec<u32>, (usize, usize, usize, usize)>), String> {
    if suffix.len() < 2 || suffix.iter().copied().collect::<BTreeSet<_>>().len() != suffix.len() {
        return Err("two-relocation suffix must be a nontrivial permutation".to_owned());
    }
    let moves = suffix
        .len()
        .checked_mul(suffix.len() - 1)
        .ok_or_else(|| "two-relocation move count".to_owned())?;
    let raw_two_move_tuples = moves
        .checked_mul(moves)
        .ok_or_else(|| "two-relocation tuple count".to_owned())?;
    let mut witnesses = BTreeMap::<Vec<u32>, (usize, usize, usize, usize)>::new();
    for from1 in 0..suffix.len() {
        for to1 in 0..suffix.len() {
            if from1 == to1 {
                continue;
            }
            let first = relocated_order(suffix, from1, to1)?;
            for from2 in 0..suffix.len() {
                for to2 in 0..suffix.len() {
                    if from2 == to2 {
                        continue;
                    }
                    let second = relocated_order(&first, from2, to2)?;
                    let witness = (from1, to1, from2, to2);
                    witnesses
                        .entry(second)
                        .and_modify(|prior| {
                            if witness < *prior {
                                *prior = witness;
                            }
                        })
                        .or_insert(witness);
                }
            }
        }
    }
    Ok((raw_two_move_tuples, witnesses))
}

fn suffix_two_relocations(
    anchor: &[u32],
    suffix_start: usize,
) -> Result<SuffixTwoRelocationCorpus, String> {
    if suffix_start >= anchor.len()
        || anchor.iter().copied().collect::<BTreeSet<_>>().len() != anchor.len()
    {
        return Err("suffix-two anchor must be a permutation with a nonempty suffix".to_owned());
    }
    let prefix = &anchor[..suffix_start];
    let suffix = &anchor[suffix_start..];
    let (_, one_relocations) = single_relocations(suffix)?;
    let mut tested = one_relocations
        .iter()
        .map(|relocation| relocation.order.clone())
        .collect::<BTreeSet<_>>();
    tested.insert(suffix.to_vec());

    let (raw_two_move_tuples, at_most_two) = two_relocation_witnesses(suffix)?;
    if !tested.iter().all(|order| at_most_two.contains_key(order)) {
        return Err("two-relocation corpus does not cover its radius-one subset".to_owned());
    }
    let unique_at_most_two_suffixes = at_most_two.len();
    let mut relocations = at_most_two
        .into_iter()
        .filter(|(candidate_suffix, _)| !tested.contains(candidate_suffix))
        .map(|(candidate_suffix, (from1, to1, from2, to2))| {
            let mut order = Vec::with_capacity(anchor.len());
            order.extend_from_slice(prefix);
            order.extend_from_slice(&candidate_suffix);
            SuffixTwoRelocation {
                from1,
                to1,
                from2,
                to2,
                suffix: candidate_suffix,
                order,
            }
        })
        .collect::<Vec<_>>();
    relocations.sort_by_key(|relocation| {
        (
            relocation.from1,
            relocation.to1,
            relocation.from2,
            relocation.to2,
        )
    });
    Ok(SuffixTwoRelocationCorpus {
        raw_two_move_tuples,
        unique_one_relocation_suffixes: one_relocations.len(),
        unique_at_most_two_suffixes,
        relocations,
    })
}

fn validate_suffix_two_relocations(
    anchor: &[u32],
    suffix_start: usize,
    corpus: &SuffixTwoRelocationCorpus,
) -> Result<(), String> {
    if suffix_start >= anchor.len() {
        return Err("suffix-two validation boundary".to_owned());
    }
    let prefix = &anchor[..suffix_start];
    let suffix = &anchor[suffix_start..];
    let anchor_set = anchor.iter().copied().collect::<BTreeSet<_>>();
    let (_, one_relocations) = single_relocations(suffix)?;
    let mut tested = one_relocations
        .iter()
        .map(|relocation| relocation.order.clone())
        .collect::<BTreeSet<_>>();
    tested.insert(suffix.to_vec());
    let (raw_two_move_tuples, at_most_two) = two_relocation_witnesses(suffix)?;
    if corpus.raw_two_move_tuples != raw_two_move_tuples
        || corpus.unique_one_relocation_suffixes != one_relocations.len()
        || corpus.unique_at_most_two_suffixes != at_most_two.len()
        || corpus.relocations.len() + tested.len() != at_most_two.len()
    {
        return Err("suffix-two corpus accounting".to_owned());
    }
    if !corpus.relocations.windows(2).all(|pair| {
        (pair[0].from1, pair[0].to1, pair[0].from2, pair[0].to2)
            < (pair[1].from1, pair[1].to1, pair[1].from2, pair[1].to2)
    }) {
        return Err("suffix-two witness order".to_owned());
    }
    let mut seen = BTreeSet::new();
    for relocation in &corpus.relocations {
        let witness = (
            relocation.from1,
            relocation.to1,
            relocation.from2,
            relocation.to2,
        );
        if at_most_two.get(&relocation.suffix) != Some(&witness) {
            return Err("suffix-two witness is not lexicographically minimal".to_owned());
        }
        let first = relocated_order(suffix, relocation.from1, relocation.to1)?;
        let rebuilt = relocated_order(&first, relocation.from2, relocation.to2)?;
        if rebuilt != relocation.suffix
            || tested.contains(&relocation.suffix)
            || relocation.order.get(..suffix_start) != Some(prefix)
            || relocation.order.get(suffix_start..) != Some(relocation.suffix.as_slice())
            || relocation.order.iter().copied().collect::<BTreeSet<_>>() != anchor_set
            || !seen.insert(relocation.suffix.clone())
        {
            return Err("suffix-two order identity or overlap".to_owned());
        }
    }
    Ok(())
}

fn suffix_two_corpus_control(
    anchor: &[u32],
    suffix_start: usize,
    corpus: &SuffixTwoRelocationCorpus,
) -> Result<SuffixTwoRelocationCorpusControl, String> {
    validate_suffix_two_relocations(anchor, suffix_start, corpus)?;
    let prefix = &anchor[..suffix_start];
    let suffix = &anchor[suffix_start..];
    let mut stream = Sha256::new();
    stream.update(b"BTMS1 payload suffix two relocation corpus v1\0");
    stream.update((suffix_start as u64).to_le_bytes());
    stream.update((corpus.raw_two_move_tuples as u64).to_le_bytes());
    stream.update((corpus.unique_one_relocation_suffixes as u64).to_le_bytes());
    stream.update((corpus.unique_at_most_two_suffixes as u64).to_le_bytes());
    stream.update((corpus.relocations.len() as u64).to_le_bytes());
    for relocation in &corpus.relocations {
        for index in [
            relocation.from1,
            relocation.to1,
            relocation.from2,
            relocation.to2,
        ] {
            stream.update((index as u64).to_le_bytes());
        }
        stream.update((relocation.suffix.len() as u64).to_le_bytes());
        for &edge in &relocation.suffix {
            stream.update(edge.to_le_bytes());
        }
        stream.update((relocation.order.len() as u64).to_le_bytes());
        for &edge in &relocation.order {
            stream.update(edge.to_le_bytes());
        }
    }
    let control = SuffixTwoRelocationCorpusControl {
        suffix_start,
        prefix_length: prefix.len(),
        suffix: suffix.to_vec(),
        prefix_sha256: serialized_sha256(&prefix).map_err(|error| error.to_string())?,
        suffix_sha256: serialized_sha256(&suffix).map_err(|error| error.to_string())?,
        raw_two_move_tuples: corpus.raw_two_move_tuples,
        unique_one_relocation_suffixes: corpus.unique_one_relocation_suffixes,
        unique_at_most_two_suffixes: corpus.unique_at_most_two_suffixes,
        exact_distance_two_suffixes: corpus.relocations.len(),
        corpus_stream_sha256: format!("{:x}", stream.finalize()),
        immutable_prefix: true,
        smallest_witnesses: true,
        anchor_and_one_relocation_excluded: true,
        all_orders_are_permutations: true,
        passed: corpus.raw_two_move_tuples == 44_100
            && corpus.unique_one_relocation_suffixes == 196
            && corpus.unique_at_most_two_suffixes == 16_578
            && corpus.relocations.len() == 16_381,
    };
    if !control.passed {
        return Err("suffix-two frozen corpus mismatch".to_owned());
    }
    Ok(control)
}

fn repository_relative_file(relative: &Path) -> AppResult<PathBuf> {
    let current = env::current_dir()?;
    for ancestor in current.ancestors() {
        let candidate = ancestor.join(relative);
        if candidate.is_file() {
            return Ok(candidate);
        }
    }
    Err(app_error(format!(
        "repository evidence file not found: {}",
        relative.display()
    )))
}

fn payload_relocation_predecessor_control() -> AppResult<PayloadRelocationPredecessorControl> {
    let evidence_directory = Path::new(PAYLOAD_RELOCATION_EVIDENCE_DIRECTORY);
    let summary_bytes = fs::read(repository_relative_file(
        &evidence_directory.join("SUMMARY.json"),
    )?)?;
    let first_stdout = fs::read(repository_relative_file(
        &evidence_directory.join("results/first.stdout"),
    )?)?;
    let repeat_stdout = fs::read(repository_relative_file(
        &evidence_directory.join("results/repeat.stdout"),
    )?)?;
    let report_bytes = first_stdout
        .strip_suffix(b"\n")
        .ok_or_else(|| app_error("predecessor stdout lacks its single trailing newline"))?;
    let summary: PriorPayloadRelocationSummary = serde_json::from_slice(&summary_bytes)?;
    let report: PriorPayloadRelocationReport = serde_json::from_slice(report_bytes)?;
    let summary_sha256 = hex_digest(&summary_bytes);
    let first_stdout_sha256 = hex_digest(&first_stdout);
    let repeat_stdout_sha256 = hex_digest(&repeat_stdout);
    let report_sha256 = hex_digest(report_bytes);
    let payloads = report
        .resource_records
        .iter()
        .map(|record| record.resource.peak_live_payload_bits.parse::<usize>())
        .collect::<Result<Vec<_>, _>>()?;
    let minimum_payload_bits = payloads
        .iter()
        .copied()
        .min()
        .ok_or_else(|| app_error("predecessor resource records are empty"))?;
    let maximum_payload_bits = payloads
        .iter()
        .copied()
        .max()
        .ok_or_else(|| app_error("predecessor resource records are empty"))?;
    let minimum_payload_tied_orders = payloads
        .iter()
        .filter(|&&payload| payload == minimum_payload_bits)
        .count();
    let universal_payload_failure = report.resource_records.len()
        == report.structurally_eligible_orders
        && report.resource_records.iter().all(|record| {
            record.resource.final_count == "256"
                && !record.passes_nonrank_gate
                && record
                    .regressions
                    .iter()
                    .any(|regression| regression == "PEAK_LIVE_PAYLOAD_BITS")
        });
    let stdout_byte_identical = first_stdout == repeat_stdout;
    let passed = summary_sha256 == PAYLOAD_RELOCATION_SUMMARY_SHA256
        && first_stdout_sha256 == PAYLOAD_RELOCATION_STDOUT_SHA256
        && repeat_stdout_sha256 == PAYLOAD_RELOCATION_STDOUT_SHA256
        && report_sha256 == PAYLOAD_RELOCATION_REPORT_SHA256
        && stdout_byte_identical
        && report.verdict == "RESOURCE_NEIGHBORHOOD_EXHAUSTED"
        && report.anchors.passed
        && report.tiny_controls.passed
        && report.raw_moves == 28_056
        && report.unique_moves == 27_889
        && report.relocation_stream_sha256
            == "5585ec5940164af330f71964d9ebbfbe4cec0c66e8689b4c75844229f18ec6e2"
        && report.structurally_eligible_orders == 22_551
        && report.resource_stream_sha256
            == "0a22cda147e78d83819566a02173a79fc2e199dd3788cfeddd08f5bd4c45784d"
        && report.nonrank_survivors == 0
        && report.rank_records.is_empty()
        && report.qualified_orders == 0
        && report.champion.is_none()
        && universal_payload_failure
        && minimum_payload_bits == 5_823
        && maximum_payload_bits == 7_103
        && minimum_payload_tied_orders == 13
        && summary.verdict == report.verdict
        && summary.neighborhood.raw_moves == report.raw_moves
        && summary.neighborhood.unique_moves == report.unique_moves
        && summary.neighborhood.relocation_stream_sha256 == report.relocation_stream_sha256
        && summary.neighborhood.structurally_eligible_orders == report.structurally_eligible_orders
        && summary.neighborhood.resource_stream_sha256 == report.resource_stream_sha256
        && summary.neighborhood.nonrank_survivors == report.nonrank_survivors
        && summary.neighborhood.rank_records == report.rank_records.len()
        && summary.neighborhood.qualified_orders == report.qualified_orders
        && summary.resource_gate.payload_pass_count == 0
        && summary
            .resource_gate
            .eligible_ranges
            .peak_live_payload_bits
            .minimum
            == minimum_payload_bits
        && summary
            .resource_gate
            .eligible_ranges
            .peak_live_payload_bits
            .maximum
            == maximum_payload_bits
        && summary.closest_payload.tied_orders == minimum_payload_tied_orders
        && summary.closest_payload.peak_live_payload_bits == minimum_payload_bits
        && summary.artifacts.report_sha256 == report_sha256
        && summary.artifacts.stdout_sha256 == first_stdout_sha256;
    let control = PayloadRelocationPredecessorControl {
        evidence_directory: PAYLOAD_RELOCATION_EVIDENCE_DIRECTORY,
        summary_sha256,
        first_stdout_sha256,
        repeat_stdout_sha256,
        report_sha256,
        stdout_byte_identical,
        verdict: report.verdict,
        raw_moves: report.raw_moves,
        unique_moves: report.unique_moves,
        relocation_stream_sha256: report.relocation_stream_sha256,
        structurally_eligible_orders: report.structurally_eligible_orders,
        resource_stream_sha256: report.resource_stream_sha256,
        resource_records: report.resource_records.len(),
        nonrank_survivors: report.nonrank_survivors,
        rank_records: report.rank_records.len(),
        qualified_orders: report.qualified_orders,
        universal_payload_failure,
        minimum_payload_bits,
        maximum_payload_bits,
        minimum_payload_tied_orders,
        passed,
    };
    if !control.passed {
        return Err(app_error(
            "predecessor payload-relocation evidence mismatch",
        ));
    }
    Ok(control)
}

fn compare_qualified_relocations(
    left_width: usize,
    left_operations: u128,
    left_order: &[u32],
    left_audit: &ExactResourceAudit,
    right_width: usize,
    right_operations: u128,
    right_order: &[u32],
    right_audit: &ExactResourceAudit,
) -> Ordering {
    left_width
        .cmp(&right_width)
        .then_with(|| left_operations.cmp(&right_operations))
        .then_with(|| {
            left_audit
                .peak_live_payload_bits_raw
                .cmp(&right_audit.peak_live_payload_bits_raw)
        })
        .then_with(|| {
            left_audit
                .peak_live_table_entries
                .cmp(&right_audit.peak_live_table_entries)
        })
        .then_with(|| {
            left_audit
                .maximum_coefficient_bits
                .cmp(&right_audit.maximum_coefficient_bits)
        })
        .then_with(|| {
            left_audit
                .scalar_multiplications_raw
                .cmp(&right_audit.scalar_multiplications_raw)
        })
        .then_with(|| {
            left_audit
                .scalar_additions_raw
                .cmp(&right_audit.scalar_additions_raw)
        })
        .then_with(|| left_order.cmp(right_order))
}

fn payload_relocation_tiny_controls() -> AppResult<PayloadRelocationTinyControls> {
    let operand_bits = 2usize;
    let raw = registered_control(operand_bits).map_err(app_error)?;
    let (candidate, _) = raw.semantic_normalization().map_err(app_error)?;
    let mut instance_meter = role_audit_meter();
    let instance = candidate.strict_instance(&mut instance_meter)?;
    let orders = deterministic_order_audit(&instance.strict, 16).map_err(app_error)?;
    let order = &orders.pooled_champion.order;
    let width = orders.pooled_champion.width;
    let mut full_meter = role_audit_meter();
    let full = exact_resource_audit(&instance.canonical, order, width, &mut full_meter)?;
    let mut screen_meter = role_audit_meter();
    let screen = exact_resource_screen(&instance.canonical, order, width, &mut screen_meter)?;
    let screen_matches_full = screen == ExactResourceScreen::from(&full);

    let mut malformed = order.clone();
    malformed[0] = malformed[1];
    let mut malformed_meter = role_audit_meter();
    let malformed_order_rejected =
        exact_resource_screen(&instance.canonical, &malformed, width, &mut malformed_meter)
            .is_err();

    let mutation = ExactFactorMutation {
        vertex: 0,
        assignment: 0,
    };
    let mut mutation_meter = role_audit_meter();
    let mutated = exact_resource_audit_inner(
        &instance.canonical,
        order,
        width,
        &mut mutation_meter,
        false,
        Some(mutation),
    )?;
    let expected_final_count = (BigUint::one() << (2 * operand_bits)).to_string();
    let mutation_detected = mutated.final_count != expected_final_count;
    let passed = full.final_count == expected_final_count
        && screen_matches_full
        && malformed_order_rejected
        && mutation_detected;
    let controls = PayloadRelocationTinyControls {
        operand_bits,
        expected_final_count,
        full_final_count: full.final_count,
        screen_matches_full,
        malformed_order_rejected,
        mutation_vertex: mutation.vertex,
        mutation_assignment: mutation.assignment,
        mutated_final_count: mutated.final_count,
        mutation_detected,
        passed,
    };
    if !controls.passed {
        return Err(app_error("payload relocation tiny controls"));
    }
    Ok(controls)
}

fn sealed_width_three_control(
    operand_bits: usize,
    baseline_candidate_sha256: &str,
    candidate_sha256: &str,
    baseline_report: &StrictReport,
    candidate_report: &StrictReport,
) -> AppResult<SealedWidthThreeControl> {
    let baseline_order_sha256 =
        serialized_sha256(&baseline_report.strict_order).map_err(app_error)?;
    let candidate_order_sha256 =
        serialized_sha256(&candidate_report.strict_order).map_err(app_error)?;
    let applied = operand_bits == 3;
    let passed = !applied
        || (baseline_candidate_sha256
            == "b167a9eaa630fa7ee9184d9a27aeae16e92528f4e352af10834f140a2815b204"
            && candidate_sha256
                == "29e5bcea9b125f3cd0a9c762c4f0a335c29282b28e1ff522cb804f35f8c29d7f"
            && baseline_report.canonical_sha256
                == "ba309879e084aa046693ffa779b8cdbecdb191c80ebcff230c0a703720def370"
            && candidate_report.canonical_sha256
                == "b9c710be15d2603f4e66ca9e550fdc3e2e77e3fe0ece801b7914e2eb649d8a2f"
            && baseline_order_sha256
                == "1d0bdb9ef3d5d508d3e24e06c6d74ba884e2dbb3dbc422be42ffd72eca36c15d"
            && candidate_order_sha256
                == "f6589793d1e11cb3e502b619285212c500d97dfb965041aa0ba2dd4af06fc34e"
            && baseline_report.strict_width == 8
            && candidate_report.strict_width == 8
            && baseline_report.strict_lower_bound == 6
            && candidate_report.strict_lower_bound == 6
            && baseline_report.strict_table_operations_exact == 6_482
            && candidate_report.strict_table_operations_exact == 6_268
            && baseline_report.strict_edges == 87
            && candidate_report.strict_edges == 87
            && baseline_report.strict_maximum_degree == 4
            && candidate_report.strict_maximum_degree == 4
            && baseline_report.live_nonconstant_gates == 21
            && candidate_report.live_nonconstant_gates == 22);
    let control = SealedWidthThreeControl {
        applied,
        baseline_candidate_sha256: baseline_candidate_sha256.to_owned(),
        candidate_sha256: candidate_sha256.to_owned(),
        baseline_canonical_sha256: baseline_report.canonical_sha256.clone(),
        candidate_canonical_sha256: candidate_report.canonical_sha256.clone(),
        baseline_strict_order_sha256: baseline_order_sha256,
        candidate_strict_order_sha256: candidate_order_sha256,
        passed,
    };
    if !control.passed {
        return Err(app_error("binary-factor role sealed width-three replay"));
    }
    Ok(control)
}

fn command_binary_factor_role_transfer(arguments: &[String]) -> AppResult<()> {
    let operand_bits = parse_usize(arguments.get(2), "operand bits")?;
    if !(3..=5).contains(&operand_bits) {
        return Err(app_error(
            "binary-factor role transfer requires operand bits in 3..=5",
        ));
    }
    let output_directory = PathBuf::from(
        arguments
            .get(3)
            .ok_or_else(|| app_error("missing binary-factor role output directory"))?,
    );
    if output_directory.exists() && fs::read_dir(&output_directory)?.next().is_some() {
        return Err(app_error(
            "binary-factor role output directory is not empty",
        ));
    }

    let local_truth_control = role_truth_control();
    if local_truth_control.assignments != 8 || local_truth_control.failures != 0 {
        return Err(app_error("binary-factor role local truth control"));
    }
    let raw_baseline = registered_control(operand_bits).map_err(app_error)?;
    let raw_candidate =
        registered_role_transfer_control(operand_bits, GateOp::Xor2).map_err(app_error)?;
    let raw_mutation =
        registered_role_transfer_control(operand_bits, GateOp::And2).map_err(app_error)?;
    let (baseline, baseline_normalization) =
        raw_baseline.semantic_normalization().map_err(app_error)?;
    let (candidate, candidate_normalization) =
        raw_candidate.semantic_normalization().map_err(app_error)?;
    let (mutation, _) = raw_mutation.semantic_normalization().map_err(app_error)?;
    let semantic_equivalent = baseline
        .first_semantic_difference(&candidate)
        .map_err(app_error)?
        .is_none();
    let multiplication_replay = baseline
        .first_counterexample()
        .map_err(app_error)?
        .is_none()
        && candidate
            .first_counterexample()
            .map_err(app_error)?
            .is_none();
    if !semantic_equivalent || !multiplication_replay {
        return Err(app_error("binary-factor role semantic replay"));
    }
    let baseline_live = baseline
        .slots
        .iter()
        .filter(|gate| !gate.op.is_constant())
        .count();
    let candidate_live = candidate
        .slots
        .iter()
        .filter(|gate| !gate.op.is_constant())
        .count();
    if candidate_live != baseline_live + 1 {
        return Err(app_error("binary-factor role added-gate accounting"));
    }
    let first_counterexample = mutation
        .first_counterexample()
        .map_err(app_error)?
        .ok_or_else(|| app_error("binary-factor role mutation was not detected"))?;
    let mutation_control = RoleMutationControl {
        outer_operation: GateOp::And2,
        first_counterexample,
        detected: true,
    };

    fs::create_dir_all(&output_directory)?;
    let baseline_path = output_directory.join("baseline-candidate.json");
    let candidate_path = output_directory.join("candidate.json");
    let mutation_path = output_directory.join("mutation.json");
    write_json(&baseline_path, &baseline)?;
    write_json(&candidate_path, &candidate)?;
    write_json(&mutation_path, &mutation)?;
    let baseline_candidate_sha256 = hex_digest(&fs::read(&baseline_path)?);
    let candidate_sha256 = hex_digest(&fs::read(&candidate_path)?);
    let mutation_sha256 = hex_digest(&fs::read(&mutation_path)?);

    let mut baseline_instance_meter = role_audit_meter();
    let baseline_instance = baseline.strict_instance(&mut baseline_instance_meter)?;
    let mut candidate_instance_meter = role_audit_meter();
    let candidate_instance = candidate.strict_instance(&mut candidate_instance_meter)?;

    let compatibility_baseline_order_audit =
        deterministic_order_audit(&baseline_instance.strict, ROLE_COMPATIBILITY_RESTARTS)
            .map_err(app_error)?;
    let compatibility_candidate_order_audit =
        deterministic_order_audit(&candidate_instance.strict, ROLE_COMPATIBILITY_RESTARTS)
            .map_err(app_error)?;
    let compatibility_baseline_strict_report = strict_report_from_champion(
        &baseline,
        &baseline_instance,
        &compatibility_baseline_order_audit.pooled_champion,
    )?;
    let compatibility_candidate_strict_report = strict_report_from_champion(
        &candidate,
        &candidate_instance,
        &compatibility_candidate_order_audit.pooled_champion,
    )?;
    let sealed_width_three_control = sealed_width_three_control(
        operand_bits,
        &baseline_candidate_sha256,
        &candidate_sha256,
        &compatibility_baseline_strict_report,
        &compatibility_candidate_strict_report,
    )?;

    let deep_baseline_order_audit =
        deterministic_order_audit(&baseline_instance.strict, ROLE_DEEP_RESTARTS)
            .map_err(app_error)?;
    let deep_candidate_order_audit =
        deterministic_order_audit(&candidate_instance.strict, ROLE_DEEP_RESTARTS)
            .map_err(app_error)?;
    let deep_baseline_strict_report = strict_report_from_champion(
        &baseline,
        &baseline_instance,
        &deep_baseline_order_audit.pooled_champion,
    )?;
    let deep_candidate_strict_report = strict_report_from_champion(
        &candidate,
        &candidate_instance,
        &deep_candidate_order_audit.pooled_champion,
    )?;

    let mut baseline_resource_meter = role_audit_meter();
    let baseline_resource_audit = exact_resource_audit(
        &baseline_instance.canonical,
        &deep_baseline_order_audit.pooled_champion.order,
        deep_baseline_strict_report.strict_width,
        &mut baseline_resource_meter,
    )?;
    let mut candidate_resource_meter = role_audit_meter();
    let candidate_resource_audit = exact_resource_audit(
        &candidate_instance.canonical,
        &deep_candidate_order_audit.pooled_champion.order,
        deep_candidate_strict_report.strict_width,
        &mut candidate_resource_meter,
    )?;
    let expected_count = (BigUint::one() << (2 * operand_bits)).to_string();
    if baseline_resource_audit.final_count != expected_count
        || candidate_resource_audit.final_count != expected_count
    {
        return Err(app_error("binary-factor role exact final count"));
    }

    let min_fill_order_robust = compare_order_scores(
        &deep_candidate_order_audit.min_fill.champion,
        &deep_baseline_order_audit.min_fill.champion,
    )
    .is_le();
    let min_degree_order_robust = compare_order_scores(
        &deep_candidate_order_audit.min_degree.champion,
        &deep_baseline_order_audit.min_degree.champion,
    )
    .is_le();
    let pooled_ordering =
        compare_strict_costs(&deep_candidate_strict_report, &deep_baseline_strict_report);
    let pooled_deep_score = match pooled_ordering {
        Ordering::Less => "BETTER",
        Ordering::Equal => "EQUAL",
        Ordering::Greater => "WORSE",
    };
    let resource_regressions =
        role_resource_regressions(&baseline_resource_audit, &candidate_resource_audit);
    let rank_censored = baseline_resource_audit.width_attaining_rank_audit_censored
        || candidate_resource_audit.width_attaining_rank_audit_censored;
    let resource_gate_pass = resource_regressions.is_empty() && !rank_censored;
    let verdict = if rank_censored {
        "CENSORED"
    } else if !min_fill_order_robust || !min_degree_order_robust {
        "ORDER_SENSITIVE_STOP"
    } else {
        match pooled_ordering {
            Ordering::Greater => "REGRESSION_STOP",
            Ordering::Equal => "EQUAL_STOP",
            Ordering::Less if !resource_gate_pass => "RESOURCE_REGRESSION_STOP",
            Ordering::Less => "ADVANCE",
        }
    };

    let report = RoleTransferReport {
        schema: ROLE_TRANSFER_SCHEMA,
        operand_bits,
        semantic_row: 1,
        semantic_column: 1,
        exhaustive_assignments: 1u64 << (2 * operand_bits),
        local_truth_control,
        semantic_equivalent,
        multiplication_replay,
        mutation_control,
        baseline_normalization,
        candidate_normalization,
        baseline_candidate_sha256,
        candidate_sha256,
        mutation_sha256,
        compatibility_baseline_order_audit,
        compatibility_candidate_order_audit,
        compatibility_baseline_strict_report,
        compatibility_candidate_strict_report,
        sealed_width_three_control,
        deep_baseline_order_audit,
        deep_candidate_order_audit,
        deep_baseline_strict_report,
        deep_candidate_strict_report,
        baseline_resource_audit,
        candidate_resource_audit,
        min_fill_order_robust,
        min_degree_order_robust,
        pooled_deep_score,
        resource_regressions,
        resource_gate_pass,
        verdict,
    };
    write_json(&output_directory.join("report.json"), &report)?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

fn payload_relocation_context(output_directory: &Path) -> AppResult<PayloadRelocationContext> {
    let tiny_controls = payload_relocation_tiny_controls()?;
    let operand_bits = PAYLOAD_RELOCATION_OPERAND_BITS;
    let raw_baseline = registered_control(operand_bits).map_err(app_error)?;
    let raw_candidate =
        registered_role_transfer_control(operand_bits, GateOp::Xor2).map_err(app_error)?;
    let raw_mutation =
        registered_role_transfer_control(operand_bits, GateOp::And2).map_err(app_error)?;
    let (baseline, _) = raw_baseline.semantic_normalization().map_err(app_error)?;
    let (candidate, _) = raw_candidate.semantic_normalization().map_err(app_error)?;
    let (mutation, _) = raw_mutation.semantic_normalization().map_err(app_error)?;
    let semantic_equivalent = baseline
        .first_semantic_difference(&candidate)
        .map_err(app_error)?
        .is_none();
    let multiplication_replay = baseline
        .first_counterexample()
        .map_err(app_error)?
        .is_none()
        && candidate
            .first_counterexample()
            .map_err(app_error)?
            .is_none();
    let first_counterexample = mutation
        .first_counterexample()
        .map_err(app_error)?
        .ok_or_else(|| app_error("payload relocation mutation was not detected"))?;
    let mutation_control = RoleMutationControl {
        outer_operation: GateOp::And2,
        first_counterexample,
        detected: true,
    };

    fs::create_dir_all(output_directory)?;
    let baseline_path = output_directory.join("baseline-candidate.json");
    let candidate_path = output_directory.join("candidate.json");
    let mutation_path = output_directory.join("mutation.json");
    write_json(&baseline_path, &baseline)?;
    write_json(&candidate_path, &candidate)?;
    write_json(&mutation_path, &mutation)?;
    let baseline_candidate_sha256 = hex_digest(&fs::read(&baseline_path)?);
    let candidate_sha256 = hex_digest(&fs::read(&candidate_path)?);
    let mutation_sha256 = hex_digest(&fs::read(&mutation_path)?);

    let mut baseline_instance_meter = role_audit_meter();
    let baseline_instance = baseline.strict_instance(&mut baseline_instance_meter)?;
    let mut candidate_instance_meter = role_audit_meter();
    let candidate_instance = candidate.strict_instance(&mut candidate_instance_meter)?;
    let baseline_orders = deterministic_order_audit(&baseline_instance.strict, ROLE_DEEP_RESTARTS)
        .map_err(app_error)?;
    let candidate_orders =
        deterministic_order_audit(&candidate_instance.strict, ROLE_DEEP_RESTARTS)
            .map_err(app_error)?;
    let baseline_order_audit_sha256 = serialized_sha256(&baseline_orders).map_err(app_error)?;
    let candidate_order_audit_sha256 = serialized_sha256(&candidate_orders).map_err(app_error)?;
    let baseline_order_sha256 = baseline_orders.pooled_champion.order_sha256.clone();
    let candidate_order_sha256 = candidate_orders.pooled_champion.order_sha256.clone();
    let baseline_report = strict_report_from_champion(
        &baseline,
        &baseline_instance,
        &baseline_orders.pooled_champion,
    )?;
    let candidate_report = strict_report_from_champion(
        &candidate,
        &candidate_instance,
        &candidate_orders.pooled_champion,
    )?;

    let mut baseline_resource_meter = role_audit_meter();
    let baseline_resource = exact_resource_audit(
        &baseline_instance.canonical,
        &baseline_orders.pooled_champion.order,
        baseline_orders.pooled_champion.width,
        &mut baseline_resource_meter,
    )?;
    let mut candidate_resource_meter = role_audit_meter();
    let candidate_resource = exact_resource_audit(
        &candidate_instance.canonical,
        &candidate_orders.pooled_champion.order,
        candidate_orders.pooled_champion.width,
        &mut candidate_resource_meter,
    )?;
    let baseline_resource_audit_sha256 =
        serialized_sha256(&baseline_resource).map_err(app_error)?;
    let candidate_resource_audit_sha256 =
        serialized_sha256(&candidate_resource).map_err(app_error)?;
    let mut candidate_screen_meter = role_audit_meter();
    let candidate_screen = exact_resource_screen(
        &candidate_instance.canonical,
        &candidate_orders.pooled_champion.order,
        candidate_orders.pooled_champion.width,
        &mut candidate_screen_meter,
    )?;
    let candidate_screen_matches_full =
        candidate_screen == ExactResourceScreen::from(&candidate_resource);
    let candidate_resource_regressions =
        role_resource_regressions(&baseline_resource, &candidate_resource);
    let baseline_resource_summary = ExactResourceSummary::from(&baseline_resource);
    let candidate_resource_summary = ExactResourceSummary::from(&candidate_resource);
    let expected_baseline_resource = ExactResourceSummary {
        final_count: "256".to_owned(),
        scalar_additions: "71582".to_owned(),
        scalar_multiplications: "117815".to_owned(),
        maximum_coefficient_bits: 9,
        peak_live_table_entries: 6_920,
        peak_live_payload_bits: "4680".to_owned(),
        maximum_canonical_separator_rank: 18,
        maximum_width_attaining_best_balanced_rank: 2,
        width_attaining_rank_audit_censored: false,
    };
    let expected_candidate_resource = ExactResourceSummary {
        final_count: "256".to_owned(),
        scalar_additions: "56684".to_owned(),
        scalar_multiplications: "91618".to_owned(),
        maximum_coefficient_bits: 9,
        peak_live_table_entries: 6_343,
        peak_live_payload_bits: "6143".to_owned(),
        maximum_canonical_separator_rank: 13,
        maximum_width_attaining_best_balanced_rank: 2,
        width_attaining_rank_audit_censored: false,
    };
    let anchor_passed = semantic_equivalent
        && multiplication_replay
        && mutation_control.first_counterexample.packed_assignment == 20
        && baseline_candidate_sha256
            == "94cddcd879b338e8a44b155a0b35e622ed188792fc69fca7a619b44104f96b80"
        && candidate_sha256 == "337e4976d58ff6eb7853984c7b6a3942c29f1293624f90ef36e6e18897b1b34d"
        && baseline_report.canonical_sha256
            == "9dc0990e1f4df529ed7be45a879bc80c0145985321365ff65e38f341d5e7f4b0"
        && candidate_report.canonical_sha256
            == "a303877348eb80f1501a48462f2c761787c632353157f92cf35b748e6807c2f2"
        && baseline_order_audit_sha256
            == "7e96b1a50992432d08058ceb2e2651bbce455b231ab353c4c4d03ed2ed2d6bf8"
        && candidate_order_audit_sha256
            == "2d7e2cf389ecf5ddcf735c1787607f449eb4da3f595a74a72bbd76ce9f1aedbc"
        && baseline_order_sha256
            == "3e552d505453f86451046446c825e94e8b6ee4db03010a9a52ec3ebd20c3ef51"
        && candidate_order_sha256
            == "f25265b93e6597a31f8cf2e65a93d018ed94d13ca9595c953f6a48b8fd3fb4fd"
        && baseline_report.strict_width == 12
        && candidate_report.strict_width == 12
        && baseline_report.strict_table_operations_exact == 72_542
        && candidate_report.strict_table_operations_exact == 57_640
        && baseline_report.strict_edges == 168
        && candidate_report.strict_edges == 168
        && baseline_report.strict_maximum_degree == 4
        && candidate_report.strict_maximum_degree == 4
        && baseline_report.live_nonconstant_gates == 40
        && candidate_report.live_nonconstant_gates == 41
        && baseline_resource_summary == expected_baseline_resource
        && candidate_resource_summary == expected_candidate_resource
        && baseline_resource_audit_sha256
            == "98099cbff2f59358bfc45f1efd70d51e8b89df62f445652fa0dbafbaa467e4c9"
        && candidate_resource_audit_sha256
            == "4a65dc19cef5be437d2fae3260f24ef9804c9f8f1fece31d33602b9c8470f1a8"
        && candidate_resource_regressions == vec!["PEAK_LIVE_PAYLOAD_BITS"]
        && candidate_screen_matches_full;
    let anchors = PayloadRelocationAnchors {
        semantic_equivalent,
        multiplication_replay,
        mutation_control,
        baseline_candidate_sha256,
        candidate_sha256,
        mutation_sha256,
        baseline_canonical_sha256: baseline_report.canonical_sha256.clone(),
        candidate_canonical_sha256: candidate_report.canonical_sha256.clone(),
        baseline_order_audit_sha256,
        candidate_order_audit_sha256,
        baseline_order_sha256,
        candidate_order_sha256,
        baseline_width: baseline_report.strict_width,
        candidate_width: candidate_report.strict_width,
        baseline_exact_table_operations: baseline_report.strict_table_operations_exact.to_string(),
        candidate_exact_table_operations: candidate_report
            .strict_table_operations_exact
            .to_string(),
        baseline_resource: baseline_resource_summary,
        candidate_resource: candidate_resource_summary,
        baseline_resource_audit_sha256,
        candidate_resource_audit_sha256,
        candidate_resource_regressions,
        candidate_screen_matches_full,
        passed: anchor_passed,
    };
    if !anchors.passed {
        return Err(app_error("payload relocation frozen anchor mismatch"));
    }
    Ok(PayloadRelocationContext {
        anchors,
        tiny_controls,
        candidate,
        candidate_instance,
        candidate_orders,
    })
}

fn command_payload_relocation_rescue(arguments: &[String]) -> AppResult<()> {
    let output_directory = PathBuf::from(
        arguments
            .get(2)
            .ok_or_else(|| app_error("missing payload relocation output directory"))?,
    );
    if output_directory.exists() && fs::read_dir(&output_directory)?.next().is_some() {
        return Err(app_error(
            "payload relocation output directory is not empty",
        ));
    }

    let PayloadRelocationContext {
        anchors,
        tiny_controls,
        candidate,
        candidate_instance,
        candidate_orders,
    } = payload_relocation_context(&output_directory)?;
    let operand_bits = PAYLOAD_RELOCATION_OPERAND_BITS;
    let (raw_moves, relocations) =
        single_relocations(&candidate_orders.pooled_champion.order).map_err(app_error)?;
    if raw_moves != 28_056 || relocations.len() != 27_889 {
        return Err(app_error("payload relocation frozen neighborhood size"));
    }
    let mut structural_histogram = BTreeMap::<(usize, u128), usize>::new();
    let mut relocation_stream = Sha256::new();
    relocation_stream.update(b"BTMS1 payload relocation structural stream v1\0");
    relocation_stream.update((raw_moves as u64).to_le_bytes());
    relocation_stream.update((relocations.len() as u64).to_le_bytes());
    let mut eligible = Vec::<(SingleRelocation, usize, u128)>::new();
    for relocation in relocations {
        let width = width_of_order(&candidate_instance.strict, &relocation.order)
            .ok_or_else(|| app_error("payload relocation order permutation"))?;
        let operations = exact_table_operations(&candidate_instance.strict, &relocation.order)
            .map_err(app_error)?;
        *structural_histogram.entry((width, operations)).or_default() += 1;
        relocation_stream.update((relocation.from as u64).to_le_bytes());
        relocation_stream.update((relocation.to as u64).to_le_bytes());
        relocation_stream.update((relocation.order.len() as u64).to_le_bytes());
        for &edge in &relocation.order {
            relocation_stream.update(edge.to_le_bytes());
        }
        relocation_stream.update((width as u64).to_le_bytes());
        relocation_stream.update(operations.to_le_bytes());
        if payload_structurally_eligible(width, operations) {
            eligible.push((relocation, width, operations));
        }
    }
    let relocation_stream_sha256 = format!("{:x}", relocation_stream.finalize());
    let structural_histogram = structural_histogram
        .into_iter()
        .map(
            |((width, exact_table_operations), orders)| RelocationScoreHistogramEntry {
                width,
                exact_table_operations: exact_table_operations.to_string(),
                orders,
            },
        )
        .collect::<Vec<_>>();
    let structurally_eligible_orders = eligible.len();

    let mut resource_stream = Sha256::new();
    resource_stream.update(b"BTMS1 payload relocation resource stream v1\0");
    resource_stream.update((structurally_eligible_orders as u64).to_le_bytes());
    let mut resource_records = Vec::with_capacity(structurally_eligible_orders);
    let mut survivors = Vec::<(SingleRelocation, usize, u128, ExactResourceScreen)>::new();
    for (relocation, width, operations) in eligible {
        let mut meter = role_audit_meter();
        let resource = exact_resource_screen(
            &candidate_instance.canonical,
            &relocation.order,
            width,
            &mut meter,
        )?;
        let regressions = payload_screen_regressions(&resource);
        let passes_nonrank_gate = regressions.is_empty();
        let record = RelocationResourceRecord {
            from: relocation.from,
            to: relocation.to,
            order_sha256: serialized_sha256(&relocation.order).map_err(app_error)?,
            width,
            exact_table_operations: operations.to_string(),
            resource: resource.clone(),
            regressions,
            passes_nonrank_gate,
        };
        let record_bytes = serde_json::to_vec(&record)?;
        resource_stream.update((record_bytes.len() as u64).to_le_bytes());
        resource_stream.update(&record_bytes);
        if passes_nonrank_gate {
            survivors.push((relocation, width, operations, resource));
        }
        resource_records.push(record);
    }
    let resource_stream_sha256 = format!("{:x}", resource_stream.finalize());
    let nonrank_survivors = survivors.len();

    let mut rank_records = Vec::with_capacity(nonrank_survivors);
    let mut best: Option<(SingleRelocation, usize, u128, ExactResourceAudit)> = None;
    let mut qualified_orders = 0usize;
    for (relocation, width, operations, screen) in survivors {
        let mut meter = role_audit_meter();
        let audit = exact_resource_audit(
            &candidate_instance.canonical,
            &relocation.order,
            width,
            &mut meter,
        )?;
        if ExactResourceScreen::from(&audit) != screen {
            return Err(app_error("payload relocation screen/full divergence"));
        }
        let regressions = payload_full_regressions(&audit);
        let qualifies = regressions.is_empty();
        let full_audit_sha256 = serialized_sha256(&audit).map_err(app_error)?;
        let order_sha256 = serialized_sha256(&relocation.order).map_err(app_error)?;
        rank_records.push(RelocationRankRecord {
            from: relocation.from,
            to: relocation.to,
            order_sha256,
            width,
            exact_table_operations: operations.to_string(),
            resource: ExactResourceSummary::from(&audit),
            full_audit_sha256,
            regressions,
            qualifies,
        });
        if qualifies {
            qualified_orders += 1;
            let replace = best.as_ref().is_none_or(
                |(best_relocation, best_width, best_operations, best_audit)| {
                    compare_qualified_relocations(
                        width,
                        operations,
                        &relocation.order,
                        &audit,
                        *best_width,
                        *best_operations,
                        &best_relocation.order,
                        best_audit,
                    )
                    .is_lt()
                },
            );
            if replace {
                best = Some((relocation, width, operations, audit));
            }
        }
    }

    let champion = if let Some((relocation, width, operations, resource_audit)) = best {
        let strict_report = candidate.strict_report_for_order(
            &candidate_instance,
            relocation.order.clone(),
            (operations as f64).log2(),
        )?;
        if strict_report.strict_width != width
            || strict_report.strict_table_operations_exact != operations
        {
            return Err(app_error("payload relocation champion strict replay"));
        }
        Some(PayloadRelocationChampion {
            from: relocation.from,
            to: relocation.to,
            order_sha256: serialized_sha256(&relocation.order).map_err(app_error)?,
            exact_table_operations: operations.to_string(),
            strict_report,
            resource_audit,
        })
    } else {
        None
    };
    let verdict = if qualified_orders > 0 {
        "ADVANCE_ORDER_RESCUE"
    } else if structurally_eligible_orders == 0 {
        "STRUCTURAL_NEIGHBORHOOD_EXHAUSTED"
    } else if nonrank_survivors == 0 {
        "RESOURCE_NEIGHBORHOOD_EXHAUSTED"
    } else {
        "RANK_NEIGHBORHOOD_EXHAUSTED"
    };
    let report = PayloadRelocationReport {
        schema: PAYLOAD_RELOCATION_SCHEMA,
        operand_bits,
        anchors,
        tiny_controls,
        raw_moves,
        unique_moves: 27_889,
        relocation_stream_sha256,
        structural_histogram,
        structurally_eligible_orders,
        resource_stream_sha256,
        resource_records,
        nonrank_survivors,
        rank_records,
        qualified_orders,
        champion,
        verdict,
    };
    write_json(&output_directory.join("report.json"), &report)?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

fn command_payload_suffix_two_relocation_rescue(arguments: &[String]) -> AppResult<()> {
    let output_directory = PathBuf::from(
        arguments
            .get(2)
            .ok_or_else(|| app_error("missing payload suffix-two output directory"))?,
    );
    if output_directory.exists() && fs::read_dir(&output_directory)?.next().is_some() {
        return Err(app_error(
            "payload suffix-two output directory is not empty",
        ));
    }

    let predecessor = payload_relocation_predecessor_control()?;
    let PayloadRelocationContext {
        anchors,
        tiny_controls,
        candidate,
        candidate_instance,
        candidate_orders,
    } = payload_relocation_context(&output_directory)?;
    let anchor = &candidate_orders.pooled_champion.order;
    if anchor.len() != 168
        || anchor.get(PAYLOAD_SUFFIX_START..) != Some(PAYLOAD_SUFFIX_EDGES.as_slice())
    {
        return Err(app_error("payload suffix-two frozen suffix mismatch"));
    }
    let corpus = suffix_two_relocations(anchor, PAYLOAD_SUFFIX_START).map_err(app_error)?;
    let corpus_control =
        suffix_two_corpus_control(anchor, PAYLOAD_SUFFIX_START, &corpus).map_err(app_error)?;

    let mut structural_histogram = BTreeMap::<(usize, u128), usize>::new();
    let mut structural_stream = Sha256::new();
    structural_stream.update(b"BTMS1 payload suffix two relocation structural stream v1\0");
    structural_stream.update(corpus_control.corpus_stream_sha256.as_bytes());
    structural_stream.update((corpus.relocations.len() as u64).to_le_bytes());
    let mut eligible = Vec::<(SuffixTwoRelocation, usize, u128)>::new();
    for relocation in corpus.relocations {
        let width = width_of_order(&candidate_instance.strict, &relocation.order)
            .ok_or_else(|| app_error("payload suffix-two order permutation"))?;
        let operations = exact_table_operations(&candidate_instance.strict, &relocation.order)
            .map_err(app_error)?;
        *structural_histogram.entry((width, operations)).or_default() += 1;
        for index in [
            relocation.from1,
            relocation.to1,
            relocation.from2,
            relocation.to2,
        ] {
            structural_stream.update((index as u64).to_le_bytes());
        }
        structural_stream.update((width as u64).to_le_bytes());
        structural_stream.update(operations.to_le_bytes());
        if payload_structurally_eligible(width, operations) {
            eligible.push((relocation, width, operations));
        }
    }
    let structural_stream_sha256 = format!("{:x}", structural_stream.finalize());
    let structural_histogram = structural_histogram
        .into_iter()
        .map(
            |((width, exact_table_operations), orders)| RelocationScoreHistogramEntry {
                width,
                exact_table_operations: exact_table_operations.to_string(),
                orders,
            },
        )
        .collect::<Vec<_>>();
    let structurally_eligible_orders = eligible.len();

    let mut resource_stream = Sha256::new();
    resource_stream.update(b"BTMS1 payload suffix two relocation resource stream v1\0");
    resource_stream.update((structurally_eligible_orders as u64).to_le_bytes());
    let mut resource_histogram =
        BTreeMap::<(String, String, String, usize, usize, String), usize>::new();
    let mut resource_records = Vec::with_capacity(structurally_eligible_orders);
    let mut survivors = Vec::<(SuffixTwoRelocation, usize, u128, ExactResourceScreen)>::new();
    for (relocation, width, operations) in eligible {
        let mut meter = role_audit_meter();
        let resource = exact_resource_screen(
            &candidate_instance.canonical,
            &relocation.order,
            width,
            &mut meter,
        )?;
        *resource_histogram
            .entry((
                resource.final_count.clone(),
                resource.scalar_additions.clone(),
                resource.scalar_multiplications.clone(),
                resource.maximum_coefficient_bits,
                resource.peak_live_table_entries,
                resource.peak_live_payload_bits.clone(),
            ))
            .or_default() += 1;
        let regressions = payload_screen_regressions(&resource);
        let passes_nonrank_gate = regressions.is_empty();
        let record = SuffixTwoRelocationResourceRecord {
            from1: relocation.from1,
            to1: relocation.to1,
            from2: relocation.from2,
            to2: relocation.to2,
            order_sha256: serialized_sha256(&relocation.order).map_err(app_error)?,
            width,
            exact_table_operations: operations.to_string(),
            resource: resource.clone(),
            regressions,
            passes_nonrank_gate,
        };
        let record_bytes = serde_json::to_vec(&record)?;
        resource_stream.update((record_bytes.len() as u64).to_le_bytes());
        resource_stream.update(&record_bytes);
        if passes_nonrank_gate {
            survivors.push((relocation, width, operations, resource));
        }
        resource_records.push(record);
    }
    let resource_stream_sha256 = format!("{:x}", resource_stream.finalize());
    let resource_histogram = resource_histogram
        .into_iter()
        .map(
            |(
                (
                    final_count,
                    scalar_additions,
                    scalar_multiplications,
                    maximum_coefficient_bits,
                    peak_live_table_entries,
                    peak_live_payload_bits,
                ),
                orders,
            )| SuffixResourceHistogramEntry {
                final_count,
                scalar_additions,
                scalar_multiplications,
                maximum_coefficient_bits,
                peak_live_table_entries,
                peak_live_payload_bits,
                orders,
            },
        )
        .collect::<Vec<_>>();
    let nonrank_survivors = survivors.len();

    let mut rank_records = Vec::with_capacity(nonrank_survivors);
    let mut best: Option<(SuffixTwoRelocation, usize, u128, ExactResourceAudit)> = None;
    let mut qualified_orders = 0usize;
    for (relocation, width, operations, screen) in survivors {
        let mut meter = role_audit_meter();
        let audit = exact_resource_audit(
            &candidate_instance.canonical,
            &relocation.order,
            width,
            &mut meter,
        )?;
        if ExactResourceScreen::from(&audit) != screen {
            return Err(app_error("payload suffix-two screen/full divergence"));
        }
        let regressions = payload_full_regressions(&audit);
        let qualifies = regressions.is_empty();
        let full_audit_sha256 = serialized_sha256(&audit).map_err(app_error)?;
        let order_sha256 = serialized_sha256(&relocation.order).map_err(app_error)?;
        rank_records.push(SuffixTwoRelocationRankRecord {
            from1: relocation.from1,
            to1: relocation.to1,
            from2: relocation.from2,
            to2: relocation.to2,
            order_sha256,
            width,
            exact_table_operations: operations.to_string(),
            resource: ExactResourceSummary::from(&audit),
            full_audit_sha256,
            regressions,
            qualifies,
        });
        if qualifies {
            qualified_orders += 1;
            let replace = best.as_ref().is_none_or(
                |(best_relocation, best_width, best_operations, best_audit)| {
                    compare_qualified_relocations(
                        width,
                        operations,
                        &relocation.order,
                        &audit,
                        *best_width,
                        *best_operations,
                        &best_relocation.order,
                        best_audit,
                    )
                    .is_lt()
                },
            );
            if replace {
                best = Some((relocation, width, operations, audit));
            }
        }
    }

    let champion = if let Some((relocation, width, operations, resource_audit)) = best {
        let strict_report = candidate.strict_report_for_order(
            &candidate_instance,
            relocation.order.clone(),
            (operations as f64).log2(),
        )?;
        if strict_report.strict_width != width
            || strict_report.strict_table_operations_exact != operations
        {
            return Err(app_error("payload suffix-two champion strict replay"));
        }
        Some(PayloadSuffixTwoRelocationChampion {
            from1: relocation.from1,
            to1: relocation.to1,
            from2: relocation.from2,
            to2: relocation.to2,
            order_sha256: serialized_sha256(&relocation.order).map_err(app_error)?,
            exact_table_operations: operations.to_string(),
            strict_report,
            resource_audit,
        })
    } else {
        None
    };
    let verdict = if qualified_orders > 0 {
        "ADVANCE_SUFFIX_TWO_RELOCATION"
    } else if structurally_eligible_orders == 0 {
        "STRUCTURAL_SUFFIX_EXHAUSTED"
    } else if nonrank_survivors == 0 {
        "RESOURCE_SUFFIX_EXHAUSTED"
    } else {
        "RANK_SUFFIX_EXHAUSTED"
    };
    let report = PayloadSuffixTwoRelocationReport {
        schema: PAYLOAD_SUFFIX_TWO_RELOCATION_SCHEMA,
        operand_bits: PAYLOAD_RELOCATION_OPERAND_BITS,
        anchors,
        tiny_controls,
        predecessor,
        corpus: corpus_control,
        structural_stream_sha256,
        structural_histogram,
        structurally_eligible_orders,
        resource_stream_sha256,
        resource_histogram,
        resource_records,
        nonrank_survivors,
        rank_records,
        qualified_orders,
        champion,
        verdict,
    };
    write_json(&output_directory.join("report.json"), &report)?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

fn command_high_carry_audit(arguments: &[String]) -> AppResult<()> {
    let operand_bits = parse_usize(arguments.get(2), "operand bits")?;
    if operand_bits < 2 {
        return Err(app_error("high-carry audit requires operand bits >= 2"));
    }
    let output_directory = PathBuf::from(
        arguments
            .get(3)
            .ok_or_else(|| app_error("missing high-carry output directory"))?,
    );
    if output_directory.exists() && fs::read_dir(&output_directory)?.next().is_some() {
        return Err(app_error("high-carry output directory is not empty"));
    }

    let (raw_baseline, baseline_carry_cells) =
        registered_control_with_factor_sites(operand_bits, &BTreeSet::new()).map_err(app_error)?;
    let (raw_factorized, factorized_carry_cells) =
        registered_high_carry_control(operand_bits).map_err(app_error)?;
    let guard_truth_table_control = guard_truth_table_control();
    if guard_truth_table_control.assignments != 8
        || guard_truth_table_control.guarded_assignments != 7
        || guard_truth_table_control.guarded_identity_failures != 0
        || guard_truth_table_control.forbidden_assignments != 1
        || !guard_truth_table_control.forbidden_difference_detected
    {
        return Err(app_error("high-carry guard truth-table control failed"));
    }

    let factorized_sites = factorized_carry_cells
        .iter()
        .filter(|site| site.factorized)
        .map(|site| high_carry_site_audit(&raw_factorized, site))
        .collect::<Result<Vec<_>, _>>()
        .map_err(app_error)?;
    if factorized_sites.len() != operand_bits - 1 {
        return Err(app_error("high-carry factorized site count"));
    }
    let all_invariants_hold = factorized_sites.iter().all(|site| {
        site.accumulated_implies_top_operand.violations == 0
            && site.incoming_carry_implies_row_operand.violations == 0
            && site.accumulated_and_carry_implies_partial.violations == 0
    });
    if !all_invariants_hold {
        return Err(app_error("high-carry structural invariant failed"));
    }
    if raw_baseline
        .first_semantic_difference(&raw_factorized)
        .map_err(app_error)?
        .is_some()
    {
        return Err(app_error(
            "raw high-carry candidate differs from registered control",
        ));
    }

    let (baseline, baseline_normalization) =
        raw_baseline.semantic_normalization().map_err(app_error)?;
    let (factorized, factorized_normalization) =
        raw_factorized.semantic_normalization().map_err(app_error)?;
    let semantic_equivalent = baseline
        .first_semantic_difference(&factorized)
        .map_err(app_error)?
        .is_none();
    if !semantic_equivalent {
        return Err(app_error(
            "normalized high-carry candidate differs from baseline",
        ));
    }
    let multiplication_replay = baseline
        .first_counterexample()
        .map_err(app_error)?
        .is_none()
        && factorized
            .first_counterexample()
            .map_err(app_error)?
            .is_none();
    if !multiplication_replay {
        return Err(app_error("high-carry multiplication replay failed"));
    }
    let mutation_control = high_carry_mutation_control(
        operand_bits,
        &raw_baseline,
        &baseline,
        &baseline_carry_cells,
    )
    .map_err(app_error)?;
    if !mutation_control.detected {
        return Err(app_error("high-carry mutation control failed"));
    }

    fs::create_dir_all(&output_directory)?;
    let raw_baseline_path = output_directory.join("raw-baseline-candidate.json");
    let raw_factorized_path = output_directory.join("raw-factorized-candidate.json");
    let baseline_path = output_directory.join("baseline-candidate.json");
    let factorized_path = output_directory.join("factorized-candidate.json");
    write_json(&raw_baseline_path, &raw_baseline)?;
    write_json(&raw_factorized_path, &raw_factorized)?;
    write_json(&baseline_path, &baseline)?;
    write_json(&factorized_path, &factorized)?;

    let mut baseline_meter = Meter::new(Limits::default());
    let baseline_strict_report = baseline.lower_strict(&mut baseline_meter)?;
    let baseline_strict_table_operations_exact = baseline_strict_report
        .strict_table_operations_exact
        .to_string();
    let mut factorized_meter = Meter::new(Limits::default());
    let factorized_strict_report = factorized.lower_strict(&mut factorized_meter)?;
    let factorized_strict_table_operations_exact = factorized_strict_report
        .strict_table_operations_exact
        .to_string();
    let factorized_score_versus_baseline =
        match compare_strict_costs(&factorized_strict_report, &baseline_strict_report) {
            Ordering::Less => "BETTER",
            Ordering::Equal => "EQUAL",
            Ordering::Greater => "WORSE",
        };
    let report = HighCarryAuditReport {
        schema: HIGH_CARRY_AUDIT_SCHEMA,
        operand_bits,
        exhaustive_assignments: 1u64 << (2 * operand_bits),
        guard_truth_table_control,
        factorized_sites,
        all_invariants_hold,
        semantic_equivalent,
        multiplication_replay,
        mutation_control,
        raw_baseline_candidate_sha256: hex_digest(&fs::read(&raw_baseline_path)?),
        raw_factorized_candidate_sha256: hex_digest(&fs::read(&raw_factorized_path)?),
        baseline_candidate_sha256: hex_digest(&fs::read(&baseline_path)?),
        factorized_candidate_sha256: hex_digest(&fs::read(&factorized_path)?),
        baseline_normalization,
        factorized_normalization,
        baseline_strict_report,
        baseline_strict_table_operations_exact,
        factorized_strict_report,
        factorized_strict_table_operations_exact,
        factorized_score_versus_baseline,
    };
    write_json(&output_directory.join("report.json"), &report)?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

fn usage() -> &'static str {
    "usage:\n  tensor-multiplier-synth initial <w>\n  tensor-multiplier-synth control <w> <out-dir>\n  tensor-multiplier-synth emit <w> <k> <initial|comma-samples> <out-dir>\n  tensor-multiplier-synth decode <w> <k> <initial|comma-samples> <model> <candidate.json>\n  tensor-multiplier-synth proof-control <formula.cnf> <proof.drat> <toolchain-dir> <out-dir> <source-commit>\n  tensor-multiplier-synth enumerate-cell <w> <k> <SEEDS.json> <toolchain-dir> <out-dir> <source-commit>\n  tensor-multiplier-synth verify-resume-prefix <w> <k> <prior-dir> <SEEDS.json> <report.json>\n  tensor-multiplier-synth resume-enumeration <w> <k> <prior-dir> <SEEDS.json> <toolchain-dir> <out-dir> <source-commit>\n  tensor-multiplier-synth solve-cell <w> <k> <SEEDS.json> <toolchain-dir> <out-dir> <source-commit>\n  tensor-multiplier-synth replay <candidate.json> <strict-report.json>\n  tensor-multiplier-synth normalize <candidate.json> <normalized.json> <report.json>\n  tensor-multiplier-synth carry-alias-audit <w> <out-dir>\n  tensor-multiplier-synth high-carry-audit <w> <out-dir>\n  tensor-multiplier-synth binary-factorization-panel <out-dir>\n  tensor-multiplier-synth binary-factor-role-transfer-audit <w> <out-dir>\n  tensor-multiplier-synth payload-relocation-rescue <out-dir>\n  tensor-multiplier-synth payload-suffix-two-relocation-rescue <out-dir>\n  tensor-multiplier-synth joint-full-adder-rank-rewrite-repair1 <toolchain-dir> <sentinel-formula.cnf> <sentinel-proof.drat> <out-dir>"
}

fn is_joint_full_adder_repair_dispatch(command: Option<&str>, argument_count: usize) -> bool {
    command == Some("joint-full-adder-rank-rewrite-repair1") && argument_count == 6
}

fn run() -> AppResult<()> {
    let arguments = env::args().collect::<Vec<_>>();
    match arguments.get(1).map(String::as_str) {
        Some("initial") if arguments.len() == 3 => command_initial(&arguments),
        Some("control") if arguments.len() == 4 => command_control(&arguments),
        Some("emit") if arguments.len() == 6 => command_emit(&arguments),
        Some("decode") if arguments.len() == 7 => command_decode(&arguments),
        Some("proof-control") if arguments.len() == 7 => command_proof_control(&arguments),
        Some("enumerate-cell") if arguments.len() == 8 => command_enumerate_cell(&arguments),
        Some("verify-resume-prefix") if arguments.len() == 7 => {
            command_verify_resume_prefix(&arguments)
        }
        Some("resume-enumeration") if arguments.len() == 9 => {
            command_resume_enumeration(&arguments)
        }
        Some("solve-cell") if arguments.len() == 8 => command_solve_cell(&arguments),
        Some("replay") if arguments.len() == 4 => command_replay(&arguments),
        Some("normalize") if arguments.len() == 5 => command_normalize(&arguments),
        Some("carry-alias-audit") if arguments.len() == 4 => command_carry_alias_audit(&arguments),
        Some("high-carry-audit") if arguments.len() == 4 => command_high_carry_audit(&arguments),
        Some("binary-factorization-panel") if arguments.len() == 3 => {
            command_binary_factorization_panel(&arguments)
        }
        Some("binary-factor-role-transfer-audit") if arguments.len() == 4 => {
            command_binary_factor_role_transfer(&arguments)
        }
        Some("payload-relocation-rescue") if arguments.len() == 3 => {
            command_payload_relocation_rescue(&arguments)
        }
        Some("payload-suffix-two-relocation-rescue") if arguments.len() == 3 => {
            command_payload_suffix_two_relocation_rescue(&arguments)
        }
        command if is_joint_full_adder_repair_dispatch(command, arguments.len()) => {
            joint_full_adder::command(&arguments)
        }
        _ => Err(app_error(usage())),
    }
}

fn main() {
    if let Err(error) = run() {
        eprintln!("tensor-multiplier-synth: {error}");
        std::process::exit(2);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn joint_full_adder_repair_dispatch_is_new_and_exact_width() {
        assert!(is_joint_full_adder_repair_dispatch(
            Some("joint-full-adder-rank-rewrite-repair1"),
            6
        ));
        for argument_count in [0, 4, 5, 7] {
            assert!(!is_joint_full_adder_repair_dispatch(
                Some("joint-full-adder-rank-rewrite-repair1"),
                argument_count
            ));
        }
        assert!(!is_joint_full_adder_repair_dispatch(
            Some("joint-full-adder-rank-rewrite"),
            4
        ));
        assert!(!usage().contains("joint-full-adder-rank-rewrite <toolchain-dir>"));
        assert!(usage().contains("joint-full-adder-rank-rewrite-repair1"));
    }

    #[test]
    fn gate_truth_tables_match_named_operations() {
        let expected = [
            0x0000, 0x0001, 0x0001, 0x0008, 0x000e, 0x0006, 0x0096, 0x00e8,
        ];
        for (operation, expected) in GateOp::ALL.into_iter().zip(expected) {
            assert_eq!(operation.truth_table(), expected, "{}", operation.name());
        }
    }

    #[test]
    fn initial_assignments_are_sorted_unique_and_bounded() {
        for operand_bits in 1..=4 {
            let assignments = initial_assignments(operand_bits).unwrap();
            assert!(assignments.windows(2).all(|pair| pair[0] < pair[1]));
            assert!(assignments
                .iter()
                .all(|assignment| *assignment < 1u64 << (2 * operand_bits)));
            assert!(assignments.contains(&0));
            assert!(assignments.contains(&((1u64 << (2 * operand_bits)) - 1)));
        }
    }

    #[test]
    fn registered_controls_replay_exhaustively() {
        for operand_bits in 1..=4 {
            let candidate = registered_control(operand_bits).unwrap();
            assert_eq!(candidate.first_counterexample().unwrap(), None);
            assert_eq!(candidate.slots.len(), gate_slots(operand_bits).unwrap());
        }
    }

    #[test]
    fn high_carry_boolean_identity_requires_guard() {
        let control = guard_truth_table_control();
        assert_eq!(control.assignments, 8);
        assert_eq!(control.guarded_assignments, 7);
        assert_eq!(control.guarded_identity_failures, 0);
        assert_eq!(control.forbidden_assignments, 1);
        assert!(control.forbidden_difference_detected);
        assert!(GateOp::Maj3.evaluate(&[true, false, true]));
        assert!(!(false & (true | true)));
    }

    #[test]
    fn final_high_carry_factorization_preserves_multiplication() {
        for operand_bits in 2..=5 {
            let baseline = registered_control(operand_bits).unwrap();
            let (factorized, carry_cells) = registered_high_carry_control(operand_bits).unwrap();
            assert_eq!(
                baseline.first_semantic_difference(&factorized).unwrap(),
                None
            );
            assert_eq!(factorized.first_counterexample().unwrap(), None);
            let sites = carry_cells
                .iter()
                .filter(|site| site.factorized)
                .collect::<Vec<_>>();
            assert_eq!(sites.len(), operand_bits - 1);
            for site in sites {
                assert_eq!(site.column, operand_bits - 1);
                let audit = high_carry_site_audit(&factorized, site).unwrap();
                assert_eq!(audit.accumulated_implies_top_operand.violations, 0);
                assert_eq!(audit.incoming_carry_implies_row_operand.violations, 0);
                assert_eq!(audit.accumulated_and_carry_implies_partial.violations, 0);
            }

            let (normalized_baseline, _) = baseline.semantic_normalization().unwrap();
            let (normalized_factorized, _) = factorized.semantic_normalization().unwrap();
            assert_eq!(
                normalized_baseline
                    .first_semantic_difference(&normalized_factorized)
                    .unwrap(),
                None
            );
        }
    }

    #[test]
    fn nonfinal_high_carry_mutation_is_detected() {
        let operand_bits = 3;
        let (raw_baseline, carry_cells) =
            registered_control_with_factor_sites(operand_bits, &BTreeSet::new()).unwrap();
        let (baseline, _) = raw_baseline.semantic_normalization().unwrap();
        let control =
            high_carry_mutation_control(operand_bits, &raw_baseline, &baseline, &carry_cells)
                .unwrap();
        assert_eq!(control.kind, "NONFINAL_SITE");
        assert_eq!(control.row, Some(2));
        assert_eq!(control.column, Some(1));
        assert_eq!(control.invariant_witness_assignment, Some(61));
        assert!(control.first_semantic_difference.is_some());
        assert!(control.detected);
    }

    #[test]
    fn high_carry_builder_is_byte_deterministic() {
        let (first, first_cells) = registered_high_carry_control(4).unwrap();
        let (second, second_cells) = registered_high_carry_control(4).unwrap();
        assert_eq!(first, second);
        assert_eq!(first_cells, second_cells);
        assert_eq!(
            serde_json::to_vec(&first).unwrap(),
            serde_json::to_vec(&second).unwrap()
        );
    }

    #[test]
    fn binary_factor_panel_enumeration_and_truth_controls_are_frozen() {
        let configurations = panel_configurations();
        assert_eq!(configurations.len(), 163);
        assert!(configurations
            .iter()
            .enumerate()
            .all(|(index, configuration)| configuration.index == index));
        assert_eq!(
            configurations
                .iter()
                .filter(|configuration| configuration.majority_rewrite.is_none())
                .count(),
            64
        );
        assert_eq!(
            configurations
                .iter()
                .filter(|configuration| matches!(
                    configuration.majority_rewrite.as_ref(),
                    Some(PanelMajorityRewrite {
                        template: PanelMajorityTemplate::Mux,
                        ..
                    })
                ))
                .count(),
            90
        );
        assert_eq!(
            configurations
                .iter()
                .filter(|configuration| matches!(
                    configuration.majority_rewrite.as_ref(),
                    Some(PanelMajorityRewrite {
                        template: PanelMajorityTemplate::SumOfProducts,
                        ..
                    })
                ))
                .count(),
            9
        );
        assert!(configurations
            .iter()
            .all(|configuration| configuration.added_gates <= 4));

        let (xor, majorities) = panel_truth_controls();
        assert_eq!(xor.instances, 3);
        assert_eq!(xor.assignments_per_instance, 8);
        assert_eq!(xor.failures, 0);
        assert_eq!(majorities.len(), 2);
        assert!(majorities.iter().all(|control| {
            control.instances == 3 && control.assignments_per_instance == 8 && control.failures == 0
        }));
    }

    #[test]
    fn binary_factor_panel_baseline_rebuild_is_byte_identical() {
        let baseline = panel_baseline().unwrap();
        let configurations = panel_configurations();
        let rebuilt = build_panel_candidate(&baseline, &configurations[0]).unwrap();
        assert_eq!(rebuilt.candidate, baseline.candidate);
        assert_eq!(
            panel_candidate_bytes(&rebuilt.candidate).unwrap(),
            panel_candidate_bytes(&baseline.candidate).unwrap()
        );
    }

    #[test]
    fn binary_factor_panel_candidates_are_exact_and_bounded() {
        let baseline = panel_baseline().unwrap();
        assert_eq!(baseline.core_slots, 21);
        assert_eq!(baseline.xor_sites, vec![11, 17, 19]);
        assert_eq!(baseline.majority_sites, vec![12, 18, 20]);
        for configuration in panel_configurations() {
            let first = build_panel_candidate(&baseline, &configuration).unwrap();
            let second = build_panel_candidate(&baseline, &configuration).unwrap();
            assert_eq!(first.candidate, second.candidate);
            assert_eq!(first.candidate.slots.len(), 25);
            assert_eq!(
                baseline
                    .candidate
                    .first_semantic_difference(&first.candidate)
                    .unwrap(),
                None,
                "{}",
                configuration.label
            );
            assert_eq!(
                first.candidate.first_counterexample().unwrap(),
                None,
                "{}",
                configuration.label
            );
        }
    }

    #[test]
    fn binary_factor_panel_mutations_are_detected() {
        let baseline = panel_baseline().unwrap();
        let configurations = panel_configurations();
        let evidence = panel_mutation_evidence(&baseline, &configurations).unwrap();
        assert_eq!(evidence.len(), 3);
        assert_eq!(
            evidence
                .iter()
                .map(|item| item.control.configuration_index)
                .collect::<Vec<_>>(),
            vec![1, 64, 154]
        );
        assert!(evidence.iter().all(|item| item.control.detected));
        assert!(evidence
            .iter()
            .all(|item| item.mutant.first_counterexample().unwrap().is_some()));
    }

    #[test]
    fn role_transfer_builder_matches_sealed_width_three_winner() {
        let panel = panel_baseline().unwrap();
        let configurations = panel_configurations();
        let sealed_winner = build_panel_candidate(&panel, &configurations[48]).unwrap();
        assert_eq!(configurations[48].label, "X0=BC_A");

        let raw_baseline = registered_control(3).unwrap();
        let raw_candidate = registered_role_transfer_control(3, GateOp::Xor2).unwrap();
        let (baseline, _) = raw_baseline.semantic_normalization().unwrap();
        let (candidate, _) = raw_candidate.semantic_normalization().unwrap();
        assert_eq!(baseline, panel.candidate);
        assert_eq!(candidate, sealed_winner.candidate);
        assert_eq!(
            hex_digest(&panel_candidate_bytes(&baseline).unwrap()),
            "b167a9eaa630fa7ee9184d9a27aeae16e92528f4e352af10834f140a2815b204"
        );
        assert_eq!(
            hex_digest(&panel_candidate_bytes(&candidate).unwrap()),
            "29e5bcea9b125f3cd0a9c762c4f0a335c29282b28e1ff522cb804f35f8c29d7f"
        );

        let mut baseline_meter = role_audit_meter();
        let baseline_instance = baseline.strict_instance(&mut baseline_meter).unwrap();
        let mut candidate_meter = role_audit_meter();
        let candidate_instance = candidate.strict_instance(&mut candidate_meter).unwrap();
        let baseline_orders =
            deterministic_order_audit(&baseline_instance.strict, ROLE_COMPATIBILITY_RESTARTS)
                .unwrap();
        let candidate_orders =
            deterministic_order_audit(&candidate_instance.strict, ROLE_COMPATIBILITY_RESTARTS)
                .unwrap();
        let baseline_report = strict_report_from_champion(
            &baseline,
            &baseline_instance,
            &baseline_orders.pooled_champion,
        )
        .unwrap();
        let candidate_report = strict_report_from_champion(
            &candidate,
            &candidate_instance,
            &candidate_orders.pooled_champion,
        )
        .unwrap();
        assert!(
            sealed_width_three_control(
                3,
                "b167a9eaa630fa7ee9184d9a27aeae16e92528f4e352af10834f140a2815b204",
                "29e5bcea9b125f3cd0a9c762c4f0a335c29282b28e1ff522cb804f35f8c29d7f",
                &baseline_report,
                &candidate_report,
            )
            .unwrap()
            .passed
        );
    }

    #[test]
    fn role_transfer_is_exact_and_mutation_is_detected_at_admitted_widths() {
        let truth = role_truth_control();
        assert_eq!(truth.assignments, 8);
        assert_eq!(truth.failures, 0);
        for operand_bits in 3..=5 {
            let baseline = registered_control(operand_bits).unwrap();
            let candidate = registered_role_transfer_control(operand_bits, GateOp::Xor2).unwrap();
            let mutation = registered_role_transfer_control(operand_bits, GateOp::And2).unwrap();
            assert_eq!(
                baseline.first_semantic_difference(&candidate).unwrap(),
                None
            );
            assert_eq!(candidate.first_counterexample().unwrap(), None);
            assert!(mutation.first_counterexample().unwrap().is_some());

            let (baseline, _) = baseline.semantic_normalization().unwrap();
            let (candidate, _) = candidate.semantic_normalization().unwrap();
            let baseline_live = baseline
                .slots
                .iter()
                .filter(|gate| !gate.op.is_constant())
                .count();
            let candidate_live = candidate
                .slots
                .iter()
                .filter(|gate| !gate.op.is_constant())
                .count();
            assert_eq!(candidate_live, baseline_live + 1);
        }
    }

    #[test]
    fn payload_relocation_replays_frozen_width_four_anchors() {
        let raw_baseline = registered_control(4).unwrap();
        let raw_candidate = registered_role_transfer_control(4, GateOp::Xor2).unwrap();
        let (baseline, _) = raw_baseline.semantic_normalization().unwrap();
        let (candidate, _) = raw_candidate.semantic_normalization().unwrap();
        assert_eq!(
            hex_digest(&serde_json::to_vec_pretty(&baseline).unwrap()),
            "94cddcd879b338e8a44b155a0b35e622ed188792fc69fca7a619b44104f96b80"
        );
        assert_eq!(
            hex_digest(&serde_json::to_vec_pretty(&candidate).unwrap()),
            "337e4976d58ff6eb7853984c7b6a3942c29f1293624f90ef36e6e18897b1b34d"
        );

        let mut baseline_meter = role_audit_meter();
        let baseline_instance = baseline.strict_instance(&mut baseline_meter).unwrap();
        let mut candidate_meter = role_audit_meter();
        let candidate_instance = candidate.strict_instance(&mut candidate_meter).unwrap();
        let baseline_orders =
            deterministic_order_audit(&baseline_instance.strict, ROLE_DEEP_RESTARTS).unwrap();
        let candidate_orders =
            deterministic_order_audit(&candidate_instance.strict, ROLE_DEEP_RESTARTS).unwrap();
        assert_eq!(
            serialized_sha256(&baseline_orders).unwrap(),
            "7e96b1a50992432d08058ceb2e2651bbce455b231ab353c4c4d03ed2ed2d6bf8"
        );
        assert_eq!(
            serialized_sha256(&candidate_orders).unwrap(),
            "2d7e2cf389ecf5ddcf735c1787607f449eb4da3f595a74a72bbd76ce9f1aedbc"
        );
        assert_eq!(
            &candidate_orders.pooled_champion.order[PAYLOAD_SUFFIX_START..],
            PAYLOAD_SUFFIX_EDGES.as_slice()
        );

        let mut baseline_resource_meter = role_audit_meter();
        let baseline_resource = exact_resource_audit(
            &baseline_instance.canonical,
            &baseline_orders.pooled_champion.order,
            baseline_orders.pooled_champion.width,
            &mut baseline_resource_meter,
        )
        .unwrap();
        let mut candidate_resource_meter = role_audit_meter();
        let candidate_resource = exact_resource_audit(
            &candidate_instance.canonical,
            &candidate_orders.pooled_champion.order,
            candidate_orders.pooled_champion.width,
            &mut candidate_resource_meter,
        )
        .unwrap();
        assert_eq!(
            serialized_sha256(&baseline_resource).unwrap(),
            "98099cbff2f59358bfc45f1efd70d51e8b89df62f445652fa0dbafbaa467e4c9"
        );
        assert_eq!(
            serialized_sha256(&candidate_resource).unwrap(),
            "4a65dc19cef5be437d2fae3260f24ef9804c9f8f1fece31d33602b9c8470f1a8"
        );
    }

    #[test]
    fn exact_order_audit_is_deterministic_and_recomputes_integer_work() {
        let graph = PrimalGraph::from_scopes(5, &[vec![0, 1, 2], vec![1, 3], vec![2, 3, 4]]);
        let first = deterministic_order_audit(&graph, 16).unwrap();
        let second = deterministic_order_audit(&graph, 16).unwrap();
        assert_eq!(
            serde_json::to_vec(&first).unwrap(),
            serde_json::to_vec(&second).unwrap()
        );
        for champion in [
            &first.min_fill.champion,
            &first.min_degree.champion,
            &first.pooled_champion,
        ] {
            assert_eq!(
                champion.exact_table_operations_raw,
                exact_table_operations(&graph, &champion.order).unwrap()
            );
            assert_eq!(
                champion.order_sha256,
                serialized_sha256(&champion.order).unwrap()
            );
        }
    }

    #[test]
    fn single_relocation_neighborhood_is_complete_and_deduplicated() {
        let anchor = vec![0, 1, 2, 3];
        let (raw_moves, relocations) = single_relocations(&anchor).unwrap();
        assert_eq!(raw_moves, 12);
        assert_eq!(relocations.len(), 9);
        assert!(relocations
            .windows(2)
            .all(|pair| { (pair[0].from, pair[0].to) < (pair[1].from, pair[1].to) }));
        assert!(relocations.iter().all(|relocation| {
            relocation.order != anchor
                && relocation.order.iter().copied().collect::<BTreeSet<_>>()
                    == anchor.iter().copied().collect::<BTreeSet<_>>()
        }));
        let adjacent = relocations
            .iter()
            .find(|relocation| relocation.order == vec![1, 0, 2, 3])
            .unwrap();
        assert_eq!((adjacent.from, adjacent.to), (0, 1));
        assert!(payload_structurally_eligible(11, u128::MAX));
        assert!(payload_structurally_eligible(12, 72_541));
        assert!(!payload_structurally_eligible(12, 72_542));
        assert!(!payload_structurally_eligible(13, 1));
    }

    #[test]
    fn suffix_two_relocation_corpus_is_complete_and_deterministic() {
        let mut anchor = (1_000u32..1_153u32).collect::<Vec<_>>();
        anchor.extend_from_slice(&PAYLOAD_SUFFIX_EDGES);
        let first = suffix_two_relocations(&anchor, PAYLOAD_SUFFIX_START).unwrap();
        let second = suffix_two_relocations(&anchor, PAYLOAD_SUFFIX_START).unwrap();
        assert_eq!(first.raw_two_move_tuples, 44_100);
        assert_eq!(first.unique_one_relocation_suffixes, 196);
        assert_eq!(first.unique_at_most_two_suffixes, 16_578);
        assert_eq!(first.relocations.len(), 16_381);
        assert_eq!(first.relocations, second.relocations);
        validate_suffix_two_relocations(&anchor, PAYLOAD_SUFFIX_START, &first).unwrap();
        let first_control =
            suffix_two_corpus_control(&anchor, PAYLOAD_SUFFIX_START, &first).unwrap();
        let second_control =
            suffix_two_corpus_control(&anchor, PAYLOAD_SUFFIX_START, &second).unwrap();
        assert_eq!(
            first_control.corpus_stream_sha256,
            second_control.corpus_stream_sha256
        );
        assert_eq!(
            first_control.corpus_stream_sha256,
            "2da6f2a95e084f5bb6f9b21f825982a093f84a74b0a458d9a71e6fde353f2ccb"
        );
        assert_eq!(first_control.suffix, PAYLOAD_SUFFIX_EDGES);
        assert!(first_control.immutable_prefix);
        assert!(first_control.smallest_witnesses);
        assert!(first_control.anchor_and_one_relocation_excluded);
        assert!(first_control.all_orders_are_permutations);
        assert!(first_control.passed);
    }

    #[test]
    fn suffix_two_relocation_controls_reject_mutations() {
        let mut anchor = (1_000u32..1_153u32).collect::<Vec<_>>();
        anchor.extend_from_slice(&PAYLOAD_SUFFIX_EDGES);
        let corpus = suffix_two_relocations(&anchor, PAYLOAD_SUFFIX_START).unwrap();

        let mut prefix_mutation = corpus.clone();
        prefix_mutation.relocations[0].order[0] = prefix_mutation.relocations[0].order[1];
        assert!(
            validate_suffix_two_relocations(&anchor, PAYLOAD_SUFFIX_START, &prefix_mutation)
                .is_err()
        );

        let mut witness_mutation = corpus.clone();
        witness_mutation.relocations[0].from1 = witness_mutation.relocations[0].to1;
        assert!(
            validate_suffix_two_relocations(&anchor, PAYLOAD_SUFFIX_START, &witness_mutation)
                .is_err()
        );

        let mut overlap_mutation = corpus.clone();
        overlap_mutation.relocations[0].suffix = PAYLOAD_SUFFIX_EDGES.to_vec();
        overlap_mutation.relocations[0].order[PAYLOAD_SUFFIX_START..]
            .copy_from_slice(&PAYLOAD_SUFFIX_EDGES);
        assert!(
            validate_suffix_two_relocations(&anchor, PAYLOAD_SUFFIX_START, &overlap_mutation)
                .is_err()
        );
        assert!(suffix_two_relocations(&[0, 1, 1, 2], 0).is_err());
    }

    #[test]
    fn payload_relocation_predecessor_evidence_replays() {
        let control = payload_relocation_predecessor_control().unwrap();
        assert_eq!(control.raw_moves, 28_056);
        assert_eq!(control.unique_moves, 27_889);
        assert_eq!(control.structurally_eligible_orders, 22_551);
        assert_eq!(control.resource_records, 22_551);
        assert_eq!(control.minimum_payload_bits, 5_823);
        assert_eq!(control.minimum_payload_tied_orders, 13);
        assert!(control.stdout_byte_identical);
        assert!(control.universal_payload_failure);
        assert!(control.passed);
    }

    #[test]
    fn exact_resource_audit_counts_a_small_strict_multiplier() {
        let raw = registered_control(2).unwrap();
        let (candidate, _) = raw.semantic_normalization().unwrap();
        let mut instance_meter = role_audit_meter();
        let instance = candidate.strict_instance(&mut instance_meter).unwrap();
        let orders = deterministic_order_audit(&instance.strict, 16).unwrap();
        let mut audit_meter = role_audit_meter();
        let audit = exact_resource_audit(
            &instance.canonical,
            &orders.pooled_champion.order,
            orders.pooled_champion.width,
            &mut audit_meter,
        )
        .unwrap();
        assert_eq!(audit.final_count, "16");
        assert!(audit.scalar_additions_raw > 0);
        assert!(audit.scalar_multiplications_raw > 0);
        assert!(audit.maximum_coefficient_bits > 0);
        assert!(audit.peak_live_table_entries > 0);
        assert!(audit.peak_live_payload_bits_raw > 0);
        assert!(!audit.width_attaining_rank_audit_censored);
        assert_eq!(
            audit.steps.len(),
            instance.canonical.vertices.len() + instance.canonical.edges.len()
        );
        let mut screen_meter = role_audit_meter();
        let screen = exact_resource_screen(
            &instance.canonical,
            &orders.pooled_champion.order,
            orders.pooled_champion.width,
            &mut screen_meter,
        )
        .unwrap();
        assert_eq!(screen, ExactResourceScreen::from(&audit));
    }

    #[test]
    fn payload_relocation_tiny_controls_detect_mutations() {
        let controls = payload_relocation_tiny_controls().unwrap();
        assert!(controls.screen_matches_full);
        assert!(controls.malformed_order_rejected);
        assert!(controls.mutation_detected);
        assert!(controls.passed);
    }

    fn evaluate_normalized_expression(source: &Source, slots: &[Gate], assignment: usize) -> bool {
        let mut values = Vec::with_capacity(slots.len());
        let source_value = |source: &Source, values: &[bool]| match source {
            Source::False => false,
            Source::True => true,
            Source::Input { index } => assignment & (1usize << index) != 0,
            Source::Gate { slot } => values[*slot],
        };
        for gate in slots {
            let inputs = gate
                .inputs
                .iter()
                .map(|input| source_value(input, &values))
                .collect::<Vec<_>>();
            values.push(gate.op.evaluate(&inputs));
        }
        source_value(source, &values)
    }

    #[test]
    fn local_semantic_normalization_is_exact_for_constants_and_aliases() {
        let pool = [
            Source::False,
            Source::True,
            Source::Input { index: 0 },
            Source::Input { index: 1 },
            Source::Input { index: 2 },
        ];
        for op in GateOp::ALL {
            let tuple_count = pool.len().pow(op.arity() as u32);
            for mut tuple in 0..tuple_count {
                let mut inputs = Vec::with_capacity(op.arity());
                for _ in 0..op.arity() {
                    inputs.push(pool[tuple % pool.len()].clone());
                    tuple /= pool.len();
                }
                let mut slots = Vec::new();
                let normalized = normalize_local_gate(op, inputs.clone(), &mut slots);
                for assignment in 0..8usize {
                    let original_inputs = inputs
                        .iter()
                        .map(|source| evaluate_normalized_expression(source, &[], assignment))
                        .collect::<Vec<_>>();
                    assert_eq!(
                        op.evaluate(&original_inputs),
                        evaluate_normalized_expression(&normalized, &slots, assignment),
                        "{op:?} {inputs:?} assignment {assignment}"
                    );
                }
            }
        }
    }

    #[test]
    fn semantic_normalization_removes_identity_buffers_and_detects_mutation() {
        let mut buffered = registered_control(2).unwrap();
        let output = buffered.outputs[0].clone();
        buffered.slots[8] = Gate {
            op: GateOp::Or2,
            inputs: vec![output.clone(), output],
        };
        buffered.outputs[0] = Source::Gate { slot: 8 };
        buffered.slots[9] = Gate {
            op: GateOp::Maj3,
            inputs: vec![
                Source::Gate { slot: 8 },
                Source::Gate { slot: 8 },
                Source::Gate { slot: 8 },
            ],
        };
        buffered.outputs[0] = Source::Gate { slot: 9 };
        buffered.validate().unwrap();
        assert_eq!(buffered.first_counterexample().unwrap(), None);

        let (normalized, stats) = buffered.semantic_normalization().unwrap();
        assert_eq!(stats.original_live_nonconstant_gates, 10);
        assert_eq!(stats.normalized_live_nonconstant_gates, 8);
        assert_eq!(stats.padded_constant_slots, 2);
        assert_eq!(
            buffered.first_semantic_difference(&normalized).unwrap(),
            None
        );
        assert_eq!(normalized.first_counterexample().unwrap(), None);

        let mut mutation = normalized.clone();
        mutation.outputs.swap(0, 1);
        assert!(normalized
            .first_semantic_difference(&mutation)
            .unwrap()
            .is_some());
    }

    #[test]
    fn semantic_normalization_preserves_registered_controls() {
        for operand_bits in 1..=4 {
            let control = registered_control(operand_bits).unwrap();
            let (normalized, _) = control.semantic_normalization().unwrap();
            assert_eq!(
                control.first_semantic_difference(&normalized).unwrap(),
                None
            );
            assert_eq!(normalized.first_counterexample().unwrap(), None);
        }
    }

    #[test]
    fn exact_signal_truth_signatures_match_known_input_patterns() {
        let control = registered_control(2).unwrap();
        let signatures = control.signal_truth_signatures().unwrap();
        assert_eq!(signatures.len(), signal_count(2).unwrap());
        assert_eq!(signatures[0], vec![0]);
        assert_eq!(signatures[1], vec![0xffff]);
        assert_eq!(signatures[2], vec![0xaaaa]);
        assert_eq!(signatures[3], vec![0xcccc]);
        assert_eq!(signatures[4], vec![0xf0f0]);
        assert_eq!(signatures[5], vec![0xff00]);
    }

    #[test]
    fn width_two_global_alias_control_recovers_seven_gate_core() {
        let raw = registered_control(2).unwrap();
        let (baseline, _) = raw.semantic_normalization().unwrap();
        let (aliased, stats) = baseline.global_alias_normalization().unwrap();
        assert_eq!(stats.nonconstant_aliases, 1);
        assert_eq!(stats.live_nonconstant_gates, 7);
        assert_eq!(stats.padded_constant_slots, 3);
        assert_eq!(stats.aliases[0].original_slot, 7);
        assert_eq!(baseline.first_semantic_difference(&aliased).unwrap(), None);
        assert_eq!(aliased.first_counterexample().unwrap(), None);

        let (repeated, repeated_stats) = baseline.global_alias_normalization().unwrap();
        assert_eq!(aliased, repeated);
        assert_eq!(
            serde_json::to_vec(&stats).unwrap(),
            serde_json::to_vec(&repeated_stats).unwrap()
        );

        let mut mutation = aliased.clone();
        mutation.outputs.swap(0, 1);
        assert!(aliased
            .first_semantic_difference(&mutation)
            .unwrap()
            .is_some());
    }

    #[test]
    fn output_mutation_is_detected() {
        let mut candidate = registered_control(3).unwrap();
        candidate.outputs.swap(0, 1);
        let counterexample = candidate.first_counterexample().unwrap().unwrap();
        assert_ne!(
            counterexample.actual_product,
            counterexample.expected_product
        );
    }

    #[test]
    fn formula_emission_is_byte_deterministic() {
        let samples = initial_assignments(2).unwrap();
        let first = EncodedFormula::build(2, 8, samples.clone()).unwrap();
        let second = EncodedFormula::build(2, 8, samples).unwrap();
        assert_eq!(first.cnf_bytes(), second.cnf_bytes());
        assert_eq!(
            serde_json::to_vec(&first.manifest()).unwrap(),
            serde_json::to_vec(&second.manifest()).unwrap()
        );
    }

    #[test]
    fn circuit_blocker_excludes_only_complete_selected_circuit() {
        let formula = EncodedFormula::build(1, 2, vec![0, 1, 2, 3]).unwrap();
        let mut values = vec![Some(false); formula.cnf.names.len() + 1];
        for choices in formula.op.iter().chain(
            formula
                .selectors
                .iter()
                .flat_map(|slot| slot.iter())
                .chain(formula.outputs.iter()),
        ) {
            values[choices[0] as usize] = Some(true);
        }
        let model = SatModel { values };
        let blocker = formula.circuit_blocking_clause(&model).unwrap();
        assert_eq!(blocker.len(), 6);
        assert!(blocker
            .iter()
            .all(|literal| model.literal(*literal) == Some(false)));
        assert!(blocker.iter().all(|literal| *literal < 0));
        assert!(blocker.iter().all(|literal| {
            let name = &formula.cnf.names[literal.unsigned_abs() as usize - 1];
            name.starts_with("slot/") || name.starts_with("output/")
        }));
    }

    #[test]
    fn resume_blocker_validator_rejects_scope_sign_name_and_index_mutations() {
        let formula = EncodedFormula::build(1, 2, vec![0, 1, 2, 3]).unwrap();
        let mut values = vec![Some(false); formula.cnf.names.len() + 1];
        for choices in formula.op.iter().chain(
            formula
                .selectors
                .iter()
                .flat_map(|slot| slot.iter())
                .chain(formula.outputs.iter()),
        ) {
            values[choices[0] as usize] = Some(true);
        }
        let model = SatModel { values };
        let literals = formula.circuit_blocking_clause(&model).unwrap();
        let selected_names = literals
            .iter()
            .map(|literal| formula.cnf.names[literal.unsigned_abs() as usize - 1].clone())
            .collect::<Vec<_>>();
        let blocker = CircuitBlocker {
            schema: CIRCUIT_BLOCKER_SCHEMA.to_owned(),
            model_index: 0,
            sha256: hex_digest(&serde_json::to_vec(&literals).unwrap()),
            literals,
            selected_names,
            excludes_current_model: true,
        };
        assert!(validate_circuit_blocker(&formula, &model, 0, &blocker).is_ok());

        let mut positive = blocker.clone();
        positive.literals[0] = positive.literals[0].abs();
        positive.sha256 = hex_digest(&serde_json::to_vec(&positive.literals).unwrap());
        assert!(validate_circuit_blocker(&formula, &model, 0, &positive).is_err());

        let mut wrong_name = blocker.clone();
        wrong_name.selected_names[0] = "order/not-a-circuit-selector".to_owned();
        assert!(validate_circuit_blocker(&formula, &model, 0, &wrong_name).is_err());

        let mut wrong_index = blocker.clone();
        wrong_index.model_index = 1;
        assert!(validate_circuit_blocker(&formula, &model, 0, &wrong_index).is_err());
    }

    #[test]
    fn resume_prefix_shape_requires_exact_contiguous_fourteen_model_state() {
        let models = (0..14usize)
            .map(|model_index| serde_json::json!({"model_index": model_index}))
            .collect::<Vec<_>>();
        let mut summary = serde_json::json!({
            "schema": ENUMERATION_SCHEMA,
            "status": "IN_PROGRESS",
            "operand_bits": 2,
            "width_bound": 4,
            "model_limit": 16,
            "models_retained": 14,
            "models": models,
            "termination": null,
        });
        assert_eq!(
            validate_prior_enumeration_shape(&summary).unwrap().len(),
            14
        );
        summary["models"][9]["model_index"] = serde_json::json!(10);
        assert!(validate_prior_enumeration_shape(&summary).is_err());
        summary["models"][9]["model_index"] = serde_json::json!(9);
        summary["status"] = serde_json::json!("MODEL_LIMIT");
        assert!(validate_prior_enumeration_shape(&summary).is_err());
    }

    #[test]
    fn resume_model_literal_binding_rejects_one_flipped_literal() {
        let model = SatModel {
            values: vec![None, Some(true), Some(false), Some(true)],
        };
        let mut candidate = registered_control(1).unwrap();
        candidate.model_literals = vec![1, -2, 3];
        assert!(validate_model_literals(&candidate, &model, 3).is_ok());
        candidate.model_literals[1] = 2;
        assert!(validate_model_literals(&candidate, &model, 3).is_err());
    }

    #[test]
    fn strict_score_uses_frozen_lexicographic_order() {
        let mut meter = Meter::new(Limits::default());
        let control = registered_control(2)
            .unwrap()
            .lower_strict(&mut meter)
            .unwrap();
        let mut candidate = control.clone();
        assert_eq!(
            compare_strict_reports(&candidate, &control),
            Ordering::Equal
        );
        candidate.strict_width += 1;
        candidate.strict_log2_table_operations = 0.0;
        candidate.strict_table_operations_exact = 0;
        assert_eq!(
            compare_strict_reports(&candidate, &control),
            Ordering::Greater
        );
        candidate = control.clone();
        candidate.strict_table_operations_exact += 1;
        candidate.strict_log2_table_operations = 0.0;
        assert_eq!(
            compare_strict_reports(&candidate, &control),
            Ordering::Greater
        );
        candidate = control.clone();
        candidate.canonical_sha256 = format!("{}0", control.canonical_sha256);
        assert_eq!(compare_strict_costs(&candidate, &control), Ordering::Equal);
    }

    #[test]
    fn exact_table_operation_counter_counts_initial_and_elimination_tables() {
        let graph = PrimalGraph::from_scopes(3, &[vec![0, 1], vec![1, 2]]);
        assert_eq!(exact_table_operations(&graph, &[0, 1, 2]).unwrap(), 18);
        assert!(exact_table_operations(&graph, &[0, 0, 2]).is_err());
    }

    #[test]
    fn legacy_strict_report_accepts_only_tiny_log_rounding_drift() {
        let candidate = registered_control(2).unwrap();
        let mut meter = Meter::new(Limits::default());
        let report = candidate.lower_strict(&mut meter).unwrap();
        let mut legacy = serde_json::to_value(&report).unwrap();
        let exact_log = (report.strict_table_operations_exact as f64).log2();
        legacy["strict_log2_table_operations"] =
            serde_json::json!(f64::from_bits(exact_log.to_bits() + 1));
        assert!(validate_strict_report_compatibility(&legacy, &report).is_ok());
        legacy["strict_edges"] = serde_json::json!(report.strict_edges + 1);
        assert!(validate_strict_report_compatibility(&legacy, &report).is_err());
    }

    #[test]
    fn solver_seed_derivation_matches_independent_vector() {
        let manifest = SeedManifest {
            master_seed_hex: "50aeee18a1db076a905d23a72acb222a7f33b06dd4c1f9d055f5ef3a39f5da10"
                .into(),
        };
        let seed = derive_seed(&manifest, "btms1/cadical/training", &[1, 2, 0, 0]).unwrap();
        assert_eq!(
            seed.digest_hex,
            "89f0be03cca98fc1554acb40e2b66f0a7855f3e92e2f99aec63986c15c2354d0"
        );
        assert_eq!(seed.raw_u64_le, 13_947_553_264_690_983_049);
        assert_eq!(seed.cadical_seed, 690_983_050);

        let enumeration = derive_seed(&manifest, "btms1/cadical/training", &[2, 4, 0, 0]).unwrap();
        assert_eq!(
            enumeration.digest_hex,
            "db79f875a0d7eb0f5e0f953f709a81054685b4bcddc8bd48494321e0ce315e3a"
        );
        assert_eq!(enumeration.raw_u64_le, 1_147_247_614_269_880_795);
        assert_eq!(enumeration.cadical_seed, 269_880_796);
    }

    #[test]
    fn proof_prefixes_use_complete_nonempty_text_lines() {
        assert_eq!(
            proof_line_boundaries(b"1 0\n-2 0\n0\n").unwrap(),
            [4, 9, 11]
        );
        assert_eq!(proof_line_boundaries(b"1 0\n0").unwrap(), [4, 5]);
        assert!(proof_line_boundaries(b"").is_err());
        assert!(proof_line_boundaries(b"1 0\n\n0\n").is_err());
        assert!(proof_line_boundaries(b"\xff\n").is_err());
    }

    #[test]
    fn proof_checker_verdict_requires_clean_explicit_status() {
        assert!(checker_accepted(b"s VERIFIED\n", b"", Some(0)));
        assert!(checker_rejected(b"s NOT VERIFIED\n", b"", Some(1)));
        assert!(!checker_accepted(b"s VERIFIED\n", b"", Some(1)));
        assert!(!checker_rejected(b"s NOT VERIFIED\n", b"", Some(0)));
        assert!(!checker_accepted(
            b"s VERIFIED\ns NOT VERIFIED\n",
            b"",
            Some(0)
        ));
        assert!(!checker_rejected(
            b"s VERIFIED\ns NOT VERIFIED\n",
            b"",
            Some(1)
        ));
        assert!(!checker_accepted(b"s VERIFIED\ns VERIFIED\n", b"", Some(0)));
        assert!(!checker_rejected(
            b"s NOT VERIFIED\ns NOT VERIFIED\n",
            b"",
            Some(1)
        ));
        assert!(!checker_accepted(b"", b"", Some(0)));
        assert!(!checker_rejected(b"", b"", Some(1)));
    }

    #[test]
    fn malformed_orders_are_rejected() {
        let mut candidate = registered_control(2).unwrap();
        candidate.shared_order[1] = candidate.shared_order[0];
        assert!(candidate.validate().is_err());
    }

    #[test]
    fn strict_control_roundtrips_canonical_ir() {
        let candidate = registered_control(2).unwrap();
        let mut meter = Meter::new(Limits::default());
        let report = candidate.lower_strict(&mut meter).unwrap();
        assert!(report.canonical_roundtrip);
        assert_eq!(
            report.shared_width,
            width_of_order(&candidate.shared_graph().unwrap(), &candidate.shared_order).unwrap()
        );
    }
}

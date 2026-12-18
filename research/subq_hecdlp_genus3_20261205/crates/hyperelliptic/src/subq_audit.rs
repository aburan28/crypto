//! Composition and fail-closed claim boundary for the sub-`q` research audit.

use std::path::Path;

use anyhow::{ensure, Context, Result};
use serde::Serialize;

use crate::subq_double_large_prime::{self, DoubleLargePrimeCandidateReport};
use crate::subq_g4_pairing_e2e::{self, G4PairingE2eReport};
use crate::subq_hard_family::{self, PrescribedOrderParityRepairReport};
use crate::subq_one_large_prime::{self, OneLargePrimeCandidateReport};
use crate::subq_pairing_control::{self, SubqPairingControlReport};
use crate::subq_successor::{self, SubqSuccessorReport};
use crate::subq_tate_e2e::{self, TatePairingE2eReport};
use crate::subq_weil_restriction::{self, WeilRestrictionLedger};

const AUDIT_SCOPE: &str = "fixed-genus HECDLP with source field cardinality Q";
const AUDIT_VERDICT: &str = "classical sub-Q controls, the prescribed-order t-parity algebra, arbitrary-precision RR equation compilation on valid curve-and-target controls, a complete bounded 133-bit six-variable BigUint shape solve, an ideal-level Rabinowitsch saturation certificate, fixed word-size saturation replay, a fixed genus-four split witness, an answer-blind extraction contract, finite answer-blind-input shift-displacement probes, conditional independent-uniform-support treewidth no-go ledgers, complete extension point counts for one explicit F_229 genus-three curve via verified sign-orbit representatives, exact fail-closed V4/Segre genus-three/four exponent ledgers with finite F_11 quotient-algebra fixtures, and a fixed F_121 source-side Cantor/BSGS DLP recovering 2,025 with Frobenius-invariant point-level quotient fibres are verified; a direct seven-variable saturated Groebner solve, varying-field RR inversion, arbitrary degree-zero V4 quotient transport and plane normalization implementations, target divisor arithmetic and exact target order, Diem relation generation, sparse linear algebra and individual logarithms, an actual-curve conditional-support theorem, a scalable structured nullspace, an infinite hard-prime family, an independent target-side fixed DLP benchmark, external novelty review, and the requested novel breakthrough remain open";
const SUPPORTED_CLAIM: &str = "the published Gaudry--Nagao double-large-prime balance recomputes exactly to Q^(5/6) in genus three and Q^(7/8) in genus four over quadratic fields, with exact Diem staged-tree parameters, a mechanics-only toy transcript, an answer-blind F_169 canonical six-point/Cantor tree-substitution execution recovering 1,234,567, and a fixed F_169 direct Riemann--Roch inversion whose six quadrics are solved by a certified 64-dimensional grevlex-to-lex shape conversion and match the independent exhaustive chart; a proof-carrying arbitrary-precision genus-three/four backend evaluates the normalized RR equation formulas past the u64 boundary on valid curve-and-target inputs, reconstructs f=V^2-UE, checks the required degree, squarefreeness, coprimality, and exact quotient, and agrees termwise with the valid F_169 word fixture; at a certified 133-bit prime a deterministic target with an explicit nonsingular witness yields a 782-term degree-six Jacobian and seven Rabinowitsch equations with a pinned canonical SHA-256; a bounded BigUint grevlex-to-shape solve completely enumerates the six-variable rational fiber without a field scan, independently cross-checks every retained Jacobian, uniquely lifts every nonsingular point, replays all seven original equations, and certifies the saturated ideal through exact shape substitution and cofactor identities, while the direct seven-variable Groebner and varying-field gates remain false; the complete six-equation F_169 word solve likewise has three nonsingular rational solutions that replay saturation; the word-size compiler also verifies a valid F_(19^2) genus-four target with an eight-point split witness, nonzero coefficient Jacobian, and replayed saturation equation; a dense finite collector contract selects a kernel without answer coefficients, proves the derived-to-raw combination nonzero from private columns, validates cofactor-projection parameters, and exhaustively measures the exact 1/r restart rate on the uniform 5^5 fixture without serializing the answer; fixed genus-three and genus-four seeds execute classical reduced Tate transfers; a candidate rigorization of Nagao's prior-art one-large-prime method has exact Q^(11/13) and Q^(15/17) ledgers, fixed tangent-rank witnesses, and scalar-blind kernel extraction in a mechanics-only toy collision transcript; a checked prescribed-order coefficient perturbation preserves G(q+1), expands the reciprocal Weil polynomial, forces t odd, and keeps its middle coefficient nonzero modulo p; the successor ledger rejects the cyclic-triple genus-four hard subgroup by the dimension cap, recomputes the exact structured-linear-algebra thresholds, and executes bounded separating-coordinate and Rabinowitsch controls; a matrix projection of the fixed F_169 transcript, answer-blind at the probe input, exhausts 86,400 raw cyclic and 144 substituted orderings and finds classical Sylvester/Stein ranks 5 and 3 rather than a scalable square-root certificate; conditional independent-uniform row-support ledgers assume that n-o(n) terminal supports survive substitution, prove tw>=n/100-1 by an explicit balanced-separator union bound, and audit treewidth-based symbolic-LU exponents 61/72 and 113/128 as worse than the classical controls; these are not lower bounds for all exact solvers, and the actual support-survival and curve-distribution hypotheses stay false; an exact mixed-Gaussian certificate over F_(1993^2) verifies an ordinary absolutely simple class of order 64 times the Pocklington-certified prime 981,517,977,278,052,769, its maximal-order principal trace polarization and Rosati-compatible integral Z[i] action, and an existential genus-three hyperelliptic-Jacobian realization; separately, complete F_229, F_(229^2), and F_(229^3) point counts for y^2=x(x^2-1)(x^2-2)(x^2-5) reconstruct an absolutely simple Weil polynomial and a fixed order-178,609 subgroup of cofactor 64; the V4/Segre ledger recomputes conditional complete-target bounds Q^(4/5+o(1)) and Q^(5/6+o(1)) for source genera three and four, attributes the cover and target algorithm to prior art, labels only the low-degree projection synthesis as a candidate pending external review, exhaustively checks its quotient identities on invertible-t affine F_11 fixtures, and executes an independently committed F_121 source-side Cantor/BSGS DLP recovering 2,025 together with Frobenius-invariant point-level positive pullback support";
const REJECTED_CLAIM: &str = "the prescribed-order transcript does not independently execute the published compact root-stability argument, prove hyperelliptic realization, or pass external review; the bounded arbitrary-precision RR path completely solves one six-variable 133-bit projection and certifies its determinant-saturated ideal by exact shape substitution, inverse, and cofactor identities, but it does not run a direct seven-variable saturated Groebner solve or execute a varying-field grid; neither finite control proves the arbitrary-algebra parameterization, etale equivalence to the ordered sum map, or staged-grid density; the genus-four witness is one fixed target, not complete solution enumeration or an asymptotic collector; the dense answer-blind extraction contract validates projection parameters but does not execute ambient-group cofactor multiplication, a scalable sparse nullspace, or a frozen staged collector; the shift probe's upstream fixed transcript still replays the fixed DLP, while only the projected probe input excludes answer coefficients; its entropy ledger is restricted to independent uniform constant-weight supports with k=o(n) and L*rho=o(n), and its finite ranks do not construct a scalable square-root-rank generator, prove a nonmonomial obstruction, or improve an exponent; the precommitted and post-large-prime treewidth no-go ledgers assume independent uniform supports, assume rather than prove that n-o(n) terminal supports survive substitution, make no complete-bipartite-minor claim, do not prove conditional min-entropy for curve-generated rows, and audit only treewidth-based symbolic LU rather than lower-bound every exact solver; the F_(1993^2) mixed-CM certificate proves one existential hyperelliptic realization but constructs no finite-field curve equation, while the separate explicit F_229 curve is one fixed control with no executed DLP; neither proves an unconditional infinite hard-prime family, efficient DLP transport, or an exponent improvement; the fixed-cofactor PPAV chain lacks external review and hyperelliptic realization; the fixed F_121 V4/Segre fixture executes only a source-side DLP and point-level positive pullback support, not arbitrary degree-zero divisor transport, projected-plane normalization, target divisor arithmetic, exact target group order, Diem relation generation, sparse linear algebra, an individual logarithm, a varying-field target solve, a hard near-prime infinite family, an independent target-side fixed DLP benchmark, or an external novelty decision, and its F_11 fixtures omit branch points and infinity; this artifact does not execute the complete asymptotic inversion for either large-prime candidate, independently source the fixed DLP fixtures, computationally reconstruct the full genus-three Weil polynomial for those DLP fixtures, execute an asymptotic pairing target solver, establish a novel algorithm, or prove an infinite family with prime subgroups of size Q^(g-o(1))";

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct SubqAcceptanceGates {
    pub published_exponent_balances_recomputed: bool,
    pub gaudry_factor_base_geometry_verified: bool,
    pub decomposition_density_verified: bool,
    pub large_prime_graph_mixing_verified: bool,
    pub sparse_matrix_rank_verified: bool,
    pub double_lp_candidate_exponent_ledgers_verified: bool,
    pub double_lp_staged_tree_parameters_verified: bool,
    pub double_lp_tree_cycle_transcript_executed: bool,
    pub double_lp_fixed_f169_transcript_executed: bool,
    pub direct_rr_inversion_equation_ledgers_audited: bool,
    pub fixed_f169_rr_chart_executed: bool,
    pub fixed_prime_field_groebner_component_executed: bool,
    pub fixed_prime_field_groebner_connected_to_rr_system: bool,
    pub hard_subgroup_dimension_cap_ledger_verified: bool,
    pub structured_linear_algebra_thresholds_verified: bool,
    pub finite_answer_blind_shift_displacement_probe_executed: bool,
    pub square_root_displacement_certificate_constructed: bool,
    pub mixed_cm_constant_cofactor_prime_class_verified: bool,
    pub mixed_cm_principal_polarization_ideal_certificate_executed: bool,
    pub mixed_cm_rosati_compatible_integral_zi_action_proved: bool,
    pub mixed_cm_absolute_simplicity_proved: bool,
    pub mixed_cm_hyperelliptic_realization_proved: bool,
    pub mixed_cm_hyperelliptic_model_constructed: bool,
    pub mixed_cm_infinite_hard_prime_family_proved: bool,
    pub explicit_f229_curve_model_enumerated: bool,
    pub explicit_f229_weil_polynomial_reconstructed: bool,
    pub explicit_f229_absolute_simplicity_proved: bool,
    pub explicit_f229_constant_cofactor_prime_subgroup_verified: bool,
    pub explicit_f229_fixed_dlp_executed: bool,
    pub explicit_f229_infinite_hard_prime_family_proved: bool,
    pub v4_segre_exponent_ledgers_recomputed: bool,
    pub v4_segre_finite_quotient_algebra_executed: bool,
    pub v4_segre_fixed_source_dlp_executed: bool,
    pub v4_segre_point_quotient_fibres_enumerated: bool,
    pub v4_segre_quotient_transport_implementation_executed: bool,
    pub v4_segre_projected_plane_normalization_executed: bool,
    pub v4_segre_target_divisor_arithmetic_implemented: bool,
    pub v4_segre_exact_target_group_order_computed: bool,
    pub v4_segre_diem_relation_generation_executed: bool,
    pub v4_segre_diem_sparse_linear_algebra_executed: bool,
    pub v4_segre_diem_individual_logarithm_executed: bool,
    pub v4_segre_varying_field_target_solver_executed: bool,
    pub v4_segre_infinite_near_prime_source_family_proved: bool,
    pub v4_segre_fixed_independent_dlp_benchmark_complete: bool,
    pub v4_segre_external_novelty_review_complete: bool,
    pub v4_segre_acceptance_complete: bool,
    pub separating_shape_retry_component_executed: bool,
    pub rabinowitsch_nonvanishing_component_executed: bool,
    pub word_size_rr_compiler_control_executed: bool,
    pub arbitrary_precision_rr_equation_compiler_executed: bool,
    pub arbitrary_precision_rr_valid_curve_and_target_replayed: bool,
    pub word_size_rr_jacobian_determinant_constructed: bool,
    pub word_size_rr_saturation_equations_compiled: bool,
    pub fixed_f169_determinant_filter_replayed: bool,
    pub genus_four_fixed_target_rr_witness_executed: bool,
    pub answer_blind_collector_contract_executed: bool,
    pub scalable_sparse_nullspace_executed: bool,
    pub frozen_stage_distinct_endpoint_state_machine_executed: bool,
    pub full_staged_collector_executed: bool,
    pub varying_field_rr_inversion_pipeline_executed: bool,
    pub arbitrary_precision_rr_jacobian_determinant_constructed: bool,
    pub arbitrary_precision_rr_saturation_equations_compiled: bool,
    pub arbitrary_precision_rr_groebner_solve_executed: bool,
    pub rr_jacobian_determinant_saturation_executed: bool,
    pub rr_parameterization_etale_equivalence_proved: bool,
    pub rr_bad_loci_negligible_or_ramified_fibers_handled: bool,
    pub fixed_cofactor_ppav_external_review_complete: bool,
    pub fixed_cofactor_hyperelliptic_realization_proved: bool,
    pub prescribed_order_t_parity_algebra_audited: bool,
    pub prescribed_order_root_stability_independently_verified: bool,
    pub prescribed_order_external_review_complete: bool,
    pub prescribed_order_hyperelliptic_realization_proved: bool,
    pub double_lp_asymptotic_inversion_executed: bool,
    pub double_lp_rigorization_externally_reviewed: bool,
    pub one_lp_candidate_exponent_ledgers_verified: bool,
    pub one_lp_fixed_tangent_witnesses_verified: bool,
    pub one_lp_rank_free_transcript_executed: bool,
    pub one_lp_asymptotic_inversion_executed: bool,
    pub one_lp_rigorization_externally_reviewed: bool,
    pub source_large_subgroup_seed_verified: bool,
    pub fixed_source_target_dlp_executed: bool,
    pub source_target_has_independent_provenance: bool,
    pub full_weil_polynomial_computationally_reconstructed: bool,
    pub pairing_transport_executed: bool,
    pub fixed_target_field_bsgs_executed: bool,
    pub asymptotic_target_solver_executed: bool,
    pub unconditional_infinite_large_prime_family_proved: bool,
    pub novel_algorithm_established: bool,
    pub goal_complete: bool,
}

fn canonical_acceptance_gates() -> SubqAcceptanceGates {
    SubqAcceptanceGates {
        published_exponent_balances_recomputed: true,
        gaudry_factor_base_geometry_verified: false,
        decomposition_density_verified: false,
        large_prime_graph_mixing_verified: false,
        sparse_matrix_rank_verified: false,
        double_lp_candidate_exponent_ledgers_verified: true,
        double_lp_staged_tree_parameters_verified: true,
        double_lp_tree_cycle_transcript_executed: true,
        double_lp_fixed_f169_transcript_executed: true,
        direct_rr_inversion_equation_ledgers_audited: true,
        fixed_f169_rr_chart_executed: true,
        fixed_prime_field_groebner_component_executed: true,
        fixed_prime_field_groebner_connected_to_rr_system: true,
        hard_subgroup_dimension_cap_ledger_verified: true,
        structured_linear_algebra_thresholds_verified: true,
        finite_answer_blind_shift_displacement_probe_executed: true,
        square_root_displacement_certificate_constructed: false,
        mixed_cm_constant_cofactor_prime_class_verified: true,
        mixed_cm_principal_polarization_ideal_certificate_executed: true,
        mixed_cm_rosati_compatible_integral_zi_action_proved: true,
        mixed_cm_absolute_simplicity_proved: true,
        mixed_cm_hyperelliptic_realization_proved: true,
        mixed_cm_hyperelliptic_model_constructed: false,
        mixed_cm_infinite_hard_prime_family_proved: false,
        explicit_f229_curve_model_enumerated: true,
        explicit_f229_weil_polynomial_reconstructed: true,
        explicit_f229_absolute_simplicity_proved: true,
        explicit_f229_constant_cofactor_prime_subgroup_verified: true,
        explicit_f229_fixed_dlp_executed: false,
        explicit_f229_infinite_hard_prime_family_proved: false,
        v4_segre_exponent_ledgers_recomputed: true,
        v4_segre_finite_quotient_algebra_executed: true,
        v4_segre_fixed_source_dlp_executed: true,
        v4_segre_point_quotient_fibres_enumerated: true,
        v4_segre_quotient_transport_implementation_executed: false,
        v4_segre_projected_plane_normalization_executed: false,
        v4_segre_target_divisor_arithmetic_implemented: false,
        v4_segre_exact_target_group_order_computed: false,
        v4_segre_diem_relation_generation_executed: false,
        v4_segre_diem_sparse_linear_algebra_executed: false,
        v4_segre_diem_individual_logarithm_executed: false,
        v4_segre_varying_field_target_solver_executed: false,
        v4_segre_infinite_near_prime_source_family_proved: false,
        v4_segre_fixed_independent_dlp_benchmark_complete: false,
        v4_segre_external_novelty_review_complete: false,
        v4_segre_acceptance_complete: false,
        separating_shape_retry_component_executed: true,
        rabinowitsch_nonvanishing_component_executed: true,
        word_size_rr_compiler_control_executed: true,
        arbitrary_precision_rr_equation_compiler_executed: true,
        arbitrary_precision_rr_valid_curve_and_target_replayed: true,
        word_size_rr_jacobian_determinant_constructed: true,
        word_size_rr_saturation_equations_compiled: true,
        fixed_f169_determinant_filter_replayed: true,
        genus_four_fixed_target_rr_witness_executed: true,
        answer_blind_collector_contract_executed: true,
        scalable_sparse_nullspace_executed: false,
        frozen_stage_distinct_endpoint_state_machine_executed: false,
        full_staged_collector_executed: false,
        varying_field_rr_inversion_pipeline_executed: false,
        arbitrary_precision_rr_jacobian_determinant_constructed: true,
        arbitrary_precision_rr_saturation_equations_compiled: true,
        arbitrary_precision_rr_groebner_solve_executed: true,
        rr_jacobian_determinant_saturation_executed: true,
        rr_parameterization_etale_equivalence_proved: false,
        rr_bad_loci_negligible_or_ramified_fibers_handled: false,
        fixed_cofactor_ppav_external_review_complete: false,
        fixed_cofactor_hyperelliptic_realization_proved: false,
        prescribed_order_t_parity_algebra_audited: true,
        prescribed_order_root_stability_independently_verified: false,
        prescribed_order_external_review_complete: false,
        prescribed_order_hyperelliptic_realization_proved: false,
        double_lp_asymptotic_inversion_executed: false,
        double_lp_rigorization_externally_reviewed: false,
        one_lp_candidate_exponent_ledgers_verified: true,
        one_lp_fixed_tangent_witnesses_verified: true,
        one_lp_rank_free_transcript_executed: true,
        one_lp_asymptotic_inversion_executed: false,
        one_lp_rigorization_externally_reviewed: false,
        source_large_subgroup_seed_verified: true,
        fixed_source_target_dlp_executed: true,
        source_target_has_independent_provenance: false,
        full_weil_polynomial_computationally_reconstructed: false,
        pairing_transport_executed: true,
        fixed_target_field_bsgs_executed: true,
        asymptotic_target_solver_executed: false,
        unconditional_infinite_large_prime_family_proved: false,
        novel_algorithm_established: false,
        goal_complete: false,
    }
}

#[derive(Clone, Debug, Serialize)]
pub struct SubqAuditReport {
    pub scope: &'static str,
    pub verdict: &'static str,
    pub weil_restriction_controls: Vec<WeilRestrictionLedger>,
    pub genus_three_pairing_control: SubqPairingControlReport,
    pub genus_three_pairing_e2e: TatePairingE2eReport,
    pub genus_four_pairing_e2e: G4PairingE2eReport,
    pub double_large_prime_candidate: DoubleLargePrimeCandidateReport,
    pub one_large_prime_candidate: OneLargePrimeCandidateReport,
    pub prescribed_order_parity_repair: PrescribedOrderParityRepairReport,
    pub successor_frontier: SubqSuccessorReport,
    pub acceptance: SubqAcceptanceGates,
    pub supported_claim: &'static str,
    pub rejected_claim: &'static str,
}

pub fn verify_subq_audit() -> Result<SubqAuditReport> {
    let weil_restriction_controls = subq_weil_restriction::audited_ledgers()?;
    ensure!(
        weil_restriction_controls
            .iter()
            .all(|ledger| ledger.strict_sub_source_field && !ledger.novel_algorithm),
        "classical Weil-restriction controls did not pass their exponent boundary"
    );

    let pairing = subq_pairing_control::verify_subq_pairing_control()?;
    ensure!(
        pairing.source_dlp_executed
            && pairing.source_generator_order_verified
            && pairing.subgroup_is_larger_than_q_squared,
        "source-side pairing control is incomplete"
    );
    ensure!(
        !pairing.pairing_executed
            && !pairing.target_field_dlp_executed
            && !pairing.end_to_end_transport_verified
            && !pairing.subq_pairing_claim_accepted,
        "an unexecuted pairing path was marked complete"
    );
    let genus_three_pairing_e2e = subq_tate_e2e::verify_tate_pairing_e2e()?;
    ensure!(
        genus_three_pairing_e2e.pairing_executed
            && genus_three_pairing_e2e.target_bsgs_executed
            && genus_three_pairing_e2e.end_to_end_transport_verified
            && genus_three_pairing_e2e.generator_pairing_has_exact_order_r
            && genus_three_pairing_e2e.source_target_was_paired_independently,
        "fixed genus-three pairing transport is incomplete"
    );
    ensure!(
        !genus_three_pairing_e2e.asymptotic_target_solver_executed
            && !genus_three_pairing_e2e.novel_algorithm,
        "classical fixed genus-three transport was promoted to an asymptotic or novel claim"
    );
    let genus_four_pairing_e2e =
        subq_g4_pairing_e2e::verify_g4_pairing_e2e().map_err(anyhow::Error::msg)?;
    ensure!(
        genus_four_pairing_e2e.source_dlp_executed
            && genus_four_pairing_e2e.target_field_dlp_executed
            && genus_four_pairing_e2e.end_to_end_transport_verified
            && genus_four_pairing_e2e.pairing_generator_nontrivial
            && genus_four_pairing_e2e.fixed_scalar_compatibility_verified,
        "fixed genus-four pairing transport is incomplete"
    );
    ensure!(
        !genus_four_pairing_e2e.asymptotic_target_solver_executed
            && !genus_four_pairing_e2e.novel_algorithm,
        "classical fixed transport was promoted to an asymptotic or novel claim"
    );
    let double_large_prime_candidate =
        subq_double_large_prime::candidate_report().map_err(anyhow::Error::msg)?;
    ensure!(
        double_large_prime_candidate.exact_exponent_ledgers_verified
            && double_large_prime_candidate.fixed_tangent_rank_witnesses_reused
            && double_large_prime_candidate.staged_tree_parameters_verified
            && double_large_prime_candidate.fixed_tree_cycle_transcript_executed
            && double_large_prime_candidate.fixed_f169_tree_transcript_executed
            && double_large_prime_candidate.direct_rr_inversion_equation_ledgers_audited
            && double_large_prime_candidate.fixed_f169_rr_chart_executed
            && double_large_prime_candidate.fixed_prime_field_groebner_component_executed
            && double_large_prime_candidate.fixed_prime_field_groebner_connected_to_rr_system
            && double_large_prime_candidate
                .tree_cycle_transcript
                .tree_is_spanning_and_acyclic
            && double_large_prime_candidate
                .tree_cycle_transcript
                .every_cycle_cancels_large_endpoints
            && double_large_prime_candidate
                .tree_cycle_transcript
                .kernel_selected_from_relation_matrix_only
            && double_large_prime_candidate
                .tree_cycle_transcript
                .replay_succeeds
            && double_large_prime_candidate
                .f169_tree_transcript
                .every_raw_cantor_equality_replays
            && double_large_prime_candidate
                .f169_tree_transcript
                .jacobian_order_primality_verified
            && double_large_prime_candidate
                .f169_tree_transcript
                .source_generator_full_prime_order_verified
            && double_large_prime_candidate
                .f169_tree_transcript
                .fixed_target_not_derived_at_runtime
            && double_large_prime_candidate
                .f169_tree_transcript
                .recovered_logarithm_replays_on_curve
            && double_large_prime_candidate
                .f169_tree_transcript
                .relation_search_used_fixed_betas_and_no_dlp_oracle
            && double_large_prime_candidate
                .f169_rr_inversion_transcript
                .normalized_chart_scan_is_complete_for_f169
            && double_large_prime_candidate
                .f169_rr_inversion_transcript
                .norm_identity_verified
            && double_large_prime_candidate
                .f169_rr_inversion_transcript
                .target_u_squarefree
            && double_large_prime_candidate
                .f169_rr_inversion_transcript
                .target_u_coprime_to_curve_polynomial
            && double_large_prime_candidate
                .f169_rr_inversion_transcript
                .split_w_coprime_to_target_and_branch_loci
            && double_large_prime_candidate
                .f169_rr_inversion_transcript
                .recovered_points_sum_to_target,
        "double-large-prime fixed certificates are incomplete"
    );
    ensure!(
        !double_large_prime_candidate.asymptotic_groebner_inversion_executed
            && !double_large_prime_candidate.hard_prime_infinite_family_proved
            && !double_large_prime_candidate.external_novelty_review_complete
            && !double_large_prime_candidate.novel_algorithm
            && !double_large_prime_candidate.goal_achieved,
        "double-large-prime control was promoted past an open gate"
    );
    let one_large_prime_candidate =
        subq_one_large_prime::candidate_report().map_err(anyhow::Error::msg)?;
    ensure!(
        one_large_prime_candidate.fixed_tangent_rank_witnesses_verified
            && one_large_prime_candidate.rank_free_collision_transcript_executed
            && one_large_prime_candidate
                .rank_free_transcript
                .replay_succeeds
            && one_large_prime_candidate
                .rank_free_transcript
                .kernel_selected_from_relation_matrix_only,
        "one-large-prime fixed certificates are incomplete"
    );
    ensure!(
        !one_large_prime_candidate.asymptotic_groebner_inversion_executed
            && !one_large_prime_candidate.hard_prime_infinite_family_proved
            && !one_large_prime_candidate.external_novelty_review_complete
            && !one_large_prime_candidate.novel_algorithm
            && !one_large_prime_candidate.goal_achieved,
        "candidate rigorization was promoted past an open gate"
    );
    let prescribed_order_parity_repair =
        subq_hard_family::prescribed_order_parity_repair_report().map_err(anyhow::Error::msg)?;
    ensure!(
        prescribed_order_parity_repair.prescribed_order_t_parity_algebra_audited
            && prescribed_order_parity_repair.bounded_perturbation_verified
            && prescribed_order_parity_repair.published_root_stability_argument_reused_not_executed
            && prescribed_order_parity_repair
                .fixed_transcript
                .algebraic_repair_verified
            && prescribed_order_parity_repair
                .fixed_transcript
                .exact_order_value_preserved
            && prescribed_order_parity_repair.fixed_transcript.t_is_odd
            && prescribed_order_parity_repair
                .fixed_transcript
                .middle_coefficient_nonzero_mod_p,
        "prescribed-order parity-repair algebra certificate is incomplete"
    );
    ensure!(
        !prescribed_order_parity_repair.root_stability_independently_verified
            && !prescribed_order_parity_repair.external_review_complete
            && !prescribed_order_parity_repair.hyperelliptic_realization_proved
            && !prescribed_order_parity_repair.hard_prime_infinite_family_proved
            && !prescribed_order_parity_repair.novel_algorithm_established
            && !prescribed_order_parity_repair.goal_achieved,
        "prescribed-order parity repair was promoted past an open gate"
    );
    let successor_frontier = subq_successor::verify_subq_successor()?;
    ensure!(
        successor_frontier
            .dimension_cap
            .hard_subgroup_requirement_rejected
            && successor_frontier
                .structured_linear_algebra_thresholds
                .iter()
                .all(|ledger| ledger.threshold_identity_recomputed
                    && !ledger.satisfying_ensemble_constructed)
            && successor_frontier
                .separating_shape_control
                .complete_augmented_certificate
            && successor_frontier
                .rabinowitsch_control
                .complete_augmented_certificate,
        "successor arithmetic or solver controls are incomplete"
    );
    ensure!(
        successor_frontier.word_size_rr_equations_compiled
            && successor_frontier.arbitrary_precision_rr_equations_compiled
            && successor_frontier.arbitrary_precision_rr_valid_curve_and_target_replayed
            && successor_frontier.word_size_rr_jacobian_determinant_constructed
            && successor_frontier.word_size_rr_saturation_equations_compiled
            && successor_frontier.fixed_f169_determinant_filter_replayed
            && successor_frontier.arbitrary_precision_rr_jacobian_determinant_constructed
            && successor_frontier.arbitrary_precision_rr_saturation_equations_compiled
            && successor_frontier.arbitrary_precision_rr_groebner_solve_executed
            && successor_frontier.answer_blind_collector_contract_executed
            && !successor_frontier.scalable_sparse_nullspace_executed
            && !successor_frontier.frozen_stage_distinct_endpoint_state_machine_executed
            && !successor_frontier.full_staged_collector_executed
            && successor_frontier.rr_jacobian_determinant_saturation_executed
            && successor_frontier.big_rr_saturation_control.schema_version == 4
            && successor_frontier
                .big_rr_saturation_control
                .wide_modulus_decimal
                == "7145929705339707732730866756067132440577"
            && successor_frontier
                .big_rr_saturation_control
                .wide_nonresidue_decimal
                == "5"
            && successor_frontier
                .big_rr_saturation_control
                .wide_modulus_bits
                == 133
            && successor_frontier.big_rr_saturation_control.wide_genus == 3
            && successor_frontier
                .big_rr_saturation_control
                .wide_equation_count
                == 6
            && successor_frontier
                .big_rr_saturation_control
                .wide_jacobian_determinant_total_degree
                == 6
            && successor_frontier
                .big_rr_saturation_control
                .wide_jacobian_determinant_term_count
                == 782
            && successor_frontier
                .big_rr_saturation_control
                .wide_saturated_equation_count
                == 7
            && successor_frontier
                .big_rr_saturation_control
                .wide_remaining_term_product_budget
                < successor_frontier
                    .big_rr_saturation_control
                    .bridge_initial_term_product_budget
            && successor_frontier
                .big_rr_saturation_control
                .bridge_initial_term_product_budget
                == 25_000_000
            && successor_frontier
                .big_rr_saturation_control
                .bridge_maximum_terms_per_polynomial
                == 100_000
            && successor_frontier
                .big_rr_saturation_control
                .wide_system_sha256
                == "71843828f0984886e1a19c35cfb46ce74348e0c0254ca7bfb41567782f8e7da4"
            && successor_frontier
                .big_rr_saturation_control
                .arbitrary_precision_jacobian_determinant_constructed
            && successor_frontier
                .big_rr_saturation_control
                .arbitrary_precision_saturation_equations_compiled
            && successor_frontier
                .big_rr_saturation_control
                .wide_fixture_has_explicit_nonsingular_witness
            && successor_frontier
                .big_rr_saturation_control
                .wide_witness_direct_numeric_determinant_matches
            && successor_frontier
                .big_rr_saturation_control
                .wide_witness_replays_saturation
            && successor_frontier
                .big_rr_saturation_control
                .wide_unsaturated_big_groebner_solve_executed
            && successor_frontier
                .big_rr_saturation_control
                .wide_unsaturated_leading_ideal_zero_dimensional
            && successor_frontier
                .big_rr_saturation_control
                .wide_unsaturated_completeness_certified
            && successor_frontier
                .big_rr_saturation_control
                .wide_unsaturated_known_witness_returned
            && successor_frontier
                .big_rr_saturation_control
                .wide_saturated_rational_enumeration_complete
            && successor_frontier
                .big_rr_saturation_control
                .wide_saturated_all_solutions_replay_original_system
            && !successor_frontier
                .big_rr_saturation_control
                .wide_direct_saturated_groebner_solve_executed
            && successor_frontier
                .big_rr_saturation_control
                .wide_saturated_ideal_certificate_complete
            && successor_frontier
                .big_rr_saturation_control
                .wide_saturated_cofactor_membership_identities_verified
            && successor_frontier
                .big_rr_saturation_control
                .fixed_f169_big_equations_match_word
            && successor_frontier
                .big_rr_saturation_control
                .fixed_f169_big_determinant_matches_word
            && successor_frontier
                .big_rr_saturation_control
                .fixed_f169_big_saturation_matches_word
            && successor_frontier
                .big_rr_saturation_control
                .fixed_word_projection_groebner_solve_executed
            && successor_frontier
                .big_rr_saturation_control
                .fixed_word_projection_leading_ideal_zero_dimensional
            && successor_frontier
                .big_rr_saturation_control
                .fixed_word_projection_completeness_certified
            && successor_frontier
                .big_rr_saturation_control
                .fixed_word_projection_direct_numeric_determinant_cross_check
            && successor_frontier
                .big_rr_saturation_control
                .fixed_word_projection_rational_solution_count
                == 3
            && successor_frontier
                .big_rr_saturation_control
                .fixed_word_projection_nonsingular_solution_count
                == 3
            && successor_frontier
                .big_rr_saturation_control
                .all_nonsingular_word_solutions_replay_saturation
            && !successor_frontier
                .big_rr_saturation_control
                .fixed_word_projection_saturated_groebner_solve_executed
            && successor_frontier
                .big_rr_saturation_control
                .arbitrary_precision_groebner_solve_executed
            && !successor_frontier
                .big_rr_saturation_control
                .varying_field_asymptotic_execution_complete
            && !successor_frontier
                .big_rr_saturation_control
                .exponent_improvement_established
            && successor_frontier
                .rr_compiler_control
                .legacy_f169_compiler_matches
            && successor_frontier
                .rr_compiler_control
                .recorded_unsaturated_solution_set_replayed
            && successor_frontier
                .rr_compiler_control
                .every_saturated_solution_replays
            && double_large_prime_candidate
                .f169_rr_inversion_transcript
                .groebner_completeness_certified
            && double_large_prime_candidate
                .f169_rr_inversion_transcript
                .groebner_solution_count
                == successor_frontier
                    .rr_compiler_control
                    .unsaturated_solution_count
            && !successor_frontier.rr_parameterization_etale_equivalence_proved
            && !successor_frontier.rr_bad_loci_negligible_or_ramified_fibers_handled
            && !successor_frontier.fixed_cofactor_ppav_theorem_chain_externally_reviewed
            && !successor_frontier.fixed_cofactor_hyperelliptic_realization_proved
            && !successor_frontier.new_relation_or_linear_algebra_exponent_proved
            && !successor_frontier.novel_algorithm_established
            && !successor_frontier.goal_achieved,
        "successor frontier was promoted past an open gate"
    );
    let v4_segre = &successor_frontier.v4_segre_candidate;
    ensure!(
        v4_segre.schema_version == 1
            && v4_segre.exact_exponent_ledgers_recomputed
            && v4_segre.finite_quotient_algebra_executed
            && v4_segre.generalized_howe_geometry_is_prior_art
            && v4_segre.diem_target_algorithm_is_prior_art
            && v4_segre.low_degree_projection_exponent_is_candidate_synthesis
            && v4_segre.exponent_ledgers.len() == 2
            && v4_segre.exponent_ledgers[0].source_genus == 3
            && v4_segre.exponent_ledgers[0]
                .complete_target_dlp_q_exponent
                .numerator
                == 4
            && v4_segre.exponent_ledgers[0]
                .complete_target_dlp_q_exponent
                .denominator
                == 5
            && v4_segre.exponent_ledgers[0].q_exponent_gain.numerator == 1
            && v4_segre.exponent_ledgers[0].q_exponent_gain.denominator == 30
            && v4_segre.exponent_ledgers[1].source_genus == 4
            && v4_segre.exponent_ledgers[1]
                .complete_target_dlp_q_exponent
                .numerator
                == 5
            && v4_segre.exponent_ledgers[1]
                .complete_target_dlp_q_exponent
                .denominator
                == 6
            && v4_segre.exponent_ledgers[1].q_exponent_gain.numerator == 1
            && v4_segre.exponent_ledgers[1].q_exponent_gain.denominator == 24
            && v4_segre.finite_algebra_fixtures.len() == 2
            && v4_segre
                .finite_algebra_fixtures
                .iter()
                .all(|fixture| fixture.quotient_identities_checked > 0
                    && !fixture.branch_and_infinity_normalization_checked)
            && v4_segre
                .fixed_source_dlp_and_point_fibre_fixture
                .source_field_size
                == 121
            && v4_segre
                .fixed_source_dlp_and_point_fibre_fixture
                .recovered_log
                == 2_025
            && v4_segre
                .fixed_source_dlp_and_point_fibre_fixture
                .source_cantor_arithmetic_executed
            && v4_segre
                .fixed_source_dlp_and_point_fibre_fixture
                .source_bsgs_executed
            && v4_segre
                .fixed_source_dlp_and_point_fibre_fixture
                .quotient_point_fibres_enumerated
            && v4_segre
                .fixed_source_dlp_and_point_fibre_fixture
                .transport_support_frobenius_invariant
            && v4_segre
                .fixed_source_dlp_and_point_fibre_fixture
                .every_transport_support_point_replays_target_equation
            && !v4_segre
                .fixed_source_dlp_and_point_fibre_fixture
                .arbitrary_degree_zero_divisor_transport_implemented
            && !v4_segre
                .fixed_source_dlp_and_point_fibre_fixture
                .target_normalization_executed
            && !v4_segre
                .fixed_source_dlp_and_point_fibre_fixture
                .target_jacobian_arithmetic_implemented
            && !v4_segre
                .fixed_source_dlp_and_point_fibre_fixture
                .fixed_fixture_is_asymptotic_evidence
            && !v4_segre
                .fixed_source_dlp_and_point_fibre_fixture
                .acceptance_complete
            && !v4_segre.gates.quotient_transport_implementation_executed
            && !v4_segre.gates.projected_plane_normalization_executed
            && !v4_segre.gates.target_divisor_arithmetic_implemented
            && !v4_segre.gates.exact_target_group_order_computed
            && !v4_segre.gates.diem_relation_generation_executed
            && !v4_segre.gates.diem_sparse_linear_algebra_executed
            && !v4_segre.gates.diem_individual_logarithm_executed
            && !v4_segre.gates.varying_field_target_solver_executed
            && !v4_segre.gates.infinite_near_prime_source_family_proved
            && !v4_segre.gates.fixed_independent_dlp_benchmark_complete
            && !v4_segre.gates.external_novelty_review_complete
            && !v4_segre.gates.acceptance_complete,
        "V4/Segre candidate evidence crossed an open theorem or execution gate"
    );
    let shift = &successor_frontier.shift_displacement_control;
    ensure!(
        shift.schema_version == 2
            && shift.fixed_f169_answer_blind_shift_probe_executed
            && shift.monomial_shift_support_rank_ledger_recomputed
            && shift.post_large_prime_graph_model_ledger_recomputed
            && shift.independent_uniform_support_model_only
            && shift.conditional_uniform_terminal_support_model_only
            && !shift.arbitrary_curve_relation_distribution_proved_uniform
            && !shift.actual_curve_conditional_terminal_min_entropy_proved
            && !shift.square_root_displacement_generator_constructed
            && !shift.nonmonomial_displacement_obstruction_proved
            && !shift.scalable_structured_nullspace_executed
            && !shift.external_novelty_review_complete
            && !shift.exponent_breakthrough_established
            && shift.finite_probe.modulus == 5_229_043
            && shift.finite_probe.raw_relation_rows == 7
            && shift.finite_probe.raw_named_columns == 6
            && shift.finite_probe.substituted_relation_rows == 4
            && shift.finite_probe.substituted_factor_base_columns == 3
            && shift.finite_probe.raw_matrix_rank == 6
            && shift.finite_probe.substituted_matrix_rank == 3
            && shift.finite_probe.elimination_identity_replayed
            && !shift.finite_probe.probe_input_contains_answer_coefficients
            && shift.finite_probe.raw_distinct_label_cauchy_rank == 6
            && shift.finite_probe.substituted_distinct_label_cauchy_rank == 3
            && shift
                .finite_probe
                .raw_cyclic_ordering_ranks
                .orderings_tested
                == 86_400
            && shift
                .finite_probe
                .raw_cyclic_ordering_ranks
                .sylvester_minimum_rank
                == 5
            && shift
                .finite_probe
                .raw_cyclic_ordering_ranks
                .sylvester_maximum_rank
                == 5
            && shift
                .finite_probe
                .raw_cyclic_ordering_ranks
                .stein_minimum_rank
                == 5
            && shift
                .finite_probe
                .raw_cyclic_ordering_ranks
                .stein_maximum_rank
                == 5
            && shift
                .finite_probe
                .substituted_all_ordering_ranks
                .orderings_tested
                == 144
            && shift
                .finite_probe
                .substituted_all_ordering_ranks
                .sylvester_minimum_rank
                == 3
            && shift
                .finite_probe
                .substituted_all_ordering_ranks
                .sylvester_maximum_rank
                == 3
            && shift
                .finite_probe
                .substituted_all_ordering_ranks
                .stein_minimum_rank
                == 3
            && shift
                .finite_probe
                .substituted_all_ordering_ranks
                .stein_maximum_rank
                == 3
            && shift.entropy_ledgers.len() == 2
            && shift
                .entropy_ledgers
                .iter()
                .zip([(3_u64, 6_u64, 4_u64), (4, 8, 6)])
                .all(
                    |(ledger, (genus, arity, entropy_gap))| ledger.genus == genus
                        && ledger.relation_arity == arity
                        && ledger.entropy_gap_leading_log_n_coefficient == entropy_gap
                        && ledger
                            .sublinear_row_shift_cycles_and_l_times_rho_leave_linear_entropy_gap
                )
            && shift.precommitted_treewidth_filter_no_go_recomputed
            && shift
                .precommitted_treewidth_filter_ledgers
                .iter()
                .map(|ledger| (
                    ledger.genus,
                    ledger.relation_arity,
                    ledger.acceptance_loss_one_minus_gamma_multiplier,
                    ledger.reoptimized_score_gamma_zero_numerator,
                    ledger.reoptimized_score_gamma_zero_denominator,
                    ledger.minimum_reoptimized_score_at_least_one,
                    ledger.strict_exponent_improvement_possible_in_model,
                ))
                .eq([(3, 6, 5, 10, 4, true, false), (4, 8, 7, 14, 6, true, false),])
            && shift.post_large_prime_graph_ledgers.len() == 2
            && shift
                .post_large_prime_graph_ledgers
                .iter()
                .map(|ledger| (
                    ledger.genus,
                    ledger.relation_arity,
                    ledger.stage_one_factor_base_support_arity,
                    ledger.later_terminal_support_arity,
                    (
                        ledger.staged_edge_epsilon_numerator,
                        ledger.staged_edge_epsilon_denominator,
                    ),
                    (
                        ledger.endpoint_collision_n_exponent_numerator,
                        ledger.endpoint_collision_n_exponent_denominator,
                    ),
                    (
                        ledger.factor_base_q_exponent_numerator,
                        ledger.factor_base_q_exponent_denominator,
                    ),
                    (
                        ledger.raw_treewidth_lu_q_exponent_at_omega_two_numerator,
                        ledger.raw_treewidth_lu_q_exponent_at_omega_two_denominator,
                    ),
                    (
                        ledger.classical_q_exponent_numerator,
                        ledger.classical_q_exponent_denominator,
                    ),
                    (
                        ledger.fixed_localization_gamma_threshold_numerator,
                        ledger.fixed_localization_gamma_threshold_denominator,
                    ),
                    (
                        ledger.adaptive_localization_gamma_threshold_numerator,
                        ledger.adaptive_localization_gamma_threshold_denominator,
                    ),
                ))
                .eq([
                    (
                        3,
                        6,
                        5,
                        4,
                        (1, 30),
                        (29, 30),
                        (5, 12),
                        (61, 72),
                        (5, 6),
                        (89, 90),
                        (59, 60),
                    ),
                    (
                        4,
                        8,
                        7,
                        6,
                        (1, 56),
                        (55, 56),
                        (7, 16),
                        (113, 128),
                        (7, 8),
                        (279, 280),
                        (223, 224),
                    ),
                ])
            && shift.post_large_prime_graph_ledgers.iter().all(|ledger| {
                ledger.balanced_separator_fraction_numerator == 1
                    && ledger.balanced_separator_fraction_denominator == 100
                    && ledger.balanced_separator_union_bound_recomputed
                    && !ledger.complete_bipartite_minor_claimed
                    && ledger.conditional_treewidth_lower_bound
                        == "tw >= n/100 - 1 with high probability under the declared independent-uniform support model"
                    && ledger.raw_treewidth_linear_under_declared_model
                    && ledger.substituted_treewidth_linear_under_declared_model
                    && ledger.raw_treewidth_lu_strictly_worse_than_classical_at_omega_two
                    && ledger.substituted_treewidth_lu_matches_classical_only_at_omega_two
                    && ledger.threshold_identities_recomputed
                    && ledger.terminal_support_survival_after_substitution_assumed
                    && !ledger.actual_terminal_support_survival_proved
                    && !ledger.actual_curve_conditional_terminal_min_entropy_proved
                    && !ledger.exponent_breakthrough_established
                    && ledger
                        .theorem_scope
                        .contains("not lower bounds for all exact solvers")
            }),
        "finite shift-displacement certificate changed or crossed an open gate"
    );
    let mixed_cm = &successor_frontier.mixed_cm_candidate;
    let polarization = &mixed_cm.polarization_certificate;
    let realization = &mixed_cm.hyperelliptic_realization_ledger;
    ensure!(
        mixed_cm.schema_version == 1
            && mixed_cm.characteristic_prime == 1_993
            && mixed_cm.field_size == 3_972_049
            && mixed_cm.fixed_cofactor == 64
            && mixed_cm.prime_subgroup_order == 981_517_977_278_052_769
            && mixed_cm.rational_group_order_decimal == "62817150545795377216"
            && mixed_cm.characteristic_primality_verified
            && mixed_cm.mixed_gaussian_norm_identity_verified
            && mixed_cm.mixed_local_congruence_verified
            && mixed_cm.mixed_local_cm_sign_pattern_verified
            && mixed_cm.cayley_h_irreducible_verified
            && mixed_cm.alpha_integrality_formulas_verified
            && mixed_cm.three_real_alpha_roots_in_weil_interval_verified
            && mixed_cm.weil_polynomial_identity_verified
            && mixed_cm.weil_polynomial_irreducible_verified
            && mixed_cm.ordinary_middle_coefficient_verified
            && mixed_cm.exact_order_formula_verified
            && mixed_cm.ordinary_simple_honda_tate_isogeny_class_verified
            && mixed_cm.constant_cofactor_prime_subgroup_verified
            && mixed_cm
                .subgroup_primality_certificate
                .factorization_complete
            && mixed_cm.subgroup_primality_certificate.every_factor_prime
            && mixed_cm
                .subgroup_primality_certificate
                .fermat_condition_verified
            && mixed_cm
                .subgroup_primality_certificate
                .pocklington_size_bound_verified
            && mixed_cm.primitive_cm_type_verified
            && !mixed_cm.primitive_cm_type_external_review_complete
            && mixed_cm.principal_polarization_ideal_certificate_executed
            && mixed_cm.rosati_compatible_integral_zi_action_proved
            && mixed_cm.absolute_simplicity_proved
            && mixed_cm.hyperelliptic_realization_proved
            && !mixed_cm.hyperelliptic_model_constructed
            && !mixed_cm.infinite_hard_prime_family_proved
            && !mixed_cm.novel_algorithm_established
            && !mixed_cm.goal_achieved
            && polarization.real_integral_basis_denominator == 1_993
            && polarization.real_field_discriminant == 121_093_254_713
            && polarization.real_field_discriminant_factorization == [31, 10_103, 386_641]
            && polarization.real_maximal_order_verified
            && polarization.gaussian_maximal_order_discriminant_decimal
                == "-938468885567199789591616"
            && polarization.gaussian_maximal_order_verified
            && polarization.pi_real_basis_coordinates == [-1_577, -2, 0]
            && polarization.pi_imaginary_basis_coordinates == [-254, 4, -2]
            && polarization.cayley_identity_in_maximal_order_verified
            && polarization.pi_times_conjugate_equals_field_size
            && polarization.different_generator_embedding_signs == [-1, 1, -1]
            && polarization.codifferent_trace_block_determinant_decimal == "1"
            && polarization.codifferent_generator_verified
            && polarization.principal_trace_pairing_unimodular
            && polarization.frobenius_similitude_identity_verified
            && polarization.polarization_cm_type_signs == [-1, 1, -1]
            && polarization.characteristic_residue_degrees == [1, 1, 2, 2]
            && polarization.frobenius_prime_valuations == [2, 0, 2, 0]
            && polarization.p_adic_cm_type_matched
            && polarization.root_ratio_check_modulus == 17
            && polarization.root_ratio_multipliers == [16, 4, 13]
            && polarization.root_ratio_gcd_degrees == [0, 0, 0]
            && polarization.normal_closure_roots_of_unity_order == 4
            && polarization.primitive_cm_type_verified
            && polarization.absolute_simplicity_root_ratio_certificate_verified
            && realization.deligne_principal_polarization_hypotheses_verified
            && realization.oort_ueno_dimension_three_jacobian_theorem_applied
            && realization.absolute_simplicity_forces_smooth_curve
            && realization.polarization_preserving_order_four_action_verified
            && realization.strong_torelli_forces_hyperelliptic
            && realization.hyperelliptic_serre_descent_obstruction_trivial
            && realization.november_2026_duality_correction_avoided_by_direct_trace_pairing
            && realization.existential_hyperelliptic_realization_proved
            && !realization.explicit_curve_equation_constructed,
        "mixed-CM finite certificate changed or crossed an open gate"
    );
    let explicit_f229 = &successor_frontier.explicit_mixed_cm_curve;
    ensure!(
        explicit_f229.schema_version == 1
            && explicit_f229.characteristic == 229
            && explicit_f229.curve_equation == "y^2=x(x^2-1)(x^2-2)(x^2-5)"
            && explicit_f229.curve_polynomial_coefficients_ascending_f229
                == [0, 219, 0, 17, 0, 221, 0, 1]
            && explicit_f229.genus == 3
            && explicit_f229.characteristic_prime_verified
            && explicit_f229.curve_polynomial_squarefree_verified
            && explicit_f229.order_four_automorphism_verified
            && explicit_f229
                .point_count_controls
                .iter()
                .map(|control| {
                    (
                        control.extension_degree,
                        control.field_size,
                        control.affine_inputs_enumerated,
                        control.affine_inputs_covered_by_sign_orbits,
                        control.projective_point_count,
                    )
                })
                .eq([
                    (1, 229, 115, 229, 218),
                    (2, 52_441, 26_221, 52_441, 52_768),
                    (3, 12_008_989, 6_004_495, 12_008_989, 12_007_442),
                ])
            && explicit_f229
                .point_count_controls
                .iter()
                .all(
                    |control| control.minus_one_square_via_base_embedding_verified
                        && control.sign_orbit_reduction_verified,
                )
            && explicit_f229.complete_extension_point_counts_executed
            && !explicit_f229.every_affine_input_directly_enumerated
            && explicit_f229.complete_affine_input_coverage_via_sign_orbits_verified
            && explicit_f229.enumeration_remaining_budget == 6_907_510
            && explicit_f229.point_count_worker_threads == 4
            && explicit_f229.frobenius_power_sums == [12, -326, 1_548]
            && explicit_f229.weil_polynomial_descending
                == [1, -12, 235, -2_760, 53_815, -629_292, 12_008_989]
            && explicit_f229.newton_identities_recomputed
            && explicit_f229.gaussian_factorization_verified
            && explicit_f229.weil_irreducible_mod_11_verified
            && explicit_f229.ordinary_simple_honda_tate_class_verified
            && !explicit_f229.ordinary_threefold_shape_shortcut_used
            && explicit_f229.root_ratio_phi_bound == 36
            && explicit_f229.root_ratio_order_search_bound == 2_592
            && explicit_f229.root_ratio_candidate_orders.len() == 72
            && explicit_f229.root_ratio_candidate_orders.last() == Some(&126)
            && explicit_f229
                .root_ratio_squarefree_witness_primes
                .iter()
                .all(|&prime| prime == 1_009)
            && explicit_f229.absolute_simplicity_root_ratio_certificate_verified
            && explicit_f229.absolute_simplicity_proved
            && explicit_f229.rational_group_order == 11_430_976
            && explicit_f229.fixed_cofactor == 64
            && explicit_f229.prime_subgroup_order == 178_609
            && explicit_f229.prime_subgroup_order_primality_verified
            && explicit_f229.unique_cyclic_sylow_subgroup_verified
            && explicit_f229.multiplication_by_cofactor_projects_onto_prime_subgroup
            && !explicit_f229.fixed_dlp_executed
            && !explicit_f229.infinite_hard_prime_family_proved
            && !explicit_f229.exponent_improvement_established
            && !explicit_f229.external_novelty_review_complete
            && !explicit_f229.novel_algorithm_established
            && !explicit_f229.goal_achieved,
        "explicit F_229 curve control changed or crossed an open gate"
    );

    let acceptance = canonical_acceptance_gates();
    ensure!(
        acceptance.arbitrary_precision_rr_equation_compiler_executed
            == successor_frontier.arbitrary_precision_rr_equations_compiled
            && acceptance.arbitrary_precision_rr_valid_curve_and_target_replayed
                == successor_frontier.arbitrary_precision_rr_valid_curve_and_target_replayed
            && acceptance.word_size_rr_jacobian_determinant_constructed
                == successor_frontier.word_size_rr_jacobian_determinant_constructed
            && acceptance.word_size_rr_saturation_equations_compiled
                == successor_frontier.word_size_rr_saturation_equations_compiled
            && acceptance.arbitrary_precision_rr_jacobian_determinant_constructed
                == successor_frontier.arbitrary_precision_rr_jacobian_determinant_constructed
            && acceptance.arbitrary_precision_rr_saturation_equations_compiled
                == successor_frontier.arbitrary_precision_rr_saturation_equations_compiled
            && acceptance.arbitrary_precision_rr_groebner_solve_executed
                == successor_frontier.arbitrary_precision_rr_groebner_solve_executed
            && acceptance.varying_field_rr_inversion_pipeline_executed
                == successor_frontier
                    .big_rr_compiler_control
                    .varying_field_asymptotic_execution_complete
            && acceptance.answer_blind_collector_contract_executed
                == successor_frontier.answer_blind_collector_contract_executed
            && acceptance.finite_answer_blind_shift_displacement_probe_executed
                == successor_frontier.finite_answer_blind_shift_displacement_probe_executed
            && acceptance.square_root_displacement_certificate_constructed
                == successor_frontier.square_root_displacement_certificate_constructed
            && acceptance.mixed_cm_constant_cofactor_prime_class_verified
                == successor_frontier.mixed_cm_constant_cofactor_prime_class_verified
            && acceptance.mixed_cm_principal_polarization_ideal_certificate_executed
                == successor_frontier.mixed_cm_principal_polarization_ideal_certificate_executed
            && acceptance.mixed_cm_rosati_compatible_integral_zi_action_proved
                == successor_frontier.mixed_cm_rosati_compatible_integral_zi_action_proved
            && acceptance.mixed_cm_absolute_simplicity_proved
                == successor_frontier.mixed_cm_absolute_simplicity_proved
            && acceptance.mixed_cm_hyperelliptic_realization_proved
                == successor_frontier.mixed_cm_hyperelliptic_realization_proved
            && acceptance.mixed_cm_hyperelliptic_model_constructed
                == successor_frontier.mixed_cm_hyperelliptic_model_constructed
            && acceptance.mixed_cm_infinite_hard_prime_family_proved
                == successor_frontier.mixed_cm_infinite_hard_prime_family_proved
            && acceptance.explicit_f229_curve_model_enumerated
                == successor_frontier.explicit_f229_curve_model_enumerated
            && acceptance.explicit_f229_weil_polynomial_reconstructed
                == successor_frontier.explicit_f229_weil_polynomial_reconstructed
            && acceptance.explicit_f229_absolute_simplicity_proved
                == successor_frontier.explicit_f229_absolute_simplicity_proved
            && acceptance.explicit_f229_constant_cofactor_prime_subgroup_verified
                == successor_frontier.explicit_f229_constant_cofactor_prime_subgroup_verified
            && acceptance.explicit_f229_fixed_dlp_executed
                == successor_frontier.explicit_f229_fixed_dlp_executed
            && acceptance.explicit_f229_infinite_hard_prime_family_proved
                == successor_frontier.explicit_f229_infinite_hard_prime_family_proved
            && acceptance.v4_segre_exponent_ledgers_recomputed
                == successor_frontier
                    .v4_segre_candidate
                    .exact_exponent_ledgers_recomputed
            && acceptance.v4_segre_finite_quotient_algebra_executed
                == successor_frontier
                    .v4_segre_candidate
                    .finite_quotient_algebra_executed
            && acceptance.v4_segre_fixed_source_dlp_executed
                == (successor_frontier
                    .v4_segre_candidate
                    .fixed_source_dlp_and_point_fibre_fixture
                    .source_cantor_arithmetic_executed
                    && successor_frontier
                        .v4_segre_candidate
                        .fixed_source_dlp_and_point_fibre_fixture
                        .source_bsgs_executed)
            && acceptance.v4_segre_point_quotient_fibres_enumerated
                == successor_frontier
                    .v4_segre_candidate
                    .fixed_source_dlp_and_point_fibre_fixture
                    .quotient_point_fibres_enumerated
            && acceptance.v4_segre_quotient_transport_implementation_executed
                == successor_frontier
                    .v4_segre_candidate
                    .gates
                    .quotient_transport_implementation_executed
            && acceptance.v4_segre_projected_plane_normalization_executed
                == successor_frontier
                    .v4_segre_candidate
                    .gates
                    .projected_plane_normalization_executed
            && acceptance.v4_segre_target_divisor_arithmetic_implemented
                == successor_frontier
                    .v4_segre_candidate
                    .gates
                    .target_divisor_arithmetic_implemented
            && acceptance.v4_segre_exact_target_group_order_computed
                == successor_frontier
                    .v4_segre_candidate
                    .gates
                    .exact_target_group_order_computed
            && acceptance.v4_segre_diem_relation_generation_executed
                == successor_frontier
                    .v4_segre_candidate
                    .gates
                    .diem_relation_generation_executed
            && acceptance.v4_segre_diem_sparse_linear_algebra_executed
                == successor_frontier
                    .v4_segre_candidate
                    .gates
                    .diem_sparse_linear_algebra_executed
            && acceptance.v4_segre_diem_individual_logarithm_executed
                == successor_frontier
                    .v4_segre_candidate
                    .gates
                    .diem_individual_logarithm_executed
            && acceptance.v4_segre_varying_field_target_solver_executed
                == successor_frontier
                    .v4_segre_candidate
                    .gates
                    .varying_field_target_solver_executed
            && acceptance.v4_segre_infinite_near_prime_source_family_proved
                == successor_frontier
                    .v4_segre_candidate
                    .gates
                    .infinite_near_prime_source_family_proved
            && acceptance.v4_segre_fixed_independent_dlp_benchmark_complete
                == successor_frontier
                    .v4_segre_candidate
                    .gates
                    .fixed_independent_dlp_benchmark_complete
            && acceptance.v4_segre_external_novelty_review_complete
                == successor_frontier
                    .v4_segre_candidate
                    .gates
                    .external_novelty_review_complete
            && acceptance.v4_segre_acceptance_complete
                == successor_frontier
                    .v4_segre_candidate
                    .gates
                    .acceptance_complete
            && acceptance.scalable_sparse_nullspace_executed
                == successor_frontier.scalable_sparse_nullspace_executed
            && acceptance.frozen_stage_distinct_endpoint_state_machine_executed
                == successor_frontier.frozen_stage_distinct_endpoint_state_machine_executed
            && acceptance.full_staged_collector_executed
                == successor_frontier.full_staged_collector_executed,
        "acceptance gates drifted from the executable successor controls"
    );

    Ok(SubqAuditReport {
        scope: AUDIT_SCOPE,
        verdict: AUDIT_VERDICT,
        weil_restriction_controls,
        genus_three_pairing_control: pairing,
        genus_three_pairing_e2e,
        genus_four_pairing_e2e,
        double_large_prime_candidate,
        one_large_prime_candidate,
        prescribed_order_parity_repair,
        successor_frontier,
        acceptance,
        supported_claim: SUPPORTED_CLAIM,
        rejected_claim: REJECTED_CLAIM,
    })
}

pub fn write_report(path: &Path, report: &SubqAuditReport) -> Result<()> {
    let parity_input = &report.prescribed_order_parity_repair.fixed_transcript;
    let replayed_parity = subq_hard_family::verify_prescribed_order_parity_repair(
        parity_input.characteristic_prime,
        parity_input.input_c1,
        parity_input.input_c2,
        parity_input.input_c3,
    )
    .map_err(anyhow::Error::msg)?;
    let replayed_successor = subq_successor::verify_subq_successor()?;
    ensure!(
        replayed_parity == *parity_input
            && replayed_successor == report.successor_frontier
            && report.scope == AUDIT_SCOPE
            && report.verdict == AUDIT_VERDICT
            && report.supported_claim == SUPPORTED_CLAIM
            && report.rejected_claim == REJECTED_CLAIM
            && report.acceptance == canonical_acceptance_gates()
            && report
                .prescribed_order_parity_repair
                .bounded_perturbation_verified
            && !report.acceptance.goal_complete
            && !report.acceptance.novel_algorithm_established
            && !report.acceptance.asymptotic_target_solver_executed
            && report
                .acceptance
                .fixed_prime_field_groebner_connected_to_rr_system
            && report
                .acceptance
                .hard_subgroup_dimension_cap_ledger_verified
            && report
                .acceptance
                .structured_linear_algebra_thresholds_verified
            && report.acceptance.separating_shape_retry_component_executed
            && report
                .acceptance
                .rabinowitsch_nonvanishing_component_executed
            && report.acceptance.word_size_rr_compiler_control_executed
            && report
                .acceptance
                .arbitrary_precision_rr_equation_compiler_executed
            && report
                .acceptance
                .word_size_rr_jacobian_determinant_constructed
            && report.acceptance.word_size_rr_saturation_equations_compiled
            && report.acceptance.fixed_f169_determinant_filter_replayed
            && report
                .acceptance
                .genus_four_fixed_target_rr_witness_executed
            && report.acceptance.answer_blind_collector_contract_executed
            && report
                .acceptance
                .finite_answer_blind_shift_displacement_probe_executed
            && !report
                .acceptance
                .square_root_displacement_certificate_constructed
            && report
                .acceptance
                .mixed_cm_constant_cofactor_prime_class_verified
            && report
                .acceptance
                .mixed_cm_principal_polarization_ideal_certificate_executed
            && report
                .acceptance
                .mixed_cm_rosati_compatible_integral_zi_action_proved
            && report.acceptance.mixed_cm_absolute_simplicity_proved
            && report.acceptance.mixed_cm_hyperelliptic_realization_proved
            && !report.acceptance.mixed_cm_hyperelliptic_model_constructed
            && !report.acceptance.mixed_cm_infinite_hard_prime_family_proved
            && report.acceptance.explicit_f229_curve_model_enumerated
            && report
                .acceptance
                .explicit_f229_weil_polynomial_reconstructed
            && report.acceptance.explicit_f229_absolute_simplicity_proved
            && report
                .acceptance
                .explicit_f229_constant_cofactor_prime_subgroup_verified
            && !report.acceptance.explicit_f229_fixed_dlp_executed
            && !report
                .acceptance
                .explicit_f229_infinite_hard_prime_family_proved
            && report.acceptance.v4_segre_exponent_ledgers_recomputed
            && report.acceptance.v4_segre_finite_quotient_algebra_executed
            && report.acceptance.v4_segre_fixed_source_dlp_executed
            && report.acceptance.v4_segre_point_quotient_fibres_enumerated
            && !report
                .acceptance
                .v4_segre_quotient_transport_implementation_executed
            && !report
                .acceptance
                .v4_segre_projected_plane_normalization_executed
            && !report
                .acceptance
                .v4_segre_target_divisor_arithmetic_implemented
            && !report.acceptance.v4_segre_exact_target_group_order_computed
            && !report.acceptance.v4_segre_diem_relation_generation_executed
            && !report
                .acceptance
                .v4_segre_diem_sparse_linear_algebra_executed
            && !report
                .acceptance
                .v4_segre_diem_individual_logarithm_executed
            && !report
                .acceptance
                .v4_segre_varying_field_target_solver_executed
            && !report
                .acceptance
                .v4_segre_infinite_near_prime_source_family_proved
            && !report
                .acceptance
                .v4_segre_fixed_independent_dlp_benchmark_complete
            && !report.acceptance.v4_segre_external_novelty_review_complete
            && !report.acceptance.v4_segre_acceptance_complete
            && !report.acceptance.scalable_sparse_nullspace_executed
            && !report
                .acceptance
                .frozen_stage_distinct_endpoint_state_machine_executed
            && !report.acceptance.full_staged_collector_executed
            && !report
                .acceptance
                .varying_field_rr_inversion_pipeline_executed
            && report
                .acceptance
                .arbitrary_precision_rr_jacobian_determinant_constructed
            && report
                .acceptance
                .arbitrary_precision_rr_saturation_equations_compiled
            && report
                .acceptance
                .arbitrary_precision_rr_groebner_solve_executed
            && report
                .acceptance
                .rr_jacobian_determinant_saturation_executed
            && !report
                .acceptance
                .rr_parameterization_etale_equivalence_proved
            && !report
                .acceptance
                .rr_bad_loci_negligible_or_ramified_fibers_handled
            && !report
                .acceptance
                .fixed_cofactor_ppav_external_review_complete
            && !report
                .acceptance
                .fixed_cofactor_hyperelliptic_realization_proved
            && report.acceptance.prescribed_order_t_parity_algebra_audited
            && !report
                .acceptance
                .prescribed_order_root_stability_independently_verified
            && !report.acceptance.prescribed_order_external_review_complete
            && !report
                .acceptance
                .prescribed_order_hyperelliptic_realization_proved
            && !report.acceptance.double_lp_asymptotic_inversion_executed
            && !report.acceptance.double_lp_rigorization_externally_reviewed
            && !report.acceptance.one_lp_asymptotic_inversion_executed
            && !report.acceptance.one_lp_rigorization_externally_reviewed
            && !report
                .acceptance
                .unconditional_infinite_large_prime_family_proved
            && !report
                .double_large_prime_candidate
                .hard_prime_infinite_family_proved
            && !report
                .one_large_prime_candidate
                .hard_prime_infinite_family_proved
            && report
                .prescribed_order_parity_repair
                .prescribed_order_t_parity_algebra_audited
            && !report
                .prescribed_order_parity_repair
                .root_stability_independently_verified
            && !report
                .prescribed_order_parity_repair
                .external_review_complete
            && !report
                .prescribed_order_parity_repair
                .hyperelliptic_realization_proved
            && !report
                .prescribed_order_parity_repair
                .hard_prime_infinite_family_proved
            && !report
                .prescribed_order_parity_repair
                .novel_algorithm_established
            && !report.prescribed_order_parity_repair.goal_achieved
            && report.successor_frontier.word_size_rr_equations_compiled
            && report
                .successor_frontier
                .arbitrary_precision_rr_equations_compiled
            && report
                .successor_frontier
                .word_size_rr_jacobian_determinant_constructed
            && report
                .successor_frontier
                .word_size_rr_saturation_equations_compiled
            && report
                .successor_frontier
                .fixed_f169_determinant_filter_replayed
            && report
                .successor_frontier
                .arbitrary_precision_rr_jacobian_determinant_constructed
            && report
                .successor_frontier
                .arbitrary_precision_rr_saturation_equations_compiled
            && report
                .successor_frontier
                .arbitrary_precision_rr_groebner_solve_executed
            && report
                .successor_frontier
                .answer_blind_collector_contract_executed
            && report
                .successor_frontier
                .finite_answer_blind_shift_displacement_probe_executed
            && !report
                .successor_frontier
                .square_root_displacement_certificate_constructed
            && report
                .successor_frontier
                .mixed_cm_constant_cofactor_prime_class_verified
            && report
                .successor_frontier
                .mixed_cm_principal_polarization_ideal_certificate_executed
            && report
                .successor_frontier
                .mixed_cm_rosati_compatible_integral_zi_action_proved
            && report
                .successor_frontier
                .mixed_cm_absolute_simplicity_proved
            && report
                .successor_frontier
                .mixed_cm_hyperelliptic_realization_proved
            && !report
                .successor_frontier
                .mixed_cm_hyperelliptic_model_constructed
            && !report
                .successor_frontier
                .mixed_cm_infinite_hard_prime_family_proved
            && report
                .successor_frontier
                .explicit_f229_curve_model_enumerated
            && report
                .successor_frontier
                .explicit_f229_weil_polynomial_reconstructed
            && report
                .successor_frontier
                .explicit_f229_absolute_simplicity_proved
            && report
                .successor_frontier
                .explicit_f229_constant_cofactor_prime_subgroup_verified
            && !report.successor_frontier.explicit_f229_fixed_dlp_executed
            && !report
                .successor_frontier
                .explicit_f229_infinite_hard_prime_family_proved
            && report
                .successor_frontier
                .explicit_mixed_cm_curve
                .characteristic
                == 229
            && report
                .successor_frontier
                .explicit_mixed_cm_curve
                .prime_subgroup_order
                == 178_609
            && !report
                .successor_frontier
                .explicit_mixed_cm_curve
                .exponent_improvement_established
            && report
                .successor_frontier
                .shift_displacement_control
                .fixed_f169_answer_blind_shift_probe_executed
            && !report
                .successor_frontier
                .shift_displacement_control
                .square_root_displacement_generator_constructed
            && report
                .successor_frontier
                .mixed_cm_candidate
                .constant_cofactor_prime_subgroup_verified
            && report
                .successor_frontier
                .mixed_cm_candidate
                .principal_polarization_ideal_certificate_executed
            && report
                .successor_frontier
                .mixed_cm_candidate
                .rosati_compatible_integral_zi_action_proved
            && report
                .successor_frontier
                .mixed_cm_candidate
                .absolute_simplicity_proved
            && report
                .successor_frontier
                .mixed_cm_candidate
                .hyperelliptic_realization_proved
            && !report
                .successor_frontier
                .mixed_cm_candidate
                .hyperelliptic_model_constructed
            && !report
                .successor_frontier
                .mixed_cm_candidate
                .infinite_hard_prime_family_proved
            && !report.successor_frontier.scalable_sparse_nullspace_executed
            && !report
                .successor_frontier
                .frozen_stage_distinct_endpoint_state_machine_executed
            && !report.successor_frontier.full_staged_collector_executed
            && report
                .successor_frontier
                .rr_jacobian_determinant_saturation_executed
            && !report
                .successor_frontier
                .rr_parameterization_etale_equivalence_proved
            && !report
                .successor_frontier
                .rr_bad_loci_negligible_or_ramified_fibers_handled
            && !report
                .successor_frontier
                .fixed_cofactor_ppav_theorem_chain_externally_reviewed
            && !report
                .successor_frontier
                .fixed_cofactor_hyperelliptic_realization_proved
            && !report
                .successor_frontier
                .new_relation_or_linear_algebra_exponent_proved
            && !report.successor_frontier.novel_algorithm_established
            && !report.successor_frontier.goal_achieved,
        "refusing to serialize a falsely completed novelty claim"
    );
    let encoded = serde_json::to_vec_pretty(report).context("serialize sub-q audit")?;
    std::fs::write(path, encoded)
        .with_context(|| format!("write sub-q audit to {}", path.display()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn composed_audit_keeps_open_gates_false() {
        let report = verify_subq_audit().unwrap();
        assert_eq!(report.weil_restriction_controls.len(), 2);
        assert!(report.acceptance.published_exponent_balances_recomputed);
        assert!(!report.acceptance.gaudry_factor_base_geometry_verified);
        assert!(!report.acceptance.decomposition_density_verified);
        assert!(!report.acceptance.large_prime_graph_mixing_verified);
        assert!(!report.acceptance.sparse_matrix_rank_verified);
        assert!(
            report
                .acceptance
                .double_lp_candidate_exponent_ledgers_verified
        );
        assert!(report.acceptance.double_lp_staged_tree_parameters_verified);
        assert!(report.acceptance.double_lp_tree_cycle_transcript_executed);
        assert!(report.acceptance.double_lp_fixed_f169_transcript_executed);
        assert!(
            report
                .acceptance
                .direct_rr_inversion_equation_ledgers_audited
        );
        assert!(report.acceptance.fixed_f169_rr_chart_executed);
        assert!(
            report
                .acceptance
                .fixed_prime_field_groebner_component_executed
        );
        assert!(
            report
                .acceptance
                .fixed_prime_field_groebner_connected_to_rr_system
        );
        assert!(
            report
                .acceptance
                .hard_subgroup_dimension_cap_ledger_verified
        );
        assert!(
            report
                .acceptance
                .structured_linear_algebra_thresholds_verified
        );
        assert!(
            report
                .acceptance
                .finite_answer_blind_shift_displacement_probe_executed
        );
        assert!(
            !report
                .acceptance
                .square_root_displacement_certificate_constructed
        );
        assert!(
            report
                .acceptance
                .mixed_cm_constant_cofactor_prime_class_verified
        );
        assert!(
            report
                .acceptance
                .mixed_cm_principal_polarization_ideal_certificate_executed
        );
        assert!(
            report
                .acceptance
                .mixed_cm_rosati_compatible_integral_zi_action_proved
        );
        assert!(report.acceptance.mixed_cm_absolute_simplicity_proved);
        assert!(report.acceptance.mixed_cm_hyperelliptic_realization_proved);
        assert!(!report.acceptance.mixed_cm_hyperelliptic_model_constructed);
        assert!(!report.acceptance.mixed_cm_infinite_hard_prime_family_proved);
        assert!(report.acceptance.explicit_f229_curve_model_enumerated);
        assert!(
            report
                .acceptance
                .explicit_f229_weil_polynomial_reconstructed
        );
        assert!(report.acceptance.explicit_f229_absolute_simplicity_proved);
        assert!(
            report
                .acceptance
                .explicit_f229_constant_cofactor_prime_subgroup_verified
        );
        assert!(!report.acceptance.explicit_f229_fixed_dlp_executed);
        assert!(
            !report
                .acceptance
                .explicit_f229_infinite_hard_prime_family_proved
        );
        assert!(report.acceptance.v4_segre_exponent_ledgers_recomputed);
        assert!(report.acceptance.v4_segre_finite_quotient_algebra_executed);
        assert!(report.acceptance.v4_segre_fixed_source_dlp_executed);
        assert!(report.acceptance.v4_segre_point_quotient_fibres_enumerated);
        assert!(
            !report
                .acceptance
                .v4_segre_quotient_transport_implementation_executed
        );
        assert!(
            !report
                .acceptance
                .v4_segre_projected_plane_normalization_executed
        );
        assert!(
            !report
                .acceptance
                .v4_segre_target_divisor_arithmetic_implemented
        );
        assert!(!report.acceptance.v4_segre_exact_target_group_order_computed);
        assert!(!report.acceptance.v4_segre_diem_relation_generation_executed);
        assert!(
            !report
                .acceptance
                .v4_segre_diem_sparse_linear_algebra_executed
        );
        assert!(
            !report
                .acceptance
                .v4_segre_diem_individual_logarithm_executed
        );
        assert!(
            !report
                .acceptance
                .v4_segre_varying_field_target_solver_executed
        );
        assert!(
            !report
                .acceptance
                .v4_segre_infinite_near_prime_source_family_proved
        );
        assert!(
            !report
                .acceptance
                .v4_segre_fixed_independent_dlp_benchmark_complete
        );
        assert!(!report.acceptance.v4_segre_external_novelty_review_complete);
        assert!(!report.acceptance.v4_segre_acceptance_complete);
        assert_eq!(
            report
                .successor_frontier
                .v4_segre_candidate
                .exponent_ledgers[0]
                .complete_target_dlp_q_exponent
                .numerator,
            4
        );
        assert_eq!(
            report
                .successor_frontier
                .v4_segre_candidate
                .exponent_ledgers[1]
                .complete_target_dlp_q_exponent
                .denominator,
            6
        );
        assert_eq!(
            report
                .successor_frontier
                .shift_displacement_control
                .finite_probe
                .raw_cyclic_ordering_ranks
                .orderings_tested,
            86_400
        );
        assert_eq!(
            report
                .successor_frontier
                .shift_displacement_control
                .finite_probe
                .substituted_all_ordering_ranks
                .orderings_tested,
            144
        );
        assert_eq!(
            report
                .successor_frontier
                .mixed_cm_candidate
                .prime_subgroup_order,
            981_517_977_278_052_769
        );
        assert!(
            report
                .successor_frontier
                .mixed_cm_candidate
                .ordinary_simple_honda_tate_isogeny_class_verified
        );
        assert!(
            report
                .successor_frontier
                .mixed_cm_candidate
                .hyperelliptic_realization_proved
        );
        assert!(
            !report
                .successor_frontier
                .mixed_cm_candidate
                .hyperelliptic_model_constructed
        );
        assert_eq!(
            report
                .successor_frontier
                .explicit_mixed_cm_curve
                .point_count_controls
                .iter()
                .map(|control| control.projective_point_count)
                .collect::<Vec<_>>(),
            [218, 52_768, 12_007_442]
        );
        assert!(
            !report
                .successor_frontier
                .explicit_mixed_cm_curve
                .every_affine_input_directly_enumerated
        );
        assert!(
            report
                .successor_frontier
                .explicit_mixed_cm_curve
                .complete_affine_input_coverage_via_sign_orbits_verified
        );
        assert_eq!(
            report
                .successor_frontier
                .explicit_mixed_cm_curve
                .point_count_controls
                .iter()
                .map(|control| control.affine_inputs_enumerated)
                .collect::<Vec<_>>(),
            [115, 26_221, 6_004_495]
        );
        assert_eq!(
            report
                .successor_frontier
                .explicit_mixed_cm_curve
                .prime_subgroup_order,
            178_609
        );
        assert!(report.acceptance.separating_shape_retry_component_executed);
        assert!(
            report
                .acceptance
                .rabinowitsch_nonvanishing_component_executed
        );
        assert!(report.acceptance.word_size_rr_compiler_control_executed);
        assert!(
            report
                .acceptance
                .arbitrary_precision_rr_equation_compiler_executed
        );
        assert!(
            report
                .acceptance
                .arbitrary_precision_rr_valid_curve_and_target_replayed
        );
        assert!(
            report
                .acceptance
                .word_size_rr_jacobian_determinant_constructed
        );
        assert!(report.acceptance.word_size_rr_saturation_equations_compiled);
        assert!(report.acceptance.fixed_f169_determinant_filter_replayed);
        assert!(
            report
                .acceptance
                .genus_four_fixed_target_rr_witness_executed
        );
        assert!(report.acceptance.answer_blind_collector_contract_executed);
        assert!(!report.acceptance.scalable_sparse_nullspace_executed);
        assert!(
            !report
                .acceptance
                .frozen_stage_distinct_endpoint_state_machine_executed
        );
        assert!(!report.acceptance.full_staged_collector_executed);
        assert!(
            !report
                .acceptance
                .varying_field_rr_inversion_pipeline_executed
        );
        assert!(
            report
                .acceptance
                .arbitrary_precision_rr_jacobian_determinant_constructed
        );
        assert!(
            report
                .acceptance
                .arbitrary_precision_rr_saturation_equations_compiled
        );
        assert_eq!(
            report
                .successor_frontier
                .big_rr_saturation_control
                .wide_system_sha256,
            "71843828f0984886e1a19c35cfb46ce74348e0c0254ca7bfb41567782f8e7da4"
        );
        assert_eq!(
            report
                .successor_frontier
                .big_rr_saturation_control
                .wide_jacobian_determinant_term_count,
            782
        );
        assert!(
            !report
                .successor_frontier
                .big_rr_saturation_control
                .fixed_word_projection_saturated_groebner_solve_executed
        );
        assert!(report
            .successor_frontier
            .shift_displacement_control
            .post_large_prime_graph_ledgers
            .iter()
            .all(|ledger| ledger.balanced_separator_union_bound_recomputed
                && !ledger.complete_bipartite_minor_claimed
                && ledger.terminal_support_survival_after_substitution_assumed
                && !ledger.actual_terminal_support_survival_proved
                && !ledger.actual_curve_conditional_terminal_min_entropy_proved));
        assert!(
            report
                .acceptance
                .arbitrary_precision_rr_groebner_solve_executed
        );
        assert!(
            report
                .acceptance
                .rr_jacobian_determinant_saturation_executed
        );
        assert!(
            !report
                .acceptance
                .rr_parameterization_etale_equivalence_proved
        );
        assert!(
            !report
                .acceptance
                .rr_bad_loci_negligible_or_ramified_fibers_handled
        );
        assert!(
            !report
                .acceptance
                .fixed_cofactor_ppav_external_review_complete
        );
        assert!(
            !report
                .acceptance
                .fixed_cofactor_hyperelliptic_realization_proved
        );
        assert!(
            report
                .successor_frontier
                .dimension_cap
                .hard_subgroup_requirement_rejected
        );
        assert_eq!(
            report
                .successor_frontier
                .separating_shape_control
                .linear_form_attempts,
            2
        );
        assert!(
            report
                .successor_frontier
                .rabinowitsch_control
                .singular_root_excluded
        );
        assert!(report.acceptance.prescribed_order_t_parity_algebra_audited);
        assert!(
            !report
                .acceptance
                .prescribed_order_root_stability_independently_verified
        );
        assert!(!report.acceptance.prescribed_order_external_review_complete);
        assert!(
            !report
                .acceptance
                .prescribed_order_hyperelliptic_realization_proved
        );
        assert!(
            report
                .prescribed_order_parity_repair
                .prescribed_order_t_parity_algebra_audited
        );
        assert!(
            report
                .prescribed_order_parity_repair
                .published_root_stability_argument_reused_not_executed
        );
        assert!(
            !report
                .prescribed_order_parity_repair
                .root_stability_independently_verified
        );
        assert!(
            !report
                .prescribed_order_parity_repair
                .external_review_complete
        );
        assert!(
            !report
                .prescribed_order_parity_repair
                .hyperelliptic_realization_proved
        );
        assert!(
            !report
                .prescribed_order_parity_repair
                .hard_prime_infinite_family_proved
        );
        assert!(
            !report
                .prescribed_order_parity_repair
                .novel_algorithm_established
        );
        assert!(!report.prescribed_order_parity_repair.goal_achieved);
        assert!(!report.acceptance.double_lp_asymptotic_inversion_executed);
        assert!(!report.acceptance.double_lp_rigorization_externally_reviewed);
        assert!(report.acceptance.one_lp_candidate_exponent_ledgers_verified);
        assert!(report.acceptance.one_lp_fixed_tangent_witnesses_verified);
        assert!(report.acceptance.one_lp_rank_free_transcript_executed);
        assert!(!report.acceptance.one_lp_asymptotic_inversion_executed);
        assert!(!report.acceptance.one_lp_rigorization_externally_reviewed);
        assert!(report.acceptance.source_large_subgroup_seed_verified);
        assert!(report.acceptance.fixed_source_target_dlp_executed);
        assert!(!report.acceptance.source_target_has_independent_provenance);
        assert!(
            !report
                .acceptance
                .full_weil_polynomial_computationally_reconstructed
        );
        assert!(report.acceptance.pairing_transport_executed);
        assert!(report.acceptance.fixed_target_field_bsgs_executed);
        assert!(!report.acceptance.asymptotic_target_solver_executed);
        assert!(
            !report
                .acceptance
                .unconditional_infinite_large_prime_family_proved
        );
        assert!(
            !report
                .double_large_prime_candidate
                .hard_prime_infinite_family_proved
        );
        assert!(
            !report
                .one_large_prime_candidate
                .hard_prime_infinite_family_proved
        );
        assert!(!report.acceptance.novel_algorithm_established);
        assert!(!report.acceptance.goal_complete);
    }

    #[test]
    fn report_writer_rejects_a_mutated_hard_family_claim() {
        let report = verify_subq_audit().unwrap();
        let mut top_level = report.clone();
        top_level
            .acceptance
            .unconditional_infinite_large_prime_family_proved = true;
        let destination = std::env::temp_dir().join(format!(
            "subq-audit-false-hard-family-{}.json",
            std::process::id()
        ));
        assert!(write_report(&destination, &top_level).is_err());
        let mut double_lp = report.clone();
        double_lp
            .double_large_prime_candidate
            .hard_prime_infinite_family_proved = true;
        assert!(write_report(&destination, &double_lp).is_err());
        let mut one_lp = report;
        one_lp
            .one_large_prime_candidate
            .hard_prime_infinite_family_proved = true;
        assert!(write_report(&destination, &one_lp).is_err());
        assert!(!destination.exists());
    }

    #[test]
    fn report_writer_rejects_promoted_parity_repair_claims() {
        let report = verify_subq_audit().unwrap();
        let destination = std::env::temp_dir().join(format!(
            "subq-audit-false-parity-repair-{}.json",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&destination);

        let mut root_stability = report.clone();
        root_stability
            .prescribed_order_parity_repair
            .root_stability_independently_verified = true;
        assert!(write_report(&destination, &root_stability).is_err());

        let mut external_review = report.clone();
        external_review
            .prescribed_order_parity_repair
            .external_review_complete = true;
        assert!(write_report(&destination, &external_review).is_err());

        let mut hyperelliptic_realization = report.clone();
        hyperelliptic_realization
            .prescribed_order_parity_repair
            .hyperelliptic_realization_proved = true;
        assert!(write_report(&destination, &hyperelliptic_realization).is_err());

        let mut novelty = report;
        novelty
            .prescribed_order_parity_repair
            .novel_algorithm_established = true;
        assert!(write_report(&destination, &novelty).is_err());

        let mut altered_transcript = verify_subq_audit().unwrap();
        altered_transcript
            .prescribed_order_parity_repair
            .fixed_transcript
            .reciprocal_t += 2;
        assert!(write_report(&destination, &altered_transcript).is_err());
        assert!(!destination.exists());
    }

    #[test]
    fn report_writer_rejects_any_acceptance_or_narrative_drift() {
        let report = verify_subq_audit().unwrap();
        let destination = std::env::temp_dir().join(format!(
            "subq-audit-boundary-drift-{}.json",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&destination);

        macro_rules! reject_acceptance_promotion {
            ($field:ident) => {{
                let mut mutated = report.clone();
                mutated.acceptance.$field = true;
                assert!(write_report(&destination, &mutated).is_err());
            }};
        }
        reject_acceptance_promotion!(gaudry_factor_base_geometry_verified);
        reject_acceptance_promotion!(decomposition_density_verified);
        reject_acceptance_promotion!(large_prime_graph_mixing_verified);
        reject_acceptance_promotion!(sparse_matrix_rank_verified);
        reject_acceptance_promotion!(source_target_has_independent_provenance);
        reject_acceptance_promotion!(full_weil_polynomial_computationally_reconstructed);

        let mut false_demotion = report.clone();
        false_demotion
            .acceptance
            .published_exponent_balances_recomputed = false;
        assert!(write_report(&destination, &false_demotion).is_err());

        let mut supported_claim = report.clone();
        supported_claim.supported_claim = "a novel exponent breakthrough was proved";
        assert!(write_report(&destination, &supported_claim).is_err());

        let mut rejected_claim = report.clone();
        rejected_claim.rejected_claim = "no blockers remain";
        assert!(write_report(&destination, &rejected_claim).is_err());

        let mut verdict = report;
        verdict.verdict = "goal complete";
        assert!(write_report(&destination, &verdict).is_err());
        assert!(!destination.exists());
    }

    #[test]
    fn report_writer_rejects_promoted_or_mutated_successor_claims() {
        let report = verify_subq_audit().unwrap();
        let destination = std::env::temp_dir().join(format!(
            "subq-audit-false-successor-{}.json",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&destination);

        let mut compiler = report.clone();
        compiler
            .acceptance
            .varying_field_rr_inversion_pipeline_executed = true;
        assert!(write_report(&destination, &compiler).is_err());

        let mut arbitrary_precision_solve = report.clone();
        arbitrary_precision_solve
            .acceptance
            .arbitrary_precision_rr_groebner_solve_executed = false;
        assert!(write_report(&destination, &arbitrary_precision_solve).is_err());

        let mut scalable_nullspace = report.clone();
        scalable_nullspace
            .acceptance
            .scalable_sparse_nullspace_executed = true;
        assert!(write_report(&destination, &scalable_nullspace).is_err());

        let mut square_root_displacement = report.clone();
        square_root_displacement
            .acceptance
            .square_root_displacement_certificate_constructed = true;
        assert!(write_report(&destination, &square_root_displacement).is_err());

        let mut demoted_shift_probe = report.clone();
        demoted_shift_probe
            .successor_frontier
            .finite_answer_blind_shift_displacement_probe_executed = false;
        assert!(write_report(&destination, &demoted_shift_probe).is_err());

        let mut mutated_shift_rank = report.clone();
        mutated_shift_rank
            .successor_frontier
            .shift_displacement_control
            .finite_probe
            .raw_cyclic_ordering_ranks
            .sylvester_minimum_rank += 1;
        assert!(write_report(&destination, &mutated_shift_rank).is_err());

        let mut demoted_mixed_cm = report.clone();
        demoted_mixed_cm
            .acceptance
            .mixed_cm_constant_cofactor_prime_class_verified = false;
        assert!(write_report(&destination, &demoted_mixed_cm).is_err());

        let mut promoted_mixed_cm_model = report.clone();
        promoted_mixed_cm_model
            .successor_frontier
            .mixed_cm_candidate
            .hyperelliptic_model_constructed = true;
        assert!(write_report(&destination, &promoted_mixed_cm_model).is_err());

        let mut demoted_mixed_cm_polarization = report.clone();
        demoted_mixed_cm_polarization
            .acceptance
            .mixed_cm_principal_polarization_ideal_certificate_executed = false;
        assert!(write_report(&destination, &demoted_mixed_cm_polarization).is_err());

        let mut demoted_mixed_cm_rosati = report.clone();
        demoted_mixed_cm_rosati
            .acceptance
            .mixed_cm_rosati_compatible_integral_zi_action_proved = false;
        assert!(write_report(&destination, &demoted_mixed_cm_rosati).is_err());

        let mut demoted_mixed_cm_absolute_simplicity = report.clone();
        demoted_mixed_cm_absolute_simplicity
            .acceptance
            .mixed_cm_absolute_simplicity_proved = false;
        assert!(write_report(&destination, &demoted_mixed_cm_absolute_simplicity).is_err());

        let mut demoted_mixed_cm_realization = report.clone();
        demoted_mixed_cm_realization
            .acceptance
            .mixed_cm_hyperelliptic_realization_proved = false;
        assert!(write_report(&destination, &demoted_mixed_cm_realization).is_err());

        let mut mutated_mixed_cm_trace_pairing = report.clone();
        mutated_mixed_cm_trace_pairing
            .successor_frontier
            .mixed_cm_candidate
            .polarization_certificate
            .codifferent_trace_block_determinant_decimal = "0".to_owned();
        assert!(write_report(&destination, &mutated_mixed_cm_trace_pairing).is_err());

        let mut promoted_mixed_cm_family = report.clone();
        promoted_mixed_cm_family
            .acceptance
            .mixed_cm_infinite_hard_prime_family_proved = true;
        assert!(write_report(&destination, &promoted_mixed_cm_family).is_err());

        let mut demoted_explicit_f229 = report.clone();
        demoted_explicit_f229
            .acceptance
            .explicit_f229_curve_model_enumerated = false;
        assert!(write_report(&destination, &demoted_explicit_f229).is_err());

        let mut mutated_explicit_f229_count = report.clone();
        mutated_explicit_f229_count
            .successor_frontier
            .explicit_mixed_cm_curve
            .point_count_controls[2]
            .projective_point_count += 1;
        assert!(write_report(&destination, &mutated_explicit_f229_count).is_err());

        let mut false_direct_enumeration = report.clone();
        false_direct_enumeration
            .successor_frontier
            .explicit_mixed_cm_curve
            .every_affine_input_directly_enumerated = true;
        assert!(write_report(&destination, &false_direct_enumeration).is_err());

        let mut removed_sign_orbit_coverage = report.clone();
        removed_sign_orbit_coverage
            .successor_frontier
            .explicit_mixed_cm_curve
            .complete_affine_input_coverage_via_sign_orbits_verified = false;
        assert!(write_report(&destination, &removed_sign_orbit_coverage).is_err());

        let mut promoted_explicit_f229_dlp = report.clone();
        promoted_explicit_f229_dlp
            .acceptance
            .explicit_f229_fixed_dlp_executed = true;
        assert!(write_report(&destination, &promoted_explicit_f229_dlp).is_err());

        let mut promoted_explicit_f229_family = report.clone();
        promoted_explicit_f229_family
            .successor_frontier
            .explicit_mixed_cm_curve
            .infinite_hard_prime_family_proved = true;
        assert!(write_report(&destination, &promoted_explicit_f229_family).is_err());

        let mut promoted_explicit_f229_exponent = report.clone();
        promoted_explicit_f229_exponent
            .successor_frontier
            .explicit_mixed_cm_curve
            .exponent_improvement_established = true;
        assert!(write_report(&destination, &promoted_explicit_f229_exponent).is_err());

        let mut invalid_wide_target = report.clone();
        invalid_wide_target
            .successor_frontier
            .big_rr_compiler_control
            .wide_control_valid_curve_and_target_replayed = false;
        assert!(write_report(&destination, &invalid_wide_target).is_err());

        let mut demoted_wide_determinant = report.clone();
        demoted_wide_determinant
            .acceptance
            .arbitrary_precision_rr_jacobian_determinant_constructed = false;
        assert!(write_report(&destination, &demoted_wide_determinant).is_err());

        let mut mutated_wide_hash = report.clone();
        mutated_wide_hash
            .successor_frontier
            .big_rr_saturation_control
            .wide_system_sha256 = "0".repeat(64);
        assert!(write_report(&destination, &mutated_wide_hash).is_err());

        let mut promoted_saturated_solve = report.clone();
        promoted_saturated_solve
            .successor_frontier
            .big_rr_saturation_control
            .fixed_word_projection_saturated_groebner_solve_executed = true;
        assert!(write_report(&destination, &promoted_saturated_solve).is_err());

        let mut promoted_curve_support_theorem = report.clone();
        promoted_curve_support_theorem
            .successor_frontier
            .shift_displacement_control
            .actual_curve_conditional_terminal_min_entropy_proved = true;
        assert!(write_report(&destination, &promoted_curve_support_theorem).is_err());

        let mut promoted_terminal_survival = report.clone();
        promoted_terminal_survival
            .successor_frontier
            .shift_displacement_control
            .post_large_prime_graph_ledgers[0]
            .actual_terminal_support_survival_proved = true;
        assert!(write_report(&destination, &promoted_terminal_survival).is_err());

        let mut promoted_complete_bipartite_minor = report.clone();
        promoted_complete_bipartite_minor
            .successor_frontier
            .shift_displacement_control
            .post_large_prime_graph_ledgers[0]
            .complete_bipartite_minor_claimed = true;
        assert!(write_report(&destination, &promoted_complete_bipartite_minor).is_err());

        let mut mutated_separator_bound = report.clone();
        mutated_separator_bound
            .successor_frontier
            .shift_displacement_control
            .post_large_prime_graph_ledgers[1]
            .balanced_separator_fraction_denominator = 99;
        assert!(write_report(&destination, &mutated_separator_bound).is_err());

        let mut frozen_collector = report.clone();
        frozen_collector
            .successor_frontier
            .collector_contract
            .frozen_stage_distinct_endpoint_state_machine_executed = true;
        assert!(write_report(&destination, &frozen_collector).is_err());

        let mut bad_locus = report.clone();
        bad_locus
            .acceptance
            .rr_bad_loci_negligible_or_ramified_fibers_handled = true;
        assert!(write_report(&destination, &bad_locus).is_err());

        let mut etale = report.clone();
        etale
            .successor_frontier
            .rr_parameterization_etale_equivalence_proved = true;
        assert!(write_report(&destination, &etale).is_err());

        let mut novelty = report.clone();
        novelty.successor_frontier.novel_algorithm_established = true;
        assert!(write_report(&destination, &novelty).is_err());

        let mut transcript = report;
        transcript
            .successor_frontier
            .separating_shape_control
            .linear_form_attempts += 1;
        assert!(write_report(&destination, &transcript).is_err());
        assert!(!destination.exists());
    }
}

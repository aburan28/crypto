//! Executable, fail-closed ledger for the current sub-`Q` frontier.
//!
//! This module records negative exponent results and exercises the bounded
//! polynomial-system primitives needed by the varying-field Riemann--Roch
//! inversion.  Arbitrary-precision equation compilation on valid synthetic
//! curve-and-target controls, a bounded arbitrary-precision determinant and
//! saturation construction, an ideal-level shape-saturation certificate,
//! fixed determinant-filter replay, and a dense answer-blind kernel/cofactor
//! contract execute.  This module deliberately does not claim a direct
//! seven-variable Groebner solve, a varying-field solver, a scalable sparse
//! nullspace, a complete staged collector, a new HECDLP exponent, or a
//! hard-prime infinite family.  It also records the fail-closed V4/Segre
//! exponent-moving candidate and its finite algebra fixtures.

use std::sync::OnceLock;

use anyhow::{anyhow, ensure, Result};
use serde::Serialize;

use crate::fixed_groebner::{
    augment_with_nonvanishing_constraint, solve_prime_field_system_via_separating_shape,
    SolverLimits, SparsePolynomial,
};
use crate::subq_cm_explicit_curve::{self, ExplicitMixedCmCurveReport};
use crate::subq_cm_mixed_candidate::{self, MixedCmCandidateReport};
use crate::subq_collector_contract::{self, CollectorContractReport};
use crate::subq_rr_big_compiler::{self, BigRrCompilerControl};
use crate::subq_rr_big_saturation::{self, BigRrSaturationControl};
use crate::subq_rr_compiler::{self, RrCompilerControl};
use crate::subq_shift_displacement::{self, ShiftDisplacementControl};
use crate::subq_v4_segre_candidate;
use crate::subq_v4_segre_e2e::{self, V4SegreE2eReport};

const CONTROL_PRIME: u64 = 101;
const CONTROL_SEED: u64 = 0x5eed;

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct DimensionCapLedger {
    pub source_dimension: u64,
    pub component_dimensions: Vec<u64>,
    pub largest_component_dimension: u64,
    pub kernel_killed_by: u64,
    pub excluded_prime_divisors: Vec<u64>,
    pub required_prime_subgroup_exponent: u64,
    pub weil_bound_exponent_cap: u64,
    pub prime_away_from_kernel_injects_into_a_component: bool,
    pub hard_subgroup_requirement_rejected: bool,
    pub theorem_scope: &'static str,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct StructuredLinearAlgebraThreshold {
    pub genus: u64,
    pub relation_arity: u64,
    pub existing_control_exponent_numerator: u64,
    pub existing_control_exponent_denominator: u64,
    pub entropy_deficit_strict_upper_numerator: u64,
    pub entropy_deficit_strict_upper_denominator: u64,
    pub exact_solve_strict_upper_numerator: u64,
    pub exact_solve_strict_upper_denominator: u64,
    pub threshold_identity_recomputed: bool,
    pub satisfying_ensemble_constructed: bool,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct SeparatingShapeControl {
    pub modulus: u64,
    pub original_variables: usize,
    pub solutions: Vec<Vec<u64>>,
    pub linear_form_seed: u64,
    pub linear_form_coefficients: Vec<u64>,
    pub linear_form_attempts: usize,
    pub nonseparating_forms_rejected: usize,
    pub quotient_basis_dimension: usize,
    pub every_projected_solution_replays: bool,
    pub every_graph_equation_replays: bool,
    pub graph_projection_bijective: bool,
    pub complete_augmented_certificate: bool,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct RabinowitschControl {
    pub modulus: u64,
    pub equation: &'static str,
    pub nonvanishing_derivative: &'static str,
    pub unsaturated_roots: Vec<u64>,
    pub saturated_solutions: Vec<Vec<u64>>,
    pub singular_root_excluded: bool,
    pub simple_root_retained: bool,
    pub complete_augmented_certificate: bool,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize)]
pub struct ExactFraction {
    pub numerator: u64,
    pub denominator: u64,
}

impl From<subq_v4_segre_candidate::Fraction> for ExactFraction {
    fn from(value: subq_v4_segre_candidate::Fraction) -> Self {
        Self {
            numerator: value.numerator,
            denominator: value.denominator,
        }
    }
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct V4SegreCandidateGates {
    pub quotient_transport_implementation_executed: bool,
    pub projected_plane_normalization_executed: bool,
    pub target_divisor_arithmetic_implemented: bool,
    pub exact_target_group_order_computed: bool,
    pub diem_relation_generation_executed: bool,
    pub diem_sparse_linear_algebra_executed: bool,
    pub diem_individual_logarithm_executed: bool,
    pub varying_field_target_solver_executed: bool,
    pub infinite_near_prime_source_family_proved: bool,
    pub fixed_independent_dlp_benchmark_complete: bool,
    pub external_novelty_review_complete: bool,
    pub acceptance_complete: bool,
}

impl From<&subq_v4_segre_candidate::CandidateGates> for V4SegreCandidateGates {
    fn from(value: &subq_v4_segre_candidate::CandidateGates) -> Self {
        Self {
            quotient_transport_implementation_executed: value
                .quotient_transport_implementation_executed,
            projected_plane_normalization_executed: value.projected_plane_normalization_executed,
            target_divisor_arithmetic_implemented: value.target_divisor_arithmetic_implemented,
            exact_target_group_order_computed: value.exact_target_group_order_computed,
            diem_relation_generation_executed: value.diem_relation_generation_executed,
            diem_sparse_linear_algebra_executed: value.diem_sparse_linear_algebra_executed,
            diem_individual_logarithm_executed: value.diem_individual_logarithm_executed,
            varying_field_target_solver_executed: value.varying_field_target_solver_executed,
            infinite_near_prime_source_family_proved: value
                .infinite_near_prime_source_family_proved,
            fixed_independent_dlp_benchmark_complete: value
                .fixed_independent_dlp_benchmark_complete,
            external_novelty_review_complete: value.external_novelty_review_complete,
            acceptance_complete: value.acceptance_complete,
        }
    }
}

impl V4SegreCandidateGates {
    fn all_fail_closed(&self) -> bool {
        !self.quotient_transport_implementation_executed
            && !self.projected_plane_normalization_executed
            && !self.target_divisor_arithmetic_implemented
            && !self.exact_target_group_order_computed
            && !self.diem_relation_generation_executed
            && !self.diem_sparse_linear_algebra_executed
            && !self.diem_individual_logarithm_executed
            && !self.varying_field_target_solver_executed
            && !self.infinite_near_prime_source_family_proved
            && !self.fixed_independent_dlp_benchmark_complete
            && !self.external_novelty_review_complete
            && !self.acceptance_complete
    }
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct V4SegreExponentLedger {
    pub source_genus: u64,
    pub source_extension_degree: u64,
    pub target_genus: u64,
    pub target_bidegree: (u64, u64),
    pub segre_series_degree: u64,
    pub segre_series_projective_dimension: u64,
    pub projected_plane_degree: u64,
    pub plane_defect_d_minus_two: u64,
    pub isogeny_degree: u64,
    pub factor_base_p_exponent: ExactFraction,
    pub large_prime_tree_support_p_exponent: ExactFraction,
    pub complete_target_dlp_p_exponent: ExactFraction,
    pub complete_target_dlp_q_exponent: ExactFraction,
    pub classical_nagao_q_exponent: ExactFraction,
    pub q_exponent_gain: ExactFraction,
    pub geometry_attribution: &'static str,
    pub target_algorithm_attribution: &'static str,
    pub novelty_status: &'static str,
    pub fatal_arithmetic_blocker: &'static str,
    pub gates: V4SegreCandidateGates,
}

impl From<subq_v4_segre_candidate::V4SegreLedger> for V4SegreExponentLedger {
    fn from(value: subq_v4_segre_candidate::V4SegreLedger) -> Self {
        Self {
            source_genus: value.source_genus,
            source_extension_degree: value.source_extension_degree,
            target_genus: value.target_genus,
            target_bidegree: value.target_bidegree,
            segre_series_degree: value.segre_series_degree,
            segre_series_projective_dimension: value.segre_series_projective_dimension,
            projected_plane_degree: value.projected_plane_degree,
            plane_defect_d_minus_two: value.plane_defect_d_minus_two,
            isogeny_degree: value.isogeny_degree,
            factor_base_p_exponent: value.factor_base_p_exponent.into(),
            large_prime_tree_support_p_exponent: value.large_prime_tree_support_p_exponent.into(),
            complete_target_dlp_p_exponent: value.complete_target_dlp_p_exponent.into(),
            complete_target_dlp_q_exponent: value.complete_target_dlp_q_exponent.into(),
            classical_nagao_q_exponent: value.classical_nagao_q_exponent.into(),
            q_exponent_gain: value.q_exponent_gain.into(),
            geometry_attribution: value.geometry_attribution,
            target_algorithm_attribution: value.target_algorithm_attribution,
            novelty_status: value.novelty_status,
            fatal_arithmetic_blocker: value.fatal_arithmetic_blocker,
            gates: (&value.gates).into(),
        }
    }
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct V4SegreFiniteAlgebraFixture {
    pub source_genus: u64,
    pub prime: u64,
    pub nonsquare: u64,
    pub a_degree: usize,
    pub b_zero_degree: usize,
    pub h_degree: usize,
    pub b_squarefree: bool,
    pub a_b_coprime: bool,
    pub h_squarefree: bool,
    pub invertible_t_affine_target_points_checked: u64,
    pub quotient_identities_checked: u64,
    pub conjugate_quotients_checked: u64,
    pub primitive_element_identities_checked: u64,
    pub projected_plane_degree: u64,
    pub branch_and_infinity_normalization_checked: bool,
    pub fixture_is_mechanics_not_asymptotic_execution: bool,
    pub gates: V4SegreCandidateGates,
}

impl From<subq_v4_segre_candidate::FiniteAlgebraFixture> for V4SegreFiniteAlgebraFixture {
    fn from(value: subq_v4_segre_candidate::FiniteAlgebraFixture) -> Self {
        Self {
            source_genus: value.source_genus,
            prime: value.prime,
            nonsquare: value.nonsquare,
            a_degree: value.a_degree,
            b_zero_degree: value.b_zero_degree,
            h_degree: value.h_degree,
            b_squarefree: value.b_squarefree,
            a_b_coprime: value.a_b_coprime,
            h_squarefree: value.h_squarefree,
            invertible_t_affine_target_points_checked: value
                .invertible_t_affine_target_points_checked,
            quotient_identities_checked: value.quotient_identities_checked,
            conjugate_quotients_checked: value.conjugate_quotients_checked,
            primitive_element_identities_checked: value.primitive_element_identities_checked,
            projected_plane_degree: value.projected_plane_degree,
            branch_and_infinity_normalization_checked: value
                .branch_and_infinity_normalization_checked,
            fixture_is_mechanics_not_asymptotic_execution: value
                .fixture_is_mechanics_not_asymptotic_execution,
            gates: (&value.gates).into(),
        }
    }
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct V4SegreCandidateEvidence {
    pub schema_version: u64,
    pub scope: &'static str,
    pub exponent_ledgers: Vec<V4SegreExponentLedger>,
    pub finite_algebra_fixtures: Vec<V4SegreFiniteAlgebraFixture>,
    pub fixed_source_dlp_and_point_fibre_fixture: V4SegreE2eReport,
    pub exact_exponent_ledgers_recomputed: bool,
    pub finite_quotient_algebra_executed: bool,
    pub generalized_howe_geometry_is_prior_art: bool,
    pub diem_target_algorithm_is_prior_art: bool,
    pub low_degree_projection_exponent_is_candidate_synthesis: bool,
    pub gates: V4SegreCandidateGates,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct SubqSuccessorReport {
    pub scope: &'static str,
    pub dimension_cap: DimensionCapLedger,
    pub structured_linear_algebra_thresholds: Vec<StructuredLinearAlgebraThreshold>,
    pub separating_shape_control: SeparatingShapeControl,
    pub rabinowitsch_control: RabinowitschControl,
    pub rr_compiler_control: RrCompilerControl,
    pub big_rr_compiler_control: BigRrCompilerControl,
    pub big_rr_saturation_control: BigRrSaturationControl,
    pub collector_contract: CollectorContractReport,
    pub shift_displacement_control: ShiftDisplacementControl,
    pub mixed_cm_candidate: MixedCmCandidateReport,
    pub explicit_mixed_cm_curve: ExplicitMixedCmCurveReport,
    pub v4_segre_candidate: V4SegreCandidateEvidence,
    pub word_size_rr_equations_compiled: bool,
    pub arbitrary_precision_rr_equations_compiled: bool,
    pub arbitrary_precision_rr_valid_curve_and_target_replayed: bool,
    pub word_size_rr_jacobian_determinant_constructed: bool,
    pub word_size_rr_saturation_equations_compiled: bool,
    pub fixed_f169_determinant_filter_replayed: bool,
    pub arbitrary_precision_rr_jacobian_determinant_constructed: bool,
    pub arbitrary_precision_rr_saturation_equations_compiled: bool,
    pub arbitrary_precision_rr_groebner_solve_executed: bool,
    pub answer_blind_collector_contract_executed: bool,
    pub finite_answer_blind_shift_displacement_probe_executed: bool,
    pub square_root_displacement_certificate_constructed: bool,
    pub scalable_sparse_nullspace_executed: bool,
    pub frozen_stage_distinct_endpoint_state_machine_executed: bool,
    pub full_staged_collector_executed: bool,
    pub rr_jacobian_determinant_saturation_executed: bool,
    pub rr_parameterization_etale_equivalence_proved: bool,
    pub rr_bad_loci_negligible_or_ramified_fibers_handled: bool,
    pub fixed_cofactor_ppav_theorem_chain_externally_reviewed: bool,
    pub fixed_cofactor_hyperelliptic_realization_proved: bool,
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
    pub new_relation_or_linear_algebra_exponent_proved: bool,
    pub novel_algorithm_established: bool,
    pub goal_achieved: bool,
}

static REPORT_CACHE: OnceLock<std::result::Result<SubqSuccessorReport, String>> = OnceLock::new();

fn polynomial(
    variables: usize,
    terms: impl IntoIterator<Item = (u64, Vec<u16>)>,
) -> Result<SparsePolynomial> {
    Ok(SparsePolynomial::from_terms(
        CONTROL_PRIME,
        variables,
        terms
            .into_iter()
            .map(|(coefficient, monomial)| (monomial, coefficient)),
    )?)
}

fn dimension_cap_ledger() -> Result<DimensionCapLedger> {
    let component_dimensions = vec![1_u64, 3];
    let source_dimension = 4_u64;
    let largest_component_dimension = component_dimensions.iter().copied().max().unwrap_or(0);
    let required_prime_subgroup_exponent = source_dimension;
    let kernel_killed_by = 9_u64;
    let excluded_prime_divisors = vec![3_u64];
    let hard_subgroup_requirement_rejected =
        largest_component_dimension < required_prime_subgroup_exponent;
    ensure!(
        source_dimension == component_dimensions.iter().sum::<u64>()
            && kernel_killed_by == 3_u64.pow(2)
            && largest_component_dimension == 3
            && hard_subgroup_requirement_rejected,
        "dimension-cap arithmetic changed"
    );

    Ok(DimensionCapLedger {
        source_dimension,
        component_dimensions,
        largest_component_dimension,
        kernel_killed_by,
        excluded_prime_divisors,
        required_prime_subgroup_exponent,
        weil_bound_exponent_cap: largest_component_dimension,
        prime_away_from_kernel_injects_into_a_component: true,
        hard_subgroup_requirement_rejected,
        theorem_scope: "for a prime r not dividing 9, a nonzero component of J(H)[r] -> E[r] x J(D)[r] is injective; the largest target dimension is three",
    })
}

fn gcd(mut left: u64, mut right: u64) -> u64 {
    while right != 0 {
        (left, right) = (right, left % right);
    }
    left
}

fn structured_threshold(genus: u64) -> Result<StructuredLinearAlgebraThreshold> {
    ensure!((3..=4).contains(&genus), "unsupported threshold genus");
    let relation_arity = 2 * genus;
    let existing_control_exponent_numerator = relation_arity - 1;
    let existing_control_exponent_denominator = relation_arity;
    let entropy_gcd = gcd(relation_arity - 2, relation_arity);
    let entropy_deficit_strict_upper_numerator = (relation_arity - 2) / entropy_gcd;
    let entropy_deficit_strict_upper_denominator = relation_arity / entropy_gcd;
    let solve_gcd = gcd(2 * relation_arity - 2, relation_arity);
    let exact_solve_strict_upper_numerator = (2 * relation_arity - 2) / solve_gcd;
    let exact_solve_strict_upper_denominator = relation_arity / solve_gcd;

    // E_Q=max(1+delta,lambda)/2 must be strictly below 1-1/d.
    let threshold_identity_recomputed = existing_control_exponent_denominator == relation_arity
        && entropy_deficit_strict_upper_numerator * relation_arity
            == (relation_arity - 2) * entropy_deficit_strict_upper_denominator
        && exact_solve_strict_upper_numerator * relation_arity
            == (2 * relation_arity - 2) * exact_solve_strict_upper_denominator
        && (entropy_deficit_strict_upper_numerator + entropy_deficit_strict_upper_denominator)
            * existing_control_exponent_denominator
            == 2 * entropy_deficit_strict_upper_denominator * existing_control_exponent_numerator
        && exact_solve_strict_upper_numerator * existing_control_exponent_denominator
            == 2 * exact_solve_strict_upper_denominator * existing_control_exponent_numerator;
    ensure!(
        threshold_identity_recomputed,
        "structured threshold identity changed"
    );

    Ok(StructuredLinearAlgebraThreshold {
        genus,
        relation_arity,
        existing_control_exponent_numerator,
        existing_control_exponent_denominator,
        entropy_deficit_strict_upper_numerator,
        entropy_deficit_strict_upper_denominator,
        exact_solve_strict_upper_numerator,
        exact_solve_strict_upper_denominator,
        threshold_identity_recomputed,
        satisfying_ensemble_constructed: false,
    })
}

fn separating_shape_control() -> Result<SeparatingShapeControl> {
    // x^2=1, y=0.  The old last coordinate y is constant on the two points;
    // the bounded wrapper rejects it and succeeds with t=x.
    let equations = [
        polynomial(2, [(1, vec![2, 0]), (100, vec![0, 0])])?,
        polynomial(2, [(1, vec![0, 1])])?,
    ];
    let certificate = solve_prime_field_system_via_separating_shape(
        &equations,
        CONTROL_SEED,
        &SolverLimits::default(),
    )?;
    ensure!(
        certificate.solutions == [vec![1, 0], vec![100, 0]]
            && certificate.linear_form_attempts == 2
            && certificate.nonseparating_forms_rejected == 1
            && certificate.linear_form_coefficients == [1, 0]
            && certificate.every_projected_solution_replays
            && certificate.every_graph_equation_replays
            && certificate.graph_projection_bijective
            && certificate.augmented_certificate.completeness_certified,
        "separating-shape control transcript changed"
    );

    Ok(SeparatingShapeControl {
        modulus: certificate.modulus,
        original_variables: certificate.original_variables,
        solutions: certificate.solutions,
        linear_form_seed: certificate.linear_form_seed,
        linear_form_coefficients: certificate.linear_form_coefficients,
        linear_form_attempts: certificate.linear_form_attempts,
        nonseparating_forms_rejected: certificate.nonseparating_forms_rejected,
        quotient_basis_dimension: certificate.augmented_certificate.quotient_basis_dimension,
        every_projected_solution_replays: certificate.every_projected_solution_replays,
        every_graph_equation_replays: certificate.every_graph_equation_replays,
        graph_projection_bijective: certificate.graph_projection_bijective,
        complete_augmented_certificate: certificate.augmented_certificate.completeness_certified,
    })
}

fn rabinowitsch_control() -> Result<RabinowitschControl> {
    // f=x^2(x-1) has a double root at zero and a simple root at one.
    let equation = polynomial(1, [(1, vec![3]), (100, vec![2])])?;
    let unsaturated_certificate = solve_prime_field_system_via_separating_shape(
        std::slice::from_ref(&equation),
        CONTROL_SEED,
        &SolverLimits::default(),
    )?;
    let unsaturated_roots = unsaturated_certificate
        .solutions
        .iter()
        .map(|solution| solution[0])
        .collect::<Vec<_>>();
    ensure!(
        unsaturated_roots == [0, 1]
            && unsaturated_certificate
                .augmented_certificate
                .completeness_certified,
        "unsaturated root control changed"
    );
    let derivative = equation.derivative(0)?;
    let expected_derivative = polynomial(1, [(3, vec![2]), (99, vec![1])])?;
    ensure!(
        derivative == expected_derivative,
        "formal derivative changed"
    );
    let augmented = augment_with_nonvanishing_constraint(
        std::slice::from_ref(&equation),
        &derivative,
        &SolverLimits::default(),
    )?;
    let certificate = solve_prime_field_system_via_separating_shape(
        &augmented,
        CONTROL_SEED,
        &SolverLimits::default(),
    )?;
    let singular_root_excluded = certificate
        .solutions
        .iter()
        .all(|solution| solution[0] != 0);
    let simple_root_retained = certificate.solutions == [vec![1, 1]];
    ensure!(
        singular_root_excluded
            && simple_root_retained
            && certificate.every_projected_solution_replays
            && certificate.augmented_certificate.completeness_certified,
        "Rabinowitsch control transcript changed"
    );

    Ok(RabinowitschControl {
        modulus: CONTROL_PRIME,
        equation: "f=x^2(x-1)",
        nonvanishing_derivative: "f'=3x^2-2x",
        unsaturated_roots,
        saturated_solutions: certificate.solutions,
        singular_root_excluded,
        simple_root_retained,
        complete_augmented_certificate: certificate.augmented_certificate.completeness_certified,
    })
}

fn exact_fraction(numerator: u64, denominator: u64) -> ExactFraction {
    ExactFraction {
        numerator,
        denominator,
    }
}

fn verify_v4_segre_candidate() -> Result<V4SegreCandidateEvidence> {
    let exponent_ledgers = subq_v4_segre_candidate::audited_ledgers()
        .into_iter()
        .map(V4SegreExponentLedger::from)
        .collect::<Vec<_>>();
    let finite_algebra_fixtures = [3_u64, 4]
        .into_iter()
        .map(|genus| {
            subq_v4_segre_candidate::finite_algebra_fixture(genus)
                .map(V4SegreFiniteAlgebraFixture::from)
                .map_err(anyhow::Error::msg)
        })
        .collect::<Result<Vec<_>>>()?;
    let fixed_source_dlp_and_point_fibre_fixture =
        subq_v4_segre_e2e::verify_v4_segre_e2e_fixture().map_err(anyhow::Error::msg)?;

    let [g3, g4] = exponent_ledgers.as_slice() else {
        return Err(anyhow!(
            "V4/Segre candidate must have exactly two exponent ledgers"
        ));
    };
    ensure!(
        g3.source_genus == 3
            && g3.source_extension_degree == 2
            && g3.target_genus == 9
            && g3.target_bidegree == (4, 4)
            && g3.segre_series_degree == 8
            && g3.segre_series_projective_dimension == 3
            && g3.projected_plane_degree == 7
            && g3.plane_defect_d_minus_two == 5
            && g3.isogeny_degree == 512
            && g3.factor_base_p_exponent == exact_fraction(4, 5)
            && g3.large_prime_tree_support_p_exponent == exact_fraction(41, 45)
            && g3.complete_target_dlp_p_exponent == exact_fraction(8, 5)
            && g3.complete_target_dlp_q_exponent == exact_fraction(4, 5)
            && g3.classical_nagao_q_exponent == exact_fraction(5, 6)
            && g3.q_exponent_gain == exact_fraction(1, 30)
            && g4.source_genus == 4
            && g4.source_extension_degree == 2
            && g4.target_genus == 12
            && g4.target_bidegree == (4, 5)
            && g4.segre_series_degree == 9
            && g4.segre_series_projective_dimension == 3
            && g4.projected_plane_degree == 8
            && g4.plane_defect_d_minus_two == 6
            && g4.isogeny_degree == 4_096
            && g4.factor_base_p_exponent == exact_fraction(5, 6)
            && g4.large_prime_tree_support_p_exponent == exact_fraction(67, 72)
            && g4.complete_target_dlp_p_exponent == exact_fraction(5, 3)
            && g4.complete_target_dlp_q_exponent == exact_fraction(5, 6)
            && g4.classical_nagao_q_exponent == exact_fraction(7, 8)
            && g4.q_exponent_gain == exact_fraction(1, 24)
            && exponent_ledgers.iter().all(|ledger| {
                ledger.gates.all_fail_closed()
                    && ledger.geometry_attribution.contains("prior art")
                    && ledger.target_algorithm_attribution.contains("prior art")
                    && ledger.novelty_status
                        == "candidate synthesis pending external review; no breakthrough claim"
                    && ledger
                        .fatal_arithmetic_blocker
                        .contains("no unconditional infinite subfamily")
            }),
        "V4/Segre exponent ledger changed or crossed an open gate"
    );

    let [fixture_g3, fixture_g4] = finite_algebra_fixtures.as_slice() else {
        return Err(anyhow!(
            "V4/Segre candidate must have exactly two finite fixtures"
        ));
    };
    ensure!(
        fixture_g3.source_genus == 3
            && fixture_g3.prime == 11
            && fixture_g3.nonsquare == 2
            && fixture_g3.a_degree == 4
            && fixture_g3.b_zero_degree == 3
            && fixture_g3.h_degree == 8
            && fixture_g3.invertible_t_affine_target_points_checked == 8
            && fixture_g3.projected_plane_degree == 7
            && fixture_g4.source_genus == 4
            && fixture_g4.prime == 11
            && fixture_g4.nonsquare == 2
            && fixture_g4.a_degree == 5
            && fixture_g4.b_zero_degree == 4
            && fixture_g4.h_degree == 10
            && fixture_g4.invertible_t_affine_target_points_checked == 6
            && fixture_g4.projected_plane_degree == 8
            && finite_algebra_fixtures.iter().all(|fixture| {
                fixture.b_squarefree
                    && fixture.a_b_coprime
                    && fixture.h_squarefree
                    && fixture.invertible_t_affine_target_points_checked > 0
                    && fixture.quotient_identities_checked
                        == fixture.invertible_t_affine_target_points_checked
                    && fixture.conjugate_quotients_checked == fixture.quotient_identities_checked
                    && fixture.primitive_element_identities_checked
                        == fixture.quotient_identities_checked
                    && fixture.fixture_is_mechanics_not_asymptotic_execution
                    && !fixture.branch_and_infinity_normalization_checked
                    && fixture.gates.all_fail_closed()
            }),
        "V4/Segre finite algebra fixture changed or crossed an open gate"
    );
    ensure!(
        fixed_source_dlp_and_point_fibre_fixture.source_characteristic == 11
            && fixed_source_dlp_and_point_fibre_fixture.source_field_size == 121
            && fixed_source_dlp_and_point_fibre_fixture.source_genus == 3
            && fixed_source_dlp_and_point_fibre_fixture.source_curve_degree == 7
            && fixed_source_dlp_and_point_fibre_fixture.source_curve_squarefree
            && fixed_source_dlp_and_point_fibre_fixture.recovered_log == 2_025
            && fixed_source_dlp_and_point_fibre_fixture.expected_log_consulted_only_after_recovery
            && fixed_source_dlp_and_point_fibre_fixture.source_cantor_arithmetic_executed
            && fixed_source_dlp_and_point_fibre_fixture.source_bsgs_executed
            && fixed_source_dlp_and_point_fibre_fixture.quotient_plus_fibre_size == 2
            && fixed_source_dlp_and_point_fibre_fixture.quotient_minus_conjugate_fibre_size == 2
            && fixed_source_dlp_and_point_fibre_fixture.transport_support_size_with_multiplicity
                == 4
            && fixed_source_dlp_and_point_fibre_fixture.transport_support_frobenius_invariant
            && fixed_source_dlp_and_point_fibre_fixture
                .every_transport_support_point_replays_target_equation
            && fixed_source_dlp_and_point_fibre_fixture.quotient_point_fibres_enumerated
            && !fixed_source_dlp_and_point_fibre_fixture
                .arbitrary_degree_zero_divisor_transport_implemented
            && !fixed_source_dlp_and_point_fibre_fixture.target_normalization_executed
            && !fixed_source_dlp_and_point_fibre_fixture.target_jacobian_arithmetic_implemented
            && !fixed_source_dlp_and_point_fibre_fixture.diem_relation_generation_executed
            && !fixed_source_dlp_and_point_fibre_fixture.diem_sparse_linear_algebra_executed
            && !fixed_source_dlp_and_point_fibre_fixture.diem_individual_logarithm_executed
            && !fixed_source_dlp_and_point_fibre_fixture.varying_field_experiment_complete
            && !fixed_source_dlp_and_point_fibre_fixture.fixed_fixture_is_asymptotic_evidence
            && !fixed_source_dlp_and_point_fibre_fixture.novel_algorithm_established
            && !fixed_source_dlp_and_point_fibre_fixture.acceptance_complete,
        "V4/Segre fixed source DLP or point-fibre fixture crossed a target-side gate"
    );

    let gates = V4SegreCandidateGates {
        quotient_transport_implementation_executed: false,
        projected_plane_normalization_executed: false,
        target_divisor_arithmetic_implemented: false,
        exact_target_group_order_computed: false,
        diem_relation_generation_executed: false,
        diem_sparse_linear_algebra_executed: false,
        diem_individual_logarithm_executed: false,
        varying_field_target_solver_executed: false,
        infinite_near_prime_source_family_proved: false,
        fixed_independent_dlp_benchmark_complete: false,
        external_novelty_review_complete: false,
        acceptance_complete: false,
    };
    ensure!(gates.all_fail_closed(), "V4/Segre top-level gate changed");

    Ok(V4SegreCandidateEvidence {
        schema_version: 1,
        scope: "exact genus-three/four V4/Segre exponent ledgers and finite F_11 quotient-algebra fixtures; no transport implementation, target arithmetic, varying-field solver, hard-family theorem, independent DLP benchmark, or novelty decision",
        exponent_ledgers,
        finite_algebra_fixtures,
        fixed_source_dlp_and_point_fibre_fixture,
        exact_exponent_ledgers_recomputed: true,
        finite_quotient_algebra_executed: true,
        generalized_howe_geometry_is_prior_art: true,
        diem_target_algorithm_is_prior_art: true,
        low_degree_projection_exponent_is_candidate_synthesis: true,
        gates,
    })
}

pub fn verify_subq_successor() -> Result<SubqSuccessorReport> {
    match REPORT_CACHE
        .get_or_init(|| verify_subq_successor_uncached().map_err(|error| format!("{error:#}")))
    {
        Ok(report) => Ok(report.clone()),
        Err(error) => Err(anyhow!(error.clone())),
    }
}

fn verify_subq_successor_uncached() -> Result<SubqSuccessorReport> {
    let rr_compiler_control = subq_rr_compiler::verify_rr_compiler_control()?;
    let big_rr_compiler_control = subq_rr_big_compiler::verify_big_rr_compiler_control()?;
    let big_rr_saturation_control = subq_rr_big_saturation::verify_big_rr_saturation_control()?;
    let arbitrary_precision_rr_jacobian_determinant_constructed =
        big_rr_saturation_control.arbitrary_precision_jacobian_determinant_constructed;
    let arbitrary_precision_rr_saturation_equations_compiled =
        big_rr_saturation_control.arbitrary_precision_saturation_equations_compiled;
    let arbitrary_precision_rr_groebner_solve_executed =
        big_rr_saturation_control.arbitrary_precision_groebner_solve_executed;
    let rr_jacobian_determinant_saturation_executed =
        big_rr_saturation_control.wide_saturated_ideal_certificate_complete;
    let collector_contract =
        subq_collector_contract::verify_collector_contract().map_err(anyhow::Error::msg)?;
    let shift_displacement_control =
        subq_shift_displacement::verify_f169_shift_displacement_control()
            .map_err(anyhow::Error::msg)?;
    let mixed_cm_candidate = subq_cm_mixed_candidate::verify_mixed_cm_candidate()?;
    let explicit_mixed_cm_curve = subq_cm_explicit_curve::verify_explicit_mixed_cm_curve()?;
    let v4_segre_candidate = verify_v4_segre_candidate()?;
    let report = SubqSuccessorReport {
        scope: "dimension cap; valid arbitrary-precision RR curve-and-target controls; a bounded complete six-variable BigUint shape solve and ideal-level Rabinowitsch saturation certificate at 133 bits; a complete F_169 word projection; finite answer-blind extraction and displacement probes; a conditional post-large-prime treewidth and symbolic-LU cost ledger; one exact principally polarized absolutely simple mixed-CM class with existential hyperelliptic realization; one explicit F_229 genus-three curve control point-counted via verified sign orbits; and a fail-closed V4/Segre candidate with exact genus-three/four exponent ledgers and finite F_11 quotient-algebra fixtures",
        dimension_cap: dimension_cap_ledger()?,
        structured_linear_algebra_thresholds: vec![
            structured_threshold(3)?,
            structured_threshold(4)?,
        ],
        separating_shape_control: separating_shape_control()?,
        rabinowitsch_control: rabinowitsch_control()?,
        rr_compiler_control,
        big_rr_compiler_control,
        big_rr_saturation_control,
        collector_contract,
        shift_displacement_control,
        mixed_cm_candidate,
        explicit_mixed_cm_curve,
        v4_segre_candidate,
        word_size_rr_equations_compiled: true,
        arbitrary_precision_rr_equations_compiled: true,
        arbitrary_precision_rr_valid_curve_and_target_replayed: true,
        word_size_rr_jacobian_determinant_constructed: true,
        word_size_rr_saturation_equations_compiled: true,
        fixed_f169_determinant_filter_replayed: true,
        arbitrary_precision_rr_jacobian_determinant_constructed,
        arbitrary_precision_rr_saturation_equations_compiled,
        arbitrary_precision_rr_groebner_solve_executed,
        answer_blind_collector_contract_executed: true,
        finite_answer_blind_shift_displacement_probe_executed: true,
        square_root_displacement_certificate_constructed: false,
        scalable_sparse_nullspace_executed: false,
        frozen_stage_distinct_endpoint_state_machine_executed: false,
        full_staged_collector_executed: false,
        rr_jacobian_determinant_saturation_executed,
        rr_parameterization_etale_equivalence_proved: false,
        rr_bad_loci_negligible_or_ramified_fibers_handled: false,
        fixed_cofactor_ppav_theorem_chain_externally_reviewed: false,
        fixed_cofactor_hyperelliptic_realization_proved: false,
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
        new_relation_or_linear_algebra_exponent_proved: false,
        novel_algorithm_established: false,
        goal_achieved: false,
    };
    ensure!(
        report.dimension_cap.hard_subgroup_requirement_rejected
            && report
                .structured_linear_algebra_thresholds
                .iter()
                .all(|ledger| ledger.threshold_identity_recomputed
                    && !ledger.satisfying_ensemble_constructed)
            && report
                .separating_shape_control
                .complete_augmented_certificate
            && report.rabinowitsch_control.complete_augmented_certificate
            && report
                .rr_compiler_control
                .word_size_modulus_rr_compiler_executed
            && report.rr_compiler_control.jacobian_determinant_constructed
            && report.rr_compiler_control.saturation_equations_compiled
            && report
                .rr_compiler_control
                .fixed_f169_determinant_filter_replayed
            && !report.rr_compiler_control.determinant_saturation_executed
            && report.rr_compiler_control.legacy_f169_compiler_matches
            && report.rr_compiler_control.selected_split_solution_retained
            && report
                .rr_compiler_control
                .genus_four_valid_curve_and_target_replayed
            && report.rr_compiler_control.genus_four_split_witness_replayed
            && report
                .rr_compiler_control
                .genus_four_jacobian_nonzero_at_witness
            && report
                .rr_compiler_control
                .genus_four_saturation_witness_replayed
            && !report
                .rr_compiler_control
                .genus_four_complete_solve_executed
            && !report
                .rr_compiler_control
                .genus_four_symbolic_compile_smoke_only
            && report
                .big_rr_compiler_control
                .recursive_pratt_certificate_verified
            && report.big_rr_compiler_control.quadratic_nonresidue_verified
            && report.big_rr_compiler_control.supported_genera == [3, 4]
            && report
                .big_rr_compiler_control
                .certified_control_modulus_bits
                == 133
            && report.big_rr_compiler_control.modulus_exceeds_u64
            && report
                .big_rr_compiler_control
                .coefficient_above_u64_observed
            && report
                .big_rr_compiler_control
                .arbitrary_precision_rr_equations_compiled
            && report.big_rr_compiler_control.genus_three_equation_count == 6
            && report.big_rr_compiler_control.genus_four_equation_count == 8
            && report.big_rr_compiler_control.every_equation_quadratic
            && report.big_rr_compiler_control.word_f169_equations_match
            && report
                .big_rr_compiler_control
                .wide_control_uses_synthetic_normalized_inputs
            && report
                .big_rr_compiler_control
                .wide_control_valid_curve_and_target_replayed
            && !report
                .big_rr_compiler_control
                .arbitrary_precision_jacobian_determinant_constructed
            && !report
                .big_rr_compiler_control
                .arbitrary_precision_saturation_equations_compiled
            && !report
                .big_rr_compiler_control
                .arbitrary_precision_groebner_solve_executed
            && !report
                .big_rr_compiler_control
                .infinite_certified_prime_family_proved
            && !report
                .big_rr_compiler_control
                .varying_field_asymptotic_execution_complete
            && report.big_rr_saturation_control.schema_version == 4
            && report.big_rr_saturation_control.wide_modulus_bits == 133
            && report.big_rr_saturation_control.wide_modulus_decimal
                == "7145929705339707732730866756067132440577"
            && report.big_rr_saturation_control.wide_nonresidue_decimal == "5"
            && report.big_rr_saturation_control.wide_genus == 3
            && report.big_rr_saturation_control.wide_equation_count == 6
            && report
                .big_rr_saturation_control
                .wide_jacobian_determinant_total_degree
                == 6
            && report
                .big_rr_saturation_control
                .wide_jacobian_determinant_term_count
                == 782
            && report
                .big_rr_saturation_control
                .wide_saturated_equation_count
                == 7
            && report
                .big_rr_saturation_control
                .wide_remaining_term_product_budget
                < report
                    .big_rr_saturation_control
                    .bridge_initial_term_product_budget
            && report
                .big_rr_saturation_control
                .bridge_initial_term_product_budget
                == 25_000_000
            && report
                .big_rr_saturation_control
                .bridge_maximum_terms_per_polynomial
                == 100_000
            && report.big_rr_saturation_control.wide_system_sha256
                == "71843828f0984886e1a19c35cfb46ce74348e0c0254ca7bfb41567782f8e7da4"
            && report
                .big_rr_saturation_control
                .arbitrary_precision_jacobian_determinant_constructed
            && report
                .big_rr_saturation_control
                .arbitrary_precision_saturation_equations_compiled
            && report
                .big_rr_saturation_control
                .wide_fixture_has_explicit_nonsingular_witness
            && report
                .big_rr_saturation_control
                .wide_witness_direct_numeric_determinant_matches
            && report
                .big_rr_saturation_control
                .wide_witness_replays_saturation
            && report
                .big_rr_saturation_control
                .wide_unsaturated_big_groebner_solve_executed
            && report
                .big_rr_saturation_control
                .wide_unsaturated_leading_ideal_zero_dimensional
            && report
                .big_rr_saturation_control
                .wide_unsaturated_completeness_certified
            && report
                .big_rr_saturation_control
                .wide_unsaturated_known_witness_returned
            && report
                .big_rr_saturation_control
                .wide_saturated_rational_enumeration_complete
            && report
                .big_rr_saturation_control
                .wide_saturated_all_solutions_replay_original_system
            && !report
                .big_rr_saturation_control
                .wide_direct_saturated_groebner_solve_executed
            && report
                .big_rr_saturation_control
                .wide_saturated_ideal_certificate_complete
            && report
                .big_rr_saturation_control
                .wide_saturated_cofactor_membership_identities_verified
            && report
                .big_rr_saturation_control
                .fixed_f169_big_equations_match_word
            && report
                .big_rr_saturation_control
                .fixed_f169_big_determinant_matches_word
            && report
                .big_rr_saturation_control
                .fixed_f169_big_saturation_matches_word
            && report
                .big_rr_saturation_control
                .fixed_word_projection_groebner_solve_executed
            && report
                .big_rr_saturation_control
                .fixed_word_projection_leading_ideal_zero_dimensional
            && report
                .big_rr_saturation_control
                .fixed_word_projection_completeness_certified
            && report
                .big_rr_saturation_control
                .fixed_word_projection_direct_numeric_determinant_cross_check
            && report
                .big_rr_saturation_control
                .fixed_word_projection_rational_solution_count
                == 3
            && report
                .big_rr_saturation_control
                .fixed_word_projection_nonsingular_solution_count
                == 3
            && report
                .big_rr_saturation_control
                .all_nonsingular_word_solutions_replay_saturation
            && !report
                .big_rr_saturation_control
                .fixed_word_projection_saturated_groebner_solve_executed
            && report
                .big_rr_saturation_control
                .arbitrary_precision_groebner_solve_executed
            && !report
                .big_rr_saturation_control
                .varying_field_asymptotic_execution_complete
            && !report
                .big_rr_saturation_control
                .exponent_improvement_established
            && report
                .collector_contract
                .uniform_finite_fixture_exact_one_over_r_restart_rate_verified
            && report
                .collector_contract
                .every_nonzero_projection_passed_final_group_check
            && report
                .collector_contract
                .answer_coefficients_absent_from_kernel_input
            && !report.collector_contract.answer_bearing_scalar_serialized
            && report
                .collector_contract
                .dense_word_size_kernel_contract_executed
            && !report.collector_contract.relation_matrix_full_rank_assumed
            && !report.collector_contract.scalable_sparse_nullspace_executed
            && !report
                .collector_contract
                .frozen_stage_distinct_endpoint_state_machine_executed
            && !report.collector_contract.full_staged_collector_executed
            && !report.collector_contract.varying_field_inversion_executed
            && report.shift_displacement_control.schema_version == 2
            && report
                .shift_displacement_control
                .fixed_f169_answer_blind_shift_probe_executed
            && report
                .shift_displacement_control
                .monomial_shift_support_rank_ledger_recomputed
            && report.shift_displacement_control.finite_probe.modulus == 5_229_043
            && report
                .shift_displacement_control
                .finite_probe
                .raw_relation_rows
                == 7
            && report
                .shift_displacement_control
                .finite_probe
                .raw_named_columns
                == 6
            && report
                .shift_displacement_control
                .finite_probe
                .substituted_relation_rows
                == 4
            && report
                .shift_displacement_control
                .finite_probe
                .substituted_factor_base_columns
                == 3
            && report
                .shift_displacement_control
                .finite_probe
                .raw_matrix_rank
                == 6
            && report
                .shift_displacement_control
                .finite_probe
                .substituted_matrix_rank
                == 3
            && report
                .shift_displacement_control
                .finite_probe
                .elimination_identity_replayed
            && !report
                .shift_displacement_control
                .finite_probe
                .probe_input_contains_answer_coefficients
            && report
                .shift_displacement_control
                .finite_probe
                .raw_distinct_label_cauchy_rank
                == 6
            && report
                .shift_displacement_control
                .finite_probe
                .substituted_distinct_label_cauchy_rank
                == 3
            && report
                .shift_displacement_control
                .finite_probe
                .raw_cyclic_ordering_ranks
                .orderings_tested
                == 86_400
            && report
                .shift_displacement_control
                .finite_probe
                .raw_cyclic_ordering_ranks
                .sylvester_minimum_rank
                == 5
            && report
                .shift_displacement_control
                .finite_probe
                .raw_cyclic_ordering_ranks
                .sylvester_maximum_rank
                == 5
            && report
                .shift_displacement_control
                .finite_probe
                .raw_cyclic_ordering_ranks
                .stein_minimum_rank
                == 5
            && report
                .shift_displacement_control
                .finite_probe
                .raw_cyclic_ordering_ranks
                .stein_maximum_rank
                == 5
            && report
                .shift_displacement_control
                .finite_probe
                .substituted_all_ordering_ranks
                .orderings_tested
                == 144
            && report
                .shift_displacement_control
                .finite_probe
                .substituted_all_ordering_ranks
                .sylvester_minimum_rank
                == 3
            && report
                .shift_displacement_control
                .finite_probe
                .substituted_all_ordering_ranks
                .sylvester_maximum_rank
                == 3
            && report
                .shift_displacement_control
                .finite_probe
                .substituted_all_ordering_ranks
                .stein_minimum_rank
                == 3
            && report
                .shift_displacement_control
                .finite_probe
                .substituted_all_ordering_ranks
                .stein_maximum_rank
                == 3
            && report.shift_displacement_control.entropy_ledgers.len() == 2
            && report
                .shift_displacement_control
                .entropy_ledgers
                .iter()
                .map(|ledger| (
                    ledger.genus,
                    ledger.relation_arity,
                    ledger.entropy_gap_leading_log_n_coefficient,
                ))
                .eq([(3, 6, 4), (4, 8, 6)])
            && report
                .shift_displacement_control
                .precommitted_treewidth_filter_no_go_recomputed
            && report
                .shift_displacement_control
                .precommitted_treewidth_filter_ledgers
                .iter()
                .map(|ledger| (
                    ledger.genus,
                    ledger.relation_arity,
                    ledger.acceptance_loss_one_minus_gamma_multiplier,
                    ledger.reoptimized_score_gamma_zero_numerator,
                    ledger.reoptimized_score_gamma_zero_denominator,
                    ledger.reoptimized_score_gamma_one_lower_bound_numerator,
                    ledger.reoptimized_score_gamma_one_lower_bound_denominator,
                    ledger.minimum_reoptimized_score_at_least_one,
                    ledger.strict_exponent_improvement_possible_in_model,
                ))
                .eq([
                    (3, 6, 5, 10, 4, 1, 1, true, false),
                    (4, 8, 7, 14, 6, 1, 1, true, false),
                ])
            && report
                .shift_displacement_control
                .post_large_prime_graph_model_ledger_recomputed
            && report
                .shift_displacement_control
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
                    (3, 6, 5, 4, (1, 30), (61, 72), (5, 6), (89, 90), (59, 60)),
                    (
                        4,
                        8,
                        7,
                        6,
                        (1, 56),
                        (113, 128),
                        (7, 8),
                        (279, 280),
                        (223, 224),
                    ),
                ])
            && report
                .shift_displacement_control
                .post_large_prime_graph_ledgers
                .iter()
                .all(|ledger| ledger.raw_treewidth_linear_under_declared_model
                    && ledger.substituted_treewidth_linear_under_declared_model
                    && ledger.balanced_separator_fraction_numerator == 1
                    && ledger.balanced_separator_fraction_denominator == 100
                    && ledger.balanced_separator_union_bound_recomputed
                    && !ledger.complete_bipartite_minor_claimed
                    && ledger.conditional_treewidth_lower_bound
                        == "tw >= n/100 - 1 with high probability under the declared independent-uniform support model"
                    && ledger.raw_treewidth_lu_strictly_worse_than_classical_at_omega_two
                    && ledger.substituted_treewidth_lu_matches_classical_only_at_omega_two
                    && ledger.threshold_identities_recomputed
                    && ledger.terminal_support_survival_after_substitution_assumed
                    && !ledger.actual_terminal_support_survival_proved
                    && !ledger.actual_curve_conditional_terminal_min_entropy_proved
                    && !ledger.exponent_breakthrough_established
                    && ledger
                        .theorem_scope
                        .contains("not lower bounds for all exact solvers"))
            && report
                .shift_displacement_control
                .independent_uniform_support_model_only
            && report
                .shift_displacement_control
                .conditional_uniform_terminal_support_model_only
            && !report
                .shift_displacement_control
                .arbitrary_curve_relation_distribution_proved_uniform
            && !report
                .shift_displacement_control
                .actual_curve_conditional_terminal_min_entropy_proved
            && !report
                .shift_displacement_control
                .square_root_displacement_generator_constructed
            && !report
                .shift_displacement_control
                .nonmonomial_displacement_obstruction_proved
            && !report
                .shift_displacement_control
                .scalable_structured_nullspace_executed
            && !report
                .shift_displacement_control
                .external_novelty_review_complete
            && !report
                .shift_displacement_control
                .exponent_breakthrough_established
            && report.mixed_cm_candidate.schema_version == 1
            && report.mixed_cm_candidate.characteristic_prime == 1_993
            && report.mixed_cm_candidate.field_size == 3_972_049
            && report.mixed_cm_candidate.gaussian_norm_coordinates == [43, 12]
            && report.mixed_cm_candidate.mixed_norm_coordinates == [85_699, 23_916]
            && report.mixed_cm_candidate.cayley_h_polynomial_descending
                == [1, -11_124, 23_917, 74_575]
            && report.mixed_cm_candidate.alpha_polynomial_descending
                == [1, 9_462, 28_759_516, 27_631_669_416]
            && report
                .mixed_cm_candidate
                .weil_polynomial_descending_decimal
                .iter()
                .map(String::as_str)
                .eq([
                    "1",
                    "9462",
                    "40675663",
                    "102798724692",
                    "161565726543487",
                    "149283613370990262",
                    "62667705263858433649",
                ])
            && report.mixed_cm_candidate.root_intervals.len() == 3
            && report
                .mixed_cm_candidate
                .root_intervals
                .iter()
                .map(|interval| (interval.lower, interval.upper))
                .eq([(-3_986, -3_985), (-3_490, -3_489), (-1_987, -1_986)])
            && report
                .mixed_cm_candidate
                .root_intervals
                .iter()
                .all(|interval| interval.strict_sign_change)
            && report.mixed_cm_candidate.rational_group_order_decimal == "62817150545795377216"
            && report.mixed_cm_candidate.fixed_cofactor == 64
            && report.mixed_cm_candidate.prime_subgroup_order == 981_517_977_278_052_769
            && report
                .mixed_cm_candidate
                .subgroup_primality_certificate
                .candidate
                == report.mixed_cm_candidate.prime_subgroup_order
            && report
                .mixed_cm_candidate
                .subgroup_primality_certificate
                .witness
                == 17
            && report
                .mixed_cm_candidate
                .subgroup_primality_certificate
                .factorization_of_candidate_minus_one
                == [(2, 5), (3, 2), (769, 1), (119_851, 1), (36_977_519, 1)]
            && report
                .mixed_cm_candidate
                .subgroup_primality_certificate
                .factorization_complete
            && report
                .mixed_cm_candidate
                .subgroup_primality_certificate
                .every_factor_prime
            && report
                .mixed_cm_candidate
                .subgroup_primality_certificate
                .fermat_condition_verified
            && report
                .mixed_cm_candidate
                .subgroup_primality_certificate
                .pocklington_size_bound_verified
            && report.mixed_cm_candidate.characteristic_primality_verified
            && report
                .mixed_cm_candidate
                .mixed_gaussian_norm_identity_verified
            && report.mixed_cm_candidate.mixed_local_congruence_verified
            && report
                .mixed_cm_candidate
                .mixed_local_cm_sign_pattern_verified
            && report.mixed_cm_candidate.cayley_h_irreducible_verified
            && report
                .mixed_cm_candidate
                .alpha_integrality_formulas_verified
            && report
                .mixed_cm_candidate
                .three_real_alpha_roots_in_weil_interval_verified
            && report.mixed_cm_candidate.weil_polynomial_identity_verified
            && report
                .mixed_cm_candidate
                .weil_polynomial_irreducible_verified
            && report
                .mixed_cm_candidate
                .ordinary_middle_coefficient_verified
            && report.mixed_cm_candidate.exact_order_formula_verified
            && report
                .mixed_cm_candidate
                .ordinary_simple_honda_tate_isogeny_class_verified
            && report
                .mixed_cm_candidate
                .constant_cofactor_prime_subgroup_verified
            && report.mixed_cm_candidate.primitive_cm_type_verified
            && !report
                .mixed_cm_candidate
                .primitive_cm_type_external_review_complete
            && report
                .mixed_cm_candidate
                .principal_polarization_ideal_certificate_executed
            && report
                .mixed_cm_candidate
                .rosati_compatible_integral_zi_action_proved
            && report.mixed_cm_candidate.absolute_simplicity_proved
            && report.mixed_cm_candidate.hyperelliptic_realization_proved
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .real_field_discriminant
                == 121_093_254_713
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .real_field_discriminant_factorization
                == [31, 10_103, 386_641]
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .real_maximal_order_verified
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .gaussian_maximal_order_verified
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .pi_real_basis_coordinates
                == [-1_577, -2, 0]
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .pi_imaginary_basis_coordinates
                == [-254, 4, -2]
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .cayley_identity_in_maximal_order_verified
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .pi_times_conjugate_equals_field_size
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .different_generator_embedding_signs
                == [-1, 1, -1]
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .codifferent_trace_block_determinant_decimal
                == "1"
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .codifferent_generator_verified
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .principal_trace_pairing_unimodular
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .frobenius_similitude_identity_verified
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .polarization_cm_type_signs
                == [-1, 1, -1]
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .characteristic_residue_degrees
                == [1, 1, 2, 2]
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .frobenius_prime_valuations
                == [2, 0, 2, 0]
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .p_adic_cm_type_matched
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .root_ratio_check_modulus
                == 17
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .root_ratio_multipliers
                == [16, 4, 13]
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .root_ratio_gcd_degrees
                == [0, 0, 0]
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .normal_closure_roots_of_unity_order
                == 4
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .primitive_cm_type_verified
            && report
                .mixed_cm_candidate
                .polarization_certificate
                .absolute_simplicity_root_ratio_certificate_verified
            && report
                .mixed_cm_candidate
                .hyperelliptic_realization_ledger
                .deligne_principal_polarization_hypotheses_verified
            && report
                .mixed_cm_candidate
                .hyperelliptic_realization_ledger
                .oort_ueno_dimension_three_jacobian_theorem_applied
            && report
                .mixed_cm_candidate
                .hyperelliptic_realization_ledger
                .absolute_simplicity_forces_smooth_curve
            && report
                .mixed_cm_candidate
                .hyperelliptic_realization_ledger
                .polarization_preserving_order_four_action_verified
            && report
                .mixed_cm_candidate
                .hyperelliptic_realization_ledger
                .strong_torelli_forces_hyperelliptic
            && report
                .mixed_cm_candidate
                .hyperelliptic_realization_ledger
                .hyperelliptic_serre_descent_obstruction_trivial
            && report
                .mixed_cm_candidate
                .hyperelliptic_realization_ledger
                .november_2026_duality_correction_avoided_by_direct_trace_pairing
            && report
                .mixed_cm_candidate
                .hyperelliptic_realization_ledger
                .existential_hyperelliptic_realization_proved
            && !report
                .mixed_cm_candidate
                .hyperelliptic_realization_ledger
                .explicit_curve_equation_constructed
            && !report.mixed_cm_candidate.hyperelliptic_model_constructed
            && !report.mixed_cm_candidate.infinite_hard_prime_family_proved
            && !report.mixed_cm_candidate.novel_algorithm_established
            && !report.mixed_cm_candidate.goal_achieved
            && report.explicit_mixed_cm_curve.schema_version == 1
            && report.explicit_mixed_cm_curve.characteristic == 229
            && report.explicit_mixed_cm_curve.curve_equation
                == "y^2=x(x^2-1)(x^2-2)(x^2-5)"
            && report
                .explicit_mixed_cm_curve
                .curve_polynomial_coefficients_ascending_f229
                == [0, 219, 0, 17, 0, 221, 0, 1]
            && report.explicit_mixed_cm_curve.curve_polynomial_degree == 7
            && report.explicit_mixed_cm_curve.genus == 3
            && report
                .explicit_mixed_cm_curve
                .characteristic_prime_verified
            && report
                .explicit_mixed_cm_curve
                .curve_polynomial_squarefree_verified
            && report.explicit_mixed_cm_curve.square_root_of_minus_one == 107
            && report
                .explicit_mixed_cm_curve
                .order_four_automorphism_verified
            && report
                .explicit_mixed_cm_curve
                .automorphism_square_is_hyperelliptic_involution
            && report
                .explicit_mixed_cm_curve
                .point_count_controls
                .iter()
                .map(|control| {
                    (
                        control.extension_degree,
                        control.field_size,
                        control.square_table_entries,
                        control.affine_inputs_enumerated,
                        control.affine_inputs_covered_by_sign_orbits,
                        control.projective_point_count,
                    )
                })
                .eq([
                    (1, 229, 229, 115, 229, 218),
                    (2, 52_441, 52_441, 26_221, 52_441, 52_768),
                    (
                        3,
                        12_008_989,
                        12_008_989,
                        6_004_495,
                        12_008_989,
                        12_007_442,
                    ),
                ])
            && report
                .explicit_mixed_cm_curve
                .point_count_controls
                .iter()
                .all(|control| control.modulus_irreducible_verified
                    && control.minus_one_square_via_base_embedding_verified
                    && control.sign_orbit_reduction_verified)
            && report.explicit_mixed_cm_curve.point_count_controls[0]
                .modulus_coefficients_ascending
                == [0, 1]
            && report.explicit_mixed_cm_curve.point_count_controls[1]
                .modulus_coefficients_ascending
                == [227, 0, 1]
            && report.explicit_mixed_cm_curve.point_count_controls[2]
                .modulus_coefficients_ascending
                == [3, 0, 0, 1]
            && report
                .explicit_mixed_cm_curve
                .complete_extension_point_counts_executed
            && !report
                .explicit_mixed_cm_curve
                .every_affine_input_directly_enumerated
            && report
                .explicit_mixed_cm_curve
                .complete_affine_input_coverage_via_sign_orbits_verified
            && report.explicit_mixed_cm_curve.enumeration_initial_budget == 25_000_000
            && report.explicit_mixed_cm_curve.enumeration_remaining_budget == 6_907_510
            && report.explicit_mixed_cm_curve.maximum_field_table_entries == 12_100_000
            && report.explicit_mixed_cm_curve.point_count_worker_threads == 4
            && report.explicit_mixed_cm_curve.frobenius_power_sums == [12, -326, 1_548]
            && report.explicit_mixed_cm_curve.weil_polynomial_descending
                == [1, -12, 235, -2_760, 53_815, -629_292, 12_008_989]
            && report
                .explicit_mixed_cm_curve
                .newton_identities_recomputed
            && report
                .explicit_mixed_cm_curve
                .gaussian_factor_real_coefficients_descending
                == [1, -12, 235, -2_760, 53_815, -629_292, 12_008_989]
            && report
                .explicit_mixed_cm_curve
                .gaussian_factor_imaginary_coefficients_descending
                == [0; 7]
            && report
                .explicit_mixed_cm_curve
                .gaussian_factorization_verified
            && report
                .explicit_mixed_cm_curve
                .weil_irreducibility_witness_modulus
                == 11
            && report
                .explicit_mixed_cm_curve
                .weil_irreducible_mod_11_verified
            && report
                .explicit_mixed_cm_curve
                .ordinary_middle_coefficient_verified
            && report
                .explicit_mixed_cm_curve
                .ordinary_simple_honda_tate_class_verified
            && !report
                .explicit_mixed_cm_curve
                .ordinary_threefold_shape_shortcut_used
            && report.explicit_mixed_cm_curve.root_ratio_phi_bound == 36
            && report
                .explicit_mixed_cm_curve
                .root_ratio_order_search_bound
                == 2_592
            && report
                .explicit_mixed_cm_curve
                .root_ratio_candidate_orders
                .len()
                == 72
            && report
                .explicit_mixed_cm_curve
                .root_ratio_candidate_orders
                .last()
                == Some(&126)
            && report
                .explicit_mixed_cm_curve
                .root_ratio_squarefree_witness_primes
                .iter()
                .all(|&prime| prime == 1_009)
            && report
                .explicit_mixed_cm_curve
                .absolute_simplicity_root_ratio_certificate_verified
            && report.explicit_mixed_cm_curve.absolute_simplicity_proved
            && report.explicit_mixed_cm_curve.rational_group_order == 11_430_976
            && report.explicit_mixed_cm_curve.fixed_cofactor == 64
            && report.explicit_mixed_cm_curve.prime_subgroup_order == 178_609
            && report
                .explicit_mixed_cm_curve
                .prime_subgroup_order_primality_verified
            && report
                .explicit_mixed_cm_curve
                .unique_cyclic_sylow_subgroup_verified
            && report
                .explicit_mixed_cm_curve
                .multiplication_by_cofactor_projects_onto_prime_subgroup
            && !report.explicit_mixed_cm_curve.fixed_dlp_executed
            && !report
                .explicit_mixed_cm_curve
                .infinite_hard_prime_family_proved
            && !report
                .explicit_mixed_cm_curve
                .exponent_improvement_established
            && !report
                .explicit_mixed_cm_curve
                .external_novelty_review_complete
            && !report.explicit_mixed_cm_curve.novel_algorithm_established
            && !report.explicit_mixed_cm_curve.goal_achieved
            && report.word_size_rr_equations_compiled
            && report.arbitrary_precision_rr_equations_compiled
                == report
                    .big_rr_compiler_control
                    .arbitrary_precision_rr_equations_compiled
            && report.arbitrary_precision_rr_valid_curve_and_target_replayed
                == report
                    .big_rr_compiler_control
                    .wide_control_valid_curve_and_target_replayed
            && report.word_size_rr_jacobian_determinant_constructed
            && report.word_size_rr_saturation_equations_compiled
            && report.fixed_f169_determinant_filter_replayed
            && report.arbitrary_precision_rr_jacobian_determinant_constructed
                == report
                    .big_rr_saturation_control
                    .arbitrary_precision_jacobian_determinant_constructed
            && report.arbitrary_precision_rr_saturation_equations_compiled
                == report
                    .big_rr_saturation_control
                    .arbitrary_precision_saturation_equations_compiled
            && report.arbitrary_precision_rr_groebner_solve_executed
                == report
                    .big_rr_saturation_control
                    .arbitrary_precision_groebner_solve_executed
            && report.answer_blind_collector_contract_executed
                == report
                    .collector_contract
                    .dense_word_size_kernel_contract_executed
            && report.finite_answer_blind_shift_displacement_probe_executed
                == report
                    .shift_displacement_control
                    .fixed_f169_answer_blind_shift_probe_executed
            && report.square_root_displacement_certificate_constructed
                == report
                    .shift_displacement_control
                    .square_root_displacement_generator_constructed
            && report.scalable_sparse_nullspace_executed
                == report.collector_contract.scalable_sparse_nullspace_executed
            && report.frozen_stage_distinct_endpoint_state_machine_executed
                == report
                    .collector_contract
                    .frozen_stage_distinct_endpoint_state_machine_executed
            && report.full_staged_collector_executed
                == report.collector_contract.full_staged_collector_executed
            && report.rr_jacobian_determinant_saturation_executed
            && !report.rr_parameterization_etale_equivalence_proved
            && !report.rr_bad_loci_negligible_or_ramified_fibers_handled
            && !report.fixed_cofactor_ppav_theorem_chain_externally_reviewed
            && !report.fixed_cofactor_hyperelliptic_realization_proved
            && report.mixed_cm_constant_cofactor_prime_class_verified
                == report
                    .mixed_cm_candidate
                    .constant_cofactor_prime_subgroup_verified
            && report.mixed_cm_principal_polarization_ideal_certificate_executed
                == report
                    .mixed_cm_candidate
                    .principal_polarization_ideal_certificate_executed
            && report.mixed_cm_rosati_compatible_integral_zi_action_proved
                == report
                    .mixed_cm_candidate
                    .rosati_compatible_integral_zi_action_proved
            && report.mixed_cm_absolute_simplicity_proved
                == report.mixed_cm_candidate.absolute_simplicity_proved
            && report.mixed_cm_hyperelliptic_realization_proved
                == report.mixed_cm_candidate.hyperelliptic_realization_proved
            && report.mixed_cm_hyperelliptic_realization_proved
                == report
                    .mixed_cm_candidate
                    .hyperelliptic_realization_ledger
                    .existential_hyperelliptic_realization_proved
            && report.mixed_cm_hyperelliptic_model_constructed
                == report.mixed_cm_candidate.hyperelliptic_model_constructed
            && report.mixed_cm_infinite_hard_prime_family_proved
                == report.mixed_cm_candidate.infinite_hard_prime_family_proved
            && report.explicit_f229_curve_model_enumerated
                == (report
                    .explicit_mixed_cm_curve
                    .complete_extension_point_counts_executed
                    && report
                        .explicit_mixed_cm_curve
                        .complete_affine_input_coverage_via_sign_orbits_verified)
            && report.explicit_f229_weil_polynomial_reconstructed
                == report.explicit_mixed_cm_curve.newton_identities_recomputed
            && report.explicit_f229_absolute_simplicity_proved
                == report.explicit_mixed_cm_curve.absolute_simplicity_proved
            && report.explicit_f229_constant_cofactor_prime_subgroup_verified
                == (report
                    .explicit_mixed_cm_curve
                    .prime_subgroup_order_primality_verified
                    && report
                        .explicit_mixed_cm_curve
                        .multiplication_by_cofactor_projects_onto_prime_subgroup)
            && report.explicit_f229_fixed_dlp_executed
                == report.explicit_mixed_cm_curve.fixed_dlp_executed
            && report.explicit_f229_infinite_hard_prime_family_proved
                == report
                    .explicit_mixed_cm_curve
                    .infinite_hard_prime_family_proved
            && report.v4_segre_candidate.schema_version == 1
            && report
                .v4_segre_candidate
                .exact_exponent_ledgers_recomputed
            && report
                .v4_segre_candidate
                .finite_quotient_algebra_executed
            && report
                .v4_segre_candidate
                .generalized_howe_geometry_is_prior_art
            && report.v4_segre_candidate.diem_target_algorithm_is_prior_art
            && report
                .v4_segre_candidate
                .low_degree_projection_exponent_is_candidate_synthesis
            && report.v4_segre_candidate.exponent_ledgers.len() == 2
            && report
                .v4_segre_candidate
                .finite_algebra_fixtures
                .len()
                == 2
            && report.v4_segre_candidate.gates.all_fail_closed()
            && report
                .v4_segre_candidate
                .exponent_ledgers
                .iter()
                .all(|ledger| ledger.gates.all_fail_closed())
            && report
                .v4_segre_candidate
                .finite_algebra_fixtures
                .iter()
                .all(|fixture| fixture.gates.all_fail_closed()
                    && !fixture.branch_and_infinity_normalization_checked)
            && report
                .v4_segre_candidate
                .fixed_source_dlp_and_point_fibre_fixture
                .recovered_log
                == 2_025
            && report
                .v4_segre_candidate
                .fixed_source_dlp_and_point_fibre_fixture
                .source_cantor_arithmetic_executed
            && report
                .v4_segre_candidate
                .fixed_source_dlp_and_point_fibre_fixture
                .source_bsgs_executed
            && report
                .v4_segre_candidate
                .fixed_source_dlp_and_point_fibre_fixture
                .quotient_point_fibres_enumerated
            && !report
                .v4_segre_candidate
                .fixed_source_dlp_and_point_fibre_fixture
                .arbitrary_degree_zero_divisor_transport_implemented
            && !report
                .v4_segre_candidate
                .fixed_source_dlp_and_point_fibre_fixture
                .target_normalization_executed
            && !report
                .v4_segre_candidate
                .fixed_source_dlp_and_point_fibre_fixture
                .target_jacobian_arithmetic_implemented
            && !report
                .v4_segre_candidate
                .fixed_source_dlp_and_point_fibre_fixture
                .acceptance_complete
            && !report.new_relation_or_linear_algebra_exponent_proved
            && !report.novel_algorithm_established
            && !report.goal_achieved,
        "successor audit crossed an open gate"
    );
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn successor_ledger_executes_controls_and_keeps_claims_closed() {
        let report = verify_subq_successor().unwrap();
        assert!(report.dimension_cap.hard_subgroup_requirement_rejected);
        assert_eq!(report.dimension_cap.weil_bound_exponent_cap, 3);
        assert_eq!(report.structured_linear_algebra_thresholds.len(), 2);
        assert_eq!(
            (
                report.structured_linear_algebra_thresholds[0]
                    .entropy_deficit_strict_upper_numerator,
                report.structured_linear_algebra_thresholds[0]
                    .entropy_deficit_strict_upper_denominator,
                report.structured_linear_algebra_thresholds[0].exact_solve_strict_upper_numerator,
                report.structured_linear_algebra_thresholds[0].exact_solve_strict_upper_denominator,
            ),
            (2, 3, 5, 3)
        );
        assert_eq!(
            (
                report.structured_linear_algebra_thresholds[1]
                    .entropy_deficit_strict_upper_numerator,
                report.structured_linear_algebra_thresholds[1]
                    .entropy_deficit_strict_upper_denominator,
                report.structured_linear_algebra_thresholds[1].exact_solve_strict_upper_numerator,
                report.structured_linear_algebra_thresholds[1].exact_solve_strict_upper_denominator,
            ),
            (3, 4, 7, 4)
        );
        assert_eq!(report.separating_shape_control.linear_form_attempts, 2);
        assert!(report.rabinowitsch_control.singular_root_excluded);
        assert!(report.word_size_rr_equations_compiled);
        assert!(report.arbitrary_precision_rr_equations_compiled);
        assert!(report.arbitrary_precision_rr_valid_curve_and_target_replayed);
        assert!(report.word_size_rr_jacobian_determinant_constructed);
        assert!(report.word_size_rr_saturation_equations_compiled);
        assert!(report.fixed_f169_determinant_filter_replayed);
        assert!(report.arbitrary_precision_rr_jacobian_determinant_constructed);
        assert!(report.arbitrary_precision_rr_saturation_equations_compiled);
        assert!(report.arbitrary_precision_rr_groebner_solve_executed);
        assert_eq!(report.big_rr_saturation_control.wide_modulus_bits, 133);
        assert_eq!(report.big_rr_saturation_control.wide_equation_count, 6);
        assert_eq!(
            report
                .big_rr_saturation_control
                .wide_jacobian_determinant_term_count,
            782
        );
        assert_eq!(
            report.big_rr_saturation_control.wide_system_sha256,
            "71843828f0984886e1a19c35cfb46ce74348e0c0254ca7bfb41567782f8e7da4"
        );
        assert_eq!(
            report
                .big_rr_saturation_control
                .wide_saturated_equation_count,
            7
        );
        assert!(
            report
                .big_rr_saturation_control
                .all_nonsingular_word_solutions_replay_saturation
        );
        assert!(
            report
                .big_rr_saturation_control
                .fixed_word_projection_direct_numeric_determinant_cross_check
        );
        assert!(
            !report
                .big_rr_saturation_control
                .fixed_word_projection_saturated_groebner_solve_executed
        );
        assert!(
            report
                .big_rr_saturation_control
                .arbitrary_precision_groebner_solve_executed
        );
        assert!(
            report
                .big_rr_saturation_control
                .wide_saturated_rational_enumeration_complete
        );
        assert!(
            !report
                .big_rr_saturation_control
                .wide_direct_saturated_groebner_solve_executed
        );
        assert!(report.answer_blind_collector_contract_executed);
        assert!(report.finite_answer_blind_shift_displacement_probe_executed);
        assert_eq!(
            report
                .shift_displacement_control
                .finite_probe
                .raw_cyclic_ordering_ranks
                .orderings_tested,
            86_400
        );
        assert_eq!(
            report
                .shift_displacement_control
                .finite_probe
                .raw_cyclic_ordering_ranks
                .sylvester_minimum_rank,
            5
        );
        assert!(
            report
                .shift_displacement_control
                .precommitted_treewidth_filter_no_go_recomputed
        );
        assert!(report
            .shift_displacement_control
            .precommitted_treewidth_filter_ledgers
            .iter()
            .all(|ledger| ledger.minimum_reoptimized_score_at_least_one
                && !ledger.strict_exponent_improvement_possible_in_model));
        assert_eq!(report.shift_displacement_control.schema_version, 2);
        assert!(
            report
                .shift_displacement_control
                .post_large_prime_graph_model_ledger_recomputed
        );
        assert_eq!(
            report
                .shift_displacement_control
                .post_large_prime_graph_ledgers[0]
                .raw_treewidth_lu_q_exponent_at_omega_two_numerator,
            61
        );
        assert_eq!(
            report
                .shift_displacement_control
                .post_large_prime_graph_ledgers[0]
                .stage_one_factor_base_support_arity,
            5
        );
        assert_eq!(
            report
                .shift_displacement_control
                .post_large_prime_graph_ledgers[1]
                .adaptive_localization_gamma_threshold_numerator,
            223
        );
        assert_eq!(
            report
                .shift_displacement_control
                .post_large_prime_graph_ledgers[1]
                .stage_one_factor_base_support_arity,
            7
        );
        assert!(report
            .shift_displacement_control
            .post_large_prime_graph_ledgers
            .iter()
            .all(|ledger| ledger.balanced_separator_fraction_numerator == 1
                && ledger.balanced_separator_fraction_denominator == 100
                && ledger.balanced_separator_union_bound_recomputed
                && !ledger.complete_bipartite_minor_claimed
                && ledger.terminal_support_survival_after_substitution_assumed
                && !ledger.actual_terminal_support_survival_proved
                && ledger
                    .theorem_scope
                    .contains("not lower bounds for all exact solvers")));
        assert!(
            !report
                .shift_displacement_control
                .actual_curve_conditional_terminal_min_entropy_proved
        );
        assert!(!report.square_root_displacement_certificate_constructed);
        assert!(report.mixed_cm_constant_cofactor_prime_class_verified);
        assert_eq!(report.mixed_cm_candidate.fixed_cofactor, 64);
        assert_eq!(
            report.mixed_cm_candidate.prime_subgroup_order,
            981_517_977_278_052_769
        );
        assert!(report.mixed_cm_principal_polarization_ideal_certificate_executed);
        assert!(report.mixed_cm_rosati_compatible_integral_zi_action_proved);
        assert!(report.mixed_cm_absolute_simplicity_proved);
        assert!(report.mixed_cm_hyperelliptic_realization_proved);
        assert_eq!(
            report
                .mixed_cm_candidate
                .polarization_certificate
                .different_generator_embedding_signs,
            [-1, 1, -1]
        );
        assert!(
            report
                .mixed_cm_candidate
                .polarization_certificate
                .principal_trace_pairing_unimodular
        );
        assert_eq!(
            report
                .mixed_cm_candidate
                .polarization_certificate
                .root_ratio_gcd_degrees,
            [0, 0, 0]
        );
        assert!(
            report
                .mixed_cm_candidate
                .hyperelliptic_realization_ledger
                .existential_hyperelliptic_realization_proved
        );
        assert!(
            !report
                .mixed_cm_candidate
                .hyperelliptic_realization_ledger
                .explicit_curve_equation_constructed
        );
        assert!(!report.mixed_cm_hyperelliptic_model_constructed);
        assert!(!report.mixed_cm_infinite_hard_prime_family_proved);
        assert!(report.explicit_f229_curve_model_enumerated);
        assert!(report.explicit_f229_weil_polynomial_reconstructed);
        assert!(report.explicit_f229_absolute_simplicity_proved);
        assert!(report.explicit_f229_constant_cofactor_prime_subgroup_verified);
        assert!(
            report
                .explicit_mixed_cm_curve
                .complete_extension_point_counts_executed
        );
        assert!(
            !report
                .explicit_mixed_cm_curve
                .every_affine_input_directly_enumerated
        );
        assert!(
            report
                .explicit_mixed_cm_curve
                .complete_affine_input_coverage_via_sign_orbits_verified
        );
        assert_eq!(
            report
                .explicit_mixed_cm_curve
                .point_count_controls
                .iter()
                .map(|control| control.affine_inputs_enumerated)
                .collect::<Vec<_>>(),
            [115, 26_221, 6_004_495]
        );
        assert!(report
            .explicit_mixed_cm_curve
            .point_count_controls
            .iter()
            .all(
                |control| control.minus_one_square_via_base_embedding_verified
                    && control.sign_orbit_reduction_verified,
            ));
        assert_eq!(
            report.explicit_mixed_cm_curve.enumeration_remaining_budget,
            6_907_510
        );
        assert_eq!(report.explicit_mixed_cm_curve.point_count_worker_threads, 4);
        assert_eq!(report.explicit_mixed_cm_curve.characteristic, 229);
        assert_eq!(
            report.explicit_mixed_cm_curve.weil_polynomial_descending,
            [1, -12, 235, -2_760, 53_815, -629_292, 12_008_989]
        );
        assert_eq!(
            report.explicit_mixed_cm_curve.rational_group_order,
            11_430_976
        );
        assert_eq!(report.explicit_mixed_cm_curve.prime_subgroup_order, 178_609);
        assert_eq!(
            report
                .explicit_mixed_cm_curve
                .root_ratio_candidate_orders
                .len(),
            72
        );
        assert!(report
            .explicit_mixed_cm_curve
            .root_ratio_squarefree_witness_primes
            .iter()
            .all(|&prime| prime == 1_009));
        assert!(!report.explicit_f229_fixed_dlp_executed);
        assert!(!report.explicit_f229_infinite_hard_prime_family_proved);
        assert!(
            !report
                .explicit_mixed_cm_curve
                .exponent_improvement_established
        );
        assert_eq!(report.v4_segre_candidate.schema_version, 1);
        assert_eq!(report.v4_segre_candidate.exponent_ledgers.len(), 2);
        assert_eq!(
            report.v4_segre_candidate.exponent_ledgers[0].complete_target_dlp_q_exponent,
            exact_fraction(4, 5)
        );
        assert_eq!(
            report.v4_segre_candidate.exponent_ledgers[0].q_exponent_gain,
            exact_fraction(1, 30)
        );
        assert_eq!(
            report.v4_segre_candidate.exponent_ledgers[1].complete_target_dlp_q_exponent,
            exact_fraction(5, 6)
        );
        assert_eq!(
            report.v4_segre_candidate.exponent_ledgers[1].q_exponent_gain,
            exact_fraction(1, 24)
        );
        assert!(report
            .v4_segre_candidate
            .finite_algebra_fixtures
            .iter()
            .all(|fixture| !fixture.branch_and_infinity_normalization_checked));
        let fixed_v4 = &report
            .v4_segre_candidate
            .fixed_source_dlp_and_point_fibre_fixture;
        assert_eq!(fixed_v4.source_field_size, 121);
        assert_eq!(fixed_v4.recovered_log, 2_025);
        assert!(fixed_v4.source_cantor_arithmetic_executed);
        assert!(fixed_v4.source_bsgs_executed);
        assert!(fixed_v4.quotient_point_fibres_enumerated);
        assert!(fixed_v4.transport_support_frobenius_invariant);
        assert!(!fixed_v4.arbitrary_degree_zero_divisor_transport_implemented);
        assert!(!fixed_v4.target_normalization_executed);
        assert!(!fixed_v4.target_jacobian_arithmetic_implemented);
        assert!(!fixed_v4.diem_relation_generation_executed);
        assert!(!fixed_v4.diem_sparse_linear_algebra_executed);
        assert!(!fixed_v4.diem_individual_logarithm_executed);
        assert!(!fixed_v4.acceptance_complete);
        assert!(report.v4_segre_candidate.gates.all_fail_closed());
        assert!(!report.scalable_sparse_nullspace_executed);
        assert!(!report.frozen_stage_distinct_endpoint_state_machine_executed);
        assert!(!report.full_staged_collector_executed);
        assert!(report.rr_jacobian_determinant_saturation_executed);
        assert!(report.rr_compiler_control.legacy_f169_compiler_matches);
        assert!(!report.rr_bad_loci_negligible_or_ramified_fibers_handled);
        assert!(!report.novel_algorithm_established);
        assert!(!report.goal_achieved);
        assert_eq!(verify_subq_successor().unwrap(), report);
    }
}

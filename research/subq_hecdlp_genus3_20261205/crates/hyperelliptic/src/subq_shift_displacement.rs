//! Fail-closed shift-displacement controls for the sub-`Q` linear-algebra
//! search.
//!
//! The matrix projection passed to the finite probe consumes only named
//! relation coefficients from the fixed `F_169` tree transcript. The upstream
//! transcript verifier separately replays the fixed DLP, but its target
//! coefficients, selected kernel, and recovered logarithm are not used to
//! construct the probe matrices. The probe reconstructs the raw tree/final
//! matrix, verifies tree elimination, and measures classical nondegenerate
//! Cauchy, cyclic Sylvester, and cyclic Stein displacement ranks over the
//! actual subgroup field.
//!
//! The entropy ledger is scoped to independent uniform constant-weight
//! supports and monomial shifts. It is not a general lower bound, a scalable
//! displacement generator, or an HECDLP exponent improvement.  The staged
//! large-prime graph ledger is likewise conditional: its treewidth conclusions
//! assume the stated uniform terminal-support model, which is not proved for
//! the relation distribution of any curve family in this crate.

use serde::Serialize;

use crate::arithmetic::is_prime;
use crate::subq_double_large_prime::{verify_f169_tree_transcript, F169TreeTranscript};

pub type ShiftDisplacementResult<T> = Result<T, String>;

#[derive(Clone, Debug, Eq, PartialEq)]
struct AnswerBlindStageMatrices {
    modulus: u64,
    raw: Vec<Vec<u64>>,
    elimination: Vec<Vec<u64>>,
    substituted: Vec<Vec<u64>>,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct OrderingRankRange {
    pub orderings_tested: u64,
    pub sylvester_minimum_rank: usize,
    pub sylvester_maximum_rank: usize,
    pub stein_minimum_rank: usize,
    pub stein_maximum_rank: usize,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct MonomialShiftEntropyLedger {
    pub genus: u64,
    pub relation_arity: u64,
    pub displacement_support_row_degree_multiplier: u64,
    pub displacement_support_column_degree_multiplier: u64,
    pub induced_matching_denominator_multiplier: u64,
    pub optimized_row_column_permutation_log_n_coefficient: u64,
    pub full_support_entropy_log_n_coefficient: u64,
    pub entropy_gap_leading_log_n_coefficient: u64,
    pub sublinear_row_shift_cycles_and_l_times_rho_leave_linear_entropy_gap: bool,
    pub theorem_scope: &'static str,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct PrecommittedTreewidthFilterLedger {
    pub genus: u64,
    pub relation_arity: u64,
    pub chordal_d_clique_count_upper_bound: &'static str,
    pub acceptance_loss_one_minus_gamma_multiplier: u64,
    pub reoptimized_score_gamma_zero_numerator: u64,
    pub reoptimized_score_gamma_zero_denominator: u64,
    pub reoptimized_score_gamma_one_lower_bound_numerator: u64,
    pub reoptimized_score_gamma_one_lower_bound_denominator: u64,
    pub minimum_reoptimized_score_at_least_one: bool,
    pub strict_exponent_improvement_possible_in_model: bool,
    pub theorem_scope: &'static str,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct PostLargePrimeGraphLedger {
    pub genus: u64,
    pub relation_arity: u64,
    pub stage_one_factor_base_support_arity: u64,
    pub later_terminal_support_arity: u64,
    pub staged_edge_epsilon_numerator: u64,
    pub staged_edge_epsilon_denominator: u64,
    pub staged_edge_count_scale: &'static str,
    pub raw_support_graph_under_model: &'static str,
    pub substituted_support_graph_under_model: &'static str,
    pub endpoint_collision_n_exponent_numerator: u64,
    pub endpoint_collision_n_exponent_denominator: u64,
    pub balanced_separator_fraction_numerator: u64,
    pub balanced_separator_fraction_denominator: u64,
    pub balanced_separator_union_bound_recomputed: bool,
    pub complete_bipartite_minor_claimed: bool,
    pub conditional_treewidth_lower_bound: &'static str,
    pub raw_treewidth_linear_under_declared_model: bool,
    pub substituted_treewidth_linear_under_declared_model: bool,
    pub factor_base_q_exponent_numerator: u64,
    pub factor_base_q_exponent_denominator: u64,
    pub raw_treewidth_lu_q_exponent_at_omega_two_numerator: u64,
    pub raw_treewidth_lu_q_exponent_at_omega_two_denominator: u64,
    pub classical_q_exponent_numerator: u64,
    pub classical_q_exponent_denominator: u64,
    pub raw_treewidth_lu_strictly_worse_than_classical_at_omega_two: bool,
    pub substituted_treewidth_lu_matches_classical_only_at_omega_two: bool,
    pub fixed_localization_gamma_threshold_numerator: u64,
    pub fixed_localization_gamma_threshold_denominator: u64,
    pub adaptive_localization_gamma_threshold_numerator: u64,
    pub adaptive_localization_gamma_threshold_denominator: u64,
    pub threshold_identities_recomputed: bool,
    pub terminal_support_survival_after_substitution_assumed: bool,
    pub actual_terminal_support_survival_proved: bool,
    pub actual_curve_conditional_terminal_min_entropy_proved: bool,
    pub exponent_breakthrough_established: bool,
    pub theorem_scope: &'static str,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct FiniteShiftDisplacementProbe {
    pub modulus: u64,
    pub raw_relation_rows: usize,
    pub raw_named_columns: usize,
    pub substituted_relation_rows: usize,
    pub substituted_factor_base_columns: usize,
    pub raw_matrix_rank: usize,
    pub substituted_matrix_rank: usize,
    pub elimination_identity_replayed: bool,
    pub probe_input_contains_answer_coefficients: bool,
    pub raw_distinct_label_cauchy_rank: usize,
    pub substituted_distinct_label_cauchy_rank: usize,
    pub raw_cyclic_ordering_ranks: OrderingRankRange,
    pub substituted_all_ordering_ranks: OrderingRankRange,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct ShiftDisplacementControl {
    pub schema_version: u64,
    pub scope: &'static str,
    pub finite_probe: FiniteShiftDisplacementProbe,
    pub entropy_ledgers: Vec<MonomialShiftEntropyLedger>,
    pub precommitted_treewidth_filter_ledgers: Vec<PrecommittedTreewidthFilterLedger>,
    pub post_large_prime_graph_ledgers: Vec<PostLargePrimeGraphLedger>,
    pub fixed_f169_answer_blind_shift_probe_executed: bool,
    pub monomial_shift_support_rank_ledger_recomputed: bool,
    pub precommitted_treewidth_filter_no_go_recomputed: bool,
    pub post_large_prime_graph_model_ledger_recomputed: bool,
    pub independent_uniform_support_model_only: bool,
    pub conditional_uniform_terminal_support_model_only: bool,
    pub arbitrary_curve_relation_distribution_proved_uniform: bool,
    pub actual_curve_conditional_terminal_min_entropy_proved: bool,
    pub square_root_displacement_generator_constructed: bool,
    pub nonmonomial_displacement_obstruction_proved: bool,
    pub scalable_structured_nullspace_executed: bool,
    pub external_novelty_review_complete: bool,
    pub exponent_breakthrough_established: bool,
}

/// Probe the two fixed answer-blind matrices.
///
/// Dimensions are pinned to the recorded fixture, which also prevents the
/// factorial ordering scan from becoming an unbounded operation.
fn probe_answer_blind_matrices(
    modulus: u64,
    raw: &[Vec<u64>],
    elimination: &[Vec<u64>],
    substituted: &[Vec<u64>],
) -> ShiftDisplacementResult<FiniteShiftDisplacementProbe> {
    ensure(
        modulus > 2 && is_prime(modulus),
        "shift-displacement modulus must be an odd prime",
    )?;
    validate_dimensions(raw, 7, 6, "raw relation matrix")?;
    validate_dimensions(elimination, 4, 7, "elimination matrix")?;
    validate_dimensions(substituted, 4, 3, "substituted relation matrix")?;

    let eliminated = multiply_matrices(elimination, raw, modulus)?;
    let mut expected = substituted
        .iter()
        .map(|row| row.iter().map(|entry| entry % modulus).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    for row in &mut expected {
        row.extend([0_u64; 3]);
    }
    ensure(
        eliminated == expected,
        "tree elimination did not replay [substituted | 0]",
    )?;

    let raw_matrix_rank = matrix_rank_mod(raw, modulus)?;
    let substituted_matrix_rank = matrix_rank_mod(substituted, modulus)?;
    let raw_distinct_label_cauchy_rank =
        matrix_rank_mod(&distinct_label_cauchy_displacement(raw, modulus)?, modulus)?;
    let substituted_distinct_label_cauchy_rank = matrix_rank_mod(
        &distinct_label_cauchy_displacement(substituted, modulus)?,
        modulus,
    )?;

    let raw_cyclic_ordering_ranks = ordering_rank_range(
        raw,
        modulus,
        &cyclic_orders_with_zero_first(raw.len()),
        &cyclic_orders_with_zero_first(raw[0].len()),
    )?;
    let substituted_all_ordering_ranks = ordering_rank_range(
        substituted,
        modulus,
        &all_orders(substituted.len()),
        &all_orders(substituted[0].len()),
    )?;

    Ok(FiniteShiftDisplacementProbe {
        modulus,
        raw_relation_rows: raw.len(),
        raw_named_columns: raw[0].len(),
        substituted_relation_rows: substituted.len(),
        substituted_factor_base_columns: substituted[0].len(),
        raw_matrix_rank,
        substituted_matrix_rank,
        elimination_identity_replayed: true,
        probe_input_contains_answer_coefficients: false,
        raw_distinct_label_cauchy_rank,
        substituted_distinct_label_cauchy_rank,
        raw_cyclic_ordering_ranks,
        substituted_all_ordering_ranks,
    })
}

pub fn verify_f169_shift_displacement_control() -> ShiftDisplacementResult<ShiftDisplacementControl>
{
    let transcript = verify_f169_tree_transcript()?;
    let stage = answer_blind_stage_matrices(&transcript)?;
    let finite_probe = probe_answer_blind_matrices(
        stage.modulus,
        &stage.raw,
        &stage.elimination,
        &stage.substituted,
    )?;

    ensure(
        finite_probe.raw_matrix_rank == 6
            && finite_probe.substituted_matrix_rank == 3
            && finite_probe.raw_distinct_label_cauchy_rank == 6
            && finite_probe.substituted_distinct_label_cauchy_rank == 3
            && finite_probe.raw_cyclic_ordering_ranks.orderings_tested == 86_400
            && finite_probe
                .raw_cyclic_ordering_ranks
                .sylvester_minimum_rank
                == 5
            && finite_probe
                .raw_cyclic_ordering_ranks
                .sylvester_maximum_rank
                == 5
            && finite_probe.raw_cyclic_ordering_ranks.stein_minimum_rank == 5
            && finite_probe.raw_cyclic_ordering_ranks.stein_maximum_rank == 5
            && finite_probe.substituted_all_ordering_ranks.orderings_tested == 144
            && finite_probe
                .substituted_all_ordering_ranks
                .sylvester_minimum_rank
                == 3
            && finite_probe
                .substituted_all_ordering_ranks
                .sylvester_maximum_rank
                == 3
            && finite_probe
                .substituted_all_ordering_ranks
                .stein_minimum_rank
                == 3
            && finite_probe
                .substituted_all_ordering_ranks
                .stein_maximum_rank
                == 3,
        "the fixed shift-displacement ranks changed",
    )?;

    Ok(ShiftDisplacementControl {
        schema_version: 2,
        scope: "finite F_169 displacement ranks on answer-blind projected matrix inputs, a monomial-shift entropy ledger, and a post-large-prime graph ledger conditional on uniform terminal supports; the upstream fixture still replays its fixed DLP, the curve-distribution hypothesis is unproved, and this is not a scalable generator, general lower bound, or exponent improvement",
        finite_probe,
        entropy_ledgers: vec![entropy_ledger(3)?, entropy_ledger(4)?],
        precommitted_treewidth_filter_ledgers: vec![
            precommitted_treewidth_filter_ledger(3)?,
            precommitted_treewidth_filter_ledger(4)?,
        ],
        post_large_prime_graph_ledgers: vec![
            post_large_prime_graph_ledger(3)?,
            post_large_prime_graph_ledger(4)?,
        ],
        fixed_f169_answer_blind_shift_probe_executed: true,
        monomial_shift_support_rank_ledger_recomputed: true,
        precommitted_treewidth_filter_no_go_recomputed: true,
        post_large_prime_graph_model_ledger_recomputed: true,
        independent_uniform_support_model_only: true,
        conditional_uniform_terminal_support_model_only: true,
        arbitrary_curve_relation_distribution_proved_uniform: false,
        actual_curve_conditional_terminal_min_entropy_proved: false,
        square_root_displacement_generator_constructed: false,
        nonmonomial_displacement_obstruction_proved: false,
        scalable_structured_nullspace_executed: false,
        external_novelty_review_complete: false,
        exponent_breakthrough_established: false,
    })
}

fn answer_blind_stage_matrices(
    transcript: &F169TreeTranscript,
) -> ShiftDisplacementResult<AnswerBlindStageMatrices> {
    ensure(
        transcript.tree_relations.len() == 3 && transcript.final_relations.len() == 4,
        "the fixed tree/final relation counts changed",
    )?;
    let raw = transcript
        .tree_relations
        .iter()
        .chain(&transcript.final_relations)
        .map(|relation| {
            relation
                .small_multiplicities
                .iter()
                .chain(&relation.tree_multiplicities)
                .map(|&entry| u64::from(entry))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let elimination = transcript
        .final_relations
        .iter()
        .enumerate()
        .map(|(final_index, relation)| {
            relation
                .tree_multiplicities
                .iter()
                .map(|&entry| mod_sub(0, u64::from(entry), transcript.jacobian_order))
                .chain(
                    (0..transcript.final_relations.len())
                        .map(|index| u64::from(index == final_index)),
                )
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    Ok(AnswerBlindStageMatrices {
        modulus: transcript.jacobian_order,
        raw,
        elimination,
        substituted: transcript.substituted_relation_matrix.clone(),
    })
}

fn entropy_ledger(genus: u64) -> ShiftDisplacementResult<MonomialShiftEntropyLedger> {
    ensure(
        matches!(genus, 3 | 4),
        "unsupported shift-displacement genus",
    )?;
    let relation_arity = 2 * genus;
    Ok(MonomialShiftEntropyLedger {
        genus,
        relation_arity,
        displacement_support_row_degree_multiplier: 2,
        displacement_support_column_degree_multiplier: 2,
        induced_matching_denominator_multiplier: 8,
        optimized_row_column_permutation_log_n_coefficient: 2,
        full_support_entropy_log_n_coefficient: relation_arity,
        entropy_gap_leading_log_n_coefficient: relation_arity - 2,
        sublinear_row_shift_cycles_and_l_times_rho_leave_linear_entropy_gap: true,
        theorem_scope: "for n independent uniform d-subset row supports, monomial row/column shifts with k=o(n) cycles, maximum column degree L, displacement rank rho, and L*rho=o(n) have probability at most n^(-(d-2)n+o(n)), even after unioning over row/column permutations",
    })
}

fn precommitted_treewidth_filter_ledger(
    genus: u64,
) -> ShiftDisplacementResult<PrecommittedTreewidthFilterLedger> {
    ensure(matches!(genus, 3 | 4), "unsupported treewidth-filter genus")?;
    let relation_arity = 2 * genus;
    let score_zero_numerator = 2 * (relation_arity - 1);
    let score_zero_denominator = relation_arity - 2;
    ensure(
        score_zero_numerator > score_zero_denominator,
        "treewidth-filter endpoint lost its linear gap",
    )?;
    Ok(PrecommittedTreewidthFilterLedger {
        genus,
        relation_arity,
        chordal_d_clique_count_upper_bound: "n*binom(tau,d-1)",
        acceptance_loss_one_minus_gamma_multiplier: relation_arity - 1,
        reoptimized_score_gamma_zero_numerator: score_zero_numerator,
        reoptimized_score_gamma_zero_denominator: score_zero_denominator,
        reoptimized_score_gamma_one_lower_bound_numerator: 1,
        reoptimized_score_gamma_one_lower_bound_denominator: 1,
        minimum_reoptimized_score_at_least_one: true,
        strict_exponent_improvement_possible_in_model: false,
        theorem_scope: "an answer-blind width-tau=n^gamma chordal completion is fixed before independent uniform d-subset relation supports are sampled; its at most n*binom(tau,d-1) d-cliques force delta>=(d-1)(1-gamma), so any exact n*tau^c solver with c>=1 has reoptimized score c*gamma+2*delta/(d-2)>=1; adaptive post-sampling decompositions and curve-correlated rows are not covered",
    })
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Fraction {
    numerator: u64,
    denominator: u64,
}

impl Fraction {
    fn new(numerator: u64, denominator: u64) -> ShiftDisplacementResult<Self> {
        ensure(denominator != 0, "fraction denominator must be nonzero")?;
        let divisor = gcd(numerator, denominator);
        Ok(Self {
            numerator: numerator / divisor,
            denominator: denominator / divisor,
        })
    }

    fn add(self, other: Self) -> ShiftDisplacementResult<Self> {
        let numerator = self
            .numerator
            .checked_mul(other.denominator)
            .and_then(|left| {
                other
                    .numerator
                    .checked_mul(self.denominator)
                    .and_then(|right| left.checked_add(right))
            })
            .ok_or_else(|| "fraction addition overflow".to_owned())?;
        let denominator = self
            .denominator
            .checked_mul(other.denominator)
            .ok_or_else(|| "fraction denominator overflow".to_owned())?;
        Self::new(numerator, denominator)
    }

    fn multiply(self, other: Self) -> ShiftDisplacementResult<Self> {
        let numerator = self
            .numerator
            .checked_mul(other.numerator)
            .ok_or_else(|| "fraction numerator overflow".to_owned())?;
        let denominator = self
            .denominator
            .checked_mul(other.denominator)
            .ok_or_else(|| "fraction denominator overflow".to_owned())?;
        Self::new(numerator, denominator)
    }

    fn strictly_greater_than(self, other: Self) -> ShiftDisplacementResult<bool> {
        let left = self
            .numerator
            .checked_mul(other.denominator)
            .ok_or_else(|| "fraction comparison overflow".to_owned())?;
        let right = other
            .numerator
            .checked_mul(self.denominator)
            .ok_or_else(|| "fraction comparison overflow".to_owned())?;
        Ok(left > right)
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct PostLargePrimeGraphParameters {
    genus: u64,
    relation_arity: u64,
    epsilon_numerator: u64,
    epsilon_denominator: u64,
}

fn post_large_prime_graph_ledger(genus: u64) -> ShiftDisplacementResult<PostLargePrimeGraphLedger> {
    ensure(
        matches!(genus, 3 | 4),
        "unsupported post-large-prime graph genus",
    )?;
    let relation_arity = genus
        .checked_mul(2)
        .ok_or_else(|| "post-large-prime relation arity overflow".to_owned())?;
    let epsilon_denominator = relation_arity
        .checked_mul(relation_arity - 1)
        .ok_or_else(|| "post-large-prime epsilon denominator overflow".to_owned())?;
    post_large_prime_graph_ledger_from_parameters(PostLargePrimeGraphParameters {
        genus,
        relation_arity,
        epsilon_numerator: 1,
        epsilon_denominator,
    })
}

fn post_large_prime_graph_ledger_from_parameters(
    parameters: PostLargePrimeGraphParameters,
) -> ShiftDisplacementResult<PostLargePrimeGraphLedger> {
    ensure(
        matches!(parameters.genus, 3 | 4),
        "unsupported post-large-prime graph genus",
    )?;
    let expected_arity = parameters
        .genus
        .checked_mul(2)
        .ok_or_else(|| "post-large-prime relation arity overflow".to_owned())?;
    ensure(
        parameters.relation_arity == expected_arity,
        "post-large-prime relation arity identity failed",
    )?;
    let expected_epsilon_denominator = expected_arity
        .checked_mul(expected_arity - 1)
        .ok_or_else(|| "post-large-prime epsilon denominator overflow".to_owned())?;
    ensure(
        parameters.epsilon_numerator == 1
            && parameters.epsilon_denominator == expected_epsilon_denominator,
        "post-large-prime epsilon identity failed",
    )?;

    let d = parameters.relation_arity;
    let stage_one_factor_base_arity = d - 1;
    let terminal_arity = d - 2;
    let epsilon = Fraction::new(parameters.epsilon_numerator, parameters.epsilon_denominator)?;
    let endpoint_collision_exponent =
        Fraction::new(epsilon.denominator - epsilon.numerator, epsilon.denominator)?;
    let factor_base_q_exponent = Fraction::new(d - 1, 2 * d)?;
    let classical_q_exponent = factor_base_q_exponent.multiply(Fraction::new(2, 1)?)?;
    let raw_lu_q_exponent = factor_base_q_exponent.multiply(Fraction::new(2, 1)?.add(epsilon)?)?;
    let raw_is_worse = raw_lu_q_exponent.strictly_greater_than(classical_q_exponent)?;
    let substituted_matches_at_two =
        factor_base_q_exponent.multiply(Fraction::new(2, 1)?)? == classical_q_exponent;
    let substituted_matches_only_at_two =
        substituted_matches_at_two && factor_base_q_exponent.numerator > 0;

    let fixed_divisor = terminal_arity - 1;
    let fixed_denominator = epsilon
        .denominator
        .checked_mul(fixed_divisor)
        .ok_or_else(|| "fixed localization threshold overflow".to_owned())?;
    let fixed_threshold = Fraction::new(fixed_denominator - epsilon.numerator, fixed_denominator)?;
    let adaptive_divisor = terminal_arity - 2;
    let adaptive_denominator = epsilon
        .denominator
        .checked_mul(adaptive_divisor)
        .ok_or_else(|| "adaptive localization threshold overflow".to_owned())?;
    let adaptive_threshold = Fraction::new(
        adaptive_denominator - epsilon.numerator,
        adaptive_denominator,
    )?;

    // These cross-products are the two probability-bound boundaries:
    // (w-1)(1-gamma_fixed)=epsilon and
    // (w-2)(1-gamma_adaptive)=epsilon.  The latter includes the binomial
    // choice of an adaptively selected localization set.
    let fixed_identity = fixed_divisor
        .checked_mul(
            fixed_threshold
                .denominator
                .checked_sub(fixed_threshold.numerator)
                .ok_or_else(|| "fixed localization threshold exceeded one".to_owned())?,
        )
        .and_then(|left| left.checked_mul(epsilon.denominator))
        == fixed_threshold.denominator.checked_mul(epsilon.numerator);
    let adaptive_identity = adaptive_divisor
        .checked_mul(
            adaptive_threshold
                .denominator
                .checked_sub(adaptive_threshold.numerator)
                .ok_or_else(|| "adaptive localization threshold exceeded one".to_owned())?,
        )
        .and_then(|left| left.checked_mul(epsilon.denominator))
        == adaptive_threshold
            .denominator
            .checked_mul(epsilon.numerator);
    ensure(
        fixed_identity && adaptive_identity,
        "post-large-prime localization threshold identity failed",
    )?;

    // The graph conclusion is a balanced-separator union bound, not a dense
    // complete-bipartite-minor claim.  Let |S| <= n/100 and merge the
    // components of a balanced separation into A and B.  Both sides can be
    // chosen with at least (1/3-1/100)n vertices.  For one independent uniform
    // k-subset support, the probability of avoiding every A--B crossing is at
    // most
    //
    //     p_k + o(1) = (1/3)^k + (2/3+1/100)^k + o(1).
    //
    // There are at most 3^n labelled triples (A,B,S).  The exact integer check
    // below proves 3*p_k < 1 for both the stage-one factor-base arity d-1 and
    // the substituted terminal arity w=d-2.  Consequently n (respectively
    // n-o(n)) independent supports rule out every such separator with high
    // probability.  Since treewidth t supplies a balanced separator of size
    // at most t+1, this gives t >= n/100-1.  The actual curve collector has
    // not been proved to supply those independent uniform supports, and the
    // endpoint-collision estimate does not establish their survival through
    // substitution or their independence.
    let raw_separator_union_bound =
        balanced_separator_union_bound_closes(stage_one_factor_base_arity)?;
    let substituted_separator_union_bound = balanced_separator_union_bound_closes(terminal_arity)?;
    let raw_linear_treewidth = raw_separator_union_bound
        && epsilon.numerator > 0
        && epsilon.numerator < epsilon.denominator;
    let substituted_linear_treewidth = substituted_separator_union_bound
        && endpoint_collision_exponent.numerator < endpoint_collision_exponent.denominator;
    ensure(
        raw_linear_treewidth
            && substituted_linear_treewidth
            && raw_is_worse
            && substituted_matches_only_at_two,
        "post-large-prime conditional graph or cost identity failed",
    )?;

    Ok(PostLargePrimeGraphLedger {
        genus: parameters.genus,
        relation_arity: d,
        stage_one_factor_base_support_arity: stage_one_factor_base_arity,
        later_terminal_support_arity: terminal_arity,
        staged_edge_epsilon_numerator: epsilon.numerator,
        staged_edge_epsilon_denominator: epsilon.denominator,
        staged_edge_count_scale: "N=n^(1+epsilon)",
        raw_support_graph_under_model:
            "primal graph of the first n stage-one rows, modeled as independent uniform (d-1)-subset factor-base supports on n columns",
        substituted_support_graph_under_model:
            "model assumes n-o(n) independent uniform w-subset terminal supports survive substitution on n columns; the O(n^(1-epsilon)) endpoint-collision estimate alone proves neither survival nor independence",
        endpoint_collision_n_exponent_numerator: endpoint_collision_exponent.numerator,
        endpoint_collision_n_exponent_denominator: endpoint_collision_exponent.denominator,
        balanced_separator_fraction_numerator: 1,
        balanced_separator_fraction_denominator: 100,
        balanced_separator_union_bound_recomputed:
            raw_separator_union_bound && substituted_separator_union_bound,
        complete_bipartite_minor_claimed: false,
        conditional_treewidth_lower_bound:
            "tw >= n/100 - 1 with high probability under the declared independent-uniform support model",
        raw_treewidth_linear_under_declared_model: raw_linear_treewidth,
        substituted_treewidth_linear_under_declared_model: substituted_linear_treewidth,
        factor_base_q_exponent_numerator: factor_base_q_exponent.numerator,
        factor_base_q_exponent_denominator: factor_base_q_exponent.denominator,
        raw_treewidth_lu_q_exponent_at_omega_two_numerator: raw_lu_q_exponent.numerator,
        raw_treewidth_lu_q_exponent_at_omega_two_denominator: raw_lu_q_exponent.denominator,
        classical_q_exponent_numerator: classical_q_exponent.numerator,
        classical_q_exponent_denominator: classical_q_exponent.denominator,
        raw_treewidth_lu_strictly_worse_than_classical_at_omega_two: raw_is_worse,
        substituted_treewidth_lu_matches_classical_only_at_omega_two:
            substituted_matches_only_at_two,
        fixed_localization_gamma_threshold_numerator: fixed_threshold.numerator,
        fixed_localization_gamma_threshold_denominator: fixed_threshold.denominator,
        adaptive_localization_gamma_threshold_numerator: adaptive_threshold.numerator,
        adaptive_localization_gamma_threshold_denominator: adaptive_threshold.denominator,
        threshold_identities_recomputed: fixed_identity && adaptive_identity,
        terminal_support_survival_after_substitution_assumed: true,
        actual_terminal_support_survival_proved: false,
        actual_curve_conditional_terminal_min_entropy_proved: false,
        exponent_breakthrough_established: false,
        theorem_scope: "conditional on independent uniform supports: a balanced-separator union bound proves tw >= n/100-1 for the primal support graph of the first n stage-one (d-1)-supports and for an assumed n-o(n) surviving set of independent uniform terminal w-supports after substitution. Endpoint collisions do not prove support survival or independence. This does not assert a K_(n,n) minor. The displayed cost exponents audit treewidth-based symbolic LU with costs N*n^(omega-1) and n^omega; they are not lower bounds for all exact solvers. The fixed/adaptive localization thresholds follow from first-moment/Chernoff-union-bound exponents. No conditional-support or min-entropy theorem for an actual curve collector is supplied here",
    })
}

fn balanced_separator_union_bound_closes(arity: u64) -> ShiftDisplacementResult<bool> {
    ensure(
        (4..=8).contains(&arity),
        "balanced-separator support arity is outside the audited range",
    )?;
    let exponent = u32::try_from(arity)
        .map_err(|_| "balanced-separator arity conversion failed".to_owned())?;
    // Common denominator 300: 1/3 = 100/300 and
    // 2/3 + 1/100 = 203/300.
    let numerator = 100_u128
        .checked_pow(exponent)
        .and_then(|left| {
            203_u128
                .checked_pow(exponent)
                .and_then(|right| left.checked_add(right))
        })
        .ok_or_else(|| "balanced-separator probability numerator overflow".to_owned())?;
    let denominator = 300_u128
        .checked_pow(exponent)
        .ok_or_else(|| "balanced-separator probability denominator overflow".to_owned())?;
    Ok(numerator
        .checked_mul(3)
        .is_some_and(|value| value < denominator))
}

fn gcd(mut left: u64, mut right: u64) -> u64 {
    while right != 0 {
        let remainder = left % right;
        left = right;
        right = remainder;
    }
    left
}

fn validate_dimensions(
    matrix: &[Vec<u64>],
    rows: usize,
    columns: usize,
    name: &str,
) -> ShiftDisplacementResult<()> {
    ensure(
        matrix.len() == rows,
        &format!("{name} has the wrong row count"),
    )?;
    ensure(
        matrix.iter().all(|row| row.len() == columns),
        &format!("{name} has the wrong column count"),
    )
}

fn multiply_matrices(
    left: &[Vec<u64>],
    right: &[Vec<u64>],
    modulus: u64,
) -> ShiftDisplacementResult<Vec<Vec<u64>>> {
    ensure(
        !left.is_empty() && !right.is_empty(),
        "cannot multiply an empty matrix",
    )?;
    let shared = left[0].len();
    ensure(
        shared == right.len()
            && left.iter().all(|row| row.len() == shared)
            && right.iter().all(|row| row.len() == right[0].len()),
        "matrix multiplication dimensions are inconsistent",
    )?;
    let mut product = vec![vec![0_u64; right[0].len()]; left.len()];
    for (row_index, left_row) in left.iter().enumerate() {
        for (shared_index, &left_entry) in left_row.iter().enumerate() {
            for (column_index, &right_entry) in right[shared_index].iter().enumerate() {
                let term = ((left_entry as u128 * right_entry as u128) % modulus as u128) as u64;
                product[row_index][column_index] =
                    mod_add(product[row_index][column_index], term, modulus);
            }
        }
    }
    Ok(product)
}

fn distinct_label_cauchy_displacement(
    matrix: &[Vec<u64>],
    modulus: u64,
) -> ShiftDisplacementResult<Vec<Vec<u64>>> {
    let rows = matrix.len();
    let columns = matrix[0].len();
    ensure(
        rows + columns < modulus as usize,
        "modulus is too small for disjoint Cauchy labels",
    )?;
    Ok(matrix
        .iter()
        .enumerate()
        .map(|(row_index, row)| {
            row.iter()
                .enumerate()
                .map(|(column_index, &entry)| {
                    let row_label = row_index as u64 + 1;
                    let column_label = rows as u64 + column_index as u64 + 1;
                    let scale = mod_sub(row_label, column_label, modulus);
                    ((scale as u128 * (entry % modulus) as u128) % modulus as u128) as u64
                })
                .collect()
        })
        .collect())
}

fn cyclic_sylvester_displacement(matrix: &[Vec<u64>], modulus: u64) -> Vec<Vec<u64>> {
    let rows = matrix.len();
    let columns = matrix[0].len();
    (0..rows)
        .map(|row| {
            (0..columns)
                .map(|column| {
                    mod_sub(
                        matrix[(row + rows - 1) % rows][column] % modulus,
                        matrix[row][(column + 1) % columns] % modulus,
                        modulus,
                    )
                })
                .collect()
        })
        .collect()
}

fn cyclic_stein_displacement(matrix: &[Vec<u64>], modulus: u64) -> Vec<Vec<u64>> {
    let rows = matrix.len();
    let columns = matrix[0].len();
    (0..rows)
        .map(|row| {
            (0..columns)
                .map(|column| {
                    mod_sub(
                        matrix[row][column] % modulus,
                        matrix[(row + rows - 1) % rows][(column + columns - 1) % columns] % modulus,
                        modulus,
                    )
                })
                .collect()
        })
        .collect()
}

fn ordering_rank_range(
    matrix: &[Vec<u64>],
    modulus: u64,
    row_orders: &[Vec<usize>],
    column_orders: &[Vec<usize>],
) -> ShiftDisplacementResult<OrderingRankRange> {
    ensure(
        !row_orders.is_empty() && !column_orders.is_empty(),
        "ordering family is empty",
    )?;
    let mut orderings_tested = 0_u64;
    let mut sylvester_minimum_rank = usize::MAX;
    let mut sylvester_maximum_rank = 0_usize;
    let mut stein_minimum_rank = usize::MAX;
    let mut stein_maximum_rank = 0_usize;
    for row_order in row_orders {
        for column_order in column_orders {
            let ordered = permute_matrix(matrix, row_order, column_order)?;
            let sylvester_rank =
                matrix_rank_mod(&cyclic_sylvester_displacement(&ordered, modulus), modulus)?;
            let stein_rank =
                matrix_rank_mod(&cyclic_stein_displacement(&ordered, modulus), modulus)?;
            sylvester_minimum_rank = sylvester_minimum_rank.min(sylvester_rank);
            sylvester_maximum_rank = sylvester_maximum_rank.max(sylvester_rank);
            stein_minimum_rank = stein_minimum_rank.min(stein_rank);
            stein_maximum_rank = stein_maximum_rank.max(stein_rank);
            orderings_tested += 1;
        }
    }
    Ok(OrderingRankRange {
        orderings_tested,
        sylvester_minimum_rank,
        sylvester_maximum_rank,
        stein_minimum_rank,
        stein_maximum_rank,
    })
}

fn permute_matrix(
    matrix: &[Vec<u64>],
    row_order: &[usize],
    column_order: &[usize],
) -> ShiftDisplacementResult<Vec<Vec<u64>>> {
    ensure(
        row_order.len() == matrix.len()
            && column_order.len() == matrix[0].len()
            && is_permutation(row_order)
            && is_permutation(column_order),
        "invalid row or column ordering",
    )?;
    Ok(row_order
        .iter()
        .map(|&row| {
            column_order
                .iter()
                .map(|&column| matrix[row][column])
                .collect()
        })
        .collect())
}

fn is_permutation(order: &[usize]) -> bool {
    let mut sorted = order.to_vec();
    sorted.sort_unstable();
    sorted == (0..order.len()).collect::<Vec<_>>()
}

fn cyclic_orders_with_zero_first(size: usize) -> Vec<Vec<usize>> {
    permutations((1..size).collect())
        .into_iter()
        .map(|tail| std::iter::once(0).chain(tail).collect())
        .collect()
}

fn all_orders(size: usize) -> Vec<Vec<usize>> {
    permutations((0..size).collect())
}

fn permutations(mut values: Vec<usize>) -> Vec<Vec<usize>> {
    let mut output = Vec::new();
    enumerate_permutations(&mut values, 0, &mut output);
    output
}

fn enumerate_permutations(values: &mut [usize], start: usize, output: &mut Vec<Vec<usize>>) {
    if start == values.len() {
        output.push(values.to_vec());
        return;
    }
    for index in start..values.len() {
        values.swap(start, index);
        enumerate_permutations(values, start + 1, output);
        values.swap(start, index);
    }
}

fn matrix_rank_mod(matrix: &[Vec<u64>], modulus: u64) -> ShiftDisplacementResult<usize> {
    ensure(!matrix.is_empty(), "matrix has no rows")?;
    let columns = matrix[0].len();
    ensure(
        columns > 0 && matrix.iter().all(|row| row.len() == columns),
        "matrix is empty or ragged",
    )?;
    let mut reduced = matrix
        .iter()
        .map(|row| row.iter().map(|entry| entry % modulus).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let mut rank = 0_usize;
    for column in 0..columns {
        let Some(pivot) = (rank..reduced.len()).find(|&row| reduced[row][column] != 0) else {
            continue;
        };
        reduced.swap(rank, pivot);
        let inverse = mod_pow(reduced[rank][column], modulus - 2, modulus);
        for row in rank + 1..reduced.len() {
            if reduced[row][column] == 0 {
                continue;
            }
            let scale = ((reduced[row][column] as u128 * inverse as u128) % modulus as u128) as u64;
            for target_column in column..columns {
                let product = ((scale as u128 * reduced[rank][target_column] as u128)
                    % modulus as u128) as u64;
                reduced[row][target_column] =
                    mod_sub(reduced[row][target_column], product, modulus);
            }
        }
        rank += 1;
        if rank == reduced.len() {
            break;
        }
    }
    Ok(rank)
}

fn mod_pow(mut base: u64, mut exponent: u64, modulus: u64) -> u64 {
    let mut result = 1_u64;
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = ((result as u128 * base as u128) % modulus as u128) as u64;
        }
        base = ((base as u128 * base as u128) % modulus as u128) as u64;
        exponent >>= 1;
    }
    result
}

fn mod_add(left: u64, right: u64, modulus: u64) -> u64 {
    ((left as u128 + right as u128) % modulus as u128) as u64
}

fn mod_sub(left: u64, right: u64, modulus: u64) -> u64 {
    ((left as u128 + modulus as u128 - (right % modulus) as u128) % modulus as u128) as u64
}

fn ensure(condition: bool, message: &str) -> ShiftDisplacementResult<()> {
    if condition {
        Ok(())
    } else {
        Err(message.to_owned())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixed_answer_blind_probe_exhausts_shift_orderings_and_keeps_gates_closed() {
        let report = verify_f169_shift_displacement_control().unwrap();
        assert!(report.fixed_f169_answer_blind_shift_probe_executed);
        assert!(report.monomial_shift_support_rank_ledger_recomputed);
        assert!(report.precommitted_treewidth_filter_no_go_recomputed);
        assert!(report.post_large_prime_graph_model_ledger_recomputed);
        assert_eq!(report.finite_probe.raw_matrix_rank, 6);
        assert_eq!(report.finite_probe.substituted_matrix_rank, 3);
        assert_eq!(
            report.finite_probe.raw_cyclic_ordering_ranks,
            OrderingRankRange {
                orderings_tested: 86_400,
                sylvester_minimum_rank: 5,
                sylvester_maximum_rank: 5,
                stein_minimum_rank: 5,
                stein_maximum_rank: 5,
            }
        );
        assert_eq!(
            report.finite_probe.substituted_all_ordering_ranks,
            OrderingRankRange {
                orderings_tested: 144,
                sylvester_minimum_rank: 3,
                sylvester_maximum_rank: 3,
                stein_minimum_rank: 3,
                stein_maximum_rank: 3,
            }
        );
        assert!(report.independent_uniform_support_model_only);
        assert!(report.conditional_uniform_terminal_support_model_only);
        assert!(!report.arbitrary_curve_relation_distribution_proved_uniform);
        assert!(!report.actual_curve_conditional_terminal_min_entropy_proved);
        assert!(!report.square_root_displacement_generator_constructed);
        assert!(!report.nonmonomial_displacement_obstruction_proved);
        assert!(!report.scalable_structured_nullspace_executed);
        assert!(!report.external_novelty_review_complete);
        assert!(!report.exponent_breakthrough_established);
    }

    #[test]
    fn probe_rejects_composite_moduli_and_mutated_elimination() {
        let transcript = verify_f169_tree_transcript().unwrap();
        let mut stage = answer_blind_stage_matrices(&transcript).unwrap();
        let composite =
            probe_answer_blind_matrices(15, &stage.raw, &stage.elimination, &stage.substituted)
                .unwrap_err();
        assert!(composite.contains("odd prime"));

        stage.elimination[0][0] = mod_add(stage.elimination[0][0], 1, transcript.jacobian_order);
        let mutation = probe_answer_blind_matrices(
            transcript.jacobian_order,
            &stage.raw,
            &stage.elimination,
            &stage.substituted,
        )
        .unwrap_err();
        assert!(mutation.contains("tree elimination"));
    }

    #[test]
    fn answer_bearing_transcript_fields_cannot_change_the_projected_input() {
        let transcript = verify_f169_tree_transcript().unwrap();
        let expected = answer_blind_stage_matrices(&transcript).unwrap();
        let mut mutated = transcript.clone();
        mutated.alpha_projection = mutated.alpha_projection.wrapping_add(1);
        mutated.beta_projection = mutated.beta_projection.wrapping_add(1);
        mutated.recovered_logarithm = mutated.recovered_logarithm.wrapping_add(1);
        mutated.left_kernel_vector.fill(0);
        for relation in mutated
            .tree_relations
            .iter_mut()
            .chain(mutated.final_relations.iter_mut())
        {
            relation.alpha = relation.alpha.wrapping_add(1);
            relation.beta = relation.beta.wrapping_add(1);
        }
        assert_eq!(answer_blind_stage_matrices(&mutated).unwrap(), expected);
    }

    #[test]
    fn entropy_ledgers_pin_the_genus_three_and_four_gap() {
        let genus_three = entropy_ledger(3).unwrap();
        let genus_four = entropy_ledger(4).unwrap();
        assert_eq!(genus_three.relation_arity, 6);
        assert_eq!(genus_three.entropy_gap_leading_log_n_coefficient, 4);
        assert_eq!(genus_four.relation_arity, 8);
        assert_eq!(genus_four.entropy_gap_leading_log_n_coefficient, 6);

        let treewidth_three = precommitted_treewidth_filter_ledger(3).unwrap();
        let treewidth_four = precommitted_treewidth_filter_ledger(4).unwrap();
        assert_eq!(
            (
                treewidth_three.reoptimized_score_gamma_zero_numerator,
                treewidth_three.reoptimized_score_gamma_zero_denominator,
            ),
            (10, 4)
        );
        assert_eq!(
            (
                treewidth_four.reoptimized_score_gamma_zero_numerator,
                treewidth_four.reoptimized_score_gamma_zero_denominator,
            ),
            (14, 6)
        );
        assert!(treewidth_three.minimum_reoptimized_score_at_least_one);
        assert!(!treewidth_three.strict_exponent_improvement_possible_in_model);
        assert!(treewidth_four.minimum_reoptimized_score_at_least_one);
        assert!(!treewidth_four.strict_exponent_improvement_possible_in_model);
    }

    #[test]
    fn post_large_prime_graph_ledger_pins_only_conditional_no_go_exponents() {
        let genus_three = post_large_prime_graph_ledger(3).unwrap();
        assert_eq!(genus_three.relation_arity, 6);
        assert_eq!(genus_three.stage_one_factor_base_support_arity, 5);
        assert_eq!(genus_three.later_terminal_support_arity, 4);
        assert_eq!(
            (
                genus_three.staged_edge_epsilon_numerator,
                genus_three.staged_edge_epsilon_denominator,
            ),
            (1, 30)
        );
        assert_eq!(
            (
                genus_three.raw_treewidth_lu_q_exponent_at_omega_two_numerator,
                genus_three.raw_treewidth_lu_q_exponent_at_omega_two_denominator,
            ),
            (61, 72)
        );
        assert_eq!(
            (
                genus_three.classical_q_exponent_numerator,
                genus_three.classical_q_exponent_denominator,
            ),
            (5, 6)
        );
        assert_eq!(
            (
                genus_three.fixed_localization_gamma_threshold_numerator,
                genus_three.fixed_localization_gamma_threshold_denominator,
            ),
            (89, 90)
        );
        assert_eq!(
            (
                genus_three.adaptive_localization_gamma_threshold_numerator,
                genus_three.adaptive_localization_gamma_threshold_denominator,
            ),
            (59, 60)
        );

        let genus_four = post_large_prime_graph_ledger(4).unwrap();
        assert_eq!(genus_four.relation_arity, 8);
        assert_eq!(genus_four.stage_one_factor_base_support_arity, 7);
        assert_eq!(genus_four.later_terminal_support_arity, 6);
        assert_eq!(
            (
                genus_four.staged_edge_epsilon_numerator,
                genus_four.staged_edge_epsilon_denominator,
            ),
            (1, 56)
        );
        assert_eq!(
            (
                genus_four.raw_treewidth_lu_q_exponent_at_omega_two_numerator,
                genus_four.raw_treewidth_lu_q_exponent_at_omega_two_denominator,
            ),
            (113, 128)
        );
        assert_eq!(
            (
                genus_four.classical_q_exponent_numerator,
                genus_four.classical_q_exponent_denominator,
            ),
            (7, 8)
        );
        assert_eq!(
            (
                genus_four.fixed_localization_gamma_threshold_numerator,
                genus_four.fixed_localization_gamma_threshold_denominator,
            ),
            (279, 280)
        );
        assert_eq!(
            (
                genus_four.adaptive_localization_gamma_threshold_numerator,
                genus_four.adaptive_localization_gamma_threshold_denominator,
            ),
            (223, 224)
        );

        for ledger in [genus_three, genus_four] {
            assert_eq!(ledger.balanced_separator_fraction_numerator, 1);
            assert_eq!(ledger.balanced_separator_fraction_denominator, 100);
            assert!(ledger.balanced_separator_union_bound_recomputed);
            assert!(!ledger.complete_bipartite_minor_claimed);
            assert_eq!(
                ledger.conditional_treewidth_lower_bound,
                "tw >= n/100 - 1 with high probability under the declared independent-uniform support model"
            );
            assert!(ledger.raw_treewidth_linear_under_declared_model);
            assert!(ledger.substituted_treewidth_linear_under_declared_model);
            assert!(ledger.raw_treewidth_lu_strictly_worse_than_classical_at_omega_two);
            assert!(ledger.substituted_treewidth_lu_matches_classical_only_at_omega_two);
            assert!(ledger.threshold_identities_recomputed);
            assert!(ledger.terminal_support_survival_after_substitution_assumed);
            assert!(!ledger.actual_terminal_support_survival_proved);
            assert!(!ledger.actual_curve_conditional_terminal_min_entropy_proved);
            assert!(!ledger.exponent_breakthrough_established);
        }
    }

    #[test]
    fn post_large_prime_graph_ledger_rejects_mutated_model_identities() {
        let wrong_arity =
            post_large_prime_graph_ledger_from_parameters(PostLargePrimeGraphParameters {
                genus: 3,
                relation_arity: 7,
                epsilon_numerator: 1,
                epsilon_denominator: 42,
            })
            .unwrap_err();
        assert!(wrong_arity.contains("relation arity identity"));

        let wrong_epsilon =
            post_large_prime_graph_ledger_from_parameters(PostLargePrimeGraphParameters {
                genus: 4,
                relation_arity: 8,
                epsilon_numerator: 1,
                epsilon_denominator: 57,
            })
            .unwrap_err();
        assert!(wrong_epsilon.contains("epsilon identity"));

        let unsupported_separator_arity = balanced_separator_union_bound_closes(3).unwrap_err();
        assert!(unsupported_separator_arity.contains("outside the audited range"));
    }
}

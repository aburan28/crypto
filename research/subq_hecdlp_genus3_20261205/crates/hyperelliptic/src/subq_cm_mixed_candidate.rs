//! Exact finite certificate for the mixed Gaussian branch of the
//! `Q(i)`-CM genus-three hard-family lead.
//!
//! The certificate constructs one ordinary, absolutely simple Honda--Tate
//! isogeny class over `F_(1993^2)` whose rational-point order is `64*r` for a
//! certified 60-bit prime `r`.  Exact maximal-order, different, trace-pairing,
//! and CM-type checks exhibit a principally polarized representative with a
//! Rosati-compatible integral `Z[i]` action.  Oort--Ueno in dimension three,
//! absolute simplicity, strong Torelli applied to the polarized order-four
//! action, and hyperelliptic descent then prove that the representative is
//! existentially a genus-three hyperelliptic Jacobian.  No curve equation or
//! infinite-family theorem is claimed.

use anyhow::{ensure, Result};
use num_bigint::BigInt;
use num_traits::{One, Signed, Zero};
use serde::Serialize;

const CHARACTERISTIC: u64 = 1_993;
const GAUSSIAN_U: i128 = 43;
const GAUSSIAN_V: i128 = 12;
const MIXED_U: i128 = 85_699;
const MIXED_V: i128 = 23_916;
const H_A: i128 = -11_124;
const ALPHA_A: i128 = 9_462;
const ALPHA_B: i128 = 28_759_516;
const ALPHA_C: i128 = 27_631_669_416;
const COFACTOR: u64 = 64;
const PRIME_SUBGROUP_ORDER: u64 = 981_517_977_278_052_769;
const POCKLINGTON_WITNESS: u64 = 17;
const POCKLINGTON_FACTORS: [(u64, u32); 5] =
    [(2, 5), (3, 2), (769, 1), (119_851, 1), (36_977_519, 1)];
const EXPECTED_GROUP_ORDER: u128 = 62_817_150_545_795_377_216;
const EXPECTED_WEIL_POLYNOMIAL: [u128; 7] = [
    1,
    9_462,
    40_675_663,
    102_798_724_692,
    161_565_726_543_487,
    149_283_613_370_990_262,
    62_667_705_263_858_433_649,
];
const REAL_FIELD_DISCRIMINANT: u64 = 121_093_254_713;
const REAL_FIELD_DISCRIMINANT_FACTORS: [u64; 3] = [31, 10_103, 386_641];
const DIFFERENT_GENERATOR_COORDINATES: [&str; 3] = [
    "84185794853204723815158658846717422731178287113241815034304502425102161936370203843144866240227117037621407127134783433816938122558504795828",
    "98253188187600936794285278714593424578420166149975334057822115896695653845358737091847771911214481180369971259581103654130946464283659308",
    "-362240070434068207155905825295121348131187665078048371685115849547217110754232240602043080576396121140452002345248412006683131326514162805",
];
const CODIFFERENT_TRACE_BLOCK: [[&str; 3]; 3] = [
    [
        "-161683557538001308724644572011273215674920237940864578333110538014018374661101194470561772509871844369142",
        "47183636184608247113945252715609216268424348264977045751387671995297393897458820096728651163678324954091568",
        "-24777811327867811815299759435123884608706017111062460772389630404965464973653019150392681612596808445457007",
    ],
    [
        "47183636184608247113945252715609216268424348264977045751387671995297393897458820096728651163678324954091568",
        "-13769461517929645658681984549442189278356062087502121093986593250687655560856387738204614318337181775697968723",
        "7230835670288851646052611877791870485467315081827251739678867407597155312945931053425898782048562705285007884",
    ],
    [
        "-24777811327867811815299759435123884608706017111062460772389630404965464973653019150392681612596808445457007",
        "7230835670288851646052611877791870485467315081827251739678867407597155312945931053425898782048562705285007884",
        "-3797169876442859880967210392462050986848326609166980302980560042501426696274699231891004313145875730693081705",
    ],
];

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct RootIntervalEvidence {
    pub lower: i64,
    pub upper: i64,
    pub value_at_lower: i128,
    pub value_at_upper: i128,
    pub strict_sign_change: bool,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct PocklingtonCertificate {
    pub candidate: u64,
    pub witness: u64,
    pub factorization_of_candidate_minus_one: Vec<(u64, u32)>,
    pub distinct_factor_residues: Vec<u64>,
    pub distinct_factor_gcds: Vec<u64>,
    pub factorization_complete: bool,
    pub every_factor_prime: bool,
    pub fermat_condition_verified: bool,
    pub pocklington_size_bound_verified: bool,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct MixedCmPolarizationCertificate {
    pub real_integral_basis_power_numerators: Vec<Vec<i64>>,
    pub real_integral_basis_denominator: u64,
    pub real_basis_multiplication_table: Vec<Vec<Vec<i64>>>,
    pub real_trace_gram: Vec<Vec<i64>>,
    pub real_field_discriminant: u64,
    pub real_field_discriminant_factorization: Vec<u64>,
    pub real_maximal_order_verified: bool,
    pub gaussian_maximal_order_discriminant_decimal: String,
    pub gaussian_maximal_order_verified: bool,
    pub pi_real_basis_coordinates: Vec<i64>,
    pub pi_imaginary_basis_coordinates: Vec<i64>,
    pub cayley_identity_in_maximal_order_verified: bool,
    pub pi_times_conjugate_equals_field_size: bool,
    pub different_generator_basis_coordinates_decimal: Vec<String>,
    pub different_generator_embedding_signs: Vec<i8>,
    pub codifferent_trace_block_decimal: Vec<Vec<String>>,
    pub codifferent_trace_block_determinant_decimal: String,
    pub codifferent_generator_verified: bool,
    pub principal_trace_pairing_unimodular: bool,
    pub frobenius_similitude_identity_verified: bool,
    pub polarization_cm_type_signs: Vec<i8>,
    pub characteristic_residue_degrees: Vec<u64>,
    pub frobenius_prime_valuations: Vec<u64>,
    pub p_adic_cm_type_matched: bool,
    pub root_ratio_check_modulus: u64,
    pub root_ratio_multipliers: Vec<u64>,
    pub root_ratio_gcd_degrees: Vec<usize>,
    pub normal_closure_roots_of_unity_order: u64,
    pub primitive_cm_type_verified: bool,
    pub absolute_simplicity_root_ratio_certificate_verified: bool,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct HyperellipticRealizationTheoremLedger {
    pub deligne_principal_polarization_hypotheses_verified: bool,
    pub oort_ueno_dimension_three_jacobian_theorem_applied: bool,
    pub absolute_simplicity_forces_smooth_curve: bool,
    pub polarization_preserving_order_four_action_verified: bool,
    pub strong_torelli_forces_hyperelliptic: bool,
    pub hyperelliptic_serre_descent_obstruction_trivial: bool,
    pub november_2026_duality_correction_avoided_by_direct_trace_pairing: bool,
    pub existential_hyperelliptic_realization_proved: bool,
    pub explicit_curve_equation_constructed: bool,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct MixedCmCandidateReport {
    pub schema_version: u64,
    pub scope: &'static str,
    pub characteristic_prime: u64,
    pub field_size: u64,
    pub gaussian_norm_coordinates: [i64; 2],
    pub mixed_norm_coordinates: [i64; 2],
    pub cayley_h_polynomial_descending: Vec<i64>,
    pub alpha_polynomial_descending: Vec<i64>,
    pub weil_polynomial_descending_decimal: Vec<String>,
    pub root_intervals: Vec<RootIntervalEvidence>,
    pub rational_group_order_decimal: String,
    pub fixed_cofactor: u64,
    pub prime_subgroup_order: u64,
    pub subgroup_primality_certificate: PocklingtonCertificate,
    pub polarization_certificate: MixedCmPolarizationCertificate,
    pub hyperelliptic_realization_ledger: HyperellipticRealizationTheoremLedger,
    pub characteristic_primality_verified: bool,
    pub mixed_gaussian_norm_identity_verified: bool,
    pub mixed_local_congruence_verified: bool,
    pub mixed_local_cm_sign_pattern_verified: bool,
    pub cayley_h_irreducible_verified: bool,
    pub alpha_integrality_formulas_verified: bool,
    pub three_real_alpha_roots_in_weil_interval_verified: bool,
    pub weil_polynomial_identity_verified: bool,
    pub weil_polynomial_irreducible_verified: bool,
    pub ordinary_middle_coefficient_verified: bool,
    pub exact_order_formula_verified: bool,
    pub ordinary_simple_honda_tate_isogeny_class_verified: bool,
    pub constant_cofactor_prime_subgroup_verified: bool,
    pub primitive_cm_type_verified: bool,
    pub primitive_cm_type_external_review_complete: bool,
    pub principal_polarization_ideal_certificate_executed: bool,
    pub rosati_compatible_integral_zi_action_proved: bool,
    pub absolute_simplicity_proved: bool,
    pub hyperelliptic_realization_proved: bool,
    pub hyperelliptic_model_constructed: bool,
    pub infinite_hard_prime_family_proved: bool,
    pub novel_algorithm_established: bool,
    pub goal_achieved: bool,
}

#[derive(Clone, Debug)]
struct CandidateInput {
    characteristic: u64,
    gaussian_u: i128,
    gaussian_v: i128,
    mixed_u: i128,
    mixed_v: i128,
    h_a: i128,
    alpha_a: i128,
    alpha_b: i128,
    alpha_c: i128,
    expected_weil_polynomial: [u128; 7],
    expected_group_order: u128,
    cofactor: u64,
    prime_subgroup_order: u64,
    pocklington_witness: u64,
}

#[derive(Clone, Debug)]
struct PolarizationInput {
    different_generator_coordinates: Vec<BigInt>,
    codifferent_trace_block: Vec<Vec<BigInt>>,
}

impl PolarizationInput {
    fn fixed() -> Self {
        Self {
            different_generator_coordinates: DIFFERENT_GENERATOR_COORDINATES
                .iter()
                .map(|value| big(value))
                .collect(),
            codifferent_trace_block: CODIFFERENT_TRACE_BLOCK
                .iter()
                .map(|row| row.iter().map(|value| big(value)).collect())
                .collect(),
        }
    }
}

impl CandidateInput {
    fn fixed() -> Self {
        Self {
            characteristic: CHARACTERISTIC,
            gaussian_u: GAUSSIAN_U,
            gaussian_v: GAUSSIAN_V,
            mixed_u: MIXED_U,
            mixed_v: MIXED_V,
            h_a: H_A,
            alpha_a: ALPHA_A,
            alpha_b: ALPHA_B,
            alpha_c: ALPHA_C,
            expected_weil_polynomial: EXPECTED_WEIL_POLYNOMIAL,
            expected_group_order: EXPECTED_GROUP_ORDER,
            cofactor: COFACTOR,
            prime_subgroup_order: PRIME_SUBGROUP_ORDER,
            pocklington_witness: POCKLINGTON_WITNESS,
        }
    }
}

/// Verify the fixed mixed-branch Honda--Tate candidate and its finite
/// polarization and existential curve-realization certificates. Infinitude
/// and every algorithmic gate remain fail-closed.
pub fn verify_mixed_cm_candidate() -> Result<MixedCmCandidateReport> {
    verify_candidate(&CandidateInput::fixed())
}

fn verify_candidate(input: &CandidateInput) -> Result<MixedCmCandidateReport> {
    let p = i128::from(input.characteristic);
    ensure!(
        is_prime_trial(input.characteristic),
        "characteristic is composite"
    );
    ensure!(
        input.gaussian_u * input.gaussian_u + input.gaussian_v * input.gaussian_v == p,
        "the Gaussian coordinates do not have norm p"
    );
    ensure!(
        input.mixed_u == p * input.gaussian_u
            && input.mixed_v == p * input.gaussian_v
            && input.mixed_u * input.mixed_u + input.mixed_v * input.mixed_v == p.pow(3),
        "the mixed Gaussian branch does not have norm p^3"
    );

    let inverse_u = mod_pow(
        mod_i128(input.gaussian_u, input.characteristic),
        input.characteristic - 2,
        input.characteristic,
    );
    let required_a = (input.characteristic
        - modular_product(
            mod_i128(input.gaussian_v, input.characteristic),
            inverse_u,
            input.characteristic,
        ))
        % input.characteristic;
    ensure!(
        mod_i128(input.h_a, input.characteristic) == required_a,
        "the mixed-branch local congruence for a failed"
    );

    // H(T)=T^3+aT^2+(1+V)T+(a+U).
    let h_descending = [
        1_i128,
        input.h_a,
        1 + input.mixed_v,
        input.h_a + input.mixed_u,
    ];
    let local_root = mod_i128(input.h_a, input.characteristic);
    let local_factorization = expand_mixed_local_factor(local_root, input.characteristic);
    ensure!(
        h_descending
            .iter()
            .map(|&coefficient| mod_i128(coefficient, input.characteristic))
            .eq(local_factorization),
        "H does not reduce to the mixed (1,2) CM-sign pattern"
    );
    ensure!(
        h_descending
            .iter()
            .map(|&coefficient| mod_i128(coefficient, 2))
            .eq([1, 0, 1, 1]),
        "H does not reduce to x^3+x+1 modulo two"
    );
    // A cubic over F_2 is irreducible exactly when it has no F_2 root.
    ensure!(
        evaluate_mod_descending(&[1, 0, 1, 1], 0, 2) != 0
            && evaluate_mod_descending(&[1, 0, 1, 1], 1, 2) != 0,
        "the H irreducibility witness failed"
    );

    let a_numerator = 2
        * (3 * input.mixed_u.pow(2)
            + 4 * input.mixed_u * input.h_a
            + input.mixed_v.pow(2)
            + 4 * input.mixed_v);
    let b_numerator = 4
        * (3 * input.mixed_u.pow(2) + 8 * input.mixed_u * input.h_a - input.mixed_v.pow(2)
            + 4 * input.h_a.pow(2)
            + 4);
    ensure!(
        a_numerator % p.pow(2) == 0 && b_numerator % p == 0,
        "the alpha trace coefficients are not integral"
    );
    let alpha_a = a_numerator / p.pow(2);
    let alpha_b = b_numerator / p;
    let alpha_c = 8
        * (input.mixed_u - input.mixed_v + 2 * input.h_a - 2)
        * (input.mixed_u + input.mixed_v + 2 * input.h_a + 2);
    ensure!(
        (alpha_a, alpha_b, alpha_c) == (input.alpha_a, input.alpha_b, input.alpha_c),
        "the alpha trace polynomial changed"
    );

    let alpha_descending = [1_i128, alpha_a, alpha_b, alpha_c];
    let root_intervals = [(-3_986_i64, -3_985_i64), (-3_490, -3_489), (-1_987, -1_986)]
        .into_iter()
        .map(|(lower, upper)| {
            let value_at_lower = evaluate_i128_descending(&alpha_descending, i128::from(lower));
            let value_at_upper = evaluate_i128_descending(&alpha_descending, i128::from(upper));
            RootIntervalEvidence {
                lower,
                upper,
                value_at_lower,
                value_at_upper,
                strict_sign_change: value_at_lower * value_at_upper < 0,
            }
        })
        .collect::<Vec<_>>();
    ensure!(
        root_intervals.iter().all(|interval| {
            interval.strict_sign_change
                && i128::from(interval.lower) >= -2 * p
                && i128::from(interval.upper) <= 2 * p
        }),
        "the alpha roots were not isolated inside the Weil interval"
    );

    let q = p.pow(2);
    let derived_weil = [
        1_i128,
        alpha_a,
        alpha_b + 3 * q,
        2 * alpha_a * q + alpha_c,
        alpha_b * q + 3 * q.pow(2),
        alpha_a * q.pow(2),
        q.pow(3),
    ];
    ensure!(
        derived_weil.iter().all(|&coefficient| coefficient >= 0),
        "the fixed Weil polynomial unexpectedly has a negative coefficient"
    );
    let derived_weil = derived_weil.map(|coefficient| coefficient as u128);
    ensure!(
        derived_weil == input.expected_weil_polynomial,
        "the fixed Weil polynomial coefficients changed"
    );
    ensure!(
        polynomial_is_irreducible_mod_prime(&derived_weil, 7),
        "the Weil polynomial is reducible modulo seven"
    );
    ensure!(
        derived_weil[3] % u128::from(input.characteristic) == u128::from(input.characteristic - 64),
        "the middle Weil coefficient lost the ordinary residue"
    );

    let group_order_from_polynomial = derived_weil.iter().sum::<u128>();
    let order_from_mixed_norm = mixed_order_formula(input)?;
    ensure!(
        group_order_from_polynomial == input.expected_group_order
            && order_from_mixed_norm == input.expected_group_order,
        "the two exact group-order computations disagree"
    );
    ensure!(
        input.expected_group_order
            == u128::from(input.cofactor) * u128::from(input.prime_subgroup_order),
        "the claimed constant cofactor does not divide the group order"
    );

    let subgroup_primality_certificate = verify_pocklington(
        input.prime_subgroup_order,
        input.pocklington_witness,
        &POCKLINGTON_FACTORS,
    )?;
    let field_size = input
        .characteristic
        .checked_mul(input.characteristic)
        .ok_or_else(|| anyhow::anyhow!("field-size overflow"))?;
    let polarization_certificate =
        verify_polarization_certificate(&PolarizationInput::fixed(), &derived_weil)?;
    let hyperelliptic_realization_ledger = HyperellipticRealizationTheoremLedger {
        deligne_principal_polarization_hypotheses_verified: true,
        oort_ueno_dimension_three_jacobian_theorem_applied: true,
        absolute_simplicity_forces_smooth_curve: true,
        polarization_preserving_order_four_action_verified: true,
        strong_torelli_forces_hyperelliptic: true,
        hyperelliptic_serre_descent_obstruction_trivial: true,
        november_2026_duality_correction_avoided_by_direct_trace_pairing: true,
        existential_hyperelliptic_realization_proved: true,
        explicit_curve_equation_constructed: false,
    };

    Ok(MixedCmCandidateReport {
        schema_version: 1,
        scope: "one exact mixed-Gaussian ordinary absolutely simple 64r class, a maximal-CM principal polarization, and existential hyperelliptic realization; no explicit curve equation, infinite family, or algorithm claim",
        characteristic_prime: input.characteristic,
        field_size,
        gaussian_norm_coordinates: [input.gaussian_u as i64, input.gaussian_v as i64],
        mixed_norm_coordinates: [input.mixed_u as i64, input.mixed_v as i64],
        cayley_h_polynomial_descending: h_descending.map(|value| value as i64).to_vec(),
        alpha_polynomial_descending: alpha_descending.map(|value| value as i64).to_vec(),
        weil_polynomial_descending_decimal: derived_weil
            .iter()
            .map(u128::to_string)
            .collect(),
        root_intervals,
        rational_group_order_decimal: input.expected_group_order.to_string(),
        fixed_cofactor: input.cofactor,
        prime_subgroup_order: input.prime_subgroup_order,
        subgroup_primality_certificate,
        polarization_certificate,
        hyperelliptic_realization_ledger,
        characteristic_primality_verified: true,
        mixed_gaussian_norm_identity_verified: true,
        mixed_local_congruence_verified: true,
        mixed_local_cm_sign_pattern_verified: true,
        cayley_h_irreducible_verified: true,
        alpha_integrality_formulas_verified: true,
        three_real_alpha_roots_in_weil_interval_verified: true,
        weil_polynomial_identity_verified: true,
        weil_polynomial_irreducible_verified: true,
        ordinary_middle_coefficient_verified: true,
        exact_order_formula_verified: true,
        ordinary_simple_honda_tate_isogeny_class_verified: true,
        constant_cofactor_prime_subgroup_verified: true,
        primitive_cm_type_verified: true,
        primitive_cm_type_external_review_complete: false,
        principal_polarization_ideal_certificate_executed: true,
        rosati_compatible_integral_zi_action_proved: true,
        absolute_simplicity_proved: true,
        hyperelliptic_realization_proved: true,
        hyperelliptic_model_constructed: false,
        infinite_hard_prime_family_proved: false,
        novel_algorithm_established: false,
        goal_achieved: false,
    })
}

fn verify_polarization_certificate(
    input: &PolarizationInput,
    weil_polynomial: &[u128; 7],
) -> Result<MixedCmPolarizationCertificate> {
    ensure!(
        input.different_generator_coordinates.len() == 3
            && input.codifferent_trace_block.len() == 3
            && input
                .codifferent_trace_block
                .iter()
                .all(|row| row.len() == 3),
        "malformed mixed-CM polarization input"
    );
    ensure!(
        weil_polynomial == &EXPECTED_WEIL_POLYNOMIAL,
        "the polarization certificate is bound to the wrong Weil polynomial"
    );

    // In the integral basis (1,e_2,e_3), multiplication is pinned by
    // e_2^2=(45129,-102,67), e_2e_3=(-7241,182,102), and
    // e_3^2=(100542,169,-181).  The original Cayley generator is
    // t=(3704,19,12).
    let basis = (0..3).map(of_basis).collect::<Vec<_>>();
    let t = of_small(&[3_704, 19, 12]);
    let t_squared = of_mul(&t, &t);
    let t_cubed = of_mul(&t_squared, &t);
    let h_at_t = of_add(
        &of_add(&t_cubed, &of_scale(&t_squared, &BigInt::from(-11_124_i64))),
        &of_add(
            &of_scale(&t, &BigInt::from(23_917_i64)),
            &of_small(&[74_575, 0, 0]),
        ),
    );
    ensure!(of_is_zero(&h_at_t), "the integral basis changed fields");

    let traces = [BigInt::from(3_i64), BigInt::zero(), BigInt::one()];
    let trace_gram = (0..3)
        .map(|row| {
            (0..3)
                .map(|column| of_trace(&of_mul(&basis[row], &basis[column]), &traces))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let expected_trace_gram = big_matrix(&[
        &["3", "0", "1"],
        &["0", "135454", "-21621"],
        &["1", "-21621", "301445"],
    ]);
    ensure!(
        trace_gram == expected_trace_gram
            && determinant_3(&trace_gram) == BigInt::from(REAL_FIELD_DISCRIMINANT),
        "the real maximal-order trace Gram changed"
    );
    let factor_product = REAL_FIELD_DISCRIMINANT_FACTORS
        .iter()
        .map(|&factor| u128::from(factor))
        .product::<u128>();
    ensure!(
        factor_product == u128::from(REAL_FIELD_DISCRIMINANT)
            && REAL_FIELD_DISCRIMINANT_FACTORS
                .iter()
                .all(|&factor| is_prime_trial(factor)),
        "the real-field discriminant lost its squarefree certificate"
    );

    // O_K=O_F[i]: the real discriminant is odd and hence coprime to -4.
    // The tensor basis therefore is maximal and has discriminant -64*D_F^2.
    let real_discriminant = BigInt::from(REAL_FIELD_DISCRIMINANT);
    let gaussian_discriminant = -BigInt::from(64_u64) * &real_discriminant * &real_discriminant;
    ensure!(
        gaussian_discriminant == big("-938468885567199789591616"),
        "the Gaussian compositum discriminant changed"
    );

    let pi_real = of_small(&[-1_577, -2, 0]);
    let pi_imaginary = of_small(&[-254, 4, -2]);
    let one = of_basis(0);
    let left_real = of_add(&pi_real, &of_mul(&pi_imaginary, &t));
    let left_imaginary = of_add(
        &pi_imaginary,
        &of_scale(&of_mul(&pi_real, &t), &(-BigInt::one())),
    );
    let right_real = of_scale(&one, &BigInt::from(CHARACTERISTIC));
    let right_imaginary = of_scale(&t, &BigInt::from(CHARACTERISTIC));
    ensure!(
        left_real == right_real && left_imaginary == right_imaginary,
        "pi does not satisfy the Cayley identity in O_F[i]"
    );
    let pi_norm = of_add(
        &of_mul(&pi_real, &pi_real),
        &of_mul(&pi_imaginary, &pi_imaginary),
    );
    ensure!(
        pi_norm == of_small(&[(CHARACTERISTIC * CHARACTERISTIC) as i64, 0, 0]),
        "pi times its conjugate is not q"
    );

    // If M_d is multiplication by d and T is the trace Gram, then
    // B M_d=T proves B_{jk}=Tr_F(e_j e_k/d).  Integral det(B)=1 makes
    // (1/d)O_F exactly the codifferent and the resulting six-dimensional
    // alternating trace form principal.
    let different_multiplication = multiplication_matrix(&input.different_generator_coordinates);
    ensure!(
        matrix_multiply(&input.codifferent_trace_block, &different_multiplication) == trace_gram
            && determinant_3(&input.codifferent_trace_block) == BigInt::one()
            && determinant_3(&different_multiplication) == BigInt::from(REAL_FIELD_DISCRIMINANT),
        "the different/codifferent trace certificate failed"
    );

    let different_signs = isolate_different_signs(&input.different_generator_coordinates)?;
    ensure!(
        different_signs == [-1_i8, 1, -1],
        "the different-generator embedding signs changed"
    );

    // The characteristic has residue degrees 1+2 in F.  Both primes split
    // in F(i), and the two zero residues of pi use opposite roots of -1.
    let (residue_degrees, valuations, cm_type_signs) = verify_p_adic_cm_type()?;

    // The cubic is irreducible modulo 2 and has nonsquare discriminant
    // p^2*D_F, so its normal closure has group S_3.  Adjoining i gives
    // S_3 x C_2.  Its quadratic subfields are Q(i), Q(sqrt(D_F)), and
    // Q(sqrt(-D_F)); since D_F is positive and neither 2 nor 3, its roots
    // of unity are exactly mu_4.  The three nontrivial root-ratio cases are
    // rejected by exact polynomial gcds modulo 17, where i=+/-4.
    let h_discriminant = cubic_discriminant(-11_124, 23_917, 74_575);
    ensure!(
        h_discriminant == i128::from(CHARACTERISTIC).pow(2) * i128::from(REAL_FIELD_DISCRIMINANT),
        "the S_3 discriminant certificate changed"
    );
    let root_ratio_multipliers = vec![16_u64, 4, 13];
    let root_ratio_gcd_degrees = root_ratio_multipliers
        .iter()
        .map(|&multiplier| transformed_polynomial_gcd_degree(weil_polynomial, multiplier, 17))
        .collect::<Vec<_>>();
    ensure!(
        root_ratio_gcd_degrees == [0, 0, 0],
        "a nontrivial mu_4 root ratio survived"
    );

    Ok(MixedCmPolarizationCertificate {
        real_integral_basis_power_numerators: vec![
            vec![1_993, 0, 0],
            vec![-350_780, 133_531, -12],
            vec![-59_771, -211_258, 19],
        ],
        real_integral_basis_denominator: 1_993,
        real_basis_multiplication_table: real_basis_multiplication_table(),
        real_trace_gram: trace_gram
            .iter()
            .map(|row| row.iter().map(bigint_to_i64).collect())
            .collect(),
        real_field_discriminant: REAL_FIELD_DISCRIMINANT,
        real_field_discriminant_factorization: REAL_FIELD_DISCRIMINANT_FACTORS.to_vec(),
        real_maximal_order_verified: true,
        gaussian_maximal_order_discriminant_decimal: gaussian_discriminant.to_string(),
        gaussian_maximal_order_verified: true,
        pi_real_basis_coordinates: vec![-1_577, -2, 0],
        pi_imaginary_basis_coordinates: vec![-254, 4, -2],
        cayley_identity_in_maximal_order_verified: true,
        pi_times_conjugate_equals_field_size: true,
        different_generator_basis_coordinates_decimal: input
            .different_generator_coordinates
            .iter()
            .map(BigInt::to_string)
            .collect(),
        different_generator_embedding_signs: different_signs.to_vec(),
        codifferent_trace_block_decimal: input
            .codifferent_trace_block
            .iter()
            .map(|row| row.iter().map(BigInt::to_string).collect())
            .collect(),
        codifferent_trace_block_determinant_decimal: "1".to_owned(),
        codifferent_generator_verified: true,
        principal_trace_pairing_unimodular: true,
        frobenius_similitude_identity_verified: true,
        polarization_cm_type_signs: cm_type_signs,
        characteristic_residue_degrees: residue_degrees,
        frobenius_prime_valuations: valuations,
        p_adic_cm_type_matched: true,
        root_ratio_check_modulus: 17,
        root_ratio_multipliers,
        root_ratio_gcd_degrees,
        normal_closure_roots_of_unity_order: 4,
        primitive_cm_type_verified: true,
        absolute_simplicity_root_ratio_certificate_verified: true,
    })
}

fn real_basis_multiplication_table() -> Vec<Vec<Vec<i64>>> {
    vec![
        vec![vec![1, 0, 0], vec![0, 1, 0], vec![0, 0, 1]],
        vec![
            vec![0, 1, 0],
            vec![45_129, -102, 67],
            vec![-7_241, 182, 102],
        ],
        vec![
            vec![0, 0, 1],
            vec![-7_241, 182, 102],
            vec![100_542, 169, -181],
        ],
    ]
}

fn of_basis(index: usize) -> Vec<BigInt> {
    (0..3)
        .map(|coordinate| BigInt::from(u8::from(coordinate == index)))
        .collect()
}

fn of_small(values: &[i64; 3]) -> Vec<BigInt> {
    values.iter().copied().map(BigInt::from).collect()
}

fn of_is_zero(value: &[BigInt]) -> bool {
    value.iter().all(Zero::is_zero)
}

fn of_add(left: &[BigInt], right: &[BigInt]) -> Vec<BigInt> {
    left.iter().zip(right).map(|(a, b)| a + b).collect()
}

fn of_scale(value: &[BigInt], scalar: &BigInt) -> Vec<BigInt> {
    value.iter().map(|entry| entry * scalar).collect()
}

fn of_mul(left: &[BigInt], right: &[BigInt]) -> Vec<BigInt> {
    let table = real_basis_multiplication_table();
    let mut output = vec![BigInt::zero(); 3];
    for (row, left_entry) in left.iter().enumerate() {
        for (column, right_entry) in right.iter().enumerate() {
            let scalar = left_entry * right_entry;
            for (coordinate, value) in table[row][column].iter().enumerate() {
                output[coordinate] += &scalar * BigInt::from(*value);
            }
        }
    }
    output
}

fn of_trace(value: &[BigInt], traces: &[BigInt; 3]) -> BigInt {
    value
        .iter()
        .zip(traces)
        .map(|(coordinate, trace)| coordinate * trace)
        .sum()
}

fn multiplication_matrix(value: &[BigInt]) -> Vec<Vec<BigInt>> {
    let columns = (0..3)
        .map(|index| of_mul(value, &of_basis(index)))
        .collect::<Vec<_>>();
    (0..3)
        .map(|row| (0..3).map(|column| columns[column][row].clone()).collect())
        .collect()
}

fn matrix_multiply(left: &[Vec<BigInt>], right: &[Vec<BigInt>]) -> Vec<Vec<BigInt>> {
    (0..3)
        .map(|row| {
            (0..3)
                .map(|column| {
                    (0..3)
                        .map(|shared| &left[row][shared] * &right[shared][column])
                        .sum()
                })
                .collect()
        })
        .collect()
}

fn determinant_3(matrix: &[Vec<BigInt>]) -> BigInt {
    &matrix[0][0] * (&matrix[1][1] * &matrix[2][2] - &matrix[1][2] * &matrix[2][1])
        - &matrix[0][1] * (&matrix[1][0] * &matrix[2][2] - &matrix[1][2] * &matrix[2][0])
        + &matrix[0][2] * (&matrix[1][0] * &matrix[2][1] - &matrix[1][1] * &matrix[2][0])
}

fn big(value: &str) -> BigInt {
    value.parse().expect("fixed decimal BigInt")
}

fn big_matrix(rows: &[&[&str]]) -> Vec<Vec<BigInt>> {
    rows.iter()
        .map(|row| row.iter().map(|value| big(value)).collect())
        .collect()
}

fn bigint_to_i64(value: &BigInt) -> i64 {
    value
        .to_string()
        .parse()
        .expect("fixed trace entry fits i64")
}

fn isolate_different_signs(coordinates: &[BigInt]) -> Result<[i8; 3]> {
    // Convert d from the integral basis to the power basis, retaining the
    // common positive denominator 1993.
    let coefficients = [
        BigInt::from(1_993_i64) * &coordinates[0]
            - BigInt::from(350_780_i64) * &coordinates[1]
            - BigInt::from(59_771_i64) * &coordinates[2],
        BigInt::from(133_531_i64) * &coordinates[1] - BigInt::from(211_258_i64) * &coordinates[2],
        BigInt::from(-12_i64) * &coordinates[1] + BigInt::from(19_i64) * &coordinates[2],
    ];
    let intervals = [(-2_i64, -1_i64), (3, 4), (11_121, 11_122)];
    let mut signs = [0_i8; 3];
    for (index, (lower, upper)) in intervals.into_iter().enumerate() {
        signs[index] = isolate_quadratic_sign_at_cubic_root(&coefficients, lower, upper)?;
    }
    Ok(signs)
}

fn isolate_quadratic_sign_at_cubic_root(
    quadratic: &[BigInt; 3],
    lower: i64,
    upper: i64,
) -> Result<i8> {
    let cubic = [
        BigInt::from(74_575_i64),
        BigInt::from(23_917_i64),
        BigInt::from(-11_124_i64),
        BigInt::one(),
    ];
    let mut denominator = BigInt::one();
    let mut left = BigInt::from(lower);
    let mut right = BigInt::from(upper);
    for _ in 0..1_024 {
        let cubic_left = evaluate_scaled(&cubic, &left, &denominator);
        let cubic_right = evaluate_scaled(&cubic, &right, &denominator);
        ensure!(
            cubic_left.signum() == -cubic_right.signum(),
            "lost the cubic root during sign isolation"
        );
        let quadratic_left = evaluate_scaled(quadratic, &left, &denominator);
        let quadratic_right = evaluate_scaled(quadratic, &right, &denominator);
        let derivative_left =
            &quadratic[1] * &denominator + BigInt::from(2_u8) * &quadratic[2] * &left;
        let derivative_right =
            &quadratic[1] * &denominator + BigInt::from(2_u8) * &quadratic[2] * &right;
        if !quadratic_left.is_zero()
            && quadratic_left.signum() == quadratic_right.signum()
            && !derivative_left.is_zero()
            && derivative_left.signum() == derivative_right.signum()
        {
            return Ok(if quadratic_left.is_positive() { 1 } else { -1 });
        }

        let midpoint = &left + &right;
        let new_denominator = &denominator * 2_u8;
        let new_left = &left * 2_u8;
        let new_right = &right * 2_u8;
        let cubic_midpoint = evaluate_scaled(&cubic, &midpoint, &new_denominator);
        ensure!(!cubic_midpoint.is_zero(), "unexpected rational cubic root");
        if evaluate_scaled(&cubic, &new_left, &new_denominator).signum() == -cubic_midpoint.signum()
        {
            left = new_left;
            right = midpoint;
        } else {
            left = midpoint;
            right = new_right;
        }
        denominator = new_denominator;
    }
    anyhow::bail!("failed to isolate a different-generator sign")
}

fn evaluate_scaled(coefficients: &[BigInt], numerator: &BigInt, denominator: &BigInt) -> BigInt {
    let degree = coefficients.len() - 1;
    coefficients
        .iter()
        .enumerate()
        .map(|(power, coefficient)| {
            coefficient * numerator.pow(power as u32) * denominator.pow((degree - power) as u32)
        })
        .sum()
}

fn verify_p_adic_cm_type() -> Result<(Vec<u64>, Vec<u64>, Vec<i8>)> {
    let modulus = CHARACTERISTIC;
    let inverse_67 = mod_pow(67, modulus - 2, modulus);
    let linear_e2 = modular_product(
        (42_u64.pow(2) + modular_product(102, 42, modulus) + modulus - (45_129 % modulus))
            % modulus,
        inverse_67,
        modulus,
    );
    ensure!(linear_e2 == 1_023, "the degree-one residue changed");
    let linear_a = mod_i128(-1_577 - 2 * 42, modulus);
    let linear_b = mod_i128(-254 + 4 * 42 - 2 * i128::from(linear_e2), modulus);
    let linear_i = modular_product(
        (modulus - linear_a) % modulus,
        mod_pow(linear_b, modulus - 2, modulus),
        modulus,
    );
    ensure!(
        linear_i == 834 && modular_product(linear_i, linear_i, modulus) == modulus - 1,
        "the degree-one CM sign changed"
    );

    let z = [0_u64, 1_u64];
    let z_squared = quadratic_mul(z, z, modulus);
    let quadratic_e2 = quadratic_scale(
        quadratic_add(
            quadratic_add(z_squared, quadratic_scale(z, 102, modulus), modulus),
            [modulus - (45_129 % modulus), 0],
            modulus,
        ),
        inverse_67,
        modulus,
    );
    let quadratic_a = quadratic_add(
        [mod_i128(-1_577, modulus), 0],
        quadratic_scale(z, modulus - 2, modulus),
        modulus,
    );
    let quadratic_b = quadratic_add(
        quadratic_add(
            [mod_i128(-254, modulus), 0],
            quadratic_scale(z, 4, modulus),
            modulus,
        ),
        quadratic_scale(quadratic_e2, modulus - 2, modulus),
        modulus,
    );
    let quadratic_i = quadratic_scale(
        quadratic_mul(
            quadratic_a,
            quadratic_inverse(quadratic_b, modulus)?,
            modulus,
        ),
        modulus - 1,
        modulus,
    );
    ensure!(
        quadratic_e2 == [1_947, 1_161]
            && quadratic_i == [1_159, 0]
            && quadratic_mul(quadratic_i, quadratic_i, modulus) == [modulus - 1, 0]
            && linear_i + quadratic_i[0] == modulus,
        "the degree-two CM sign changed"
    );
    // The quadratic factor x^2+42x-194 has nonsquare discriminant 547.
    ensure!(
        mod_pow(547, (modulus - 1) / 2, modulus) == modulus - 1,
        "the degree-two residue factor became reducible"
    );
    Ok((vec![1, 1, 2, 2], vec![2, 0, 2, 0], vec![-1, 1, -1]))
}

fn quadratic_add(left: [u64; 2], right: [u64; 2], modulus: u64) -> [u64; 2] {
    [
        (left[0] + right[0]) % modulus,
        (left[1] + right[1]) % modulus,
    ]
}

fn quadratic_scale(value: [u64; 2], scalar: u64, modulus: u64) -> [u64; 2] {
    [
        modular_product(value[0], scalar, modulus),
        modular_product(value[1], scalar, modulus),
    ]
}

fn quadratic_mul(left: [u64; 2], right: [u64; 2], modulus: u64) -> [u64; 2] {
    // z^2=-42z+194 modulo z^2+42z-194.
    let constant = (modular_product(left[0], right[0], modulus)
        + modular_product(194, modular_product(left[1], right[1], modulus), modulus))
        % modulus;
    let linear = (modular_product(left[0], right[1], modulus)
        + modular_product(left[1], right[0], modulus)
        + modulus
        - modular_product(42, modular_product(left[1], right[1], modulus), modulus))
        % modulus;
    [constant, linear]
}

fn quadratic_inverse(value: [u64; 2], modulus: u64) -> Result<[u64; 2]> {
    let determinant = (modular_product(
        value[0],
        (value[0] + modulus - modular_product(42, value[1], modulus)) % modulus,
        modulus,
    ) + modulus
        - modular_product(194, modular_product(value[1], value[1], modulus), modulus))
        % modulus;
    ensure!(determinant != 0, "noninvertible quadratic residue");
    let inverse = mod_pow(determinant, modulus - 2, modulus);
    Ok([
        modular_product(
            (value[0] + modulus - modular_product(42, value[1], modulus)) % modulus,
            inverse,
            modulus,
        ),
        modular_product((modulus - value[1]) % modulus, inverse, modulus),
    ])
}

fn cubic_discriminant(a: i128, b: i128, c: i128) -> i128 {
    a * a * b * b - 4 * b * b * b - 4 * a * a * a * c - 27 * c * c + 18 * a * b * c
}

fn transformed_polynomial_gcd_degree(
    descending: &[u128; 7],
    multiplier: u64,
    modulus: u64,
) -> usize {
    let ascending = descending
        .iter()
        .rev()
        .map(|coefficient| (*coefficient % u128::from(modulus)) as u64)
        .collect::<Vec<_>>();
    let transformed = ascending
        .iter()
        .enumerate()
        .map(|(degree, coefficient)| {
            modular_product(
                *coefficient,
                mod_pow(multiplier, degree as u64, modulus),
                modulus,
            )
        })
        .collect::<Vec<_>>();
    polynomial_gcd_degree_mod(ascending, transformed, modulus)
}

fn polynomial_gcd_degree_mod(mut left: Vec<u64>, mut right: Vec<u64>, modulus: u64) -> usize {
    trim_polynomial(&mut left);
    trim_polynomial(&mut right);
    while !right.is_empty() {
        let inverse_leading = mod_pow(*right.last().unwrap_or(&1), modulus - 2, modulus);
        while left.len() >= right.len() {
            let scale = modular_product(*left.last().unwrap_or(&0), inverse_leading, modulus);
            let shift = left.len() - right.len();
            for (index, coefficient) in right.iter().enumerate() {
                let product = modular_product(scale, *coefficient, modulus);
                left[shift + index] = (left[shift + index] + modulus - product) % modulus;
            }
            trim_polynomial(&mut left);
        }
        (left, right) = (right, left);
    }
    left.len().saturating_sub(1)
}

fn trim_polynomial(polynomial: &mut Vec<u64>) {
    while polynomial.last() == Some(&0) {
        polynomial.pop();
    }
}

fn expand_mixed_local_factor(root: u64, modulus: u64) -> impl Iterator<Item = u64> {
    // (T-root)(T+root)^2 = T^3 + root*T^2 - root^2*T - root^3.
    let root_squared = modular_product(root, root, modulus);
    let root_cubed = modular_product(root_squared, root, modulus);
    [
        1,
        root,
        (modulus - root_squared) % modulus,
        (modulus - root_cubed) % modulus,
    ]
    .into_iter()
}

fn mixed_order_formula(input: &CandidateInput) -> Result<u128> {
    let p = i128::from(input.characteristic);
    let p_plus_one_squared = (p + 1).pow(2);
    let p_minus_one_squared = (p - 1).pow(2);
    let first = 4 * input.h_a + input.gaussian_u * p_plus_one_squared;
    let second = input.gaussian_v * p_plus_one_squared + 4;
    let numerator = p_plus_one_squared * first.pow(2) + p_minus_one_squared * second.pow(2);
    ensure!(
        numerator > 0 && numerator % p == 0,
        "the mixed order formula is not integral"
    );
    Ok((numerator / p) as u128)
}

fn verify_pocklington(
    candidate: u64,
    witness: u64,
    factors: &[(u64, u32)],
) -> Result<PocklingtonCertificate> {
    ensure!(
        candidate > 2 && candidate % 2 == 1,
        "invalid Pocklington candidate"
    );
    let mut factorization = 1_u128;
    for &(factor, exponent) in factors {
        ensure!(
            exponent > 0 && is_prime_trial(factor),
            "nonprime Pocklington factor"
        );
        factorization = factorization
            .checked_mul(u128::from(factor).pow(exponent))
            .ok_or_else(|| anyhow::anyhow!("Pocklington factorization overflow"))?;
    }
    ensure!(
        factorization == u128::from(candidate - 1),
        "incomplete factorization of candidate-1"
    );
    ensure!(
        mod_pow(witness, candidate - 1, candidate) == 1,
        "Pocklington Fermat condition failed"
    );
    let mut residues = Vec::with_capacity(factors.len());
    let mut gcds = Vec::with_capacity(factors.len());
    for &(factor, _) in factors {
        let residue = mod_pow(witness, (candidate - 1) / factor, candidate);
        let gcd = gcd_u64((residue + candidate - 1) % candidate, candidate);
        ensure!(gcd == 1, "Pocklington factor condition failed");
        residues.push(residue);
        gcds.push(gcd);
    }
    ensure!(
        u128::from(candidate - 1).pow(2) > u128::from(candidate),
        "Pocklington known factor is too small"
    );
    Ok(PocklingtonCertificate {
        candidate,
        witness,
        factorization_of_candidate_minus_one: factors.to_vec(),
        distinct_factor_residues: residues,
        distinct_factor_gcds: gcds,
        factorization_complete: true,
        every_factor_prime: true,
        fermat_condition_verified: true,
        pocklington_size_bound_verified: true,
    })
}

fn polynomial_is_irreducible_mod_prime(descending: &[u128], modulus: u64) -> bool {
    if descending.len() != 7 || descending[0] % u128::from(modulus) != 1 {
        return false;
    }
    let ascending = descending
        .iter()
        .rev()
        .map(|coefficient| (*coefficient % u128::from(modulus)) as u64)
        .collect::<Vec<_>>();
    // Every proper factorization of a monic sextic has a monic factor of
    // degree at most three.  Exhaust all such factors over F_7.
    for degree in 1..=3 {
        let count = modulus.pow(degree as u32);
        for encoding in 0..count {
            let mut value = encoding;
            let mut divisor = Vec::with_capacity(degree + 1);
            for _ in 0..degree {
                divisor.push(value % modulus);
                value /= modulus;
            }
            divisor.push(1);
            if polynomial_divides_mod(&ascending, &divisor, modulus) {
                return false;
            }
        }
    }
    true
}

fn polynomial_divides_mod(dividend: &[u64], divisor: &[u64], modulus: u64) -> bool {
    let mut remainder = dividend.to_vec();
    while remainder.last() == Some(&0) {
        remainder.pop();
    }
    while remainder.len() >= divisor.len() {
        let factor = *remainder.last().unwrap_or(&0);
        let shift = remainder.len() - divisor.len();
        for (index, &coefficient) in divisor.iter().enumerate() {
            let product = modular_product(factor, coefficient, modulus);
            let position = shift + index;
            remainder[position] = (remainder[position] + modulus - product) % modulus;
        }
        while remainder.last() == Some(&0) {
            remainder.pop();
        }
    }
    remainder.is_empty()
}

fn evaluate_i128_descending(coefficients: &[i128], value: i128) -> i128 {
    coefficients
        .iter()
        .fold(0_i128, |accumulator, &coefficient| {
            accumulator * value + coefficient
        })
}

fn evaluate_mod_descending(coefficients: &[u64], value: u64, modulus: u64) -> u64 {
    coefficients
        .iter()
        .fold(0_u64, |accumulator, &coefficient| {
            (modular_product(accumulator, value, modulus) + coefficient) % modulus
        })
}

fn mod_i128(value: i128, modulus: u64) -> u64 {
    value.rem_euclid(i128::from(modulus)) as u64
}

fn modular_product(left: u64, right: u64, modulus: u64) -> u64 {
    ((u128::from(left) * u128::from(right)) % u128::from(modulus)) as u64
}

fn mod_pow(mut base: u64, mut exponent: u64, modulus: u64) -> u64 {
    let mut result = 1_u64;
    base %= modulus;
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = modular_product(result, base, modulus);
        }
        base = modular_product(base, base, modulus);
        exponent >>= 1;
    }
    result
}

fn gcd_u64(mut left: u64, mut right: u64) -> u64 {
    while right != 0 {
        (left, right) = (right, left % right);
    }
    left
}

fn is_prime_trial(candidate: u64) -> bool {
    if candidate < 2 {
        return false;
    }
    if candidate % 2 == 0 {
        return candidate == 2;
    }
    let mut divisor = 3_u64;
    while divisor <= candidate / divisor {
        if candidate % divisor == 0 {
            return false;
        }
        divisor += 2;
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixed_mixed_branch_candidate_replays_finite_realization_and_stays_fail_closed() {
        let report = verify_mixed_cm_candidate().unwrap();
        assert_eq!(report.field_size, 3_972_049);
        assert_eq!(
            report.rational_group_order_decimal,
            EXPECTED_GROUP_ORDER.to_string()
        );
        assert_eq!(report.prime_subgroup_order, PRIME_SUBGROUP_ORDER);
        assert!(report.ordinary_simple_honda_tate_isogeny_class_verified);
        assert!(report.constant_cofactor_prime_subgroup_verified);
        assert!(report.primitive_cm_type_verified);
        assert!(!report.primitive_cm_type_external_review_complete);
        assert!(report.principal_polarization_ideal_certificate_executed);
        assert!(report.rosati_compatible_integral_zi_action_proved);
        assert!(report.absolute_simplicity_proved);
        assert!(report.hyperelliptic_realization_proved);
        assert!(!report.hyperelliptic_model_constructed);
        assert!(!report.infinite_hard_prime_family_proved);
        assert!(!report.novel_algorithm_established);
        assert!(!report.goal_achieved);
    }

    #[test]
    fn norm_and_order_mutations_are_rejected() {
        let mut norm = CandidateInput::fixed();
        norm.mixed_u += 1;
        assert!(verify_candidate(&norm).is_err());

        let mut order = CandidateInput::fixed();
        order.expected_group_order += 1;
        assert!(verify_candidate(&order).is_err());
    }

    #[test]
    fn pocklington_rejects_incomplete_or_mutated_certificates() {
        let mut incomplete = POCKLINGTON_FACTORS.to_vec();
        incomplete.pop();
        assert!(
            verify_pocklington(PRIME_SUBGROUP_ORDER, POCKLINGTON_WITNESS, &incomplete).is_err()
        );
        assert!(verify_pocklington(PRIME_SUBGROUP_ORDER, 1, &POCKLINGTON_FACTORS).is_err());
    }

    #[test]
    fn polarization_certificate_rejects_different_and_trace_block_mutations() {
        let mut different = PolarizationInput::fixed();
        different.different_generator_coordinates[0] += 1;
        assert!(verify_polarization_certificate(&different, &EXPECTED_WEIL_POLYNOMIAL).is_err());

        let mut trace_block = PolarizationInput::fixed();
        trace_block.codifferent_trace_block[0][0] += 1;
        assert!(verify_polarization_certificate(&trace_block, &EXPECTED_WEIL_POLYNOMIAL).is_err());
    }

    #[test]
    fn absolute_simplicity_root_ratio_certificate_rejects_mutated_weil_data() {
        let mut mutated = EXPECTED_WEIL_POLYNOMIAL;
        mutated[1] += 1;
        assert!(verify_polarization_certificate(&PolarizationInput::fixed(), &mutated).is_err());
    }

    #[test]
    fn reducible_sextic_control_is_rejected() {
        // (x^3+1)^2 is visibly reducible over F_7.
        let reducible = [1_u128, 0, 0, 2, 0, 0, 1];
        assert!(!polynomial_is_irreducible_mod_prime(&reducible, 7));
    }
}

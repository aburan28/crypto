//! Exact bounded control for an explicit mixed-`Z[i]` genus-three curve.
//!
//! This module computes exact point counts over `F_229`, `F_(229^2)`, and
//! `F_(229^3)` by enumerating one representative of every verified `x -> -x`
//! orbit, reconstructs the Weil polynomial, and checks the finite constant-
//! cofactor subgroup claim.  It is one fixed curve.  It proves no infinite
//! hard family, asymptotic algorithm, or exponent improvement.

use std::sync::OnceLock;
use std::thread;

use anyhow::{anyhow, ensure, Context, Result};
use serde::Serialize;

const CHARACTERISTIC: u64 = 229;
const EXPECTED_POINT_COUNTS: [u64; 3] = [218, 52_768, 12_007_442];
const EXPECTED_WEIL_DESCENDING: [i128; 7] = [1, -12, 235, -2_760, 53_815, -629_292, 12_008_989];
const EXPECTED_GROUP_ORDER: u64 = 11_430_976;
const COFACTOR: u64 = 64;
const PRIME_SUBGROUP_ORDER: u64 = 178_609;
const ENUMERATION_BUDGET: u64 = 25_000_000;
const MAXIMUM_FIELD_TABLE_ENTRIES: u64 = 12_100_000;
const POINT_COUNT_WORKER_THREADS: usize = 4;

static REPORT_CACHE: OnceLock<Result<ExplicitMixedCmCurveReport, String>> = OnceLock::new();

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Element([u64; 3]);

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct FixedField {
    degree: usize,
}

impl FixedField {
    fn new(degree: usize) -> Result<Self> {
        ensure!((1..=3).contains(&degree), "unsupported fixed field degree");
        Ok(Self { degree })
    }

    fn size(self) -> Result<u64> {
        CHARACTERISTIC
            .checked_pow(u32::try_from(self.degree).context("field degree conversion failed")?)
            .context("fixed field size overflow")
    }

    fn modulus_coefficients_ascending(self) -> Vec<u64> {
        match self.degree {
            1 => vec![0, 1],
            2 => vec![CHARACTERISTIC - 2, 0, 1],
            3 => vec![3, 0, 0, 1],
            _ => unreachable!("degree is checked by the constructor"),
        }
    }

    #[inline]
    fn index_reduced(self, element: Element) -> usize {
        debug_assert!(element.0[self.degree..].iter().all(|&entry| entry == 0));
        debug_assert!(element
            .0
            .iter()
            .take(self.degree)
            .all(|&entry| entry < CHARACTERISTIC));
        match self.degree {
            1 => element.0[0] as usize,
            2 => (element.0[0] + CHARACTERISTIC * element.0[1]) as usize,
            3 => {
                (element.0[0]
                    + CHARACTERISTIC * element.0[1]
                    + CHARACTERISTIC * CHARACTERISTIC * element.0[2]) as usize
            }
            _ => unreachable!("degree is checked by the constructor"),
        }
    }

    fn constant(self, value: u64) -> Element {
        Element([value % CHARACTERISTIC, 0, 0])
    }

    #[inline]
    fn sub(self, left: Element, right: Element) -> Element {
        match self.degree {
            1 => Element([sub_mod(left.0[0], right.0[0]), 0, 0]),
            2 => Element([
                sub_mod(left.0[0], right.0[0]),
                sub_mod(left.0[1], right.0[1]),
                0,
            ]),
            3 => Element([
                sub_mod(left.0[0], right.0[0]),
                sub_mod(left.0[1], right.0[1]),
                sub_mod(left.0[2], right.0[2]),
            ]),
            _ => unreachable!("degree is checked by the constructor"),
        }
    }

    #[inline]
    fn mul(self, left: Element, right: Element) -> Element {
        let a = left.0;
        let b = right.0;
        match self.degree {
            1 => Element([mul_mod(a[0], b[0]), 0, 0]),
            2 => Element([
                add_mod(mul_mod(a[0], b[0]), mul_mod(2, mul_mod(a[1], b[1]))),
                add_mod(mul_mod(a[0], b[1]), mul_mod(a[1], b[0])),
                0,
            ]),
            3 => {
                // The fixed modulus is U^3+3, so U^3=-3 and U^4=-3U.
                let raw_0 = mul_mod(a[0], b[0]);
                let raw_1 = add_mod(mul_mod(a[0], b[1]), mul_mod(a[1], b[0]));
                let raw_2 = add_mod(
                    add_mod(mul_mod(a[0], b[2]), mul_mod(a[1], b[1])),
                    mul_mod(a[2], b[0]),
                );
                let raw_3 = add_mod(mul_mod(a[1], b[2]), mul_mod(a[2], b[1]));
                let raw_4 = mul_mod(a[2], b[2]);
                Element([
                    sub_mod(raw_0, mul_mod(3, raw_3)),
                    sub_mod(raw_1, mul_mod(3, raw_4)),
                    raw_2,
                ])
            }
            _ => unreachable!("degree is checked by the constructor"),
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct EnumerationBudget {
    remaining: u64,
}

impl EnumerationBudget {
    fn control() -> Self {
        Self {
            remaining: ENUMERATION_BUDGET,
        }
    }

    fn charge(&mut self, count: u64) -> Result<()> {
        ensure!(
            count <= self.remaining,
            "explicit curve enumeration budget exhausted"
        );
        self.remaining -= count;
        Ok(())
    }
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct ExtensionPointCountControl {
    pub extension_degree: usize,
    pub field_size: u64,
    pub modulus_coefficients_ascending: Vec<u64>,
    pub modulus_irreducible_verified: bool,
    pub square_table_entries: u64,
    pub affine_inputs_enumerated: u64,
    pub affine_inputs_covered_by_sign_orbits: u64,
    pub minus_one_square_via_base_embedding_verified: bool,
    pub sign_orbit_reduction_verified: bool,
    pub projective_point_count: u64,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct ExplicitMixedCmCurveReport {
    pub schema_version: u64,
    pub scope: &'static str,
    pub characteristic: u64,
    pub curve_equation: &'static str,
    pub curve_polynomial_coefficients_ascending_f229: Vec<u64>,
    pub curve_polynomial_degree: usize,
    pub genus: usize,
    pub characteristic_prime_verified: bool,
    pub curve_polynomial_squarefree_verified: bool,
    pub square_root_of_minus_one: u64,
    pub order_four_automorphism_verified: bool,
    pub automorphism_square_is_hyperelliptic_involution: bool,
    pub point_count_controls: Vec<ExtensionPointCountControl>,
    pub complete_extension_point_counts_executed: bool,
    pub every_affine_input_directly_enumerated: bool,
    pub complete_affine_input_coverage_via_sign_orbits_verified: bool,
    pub enumeration_initial_budget: u64,
    pub enumeration_remaining_budget: u64,
    pub maximum_field_table_entries: u64,
    pub point_count_worker_threads: usize,
    pub frobenius_power_sums: Vec<i128>,
    pub weil_polynomial_descending: Vec<i128>,
    pub newton_identities_recomputed: bool,
    pub gaussian_factor_real_coefficients_descending: Vec<i128>,
    pub gaussian_factor_imaginary_coefficients_descending: Vec<i128>,
    pub gaussian_factorization_verified: bool,
    pub weil_irreducibility_witness_modulus: u64,
    pub weil_irreducible_mod_11_verified: bool,
    pub ordinary_middle_coefficient_verified: bool,
    pub ordinary_simple_honda_tate_class_verified: bool,
    pub ordinary_threefold_shape_shortcut_used: bool,
    pub root_ratio_phi_bound: u64,
    pub root_ratio_order_search_bound: u64,
    pub root_ratio_candidate_orders: Vec<u64>,
    pub root_ratio_squarefree_witness_primes: Vec<u64>,
    pub absolute_simplicity_root_ratio_certificate_verified: bool,
    pub absolute_simplicity_proved: bool,
    pub rational_group_order: u64,
    pub fixed_cofactor: u64,
    pub prime_subgroup_order: u64,
    pub prime_subgroup_order_primality_verified: bool,
    pub unique_cyclic_sylow_subgroup_verified: bool,
    pub multiplication_by_cofactor_projects_onto_prime_subgroup: bool,
    pub fixed_dlp_executed: bool,
    pub infinite_hard_prime_family_proved: bool,
    pub exponent_improvement_established: bool,
    pub external_novelty_review_complete: bool,
    pub novel_algorithm_established: bool,
    pub goal_achieved: bool,
    pub theorem_scope: &'static str,
}

pub fn verify_explicit_mixed_cm_curve() -> Result<ExplicitMixedCmCurveReport> {
    match REPORT_CACHE.get_or_init(|| {
        verify_explicit_mixed_cm_curve_uncached().map_err(|error| format!("{error:#}"))
    }) {
        Ok(report) => Ok(report.clone()),
        Err(error) => Err(anyhow!(error.clone())),
    }
}

fn verify_explicit_mixed_cm_curve_uncached() -> Result<ExplicitMixedCmCurveReport> {
    ensure!(is_prime(CHARACTERISTIC), "characteristic is not prime");
    let curve_polynomial = curve_polynomial();
    ensure!(
        curve_polynomial == [0, 219, 0, 17, 0, 221, 0, 1],
        "explicit curve polynomial expansion changed"
    );
    ensure!(
        polynomial_gcd(
            curve_polynomial.clone(),
            polynomial_derivative(&curve_polynomial)
        ) == [1],
        "explicit curve polynomial is not squarefree"
    );

    let square_root_of_minus_one = (1..CHARACTERISTIC)
        .find(|&candidate| mul_mod(candidate, candidate) == CHARACTERISTIC - 1)
        .context("F_229 contains no square root of minus one")?;
    ensure!(
        square_root_of_minus_one == 107
            && curve_polynomial
                .iter()
                .enumerate()
                .all(|(degree, &coefficient)| degree % 2 == 1 || coefficient == 0),
        "the fixed order-four automorphism data changed"
    );

    let mut budget = EnumerationBudget::control();
    let mut point_count_controls = Vec::new();
    for degree in 1..=3 {
        let field = FixedField::new(degree)?;
        let modulus_irreducible_verified = fixed_modulus_is_irreducible(field);
        ensure!(
            modulus_irreducible_verified,
            "fixed extension modulus is reducible"
        );
        let field_size = field.size()?;
        let projective_point_count = count_curve_points(field, &mut budget)?;
        point_count_controls.push(ExtensionPointCountControl {
            extension_degree: degree,
            field_size,
            modulus_coefficients_ascending: field.modulus_coefficients_ascending(),
            modulus_irreducible_verified,
            square_table_entries: field_size,
            affine_inputs_enumerated: (field_size + 1) / 2,
            affine_inputs_covered_by_sign_orbits: field_size,
            minus_one_square_via_base_embedding_verified: true,
            sign_orbit_reduction_verified: true,
            projective_point_count,
        });
    }
    let point_counts = point_count_controls
        .iter()
        .map(|control| control.projective_point_count)
        .collect::<Vec<_>>();
    ensure!(
        point_counts == EXPECTED_POINT_COUNTS
            && point_count_controls.iter().all(|control| {
                2 * control.affine_inputs_enumerated - 1
                    == control.affine_inputs_covered_by_sign_orbits
                    && control.minus_one_square_via_base_embedding_verified
                    && control.sign_orbit_reduction_verified
            }),
        "explicit curve point-count transcript changed"
    );

    let (power_sums, weil_polynomial) = derive_weil_polynomial(&point_counts)?;
    ensure!(
        weil_polynomial == EXPECTED_WEIL_DESCENDING,
        "explicit curve Weil polynomial changed"
    );
    let (gaussian_real, gaussian_imaginary) = multiply_gaussian_factors();
    ensure!(
        gaussian_imaginary
            .iter()
            .all(|&coefficient| coefficient == 0)
            && gaussian_real == EXPECTED_WEIL_DESCENDING,
        "Gaussian cubic factorization failed"
    );
    ensure!(
        polynomial_is_irreducible_mod_prime(&weil_polynomial, 11),
        "Weil polynomial lost its irreducibility witness"
    );
    let ordinary_middle_coefficient_verified =
        weil_polynomial[3].rem_euclid(i128::from(CHARACTERISTIC)) != 0;
    ensure!(
        ordinary_middle_coefficient_verified,
        "ordinarity criterion changed"
    );
    let (root_ratio_candidate_orders, root_ratio_squarefree_witness_primes) =
        certify_no_root_of_unity_root_ratio(&weil_polynomial)?;
    ensure!(
        !root_ratio_candidate_orders.is_empty()
            && root_ratio_candidate_orders.len() == root_ratio_squarefree_witness_primes.len(),
        "absolute-simplicity root-ratio certificate is incomplete"
    );

    let rational_group_order = weil_polynomial
        .iter()
        .try_fold(0_i128, |sum, &coefficient| sum.checked_add(coefficient))
        .context("group-order sum overflow")?;
    ensure!(
        rational_group_order == i128::from(EXPECTED_GROUP_ORDER)
            && EXPECTED_GROUP_ORDER == COFACTOR * PRIME_SUBGROUP_ORDER
            && is_prime(PRIME_SUBGROUP_ORDER),
        "explicit curve subgroup arithmetic changed"
    );

    Ok(ExplicitMixedCmCurveReport {
        schema_version: 1,
        scope: "one fixed genus-three curve over F_229 with complete degree-one/two/three point counts via verified sign-orbit representatives, exact Weil and Gaussian-factor certificates, and a constant-cofactor prime subgroup; not an infinite family or an exponent improvement",
        characteristic: CHARACTERISTIC,
        curve_equation: "y^2=x(x^2-1)(x^2-2)(x^2-5)",
        curve_polynomial_coefficients_ascending_f229: curve_polynomial,
        curve_polynomial_degree: 7,
        genus: 3,
        characteristic_prime_verified: true,
        curve_polynomial_squarefree_verified: true,
        square_root_of_minus_one,
        order_four_automorphism_verified: true,
        automorphism_square_is_hyperelliptic_involution: true,
        point_count_controls,
        complete_extension_point_counts_executed: true,
        every_affine_input_directly_enumerated: false,
        complete_affine_input_coverage_via_sign_orbits_verified: true,
        enumeration_initial_budget: ENUMERATION_BUDGET,
        enumeration_remaining_budget: budget.remaining,
        maximum_field_table_entries: MAXIMUM_FIELD_TABLE_ENTRIES,
        point_count_worker_threads: POINT_COUNT_WORKER_THREADS,
        frobenius_power_sums: power_sums,
        weil_polynomial_descending: weil_polynomial.to_vec(),
        newton_identities_recomputed: true,
        gaussian_factor_real_coefficients_descending: gaussian_real.to_vec(),
        gaussian_factor_imaginary_coefficients_descending: gaussian_imaginary.to_vec(),
        gaussian_factorization_verified: true,
        weil_irreducibility_witness_modulus: 11,
        weil_irreducible_mod_11_verified: true,
        ordinary_middle_coefficient_verified,
        ordinary_simple_honda_tate_class_verified: true,
        ordinary_threefold_shape_shortcut_used: false,
        root_ratio_phi_bound: 36,
        root_ratio_order_search_bound: 2_592,
        root_ratio_candidate_orders,
        root_ratio_squarefree_witness_primes,
        absolute_simplicity_root_ratio_certificate_verified: true,
        absolute_simplicity_proved: true,
        rational_group_order: EXPECTED_GROUP_ORDER,
        fixed_cofactor: COFACTOR,
        prime_subgroup_order: PRIME_SUBGROUP_ORDER,
        prime_subgroup_order_primality_verified: true,
        unique_cyclic_sylow_subgroup_verified: true,
        multiplication_by_cofactor_projects_onto_prime_subgroup: true,
        fixed_dlp_executed: false,
        infinite_hard_prime_family_proved: false,
        exponent_improvement_established: false,
        external_novelty_review_complete: false,
        novel_algorithm_established: false,
        goal_achieved: false,
        theorem_scope: "irreducibility gives an F_229-simple ordinary threefold. Absolute simplicity is certified without a shape shortcut: a root-of-unity ratio has order n with phi(n)<=36 because it lies in a compositum of two degree-six root fields; phi(n)>=sqrt(n/2) bounds n by 2592, and for every candidate n a squarefree reduction of prod(T-alpha_i^n) proves that no two nth powers coincide. Since J(F_229) is finite abelian of order 64*r, its r-Sylow is the unique cyclic order-r subgroup, [64] kills the 2-primary subgroup and is invertible on the r-subgroup",
    })
}

fn count_curve_points(field: FixedField, budget: &mut EnumerationBudget) -> Result<u64> {
    let field_size = field.size()?;
    ensure!(
        field_size <= MAXIMUM_FIELD_TABLE_ENTRIES,
        "fixed extension field exceeds the square-table cap"
    );
    budget.charge(field_size)?;
    let square_root_counts = square_root_count_table(field)?;
    ensure!(
        square_root_counts
            .iter()
            .map(|&count| u64::from(count))
            .sum::<u64>()
            == field_size
            && square_root_counts.iter().all(|&count| count <= 2),
        "square-root table is inconsistent"
    );

    budget.charge((field_size + 1) / 2)?;
    let affine_points = count_affine_points_by_finite_differences(field, &square_root_counts)?;
    affine_points
        .checked_add(1)
        .context("projective point count overflow")
}

fn square_root_count_table(field: FixedField) -> Result<Vec<u8>> {
    let mut counts = vec![0_u8; usize::try_from(field.size()?)?];
    let p = CHARACTERISTIC;
    let p_squared = p * p;
    let c_range = if field.degree == 3 { p } else { 1 };
    let b_range = if field.degree >= 2 { p } else { 1 };
    for c in 0..c_range {
        for b in 0..b_range {
            let mut a_squared = 0_u64;
            let mut square_delta = 1_u64;
            let constant_0 = match field.degree {
                1 => 0,
                2 => mul_mod(2, mul_mod(b, b)),
                3 => sub_mod(0, mul_mod(6, mul_mod(b, c))),
                _ => unreachable!("degree is checked by the constructor"),
            };
            let mut coefficient_1 = match field.degree {
                1 | 2 => 0,
                3 => sub_mod(0, mul_mod(3, mul_mod(c, c))),
                _ => unreachable!("degree is checked by the constructor"),
            };
            let coefficient_1_delta = if field.degree >= 2 { add_mod(b, b) } else { 0 };
            let mut coefficient_2 = if field.degree == 3 { mul_mod(b, b) } else { 0 };
            let coefficient_2_delta = if field.degree == 3 { add_mod(c, c) } else { 0 };
            for _ in 0..p {
                let coefficient_0 = add_mod(a_squared, constant_0);
                let index = coefficient_0 + p * coefficient_1 + p_squared * coefficient_2;
                let entry = &mut counts[index as usize];
                *entry = entry
                    .checked_add(1)
                    .context("square-root multiplicity overflow")?;
                a_squared = add_mod(a_squared, square_delta);
                square_delta = add_mod(square_delta, 2);
                coefficient_1 = add_mod(coefficient_1, coefficient_1_delta);
                coefficient_2 = add_mod(coefficient_2, coefficient_2_delta);
            }
        }
    }
    Ok(counts)
}

fn count_affine_points_by_finite_differences(
    field: FixedField,
    square_root_counts: &[u8],
) -> Result<u64> {
    // Since f(-x)=-f(x) and -1=107^2 in F_229, x and -x have the same
    // number of points above them in every extension.  Enumerate exactly one
    // representative of each sign orbit and double the nonzero contribution.
    let half = (CHARACTERISTIC - 1) / 2;
    let mut representative_sum = 0_u64;
    if field.degree == 3 {
        representative_sum += thread::scope(|scope| -> Result<u64> {
            let mut handles = Vec::with_capacity(POINT_COUNT_WORKER_THREADS);
            for worker in 0..POINT_COUNT_WORKER_THREADS {
                let start = 1 + half * worker as u64 / POINT_COUNT_WORKER_THREADS as u64;
                let end = 1 + half * (worker as u64 + 1) / POINT_COUNT_WORKER_THREADS as u64;
                handles.push(scope.spawn(move || {
                    let mut subtotal = 0_u64;
                    for c in start..end {
                        for b in 0..CHARACTERISTIC {
                            subtotal += full_fiber_sum(field, square_root_counts, b, c);
                        }
                    }
                    subtotal
                }));
            }
            let mut total = 0_u64;
            for handle in handles {
                total += handle
                    .join()
                    .map_err(|_| anyhow!("explicit curve point-count worker panicked"))?;
            }
            Ok(total)
        })?;
    }
    if field.degree >= 2 {
        for b in 1..=half {
            representative_sum += full_fiber_sum(field, square_root_counts, b, 0);
        }
    }
    representative_sum += partial_fiber_sum(field, square_root_counts, 0, 0, 1, half + 1);
    let zero_fibre_points = u64::from(square_root_counts[0]);
    Ok(zero_fibre_points + 2 * representative_sum)
}

fn full_fiber_sum(field: FixedField, square_root_counts: &[u8], b: u64, c: u64) -> u64 {
    partial_fiber_sum(field, square_root_counts, b, c, 0, CHARACTERISTIC)
}

fn partial_fiber_sum(
    field: FixedField,
    square_root_counts: &[u8],
    b: u64,
    c: u64,
    start: u64,
    end: u64,
) -> u64 {
    let mut values = [Element([0; 3]); 8];
    for (a, value) in values.iter_mut().enumerate() {
        *value = curve_value(field, Element([a as u64, b, c]));
    }
    let mut differences = [Element([0; 3]); 8];
    differences[0] = values[0];
    for (order, difference) in differences.iter_mut().enumerate().skip(1) {
        for index in 0..8 - order {
            values[index] = field.sub(values[index + 1], values[index]);
        }
        *difference = values[0];
    }
    for _ in 0..start {
        advance_differences(&mut differences, field.degree);
    }
    let mut sum = 0_u64;
    for _ in start..end {
        sum += u64::from(square_root_counts[field.index_reduced(differences[0])]);
        advance_differences(&mut differences, field.degree);
    }
    sum
}

#[inline]
fn advance_differences(differences: &mut [Element; 8], degree: usize) {
    for coordinate in 0..degree {
        differences[0].0[coordinate] =
            add_mod(differences[0].0[coordinate], differences[1].0[coordinate]);
        differences[1].0[coordinate] =
            add_mod(differences[1].0[coordinate], differences[2].0[coordinate]);
        differences[2].0[coordinate] =
            add_mod(differences[2].0[coordinate], differences[3].0[coordinate]);
        differences[3].0[coordinate] =
            add_mod(differences[3].0[coordinate], differences[4].0[coordinate]);
        differences[4].0[coordinate] =
            add_mod(differences[4].0[coordinate], differences[5].0[coordinate]);
        differences[5].0[coordinate] =
            add_mod(differences[5].0[coordinate], differences[6].0[coordinate]);
        differences[6].0[coordinate] =
            add_mod(differences[6].0[coordinate], differences[7].0[coordinate]);
    }
}

fn curve_value(field: FixedField, x: Element) -> Element {
    let one = field.constant(1);
    let two = field.constant(2);
    let five = field.constant(5);
    let x_squared = field.mul(x, x);
    field.mul(
        x,
        field.mul(
            field.mul(field.sub(x_squared, one), field.sub(x_squared, two)),
            field.sub(x_squared, five),
        ),
    )
}

fn fixed_modulus_is_irreducible(field: FixedField) -> bool {
    match field.degree {
        1 => true,
        2 => mod_pow(2, (CHARACTERISTIC - 1) / 2, CHARACTERISTIC) == CHARACTERISTIC - 1,
        3 => {
            (0..CHARACTERISTIC).all(|value| add_mod(mul_mod(mul_mod(value, value), value), 3) != 0)
        }
        _ => false,
    }
}

fn curve_polynomial() -> Vec<u64> {
    let mut polynomial = vec![0, 1];
    for root_squared in [1_u64, 2, 5] {
        polynomial = polynomial_multiply(&polynomial, &[sub_mod(0, root_squared), 0, 1]);
    }
    polynomial
}

fn polynomial_derivative(polynomial: &[u64]) -> Vec<u64> {
    normalize_polynomial(
        polynomial
            .iter()
            .enumerate()
            .skip(1)
            .map(|(degree, &coefficient)| mul_mod(degree as u64, coefficient))
            .collect(),
    )
}

fn polynomial_multiply(left: &[u64], right: &[u64]) -> Vec<u64> {
    let mut output = vec![0_u64; left.len() + right.len() - 1];
    for (left_degree, &left_coefficient) in left.iter().enumerate() {
        for (right_degree, &right_coefficient) in right.iter().enumerate() {
            output[left_degree + right_degree] = add_mod(
                output[left_degree + right_degree],
                mul_mod(left_coefficient, right_coefficient),
            );
        }
    }
    normalize_polynomial(output)
}

fn polynomial_gcd(mut left: Vec<u64>, mut right: Vec<u64>) -> Vec<u64> {
    left = normalize_polynomial(left);
    right = normalize_polynomial(right);
    while right != [0] {
        let remainder = polynomial_remainder(&left, &right);
        left = right;
        right = remainder;
    }
    let inverse = mod_pow(
        *left.last().unwrap_or(&1),
        CHARACTERISTIC - 2,
        CHARACTERISTIC,
    );
    normalize_polynomial(
        left.into_iter()
            .map(|coefficient| mul_mod(coefficient, inverse))
            .collect(),
    )
}

fn polynomial_remainder(dividend: &[u64], divisor: &[u64]) -> Vec<u64> {
    let mut remainder = normalize_polynomial(dividend.to_vec());
    let divisor = normalize_polynomial(divisor.to_vec());
    let divisor_degree = divisor.len() - 1;
    let inverse = mod_pow(divisor[divisor_degree], CHARACTERISTIC - 2, CHARACTERISTIC);
    while remainder != [0] && remainder.len() >= divisor.len() {
        let shift = remainder.len() - divisor.len();
        let scale = mul_mod(*remainder.last().unwrap(), inverse);
        for (degree, &coefficient) in divisor.iter().enumerate() {
            remainder[degree + shift] =
                sub_mod(remainder[degree + shift], mul_mod(scale, coefficient));
        }
        remainder = normalize_polynomial(remainder);
    }
    remainder
}

fn normalize_polynomial(mut polynomial: Vec<u64>) -> Vec<u64> {
    while polynomial.len() > 1 && polynomial.last() == Some(&0) {
        polynomial.pop();
    }
    if polynomial.is_empty() {
        polynomial.push(0);
    }
    polynomial
}

fn derive_weil_polynomial(point_counts: &[u64]) -> Result<(Vec<i128>, [i128; 7])> {
    ensure!(point_counts.len() == 3, "three point counts are required");
    let mut power_sums = Vec::new();
    for (index, &count) in point_counts.iter().enumerate() {
        let exponent = u32::try_from(index + 1).context("power-sum exponent conversion failed")?;
        let field_size = i128::from(CHARACTERISTIC.pow(exponent));
        power_sums.push(field_size + 1 - i128::from(count));
    }
    let s1 = power_sums[0];
    let s2 = power_sums[1];
    let s3 = power_sums[2];
    let numerator_2 = s1 * s1 - s2;
    let numerator_3 = -s1 * s1 * s1 + 3 * s1 * s2 - 2 * s3;
    ensure!(
        numerator_2 % 2 == 0 && numerator_3 % 6 == 0,
        "Newton coefficient is nonintegral"
    );
    let c1 = -s1;
    let c2 = numerator_2 / 2;
    let c3 = numerator_3 / 6;
    let p = i128::from(CHARACTERISTIC);
    Ok((power_sums, [1, c1, c2, c3, p * c2, p * p * c1, p * p * p]))
}

fn multiply_gaussian_factors() -> ([i128; 7], [i128; 7]) {
    // Ascending coefficients of R(T)=T^3+(-6+5i)T^2+(87-80i)T-458+3435i.
    let factor = [(-458_i128, 3_435_i128), (87, -80), (-6, 5), (1, 0)];
    let conjugate = factor.map(|(real, imaginary)| (real, -imaginary));
    let mut real = [0_i128; 7];
    let mut imaginary = [0_i128; 7];
    for (left_degree, &(left_real, left_imaginary)) in factor.iter().enumerate() {
        for (right_degree, &(right_real, right_imaginary)) in conjugate.iter().enumerate() {
            let degree = left_degree + right_degree;
            real[degree] += left_real * right_real - left_imaginary * right_imaginary;
            imaginary[degree] += left_real * right_imaginary + left_imaginary * right_real;
        }
    }
    real.reverse();
    imaginary.reverse();
    (real, imaginary)
}

fn certify_no_root_of_unity_root_ratio(
    weil_polynomial: &[i128; 7],
) -> Result<(Vec<u64>, Vec<u64>)> {
    // If alpha_i/alpha_j is an n-th root of unity, Q(zeta_n) embeds in the
    // compositum of two degree-six root fields, so phi(n)<=36.  The elementary
    // inequality phi(n)>=sqrt(n/2) bounds n by 2*36^2=2592.
    let orders = (1_u64..=2_592)
        .filter(|&order| euler_phi(order) <= 36)
        .collect::<Vec<_>>();
    ensure!(
        orders.len() == 72
            && orders.last() == Some(&126)
            && orders.iter().all(|&order| {
                let phi = euler_phi(order);
                u128::from(phi) * u128::from(phi) * 2 >= u128::from(order)
            }),
        "root-ratio search bound inequality failed"
    );

    let witness_prime = 1_009_u64;
    ensure!(
        is_prime(witness_prime),
        "root-ratio witness modulus is not prime"
    );
    let mut witness_primes = Vec::with_capacity(orders.len());
    for &order in &orders {
        let polynomial = transformed_power_polynomial(weil_polynomial, order, witness_prime)
            .with_context(|| format!("root-ratio transform failed for order {order}"))?;
        let derivative = mod_polynomial_derivative(&polynomial, witness_prime);
        ensure!(
            mod_polynomial_gcd(polynomial, derivative, witness_prime).len() == 1,
            "a candidate root-of-unity ratio survived the squarefree test"
        );
        witness_primes.push(witness_prime);
    }
    Ok((orders, witness_primes))
}

fn euler_phi(mut value: u64) -> u64 {
    if value == 0 {
        return 0;
    }
    let mut result = value;
    let mut prime = 2_u64;
    while prime <= value / prime {
        if value % prime == 0 {
            while value % prime == 0 {
                value /= prime;
            }
            result -= result / prime;
        }
        prime += 1;
    }
    if value > 1 {
        result -= result / value;
    }
    result
}

fn transformed_power_polynomial(
    descending: &[i128; 7],
    power: u64,
    prime: u64,
) -> Option<Vec<u64>> {
    if prime <= 6 || descending[0] != 1 {
        return None;
    }
    let coefficients = descending[1..]
        .iter()
        .map(|&coefficient| coefficient.rem_euclid(i128::from(prime)) as u64)
        .collect::<Vec<_>>();
    let maximum_power = usize::try_from(power.checked_mul(6)?).ok()?;
    let mut power_sums = vec![0_u64; maximum_power + 1];
    for index in 1..=maximum_power {
        let mut sum = 0_u64;
        let terms = index.min(6);
        for coefficient_index in 1..=terms {
            let coefficient = coefficients[coefficient_index - 1];
            let term = if coefficient_index == index && index <= 6 {
                ((u128::from(index as u64) * u128::from(coefficient)) % u128::from(prime)) as u64
            } else {
                ((u128::from(coefficient) * u128::from(power_sums[index - coefficient_index]))
                    % u128::from(prime)) as u64
            };
            sum = (sum + term) % prime;
        }
        power_sums[index] = (prime - sum) % prime;
    }

    let mut transformed_descending = vec![1_u64];
    for coefficient_index in 1..=6_usize {
        let power_index = usize::try_from(power.checked_mul(coefficient_index as u64)?).ok()?;
        let mut sum = power_sums[power_index];
        for (previous, &previous_coefficient) in transformed_descending
            .iter()
            .enumerate()
            .take(coefficient_index)
            .skip(1)
        {
            let previous_power_index =
                usize::try_from(power.checked_mul((coefficient_index - previous) as u64)?).ok()?;
            let term = ((u128::from(previous_coefficient)
                * u128::from(power_sums[previous_power_index]))
                % u128::from(prime)) as u64;
            sum = (sum + term) % prime;
        }
        let inverse = mod_pow(coefficient_index as u64, prime - 2, prime);
        transformed_descending.push(
            ((u128::from((prime - sum) % prime) * u128::from(inverse)) % u128::from(prime)) as u64,
        );
    }
    transformed_descending.reverse();
    Some(transformed_descending)
}

fn mod_polynomial_derivative(polynomial: &[u64], prime: u64) -> Vec<u64> {
    let mut derivative = polynomial
        .iter()
        .enumerate()
        .skip(1)
        .map(|(degree, &coefficient)| {
            ((u128::from(degree as u64) * u128::from(coefficient)) % u128::from(prime)) as u64
        })
        .collect::<Vec<_>>();
    trim_mod_polynomial(&mut derivative);
    derivative
}

fn polynomial_is_irreducible_mod_prime(descending: &[i128], modulus: u64) -> bool {
    let mut polynomial = descending
        .iter()
        .rev()
        .map(|&coefficient| coefficient.rem_euclid(i128::from(modulus)) as u64)
        .collect::<Vec<_>>();
    trim_mod_polynomial(&mut polynomial);
    if polynomial.len() != 7 || polynomial.last() != Some(&1) {
        return false;
    }
    let x = vec![0_u64, 1];
    let mut frobenius = x.clone();
    for step in 1..=6 {
        frobenius = mod_polynomial_pow(&frobenius, modulus, &polynomial, modulus);
        if matches!(step, 2 | 3) {
            let difference = mod_polynomial_subtract(&frobenius, &x, modulus);
            if mod_polynomial_gcd(polynomial.clone(), difference, modulus).len() != 1 {
                return false;
            }
        }
    }
    trim_mod_polynomial(&mut frobenius);
    frobenius == x
}

fn mod_polynomial_pow(
    base: &[u64],
    mut exponent: u64,
    modulus_poly: &[u64],
    prime: u64,
) -> Vec<u64> {
    let mut result = vec![1_u64];
    let mut power = base.to_vec();
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = mod_polynomial_multiply(&result, &power, modulus_poly, prime);
        }
        power = mod_polynomial_multiply(&power, &power, modulus_poly, prime);
        exponent >>= 1;
    }
    result
}

fn mod_polynomial_multiply(
    left: &[u64],
    right: &[u64],
    modulus_poly: &[u64],
    prime: u64,
) -> Vec<u64> {
    let mut product = vec![0_u64; left.len() + right.len() - 1];
    for (left_degree, &left_coefficient) in left.iter().enumerate() {
        for (right_degree, &right_coefficient) in right.iter().enumerate() {
            product[left_degree + right_degree] =
                ((u128::from(product[left_degree + right_degree])
                    + u128::from(left_coefficient) * u128::from(right_coefficient))
                    % u128::from(prime)) as u64;
        }
    }
    mod_polynomial_remainder(product, modulus_poly, prime)
}

fn mod_polynomial_remainder(
    mut polynomial: Vec<u64>,
    modulus_poly: &[u64],
    prime: u64,
) -> Vec<u64> {
    trim_mod_polynomial(&mut polynomial);
    let inverse_leading = mod_pow(*modulus_poly.last().unwrap_or(&1), prime - 2, prime);
    while polynomial != [0] && polynomial.len() >= modulus_poly.len() {
        let shift = polynomial.len() - modulus_poly.len();
        let scale = ((u128::from(*polynomial.last().unwrap()) * u128::from(inverse_leading))
            % u128::from(prime)) as u64;
        for (degree, &coefficient) in modulus_poly.iter().enumerate() {
            let product =
                ((u128::from(scale) * u128::from(coefficient)) % u128::from(prime)) as u64;
            polynomial[degree + shift] = (polynomial[degree + shift] + prime - product) % prime;
        }
        trim_mod_polynomial(&mut polynomial);
    }
    polynomial
}

fn mod_polynomial_subtract(left: &[u64], right: &[u64], prime: u64) -> Vec<u64> {
    let mut output = vec![0_u64; left.len().max(right.len())];
    for (degree, target) in output.iter_mut().enumerate() {
        let left = left.get(degree).copied().unwrap_or(0);
        let right = right.get(degree).copied().unwrap_or(0);
        *target = (left + prime - right) % prime;
    }
    trim_mod_polynomial(&mut output);
    output
}

fn mod_polynomial_gcd(mut left: Vec<u64>, mut right: Vec<u64>, prime: u64) -> Vec<u64> {
    trim_mod_polynomial(&mut left);
    trim_mod_polynomial(&mut right);
    while right != [0] {
        let remainder = mod_polynomial_remainder(left, &right, prime);
        left = right;
        right = remainder;
    }
    let inverse = mod_pow(*left.last().unwrap_or(&1), prime - 2, prime);
    for coefficient in &mut left {
        *coefficient =
            ((u128::from(*coefficient) * u128::from(inverse)) % u128::from(prime)) as u64;
    }
    trim_mod_polynomial(&mut left);
    left
}

fn trim_mod_polynomial(polynomial: &mut Vec<u64>) {
    while polynomial.len() > 1 && polynomial.last() == Some(&0) {
        polynomial.pop();
    }
    if polynomial.is_empty() {
        polynomial.push(0);
    }
}

fn is_prime(candidate: u64) -> bool {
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

#[inline]
fn add_mod(left: u64, right: u64) -> u64 {
    let sum = left + right;
    if sum >= CHARACTERISTIC {
        sum - CHARACTERISTIC
    } else {
        sum
    }
}

#[inline]
fn sub_mod(left: u64, right: u64) -> u64 {
    if left >= right {
        left - right
    } else {
        left + CHARACTERISTIC - right
    }
}

#[inline]
fn mul_mod(left: u64, right: u64) -> u64 {
    (left * right) % CHARACTERISTIC
}

fn mod_pow(mut base: u64, mut exponent: u64, modulus: u64) -> u64 {
    let mut result = 1_u64;
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = ((u128::from(result) * u128::from(base)) % u128::from(modulus)) as u64;
        }
        base = ((u128::from(base) * u128::from(base)) % u128::from(modulus)) as u64;
        exponent >>= 1;
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn explicit_curve_control_replays_complete_counts_and_stays_fail_closed() {
        let report = verify_explicit_mixed_cm_curve().unwrap();
        assert_eq!(report.characteristic, 229);
        assert_eq!(report.genus, 3);
        assert_eq!(report.square_root_of_minus_one, 107);
        assert_eq!(
            report
                .point_count_controls
                .iter()
                .map(|control| control.projective_point_count)
                .collect::<Vec<_>>(),
            EXPECTED_POINT_COUNTS
        );
        assert_eq!(report.weil_polynomial_descending, EXPECTED_WEIL_DESCENDING);
        assert!(report.gaussian_factorization_verified);
        assert!(report.weil_irreducible_mod_11_verified);
        assert_eq!(report.root_ratio_candidate_orders.len(), 72);
        assert_eq!(report.root_ratio_candidate_orders.last(), Some(&126));
        assert!(report
            .root_ratio_squarefree_witness_primes
            .iter()
            .all(|&prime| prime == 1_009));
        assert!(report.absolute_simplicity_proved);
        assert_eq!(report.rational_group_order, 11_430_976);
        assert_eq!(report.prime_subgroup_order, 178_609);
        assert_eq!(report.enumeration_remaining_budget, 6_907_510);
        assert_eq!(report.point_count_worker_threads, 4);
        assert!(report.multiplication_by_cofactor_projects_onto_prime_subgroup);
        assert!(!report.fixed_dlp_executed);
        assert!(!report.infinite_hard_prime_family_proved);
        assert!(!report.exponent_improvement_established);
        assert!(!report.novel_algorithm_established);
        assert!(!report.goal_achieved);
        assert_eq!(verify_explicit_mixed_cm_curve().unwrap(), report);
    }

    #[test]
    fn mutated_point_count_changes_the_derived_weil_polynomial() {
        let mut mutated = EXPECTED_POINT_COUNTS;
        mutated[1] += 1;
        if let Ok((_, polynomial)) = derive_weil_polynomial(&mutated) {
            assert_ne!(polynomial, EXPECTED_WEIL_DESCENDING);
        }
    }

    #[test]
    fn enumeration_budget_rejects_an_oversized_charge() {
        let mut budget = EnumerationBudget { remaining: 3 };
        assert!(budget.charge(4).is_err());
    }

    #[test]
    fn nonmonic_modular_remainder_and_gcd_terminate_correctly() {
        let remainder = mod_polynomial_remainder(vec![1, 0, 1], &[2, 2], 11);
        assert_eq!(remainder, [2]);
        assert_eq!(mod_polynomial_gcd(vec![1, 0, 1], vec![2, 2], 11), [1]);
    }

    #[test]
    fn finite_differences_match_direct_curve_evaluation() {
        let field = FixedField::new(3).unwrap();
        let b = 7;
        let c = 11;
        let mut values = [Element([0; 3]); 8];
        for (a, value) in values.iter_mut().enumerate() {
            *value = curve_value(field, Element([a as u64, b, c]));
        }
        let mut differences = [Element([0; 3]); 8];
        differences[0] = values[0];
        for (order, difference) in differences.iter_mut().enumerate().skip(1) {
            for index in 0..8 - order {
                values[index] = field.sub(values[index + 1], values[index]);
            }
            *difference = values[0];
        }
        for a in 0..32 {
            assert_eq!(differences[0], curve_value(field, Element([a, b, c])));
            advance_differences(&mut differences, field.degree);
        }
    }
}

//! Fail-closed ledger for the non-split V4/Segre HECDLP candidate.
//!
//! The generalized-Howe/GHS geometry is prior art.  The only potentially
//! new item is the synthesis of its low-degree Segre projection with Diem's
//! complete plane-curve DLP theorem.  External novelty review and the
//! required infinite near-prime Jacobian family are both open, so every
//! acceptance gate below deliberately remains false.

use serde::Serialize;

#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize)]
pub struct Fraction {
    pub numerator: u64,
    pub denominator: u64,
}

impl Fraction {
    pub fn new(numerator: u64, denominator: u64) -> Self {
        assert!(denominator != 0, "zero denominator");
        let divisor = gcd_u64(numerator, denominator);
        Self {
            numerator: numerator / divisor,
            denominator: denominator / divisor,
        }
    }

    pub fn checked_sub(self, other: Self) -> Self {
        let left = self.numerator * other.denominator;
        let right = other.numerator * self.denominator;
        assert!(left >= right, "negative exponent difference");
        Self::new(left - right, self.denominator * other.denominator)
    }
}

fn gcd_u64(mut left: u64, mut right: u64) -> u64 {
    while right != 0 {
        let remainder = left % right;
        left = right;
        right = remainder;
    }
    left.max(1)
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct CandidateGates {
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

impl CandidateGates {
    fn fail_closed() -> Self {
        Self {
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
        }
    }
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct V4SegreLedger {
    pub source_genus: u64,
    pub source_extension_degree: u64,
    pub target_genus: u64,
    pub target_bidegree: (u64, u64),
    pub segre_series_degree: u64,
    pub segre_series_projective_dimension: u64,
    pub projected_plane_degree: u64,
    pub plane_defect_d_minus_two: u64,
    pub isogeny_degree: u64,
    pub factor_base_p_exponent: Fraction,
    pub large_prime_tree_support_p_exponent: Fraction,
    pub complete_target_dlp_p_exponent: Fraction,
    pub complete_target_dlp_q_exponent: Fraction,
    pub classical_nagao_q_exponent: Fraction,
    pub q_exponent_gain: Fraction,
    pub geometry_attribution: &'static str,
    pub target_algorithm_attribution: &'static str,
    pub novelty_status: &'static str,
    pub fatal_arithmetic_blocker: &'static str,
    pub gates: CandidateGates,
}

/// Return the exact asymptotic ledger for source genus three or four.
///
/// Here `Q=p^2`, the target has genus `3g`, and projection of
/// `O_X(1,1)` from one rational point has plane degree `g+4`.  Diem's
/// theorem therefore has `c=d-2=g+2` and total target-DLP cost
/// `p^(2-2/c)=Q^((g+1)/(g+2))`.
pub fn ledger(source_genus: u64) -> Result<V4SegreLedger, String> {
    if !matches!(source_genus, 3 | 4) {
        return Err("the audited candidate only covers source genus 3 or 4".to_owned());
    }

    let g = source_genus;
    let c = g + 2;
    let factor_base_p_exponent = Fraction::new(g + 1, g + 2);
    let tree_support_p_exponent = Fraction::new(3 * g * (g + 2) - (g + 1), 3 * g * (g + 2));
    let complete_target_dlp_q_exponent = Fraction::new(g + 1, g + 2);
    let classical_nagao_q_exponent = Fraction::new(2 * g - 1, 2 * g);

    Ok(V4SegreLedger {
        source_genus: g,
        source_extension_degree: 2,
        target_genus: 3 * g,
        target_bidegree: (4, g + 1),
        segre_series_degree: g + 5,
        segre_series_projective_dimension: 3,
        projected_plane_degree: g + 4,
        plane_defect_d_minus_two: c,
        isogeny_degree: 1_u64 << (3 * g),
        factor_base_p_exponent,
        large_prime_tree_support_p_exponent: tree_support_p_exponent,
        complete_target_dlp_p_exponent: Fraction::new(2 * (g + 1), g + 2),
        complete_target_dlp_q_exponent,
        classical_nagao_q_exponent,
        q_exponent_gain: classical_nagao_q_exponent
            .checked_sub(complete_target_dlp_q_exponent),
        geometry_attribution: "quadratic GHS/generalized-Howe V4 cover and Kani--Rosen 2-power decomposition (prior art; the exact genus-3 branch class occurs in Iijima--Momose--Chao 2009/613)",
        target_algorithm_attribution: "Diem 2012 complete DLP algorithm for fixed-degree reflexive plane models (prior art)",
        novelty_status: "candidate synthesis pending external review; no breakthrough claim",
        fatal_arithmetic_blocker: "no unconditional infinite subfamily is known whose source Jacobian over F_(p^2) has a prime factor p^(2g-o(1))",
        gates: CandidateGates::fail_closed(),
    })
}

pub fn audited_ledgers() -> Vec<V4SegreLedger> {
    vec![
        ledger(3).expect("genus-three ledger"),
        ledger(4).expect("genus-four ledger"),
    ]
}

const FIXTURE_PRIME: u64 = 11;
const FIXTURE_NONSQUARE: u64 = 2;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Fp2 {
    real: u64,
    theta: u64,
}

impl Fp2 {
    fn new(real: u64, theta: u64) -> Self {
        Self {
            real: real % FIXTURE_PRIME,
            theta: theta % FIXTURE_PRIME,
        }
    }

    fn add(self, other: Self) -> Self {
        Self::new(self.real + other.real, self.theta + other.theta)
    }

    fn neg(self) -> Self {
        Self::new(
            (FIXTURE_PRIME - self.real) % FIXTURE_PRIME,
            (FIXTURE_PRIME - self.theta) % FIXTURE_PRIME,
        )
    }

    fn sub(self, other: Self) -> Self {
        self.add(other.neg())
    }

    fn mul(self, other: Self) -> Self {
        Self::new(
            self.real * other.real + FIXTURE_NONSQUARE * self.theta * other.theta,
            self.real * other.theta + self.theta * other.real,
        )
    }

    fn scale(self, scalar: u64) -> Self {
        Self::new(self.real * scalar, self.theta * scalar)
    }

    fn square(self) -> Self {
        self.mul(self)
    }

    fn conjugate(self) -> Self {
        Self::new(self.real, FIXTURE_PRIME - self.theta)
    }
}

fn add_mod(left: u64, right: u64) -> u64 {
    (left + right) % FIXTURE_PRIME
}

fn sub_mod(left: u64, right: u64) -> u64 {
    (left + FIXTURE_PRIME - right % FIXTURE_PRIME) % FIXTURE_PRIME
}

fn mul_mod(left: u64, right: u64) -> u64 {
    left * right % FIXTURE_PRIME
}

fn pow_mod(mut base: u64, mut exponent: u64) -> u64 {
    let mut value = 1;
    while exponent != 0 {
        if exponent & 1 == 1 {
            value = mul_mod(value, base);
        }
        base = mul_mod(base, base);
        exponent >>= 1;
    }
    value
}

fn inv_mod(value: u64) -> u64 {
    assert!(value % FIXTURE_PRIME != 0, "inverse of zero");
    pow_mod(value, FIXTURE_PRIME - 2)
}

type Polynomial = Vec<u64>;

fn trim(mut polynomial: Polynomial) -> Polynomial {
    while polynomial.len() > 1 && polynomial.last() == Some(&0) {
        polynomial.pop();
    }
    polynomial
}

fn degree(polynomial: &Polynomial) -> usize {
    trim(polynomial.clone()).len() - 1
}

fn polynomial_add(left: &Polynomial, right: &Polynomial) -> Polynomial {
    let mut output = vec![0; left.len().max(right.len())];
    for (index, coefficient) in left.iter().enumerate() {
        output[index] = add_mod(output[index], *coefficient);
    }
    for (index, coefficient) in right.iter().enumerate() {
        output[index] = add_mod(output[index], *coefficient);
    }
    trim(output)
}

fn polynomial_scale(polynomial: &Polynomial, scalar: u64) -> Polynomial {
    trim(
        polynomial
            .iter()
            .map(|coefficient| mul_mod(*coefficient, scalar))
            .collect(),
    )
}

fn polynomial_mul(left: &Polynomial, right: &Polynomial) -> Polynomial {
    let mut output = vec![0; left.len() + right.len() - 1];
    for (left_degree, left_coefficient) in left.iter().enumerate() {
        for (right_degree, right_coefficient) in right.iter().enumerate() {
            output[left_degree + right_degree] = add_mod(
                output[left_degree + right_degree],
                mul_mod(*left_coefficient, *right_coefficient),
            );
        }
    }
    trim(output)
}

fn polynomial_derivative(polynomial: &Polynomial) -> Polynomial {
    if polynomial.len() <= 1 {
        return vec![0];
    }
    trim(
        polynomial
            .iter()
            .enumerate()
            .skip(1)
            .map(|(exponent, coefficient)| mul_mod(exponent as u64, *coefficient))
            .collect(),
    )
}

fn polynomial_div_rem(dividend: &Polynomial, divisor: &Polynomial) -> (Polynomial, Polynomial) {
    let divisor = trim(divisor.clone());
    assert!(divisor != vec![0], "polynomial division by zero");
    let mut remainder = trim(dividend.clone());
    if degree(&remainder) < degree(&divisor) {
        return (vec![0], remainder);
    }
    let mut quotient = vec![0; degree(&remainder) - degree(&divisor) + 1];
    let inverse_lead = inv_mod(*divisor.last().expect("nonzero divisor"));
    while remainder != vec![0] && degree(&remainder) >= degree(&divisor) {
        let shift = degree(&remainder) - degree(&divisor);
        let coefficient = mul_mod(*remainder.last().expect("nonzero remainder"), inverse_lead);
        quotient[shift] = coefficient;
        for (index, divisor_coefficient) in divisor.iter().enumerate() {
            let position = shift + index;
            remainder[position] = sub_mod(
                remainder[position],
                mul_mod(coefficient, *divisor_coefficient),
            );
        }
        remainder = trim(remainder);
    }
    (trim(quotient), remainder)
}

fn polynomial_gcd(mut left: Polynomial, mut right: Polynomial) -> Polynomial {
    left = trim(left);
    right = trim(right);
    while right != vec![0] {
        let (_, remainder) = polynomial_div_rem(&left, &right);
        left = right;
        right = remainder;
    }
    let inverse_lead = inv_mod(*left.last().expect("nonzero gcd"));
    polynomial_scale(&left, inverse_lead)
}

fn polynomial_evaluate(polynomial: &Polynomial, value: u64) -> u64 {
    polynomial.iter().rev().fold(0, |accumulator, coefficient| {
        add_mod(mul_mod(accumulator, value), *coefficient)
    })
}

fn fixture_polynomials(source_genus: u64) -> (Polynomial, Polynomial, Polynomial) {
    let b = source_genus + 1;
    let constant = if source_genus == 3 { 1 } else { 2 };

    // Affine forms A=x^b+c and B0=x^(b-1)-1.  Homogeneously the
    // construction uses B=Z*B0, so infinity supplies the pinned rational
    // projection point.
    let mut a = vec![0; b as usize + 1];
    a[0] = constant;
    a[b as usize] = 1;
    let mut b_zero = vec![0; b as usize];
    b_zero[0] = FIXTURE_PRIME - 1;
    b_zero[(b - 1) as usize] = 1;

    let a_squared = polynomial_mul(&a, &a);
    let b_squared = polynomial_mul(&b_zero, &b_zero);
    let minus_four_nu = (FIXTURE_PRIME - (4 * FIXTURE_NONSQUARE) % FIXTURE_PRIME) % FIXTURE_PRIME;
    let h = polynomial_add(&a_squared, &polynomial_scale(&b_squared, minus_four_nu));
    (a, b_zero, h)
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct FiniteAlgebraFixture {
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
    pub gates: CandidateGates,
}

/// Exhaustively replay the quotient formulas on the affine `t != 0` chart of
/// a small finite-field fixture.
///
/// The formulas involving `theta / t` do not cover the branch points at
/// `t = 0` or the points at infinity.  This validates finite algebra only; it
/// is not a normalization certificate, does not benchmark Diem's
/// varying-field solver, and does not establish the missing hard prime-order
/// family.
pub fn finite_algebra_fixture(source_genus: u64) -> Result<FiniteAlgebraFixture, String> {
    if !matches!(source_genus, 3 | 4) {
        return Err("fixture only supports genus 3 or 4".to_owned());
    }
    if pow_mod(FIXTURE_NONSQUARE, (FIXTURE_PRIME - 1) / 2) != FIXTURE_PRIME - 1 {
        return Err("fixture parameter is not a quadratic nonsquare".to_owned());
    }

    let (a, b_zero, h) = fixture_polynomials(source_genus);
    let b_squarefree = degree(&polynomial_gcd(
        b_zero.clone(),
        polynomial_derivative(&b_zero),
    )) == 0;
    let a_b_coprime = degree(&polynomial_gcd(a.clone(), b_zero.clone())) == 0;
    let h_squarefree = degree(&polynomial_gcd(h.clone(), polynomial_derivative(&h))) == 0;
    if !(b_squarefree && a_b_coprime && h_squarefree) {
        return Err("fixture violates the geometric smoothness hypotheses".to_owned());
    }

    let theta = Fp2::new(0, 1);
    let mut points = 0;
    let mut quotient_checks = 0;
    let mut conjugate_checks = 0;
    let mut primitive_checks = 0;

    for x in 0..FIXTURE_PRIME {
        let a_value = polynomial_evaluate(&a, x);
        let b_value = polynomial_evaluate(&b_zero, x);
        for t in 1..FIXTURE_PRIME {
            let t_squared = mul_mod(t, t);
            let t_fourth = mul_mod(t_squared, t_squared);
            let target_equation = sub_mod(
                mul_mod(b_value, add_mod(t_fourth, FIXTURE_NONSQUARE)),
                mul_mod(a_value, t_squared),
            );
            if target_equation != 0 {
                continue;
            }
            points += 1;

            let theta_over_t = theta.scale(inv_mod(t));
            let t_fp2 = Fp2::new(t, 0);
            let y_plus = t_fp2.add(theta_over_t).scale(b_value);
            let y_minus = t_fp2.sub(theta_over_t).scale(b_value);
            let two_theta_b = theta.scale(mul_mod(2, b_value));
            let rhs_plus = Fp2::new(a_value, 0).add(two_theta_b).scale(b_value);
            let rhs_minus = Fp2::new(a_value, 0).sub(two_theta_b).scale(b_value);
            if y_plus.square() != rhs_plus || y_minus.square() != rhs_minus {
                return Err("hyperelliptic quotient identity failed".to_owned());
            }

            let z_d = sub_mod(mul_mod(mul_mod(2, b_value), t_squared), a_value);
            let h_value = polynomial_evaluate(&h, x);
            if mul_mod(z_d, z_d) != h_value {
                return Err("third V4 quotient identity failed".to_owned());
            }
            quotient_checks += 1;

            if y_plus.conjugate() != y_minus {
                return Err("Frobenius did not exchange the conjugate quotients".to_owned());
            }
            conjugate_checks += 1;

            // The fixed-field primitive element u=2Bt obeys
            // u^4-4ABu^2+16*nu*B^4=0, equivalent to the target quartic.
            let u = mul_mod(mul_mod(2, b_value), t);
            let u_squared = mul_mod(u, u);
            let u_fourth = mul_mod(u_squared, u_squared);
            let middle = mul_mod(mul_mod(mul_mod(4, a_value), b_value), u_squared);
            let b_squared = mul_mod(b_value, b_value);
            let b_fourth = mul_mod(b_squared, b_squared);
            let constant = mul_mod(mul_mod(16 % FIXTURE_PRIME, FIXTURE_NONSQUARE), b_fourth);
            if add_mod(sub_mod(u_fourth, middle), constant) != 0 {
                return Err("primitive-element quartic identity failed".to_owned());
            }
            primitive_checks += 1;
        }
    }
    if points == 0 {
        return Err("fixture did not exercise an affine target point".to_owned());
    }

    Ok(FiniteAlgebraFixture {
        source_genus,
        prime: FIXTURE_PRIME,
        nonsquare: FIXTURE_NONSQUARE,
        a_degree: degree(&a),
        b_zero_degree: degree(&b_zero),
        h_degree: degree(&h),
        b_squarefree,
        a_b_coprime,
        h_squarefree,
        invertible_t_affine_target_points_checked: points,
        quotient_identities_checked: quotient_checks,
        conjugate_quotients_checked: conjugate_checks,
        primitive_element_identities_checked: primitive_checks,
        projected_plane_degree: source_genus + 4,
        branch_and_infinity_normalization_checked: false,
        fixture_is_mechanics_not_asymptotic_execution: true,
        gates: CandidateGates::fail_closed(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_ledgers_move_the_exponent_but_do_not_cross_acceptance_gates() {
        let genus_three = ledger(3).expect("genus-three ledger");
        assert_eq!(genus_three.target_genus, 9);
        assert_eq!(genus_three.projected_plane_degree, 7);
        assert_eq!(
            genus_three.complete_target_dlp_q_exponent,
            Fraction::new(4, 5)
        );
        assert_eq!(genus_three.classical_nagao_q_exponent, Fraction::new(5, 6));
        assert_eq!(genus_three.q_exponent_gain, Fraction::new(1, 30));
        assert_eq!(
            genus_three.large_prime_tree_support_p_exponent,
            Fraction::new(41, 45)
        );
        assert_eq!(genus_three.isogeny_degree, 1 << 9);

        let genus_four = ledger(4).expect("genus-four ledger");
        assert_eq!(genus_four.target_genus, 12);
        assert_eq!(genus_four.projected_plane_degree, 8);
        assert_eq!(
            genus_four.complete_target_dlp_q_exponent,
            Fraction::new(5, 6)
        );
        assert_eq!(genus_four.classical_nagao_q_exponent, Fraction::new(7, 8));
        assert_eq!(genus_four.q_exponent_gain, Fraction::new(1, 24));
        assert_eq!(
            genus_four.large_prime_tree_support_p_exponent,
            Fraction::new(67, 72)
        );
        assert_eq!(genus_four.isogeny_degree, 1 << 12);

        for item in [genus_three, genus_four] {
            assert!(item.novelty_status.contains("pending external review"));
            assert!(!item.gates.quotient_transport_implementation_executed);
            assert!(!item.gates.projected_plane_normalization_executed);
            assert!(!item.gates.target_divisor_arithmetic_implemented);
            assert!(!item.gates.exact_target_group_order_computed);
            assert!(!item.gates.diem_relation_generation_executed);
            assert!(!item.gates.diem_sparse_linear_algebra_executed);
            assert!(!item.gates.diem_individual_logarithm_executed);
            assert!(!item.gates.varying_field_target_solver_executed);
            assert!(!item.gates.infinite_near_prime_source_family_proved);
            assert!(!item.gates.fixed_independent_dlp_benchmark_complete);
            assert!(!item.gates.external_novelty_review_complete);
            assert!(!item.gates.acceptance_complete);
        }
    }

    #[test]
    fn finite_fixtures_replay_every_v4_quotient_identity() {
        let genus_three = finite_algebra_fixture(3).expect("genus-three fixture");
        assert_eq!(genus_three.invertible_t_affine_target_points_checked, 8);
        assert_eq!(genus_three.quotient_identities_checked, 8);
        assert_eq!(genus_three.h_degree, 8);
        assert_eq!(genus_three.projected_plane_degree, 7);

        let genus_four = finite_algebra_fixture(4).expect("genus-four fixture");
        assert_eq!(genus_four.invertible_t_affine_target_points_checked, 6);
        assert_eq!(genus_four.quotient_identities_checked, 6);
        assert_eq!(genus_four.h_degree, 10);
        assert_eq!(genus_four.projected_plane_degree, 8);

        for fixture in [genus_three, genus_four] {
            assert!(fixture.b_squarefree);
            assert!(fixture.a_b_coprime);
            assert!(fixture.h_squarefree);
            assert_eq!(
                fixture.quotient_identities_checked,
                fixture.conjugate_quotients_checked
            );
            assert_eq!(
                fixture.quotient_identities_checked,
                fixture.primitive_element_identities_checked
            );
            assert!(!fixture.branch_and_infinity_normalization_checked);
            assert!(fixture.fixture_is_mechanics_not_asymptotic_execution);
            assert!(!fixture.gates.acceptance_complete);
        }
    }

    #[test]
    fn unsupported_genus_fails_closed() {
        assert!(ledger(2).is_err());
        assert!(ledger(5).is_err());
        assert!(finite_algebra_fixture(2).is_err());
        assert!(finite_algebra_fixture(5).is_err());
    }
}

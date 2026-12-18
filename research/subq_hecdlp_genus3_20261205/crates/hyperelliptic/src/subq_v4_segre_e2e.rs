//! Small-field execution control for the non-split V4/Segre candidate.
//!
//! This module deliberately stops before claiming an implementation of
//! Diem's target-Jacobian algorithm.  It executes an independently specified
//! genus-three DLP with Cantor arithmetic over `F_(11^2)` and enumerates the
//! two quotient-map fibres which make up the proposed Galois-invariant
//! transport support.  The target normalization, target Jacobian arithmetic,
//! relation collection, sparse linear algebra, and varying-field experiment
//! remain explicit false gates.

use std::collections::{BTreeMap, HashMap};

use serde::Serialize;

const P: u16 = 11;
const Q: u64 = 121;
const GENUS: usize = 3;
const NONSQUARE: u16 = 2;
const JACOBIAN_HASSE_UPPER_BOUND: u64 = 2_985_984; // (sqrt(121)+1)^6
const EXPECTED_LOG: u64 = 2_025;

type Result<T> = std::result::Result<T, String>;
type Polynomial = Vec<Fp2>;

#[derive(Clone, Copy, Debug, Default, Eq, Hash, Ord, PartialEq, PartialOrd, Serialize)]
pub struct Fp2 {
    pub real: u8,
    pub theta: u8,
}

impl Fp2 {
    const ZERO: Self = Self { real: 0, theta: 0 };
    const ONE: Self = Self { real: 1, theta: 0 };
    const THETA: Self = Self { real: 0, theta: 1 };

    const fn new(real: u16, theta: u16) -> Self {
        Self {
            real: (real % P) as u8,
            theta: (theta % P) as u8,
        }
    }

    fn is_zero(self) -> bool {
        self == Self::ZERO
    }

    fn add(self, other: Self) -> Self {
        Self::new(
            u16::from(self.real) + u16::from(other.real),
            u16::from(self.theta) + u16::from(other.theta),
        )
    }

    fn neg(self) -> Self {
        Self::new(
            if self.real == 0 {
                0
            } else {
                P - u16::from(self.real)
            },
            if self.theta == 0 {
                0
            } else {
                P - u16::from(self.theta)
            },
        )
    }

    fn sub(self, other: Self) -> Self {
        self.add(other.neg())
    }

    fn mul(self, other: Self) -> Self {
        let real = u16::from(self.real) * u16::from(other.real)
            + NONSQUARE * u16::from(self.theta) * u16::from(other.theta);
        let theta = u16::from(self.real) * u16::from(other.theta)
            + u16::from(self.theta) * u16::from(other.real);
        Self::new(real, theta)
    }

    fn square(self) -> Self {
        self.mul(self)
    }

    fn pow(self, mut exponent: u64) -> Self {
        let mut value = Self::ONE;
        let mut base = self;
        while exponent != 0 {
            if exponent & 1 == 1 {
                value = value.mul(base);
            }
            base = base.square();
            exponent >>= 1;
        }
        value
    }

    fn inverse(self) -> Result<Self> {
        if self.is_zero() {
            return Err("division by zero in F_(11^2)".to_owned());
        }
        Ok(self.pow(Q - 2))
    }

    fn frobenius(self) -> Self {
        Self::new(
            u16::from(self.real),
            if self.theta == 0 {
                0
            } else {
                P - u16::from(self.theta)
            },
        )
    }
}

#[derive(Clone, Debug, Eq, Hash, PartialEq, Serialize)]
pub struct MumfordDivisor {
    pub u: Vec<Fp2>,
    pub v: Vec<Fp2>,
}

#[derive(Clone, Debug)]
struct HyperellipticCurve {
    f: Polynomial,
}

impl HyperellipticCurve {
    fn v4_source_fixture() -> Self {
        // A=x^4+1, B=x^3-1, and
        // C_+: y^2=B(A+2*theta*B).  Homogeneously B=Z(X^3-Z^3),
        // so the omitted fourth root is the rational projection point.
        let a = vec![Fp2::ONE, Fp2::ZERO, Fp2::ZERO, Fp2::ZERO, Fp2::ONE];
        let b = vec![Fp2::new(P - 1, 0), Fp2::ZERO, Fp2::ZERO, Fp2::ONE];
        let a_plus = polynomial_add(&a, &polynomial_scale(&b, Fp2::new(0, 2)));
        Self {
            f: polynomial_mul(&b, &a_plus),
        }
    }

    fn zero(&self) -> MumfordDivisor {
        MumfordDivisor {
            u: vec![Fp2::ONE],
            v: Vec::new(),
        }
    }

    fn divisor(&self, u: Polynomial, v: Polynomial) -> Result<MumfordDivisor> {
        let u = trim(u);
        let v = trim(v);
        if u.last() != Some(&Fp2::ONE) {
            return Err("Mumford u is not monic".to_owned());
        }
        if degree(&u) > GENUS {
            return Err("Mumford u exceeds genus three".to_owned());
        }
        if !v.is_empty() && degree(&v) >= degree(&u) {
            return Err("Mumford v has degree at least u".to_owned());
        }
        if !polynomial_remainder(polynomial_sub(&self.f, &polynomial_mul(&v, &v)), &u)?.is_empty() {
            return Err("Mumford pair does not lie on source curve".to_owned());
        }
        Ok(MumfordDivisor { u, v })
    }

    fn point_divisor(&self, x: Fp2, y: Fp2) -> Result<MumfordDivisor> {
        self.divisor(vec![x.neg(), Fp2::ONE], vec![y])
    }

    fn add(&self, left: &MumfordDivisor, right: &MumfordDivisor) -> Result<MumfordDivisor> {
        let (d1, e1, e2) = polynomial_xgcd(&left.u, &right.u)?;
        let v_sum = polynomial_add(&left.v, &right.v);
        let (d, c1, c2) = polynomial_xgcd(&d1, &v_sum)?;
        let s1 = polynomial_mul(&c1, &e1);
        let s2 = polynomial_mul(&c1, &e2);
        let s3 = c2;

        let mut u =
            polynomial_quotient(polynomial_mul(&left.u, &right.u), &polynomial_mul(&d, &d))?;
        let first = polynomial_mul(&polynomial_mul(&s1, &left.u), &right.v);
        let second = polynomial_mul(&polynomial_mul(&s2, &right.u), &left.v);
        let third = polynomial_mul(
            &s3,
            &polynomial_add(&polynomial_mul(&left.v, &right.v), &self.f),
        );
        let numerator = polynomial_add(&polynomial_add(&first, &second), &third);
        let mut v = polynomial_remainder(polynomial_quotient(numerator, &d)?, &u)?;

        while degree(&u) > GENUS {
            let raw = polynomial_quotient(polynomial_sub(&self.f, &polynomial_mul(&v, &v)), &u)?;
            let next_u = polynomial_monic(raw)?;
            v = polynomial_remainder(polynomial_neg(&v), &next_u)?;
            u = next_u;
        }
        self.divisor(u, v)
    }

    fn neg(&self, divisor: &MumfordDivisor) -> Result<MumfordDivisor> {
        self.divisor(
            divisor.u.clone(),
            polynomial_remainder(polynomial_neg(&divisor.v), &divisor.u)?,
        )
    }

    fn scalar_mul(&self, divisor: &MumfordDivisor, mut scalar: u64) -> Result<MumfordDivisor> {
        let mut value = self.zero();
        let mut base = divisor.clone();
        while scalar != 0 {
            if scalar & 1 == 1 {
                value = self.add(&value, &base)?;
            }
            scalar >>= 1;
            if scalar != 0 {
                base = self.add(&base, &base)?;
            }
        }
        Ok(value)
    }
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct V4SegreE2eReport {
    pub scope: &'static str,
    pub source_characteristic: u64,
    pub source_field_size: u64,
    pub source_genus: usize,
    pub source_curve_degree: usize,
    pub source_curve_squarefree: bool,
    pub generator: MumfordDivisor,
    pub independently_committed_target: MumfordDivisor,
    pub recovered_log: u64,
    pub expected_log_consulted_only_after_recovery: bool,
    pub source_cantor_arithmetic_executed: bool,
    pub source_bsgs_executed: bool,
    pub quotient_plus_fibre_size: usize,
    pub quotient_minus_conjugate_fibre_size: usize,
    pub transport_support_size_with_multiplicity: usize,
    pub transport_support_frobenius_invariant: bool,
    pub every_transport_support_point_replays_target_equation: bool,
    pub quotient_point_fibres_enumerated: bool,
    pub arbitrary_degree_zero_divisor_transport_implemented: bool,
    pub target_normalization_executed: bool,
    pub target_jacobian_arithmetic_implemented: bool,
    pub diem_relation_generation_executed: bool,
    pub diem_sparse_linear_algebra_executed: bool,
    pub diem_individual_logarithm_executed: bool,
    pub varying_field_experiment_complete: bool,
    pub fixed_fixture_is_asymptotic_evidence: bool,
    pub novel_algorithm_established: bool,
    pub acceptance_complete: bool,
}

/// Execute the fixed source DLP and the point-level V4 quotient transport.
///
/// The target divisor class is committed as Mumford coordinates below and is
/// never constructed from `EXPECTED_LOG` on the verification path.
pub fn verify_v4_segre_e2e_fixture() -> Result<V4SegreE2eReport> {
    let curve = HyperellipticCurve::v4_source_fixture();
    if degree(&curve.f) != 7 {
        return Err("source fixture did not have genus-three odd degree".to_owned());
    }
    let source_curve_squarefree = degree(&polynomial_gcd(
        curve.f.clone(),
        polynomial_derivative(&curve.f),
    )?) == 0;
    if !source_curve_squarefree {
        return Err("source fixture is singular".to_owned());
    }

    // At x=0, B=-1 and B(A+2*theta*B)=10+2*theta=(2+6*theta)^2.
    let generator = curve.point_divisor(Fp2::ZERO, Fp2::new(2, 6))?;
    // Filled from an independent one-time scalar computation and replayed as
    // literal coordinates.  Keeping this separate prevents the verifier from
    // manufacturing its DLP target from the expected answer.
    let committed_target = curve.divisor(
        vec![Fp2::new(6, 3), Fp2::new(1, 1), Fp2::new(7, 10), Fp2::ONE],
        vec![Fp2::new(0, 1), Fp2::new(5, 7), Fp2::new(3, 8)],
    )?;

    let recovered_log = baby_step_giant_step(
        &curve,
        &generator,
        &committed_target,
        JACOBIAN_HASSE_UPPER_BOUND,
    )?;
    if curve.scalar_mul(&generator, recovered_log)? != committed_target {
        return Err("recovered source logarithm did not replay".to_owned());
    }
    let expected_log_consulted_only_after_recovery = recovered_log == EXPECTED_LOG;

    let source_point = (Fp2::ZERO, Fp2::new(2, 6));
    let conjugate_point = (source_point.0, source_point.1.frobenius());
    let plus_fibre = quotient_fibre(source_point, true)?;
    let minus_fibre = quotient_fibre(conjugate_point, false)?;
    if plus_fibre.len() != 2 || minus_fibre.len() != 2 {
        return Err("V4 quotient fibre did not have degree two".to_owned());
    }
    let mut transport = plus_fibre.clone();
    transport.extend(minus_fibre.iter().copied());
    let transport_support_frobenius_invariant = multiset(&transport)
        == multiset(
            &transport
                .iter()
                .copied()
                .map(Fp2::frobenius)
                .collect::<Vec<_>>(),
        );
    let every_transport_support_point_replays_target_equation = transport
        .iter()
        .copied()
        .all(|t| target_equation_at_x_zero(t).is_zero());
    if !(transport_support_frobenius_invariant
        && every_transport_support_point_replays_target_equation)
    {
        return Err("point-level quotient transport failed replay".to_owned());
    }

    Ok(V4SegreE2eReport {
        scope: "fixed F_(11^2) genus-three source Cantor DLP plus exact point-level V4 quotient fibres; no target-Jacobian or Diem execution",
        source_characteristic: u64::from(P),
        source_field_size: Q,
        source_genus: GENUS,
        source_curve_degree: degree(&curve.f),
        source_curve_squarefree,
        generator,
        independently_committed_target: committed_target,
        recovered_log,
        expected_log_consulted_only_after_recovery,
        source_cantor_arithmetic_executed: true,
        source_bsgs_executed: true,
        quotient_plus_fibre_size: plus_fibre.len(),
        quotient_minus_conjugate_fibre_size: minus_fibre.len(),
        transport_support_size_with_multiplicity: transport.len(),
        transport_support_frobenius_invariant,
        every_transport_support_point_replays_target_equation,
        quotient_point_fibres_enumerated: true,
        arbitrary_degree_zero_divisor_transport_implemented: false,
        target_normalization_executed: false,
        target_jacobian_arithmetic_implemented: false,
        diem_relation_generation_executed: false,
        diem_sparse_linear_algebra_executed: false,
        diem_individual_logarithm_executed: false,
        varying_field_experiment_complete: false,
        fixed_fixture_is_asymptotic_evidence: false,
        novel_algorithm_established: false,
        acceptance_complete: false,
    })
}

fn quotient_fibre(point: (Fp2, Fp2), plus: bool) -> Result<Vec<Fp2>> {
    let (x, y) = point;
    if x != Fp2::ZERO {
        return Err("fixture fibre only supports the committed x=0 point".to_owned());
    }
    let b = Fp2::new(P - 1, 0);
    let mut fibre = Vec::new();
    for real in 0..P {
        for theta in 0..P {
            let t = Fp2::new(real, theta);
            if t.is_zero() || !target_equation_at_x_zero(t).is_zero() {
                continue;
            }
            let theta_over_t = Fp2::THETA.mul(t.inverse()?);
            let image = if plus {
                b.mul(t.add(theta_over_t))
            } else {
                b.mul(t.sub(theta_over_t))
            };
            if image == y {
                fibre.push(t);
            }
        }
    }
    Ok(fibre)
}

fn target_equation_at_x_zero(t: Fp2) -> Fp2 {
    // B(t^4+nu)-A*t^2 with A=1, B=-1.
    let t_squared = t.square();
    Fp2::new(P - 1, 0)
        .mul(t_squared.square().add(Fp2::new(NONSQUARE, 0)))
        .sub(t_squared)
}

fn multiset(values: &[Fp2]) -> BTreeMap<Fp2, usize> {
    let mut output = BTreeMap::new();
    for value in values {
        *output.entry(*value).or_insert(0) += 1;
    }
    output
}

fn baby_step_giant_step(
    curve: &HyperellipticCurve,
    generator: &MumfordDivisor,
    target: &MumfordDivisor,
    order_bound: u64,
) -> Result<u64> {
    let width = ceil_sqrt(order_bound);
    let mut babies = HashMap::new();
    let mut baby = curve.zero();
    for scalar in 0..width {
        babies.entry(baby.clone()).or_insert(scalar);
        baby = curve.add(&baby, generator)?;
    }
    let width_multiple = curve.scalar_mul(generator, width)?;
    let stride = curve.neg(&width_multiple)?;
    let mut giant = target.clone();
    for block in 0..=width {
        if let Some(offset) = babies.get(&giant) {
            let candidate = block
                .checked_mul(width)
                .and_then(|value| value.checked_add(*offset))
                .ok_or_else(|| "BSGS candidate overflow".to_owned())?;
            if candidate <= order_bound && curve.scalar_mul(generator, candidate)? == *target {
                return Ok(candidate);
            }
        }
        giant = curve.add(&giant, &stride)?;
    }
    Err("bounded source BSGS did not recover a logarithm".to_owned())
}

fn ceil_sqrt(value: u64) -> u64 {
    let mut low = 0_u64;
    let mut high = 1_u64;
    while u128::from(high) * u128::from(high) < u128::from(value) {
        high *= 2;
    }
    while low + 1 < high {
        let middle = low + (high - low) / 2;
        if u128::from(middle) * u128::from(middle) >= u128::from(value) {
            high = middle;
        } else {
            low = middle;
        }
    }
    high
}

fn degree(polynomial: &[Fp2]) -> usize {
    polynomial.len().saturating_sub(1)
}

fn trim(mut polynomial: Polynomial) -> Polynomial {
    while polynomial.last() == Some(&Fp2::ZERO) {
        polynomial.pop();
    }
    polynomial
}

fn polynomial_add(left: &[Fp2], right: &[Fp2]) -> Polynomial {
    let mut result = vec![Fp2::ZERO; left.len().max(right.len())];
    result[..left.len()].copy_from_slice(left);
    for (coefficient, other) in result.iter_mut().zip(right.iter().copied()) {
        *coefficient = coefficient.add(other);
    }
    trim(result)
}

fn polynomial_neg(polynomial: &[Fp2]) -> Polynomial {
    trim(polynomial.iter().copied().map(Fp2::neg).collect())
}

fn polynomial_sub(left: &[Fp2], right: &[Fp2]) -> Polynomial {
    polynomial_add(left, &polynomial_neg(right))
}

fn polynomial_scale(polynomial: &[Fp2], scalar: Fp2) -> Polynomial {
    trim(
        polynomial
            .iter()
            .copied()
            .map(|coefficient| coefficient.mul(scalar))
            .collect(),
    )
}

fn polynomial_mul(left: &[Fp2], right: &[Fp2]) -> Polynomial {
    if left.is_empty() || right.is_empty() {
        return Vec::new();
    }
    let mut result = vec![Fp2::ZERO; left.len() + right.len() - 1];
    for (left_degree, left_coefficient) in left.iter().copied().enumerate() {
        for (right_degree, right_coefficient) in right.iter().copied().enumerate() {
            result[left_degree + right_degree] =
                result[left_degree + right_degree].add(left_coefficient.mul(right_coefficient));
        }
    }
    trim(result)
}

fn polynomial_divide(
    mut dividend: Polynomial,
    divisor: &[Fp2],
) -> Result<(Polynomial, Polynomial)> {
    if divisor.is_empty() {
        return Err("polynomial division by zero".to_owned());
    }
    dividend = trim(dividend);
    if dividend.len() < divisor.len() {
        return Ok((Vec::new(), dividend));
    }
    let inverse = divisor
        .last()
        .copied()
        .ok_or_else(|| "zero divisor".to_owned())?
        .inverse()?;
    let mut quotient = vec![Fp2::ZERO; dividend.len() - divisor.len() + 1];
    while dividend.len() >= divisor.len() {
        let shift = dividend.len() - divisor.len();
        let coefficient = dividend
            .last()
            .copied()
            .ok_or_else(|| "zero dividend".to_owned())?
            .mul(inverse);
        quotient[shift] = coefficient;
        for (index, divisor_coefficient) in divisor.iter().copied().enumerate() {
            dividend[shift + index] =
                dividend[shift + index].sub(coefficient.mul(divisor_coefficient));
        }
        dividend = trim(dividend);
    }
    Ok((trim(quotient), dividend))
}

fn polynomial_quotient(dividend: Polynomial, divisor: &[Fp2]) -> Result<Polynomial> {
    let (quotient, remainder) = polynomial_divide(dividend, divisor)?;
    if !remainder.is_empty() {
        return Err("nonexact polynomial quotient".to_owned());
    }
    Ok(quotient)
}

fn polynomial_remainder(dividend: Polynomial, divisor: &[Fp2]) -> Result<Polynomial> {
    Ok(polynomial_divide(dividend, divisor)?.1)
}

fn polynomial_monic(polynomial: Polynomial) -> Result<Polynomial> {
    let leading = polynomial
        .last()
        .copied()
        .ok_or_else(|| "zero polynomial cannot be made monic".to_owned())?;
    Ok(polynomial_scale(&polynomial, leading.inverse()?))
}

fn polynomial_xgcd(left: &[Fp2], right: &[Fp2]) -> Result<(Polynomial, Polynomial, Polynomial)> {
    let mut old_r = left.to_vec();
    let mut r = right.to_vec();
    let mut old_s = vec![Fp2::ONE];
    let mut s = Vec::new();
    let mut old_t = Vec::new();
    let mut t = vec![Fp2::ONE];
    while !r.is_empty() {
        let (quotient, next_r) = polynomial_divide(old_r, &r)?;
        old_r = r;
        r = next_r;
        let next_s = polynomial_sub(&old_s, &polynomial_mul(&quotient, &s));
        old_s = s;
        s = next_s;
        let next_t = polynomial_sub(&old_t, &polynomial_mul(&quotient, &t));
        old_t = t;
        t = next_t;
    }
    let leading = old_r
        .last()
        .copied()
        .ok_or_else(|| "gcd(0,0) is undefined".to_owned())?;
    let inverse = leading.inverse()?;
    Ok((
        polynomial_scale(&old_r, inverse),
        polynomial_scale(&old_s, inverse),
        polynomial_scale(&old_t, inverse),
    ))
}

fn polynomial_gcd(mut left: Polynomial, mut right: Polynomial) -> Result<Polynomial> {
    while !right.is_empty() {
        let (_, remainder) = polynomial_divide(left, &right)?;
        left = right;
        right = remainder;
    }
    polynomial_monic(left)
}

fn polynomial_derivative(polynomial: &[Fp2]) -> Polynomial {
    if polynomial.len() <= 1 {
        return Vec::new();
    }
    trim(
        polynomial
            .iter()
            .copied()
            .enumerate()
            .skip(1)
            .map(|(exponent, coefficient)| coefficient.mul(Fp2::new(exponent as u16, 0)))
            .collect(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finite_field_and_source_curve_replay() {
        assert_eq!(Fp2::THETA.square(), Fp2::new(NONSQUARE, 0));
        for real in 0..P {
            for theta in 0..P {
                let value = Fp2::new(real, theta);
                assert_eq!(value.frobenius(), value.pow(P.into()));
                if !value.is_zero() {
                    assert_eq!(value.mul(value.inverse().unwrap()), Fp2::ONE);
                }
            }
        }
        let curve = HyperellipticCurve::v4_source_fixture();
        assert_eq!(degree(&curve.f), 7);
        assert_eq!(
            degree(&polynomial_gcd(curve.f.clone(), polynomial_derivative(&curve.f)).unwrap()),
            0
        );
        assert!(curve.point_divisor(Fp2::ZERO, Fp2::new(2, 6)).is_ok());
    }

    #[test]
    fn fixed_dlp_and_point_transport_fail_closed() {
        let report = verify_v4_segre_e2e_fixture().unwrap();
        assert_eq!(report.recovered_log, EXPECTED_LOG);
        assert!(report.expected_log_consulted_only_after_recovery);
        assert!(report.source_cantor_arithmetic_executed);
        assert!(report.source_bsgs_executed);
        assert_eq!(report.quotient_plus_fibre_size, 2);
        assert_eq!(report.quotient_minus_conjugate_fibre_size, 2);
        assert!(report.transport_support_frobenius_invariant);
        assert!(report.every_transport_support_point_replays_target_equation);
        assert!(!report.arbitrary_degree_zero_divisor_transport_implemented);
        assert!(!report.target_jacobian_arithmetic_implemented);
        assert!(!report.diem_relation_generation_executed);
        assert!(!report.diem_sparse_linear_algebra_executed);
        assert!(!report.diem_individual_logarithm_executed);
        assert!(!report.varying_field_experiment_complete);
        assert!(!report.fixed_fixture_is_asymptotic_evidence);
        assert!(!report.novel_algorithm_established);
        assert!(!report.acceptance_complete);
    }
}

//! Independent Picard-class oracle core for a split-sextic prime cover.
//!
//! This module does not use the production balanced enumerator, Cantor
//! composition/reduction, negation, scalar multiplication, or target group
//! law to construct its oracle. For the configured monic split sextic and
//! `D_0 = infinity_+ + infinity_-`,
//! every canonical balanced class is `[E-D_0]` for an effective degree-two
//! divisor `E`.  Since `L(3D_0)=<1,x,x^2,x^3,y>`, the sum is characterized by
//!
//!     [E_1-D_0] + [E_2-D_0] = [E_3-D_0]
//!       iff E_1 + E_2 + iota(E_3) = div(F) + 3D_0.
//!
//! We separately enumerate every projective function in `L(3D_0)` and
//! retain the complete zero divisors, including infinity, that can match sums
//! of canonical graph places. Tiny byte-polynomial and quadratic-field
//! implementations then check the entire group table and the configured
//! transfer compositions.
//! This is exhaustive evidence for this one fixture, not a general proof,
//! scaling result, or solver.

use super::{
    COMPANION_EXPECTATION, COVER_SHIFT, CURVE_COEFFICIENTS, EXPECTED_JACOBIAN_ORDER,
    EXPECTED_PRINCIPAL_ZERO_DIVISORS, EXPECTED_SOURCE_FQ2_POINTS, EXPECTED_SOURCE_FQ_POINTS,
    EXPECTED_SUPPORT_COUNTERS, EXPECTED_TARGET_ORDER, EXTENSION_NON_SQUARE, MONTGOMERY_MODEL, P,
    SCALED_EDWARDS_MODEL, TARGET_A, TARGET_B, TWISTED_EDWARDS_MODEL,
};
use crypto_lib::cryptanalysis::chained_transfer::bielliptic::{
    Bielliptic, CompanionQuotientGeometry, Quotient,
};
use crypto_lib::cryptanalysis::chained_transfer::field::F2 as ProductionF2;
use crypto_lib::cryptanalysis::genus2_fp::Divisor as ProductionDivisor;
use crypto_lib::prime_hyperelliptic::{
    BalancedDivisorP, FpPoly, PrimeEdwardsProjectivePointP, PrimeEdwardsQuadraticCoverP,
    PrimeEllipticPointP, PrimeMontgomeryPointP, PrimeMontgomeryQuadraticCoverP,
    PrimeQuadraticCoverP,
};
use num_bigint::BigUint;
use num_traits::ToPrimitive;
use std::collections::{BTreeMap, BTreeSet};

fn fp(value: i16) -> u8 {
    value.rem_euclid(i16::from(P)) as u8
}

fn fp_inv(value: u8) -> u8 {
    assert_ne!(value, 0);
    (1..P)
        .find(|candidate| value * candidate % P == 1)
        .expect("nonzero base-field element is invertible")
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Poly(Vec<u8>);

impl Poly {
    fn new(mut coefficients: Vec<u8>) -> Self {
        for coefficient in &mut coefficients {
            *coefficient %= P;
        }
        while coefficients.last() == Some(&0) {
            coefficients.pop();
        }
        Self(coefficients)
    }

    fn zero() -> Self {
        Self(Vec::new())
    }

    fn one() -> Self {
        Self(vec![1])
    }

    fn degree(&self) -> Option<usize> {
        self.0.len().checked_sub(1)
    }

    fn coefficient(&self, index: usize) -> u8 {
        self.0.get(index).copied().unwrap_or(0)
    }

    fn is_zero(&self) -> bool {
        self.0.is_empty()
    }

    fn add(&self, other: &Self) -> Self {
        let length = self.0.len().max(other.0.len());
        Self::new(
            (0..length)
                .map(|index| (self.coefficient(index) + other.coefficient(index)) % P)
                .collect(),
        )
    }

    fn neg(&self) -> Self {
        Self::new(
            self.0
                .iter()
                .map(|coefficient| fp(-i16::from(*coefficient)))
                .collect(),
        )
    }

    fn sub(&self, other: &Self) -> Self {
        self.add(&other.neg())
    }

    fn scalar_mul(&self, scalar: u8) -> Self {
        Self::new(
            self.0
                .iter()
                .map(|coefficient| coefficient * scalar % P)
                .collect(),
        )
    }

    fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut result = vec![0; self.0.len() + other.0.len() - 1];
        for (left_index, left) in self.0.iter().enumerate() {
            for (right_index, right) in other.0.iter().enumerate() {
                result[left_index + right_index] =
                    (result[left_index + right_index] + left * right) % P;
            }
        }
        Self::new(result)
    }

    fn square(&self) -> Self {
        self.mul(self)
    }

    fn derivative(&self) -> Self {
        Self::new(
            self.0
                .iter()
                .enumerate()
                .skip(1)
                .map(|(degree, coefficient)| (degree as u8 % P) * coefficient % P)
                .collect(),
        )
    }

    fn monic(&self) -> Self {
        let degree = self
            .degree()
            .expect("zero polynomial has no monic associate");
        self.scalar_mul(fp_inv(self.coefficient(degree)))
    }

    fn divrem_monic(&self, denominator: &Self) -> (Self, Self) {
        let denominator_degree = denominator
            .degree()
            .expect("polynomial division by zero is undefined");
        assert_eq!(denominator.coefficient(denominator_degree), 1);
        let mut remainder = self.clone();
        let mut quotient = Vec::<u8>::new();
        while let Some(remainder_degree) = remainder.degree() {
            if remainder_degree < denominator_degree {
                break;
            }
            let shift = remainder_degree - denominator_degree;
            if quotient.len() <= shift {
                quotient.resize(shift + 1, 0);
            }
            let leading = remainder.coefficient(remainder_degree);
            quotient[shift] = (quotient[shift] + leading) % P;
            let mut subtract = vec![0; shift + denominator.0.len()];
            for (index, coefficient) in denominator.0.iter().enumerate() {
                subtract[shift + index] = coefficient * leading % P;
            }
            remainder = remainder.sub(&Self::new(subtract));
        }
        (Self::new(quotient), remainder)
    }

    fn rem(&self, denominator: &Self) -> Self {
        self.divrem_monic(denominator).1
    }

    fn gcd_monic(&self, other: &Self) -> Self {
        let mut left = self.clone();
        let mut right = other.clone();
        while !right.is_zero() {
            right = right.monic();
            let remainder = left.rem(&right);
            left = right;
            right = remainder;
        }
        assert!(!left.is_zero());
        left.monic()
    }

    fn eval_base(&self, value: u8) -> u8 {
        self.0.iter().rev().fold(0, |accumulator, coefficient| {
            (accumulator * value + coefficient) % P
        })
    }

    fn compose_neg(&self) -> Self {
        Self::new(
            self.0
                .iter()
                .enumerate()
                .map(|(index, coefficient)| {
                    if index % 2 == 0 {
                        *coefficient
                    } else {
                        fp(-i16::from(*coefficient))
                    }
                })
                .collect(),
        )
    }
}

fn curve_polynomial() -> Poly {
    assert_eq!(CURVE_COEFFICIENTS.len(), 7);
    assert_eq!(CURVE_COEFFICIENTS[6], 1);
    Poly::new(CURVE_COEFFICIENTS.to_vec())
}

fn monic_polynomials(degree: usize) -> Vec<Poly> {
    let count = usize::from(P).pow(degree as u32);
    (0..count)
        .map(|mut code| {
            let mut coefficients = Vec::with_capacity(degree + 1);
            for _ in 0..degree {
                coefficients.push((code % usize::from(P)) as u8);
                code /= usize::from(P);
            }
            coefficients.push(1);
            Poly::new(coefficients)
        })
        .collect()
}

fn irreducibles_through_degree_three() -> Vec<Poly> {
    let mut irreducibles = Vec::new();
    for degree in 1..=3 {
        for polynomial in monic_polynomials(degree) {
            if degree == 1 || (0..P).all(|root| polynomial.eval_base(root) != 0) {
                irreducibles.push(polynomial);
            }
        }
    }
    irreducibles
}

/// Factor a nonzero polynomial of degree at most six. Any reducible
/// polynomial in this range has an irreducible factor of degree at most three.
fn factor_small(polynomial: &Poly) -> Vec<(Poly, u8)> {
    assert!(!polynomial.is_zero());
    assert!(polynomial.degree().unwrap() <= 6);
    let irreducibles = irreducibles_through_degree_three();
    let mut remaining = polynomial.monic();
    let mut factors = Vec::new();
    for candidate in &irreducibles {
        let mut multiplicity = 0u8;
        loop {
            let (quotient, remainder) = remaining.divrem_monic(candidate);
            if !remainder.is_zero() {
                break;
            }
            remaining = quotient;
            multiplicity += 1;
            if remaining.degree() == Some(0) {
                break;
            }
        }
        if multiplicity != 0 {
            factors.push((candidate.clone(), multiplicity));
        }
        if remaining.degree() == Some(0) {
            break;
        }
    }
    if remaining.degree().unwrap_or(0) > 0 {
        assert!(irreducibles
            .iter()
            .all(|candidate| !remaining.rem(candidate).is_zero()));
        factors.push((remaining, 1));
    }
    factors
}

/// A finite prime divisor `(h(x), y-v(x))`.  Multiplicity is stored by the
/// containing effective divisor; thus equality below compares product-ideal
/// valuations, not just the set of geometric support points.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Place {
    h: Poly,
    v: Poly,
}

#[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
struct EffectiveDivisor {
    finite: BTreeMap<Place, u8>,
    infinity_plus: u8,
    infinity_minus: u8,
}

impl EffectiveDivisor {
    fn add_place(&mut self, place: Place, multiplicity: u8) {
        *self.finite.entry(place).or_default() += multiplicity;
    }

    fn degree(&self) -> usize {
        self.finite
            .iter()
            .map(|(place, multiplicity)| place.h.degree().unwrap() * usize::from(*multiplicity))
            .sum::<usize>()
            + usize::from(self.infinity_plus)
            + usize::from(self.infinity_minus)
    }

    fn add(&self, other: &Self) -> Self {
        let mut result = self.clone();
        for (place, multiplicity) in &other.finite {
            result.add_place(place.clone(), *multiplicity);
        }
        result.infinity_plus += other.infinity_plus;
        result.infinity_minus += other.infinity_minus;
        result
    }

    fn involution(&self) -> Self {
        let mut result = Self {
            finite: BTreeMap::new(),
            infinity_plus: self.infinity_minus,
            infinity_minus: self.infinity_plus,
        };
        for (place, multiplicity) in &self.finite {
            result.add_place(
                Place {
                    h: place.h.clone(),
                    v: place.v.neg().rem(&place.h),
                },
                *multiplicity,
            );
        }
        result
    }

    fn deck_transform(&self) -> Self {
        let mut result = Self {
            finite: BTreeMap::new(),
            infinity_plus: self.infinity_minus,
            infinity_minus: self.infinity_plus,
        };
        for (place, multiplicity) in &self.finite {
            let degree = place.h.degree().unwrap();
            let transformed_h = Poly::new(
                place
                    .h
                    .0
                    .iter()
                    .enumerate()
                    .map(|(index, coefficient)| {
                        if (degree + index) % 2 == 0 {
                            *coefficient
                        } else {
                            fp(-i16::from(*coefficient))
                        }
                    })
                    .collect(),
            );
            assert_eq!(transformed_h.coefficient(degree), 1);
            result.add_place(
                Place {
                    v: place.v.compose_neg().rem(&transformed_h),
                    h: transformed_h,
                },
                *multiplicity,
            );
        }
        result
    }

    /// Deck action of the reciprocal quotient: `(x,y) -> (-x,-y)`.
    fn companion_deck_transform(&self) -> Self {
        let mut result = Self {
            finite: BTreeMap::new(),
            infinity_plus: self.infinity_plus,
            infinity_minus: self.infinity_minus,
        };
        for (place, multiplicity) in &self.finite {
            let degree = place.h.degree().unwrap();
            let transformed_h = Poly::new(
                place
                    .h
                    .0
                    .iter()
                    .enumerate()
                    .map(|(index, coefficient)| {
                        if (degree + index) % 2 == 0 {
                            *coefficient
                        } else {
                            fp(-i16::from(*coefficient))
                        }
                    })
                    .collect(),
            );
            assert_eq!(transformed_h.coefficient(degree), 1);
            result.add_place(
                Place {
                    v: place.v.compose_neg().neg().rem(&transformed_h),
                    h: transformed_h,
                },
                *multiplicity,
            );
        }
        result
    }
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct ClassTriple {
    u: Poly,
    v: Poly,
    n_plus: u8,
}

fn valid_class(triple: &ClassTriple) -> bool {
    curve_polynomial()
        .sub(&triple.v.square())
        .rem(&triple.u)
        .is_zero()
}

fn enumerate_classes() -> Vec<ClassTriple> {
    let mut classes = Vec::new();
    for n_plus in 0..=2 {
        classes.push(ClassTriple {
            u: Poly::one(),
            v: Poly::zero(),
            n_plus,
        });
    }
    for u in monic_polynomials(1) {
        for v0 in 0..P {
            let v = Poly::new(vec![v0]);
            for n_plus in 0..=1 {
                let triple = ClassTriple {
                    u: u.clone(),
                    v: v.clone(),
                    n_plus,
                };
                if valid_class(&triple) {
                    classes.push(triple);
                }
            }
        }
    }
    for u in monic_polynomials(2) {
        for v0 in 0..P {
            for v1 in 0..P {
                let triple = ClassTriple {
                    u: u.clone(),
                    v: Poly::new(vec![v0, v1]),
                    n_plus: 0,
                };
                if valid_class(&triple) {
                    classes.push(triple);
                }
            }
        }
    }
    classes
}

fn effective_divisor(triple: &ClassTriple) -> EffectiveDivisor {
    let support_degree = triple.u.degree().unwrap();
    let mut divisor = EffectiveDivisor {
        finite: BTreeMap::new(),
        infinity_plus: triple.n_plus,
        infinity_minus: (2 - support_degree) as u8 - triple.n_plus,
    };
    if support_degree != 0 {
        for (factor, multiplicity) in factor_small(&triple.u) {
            divisor.add_place(
                Place {
                    v: triple.v.rem(&factor),
                    h: factor,
                },
                multiplicity,
            );
        }
    }
    assert_eq!(divisor.degree(), 2);
    divisor
}

fn residue_y_roots(factor: &Poly) -> Vec<Poly> {
    let degree = factor.degree().unwrap();
    let count = usize::from(P).pow(degree as u32);
    (0..count)
        .filter_map(|mut code| {
            let mut coefficients = Vec::with_capacity(degree);
            for _ in 0..degree {
                coefficients.push((code % usize::from(P)) as u8);
                code /= usize::from(P);
            }
            let candidate = Poly::new(coefficients);
            candidate
                .square()
                .sub(&curve_polynomial())
                .rem(factor)
                .is_zero()
                .then_some(candidate)
        })
        .collect()
}

/// Complete zero divisor of `y+a(x)`, after adding `3D_0`.
fn zeros_y_plus_a(a: &Poly) -> EffectiveDivisor {
    let norm = curve_polynomial().sub(&a.square());
    assert!(!norm.is_zero());
    let norm_degree = norm.degree().unwrap();
    let mut divisor = EffectiveDivisor::default();
    for (factor, multiplicity) in factor_small(&norm) {
        divisor.add_place(
            Place {
                v: a.neg().rem(&factor),
                h: factor,
            },
            multiplicity,
        );
    }
    // y/x^3 tends to +1 at infinity_+ and -1 at infinity_-.
    // If the cubic terms cancel, the norm degree records the exact remaining
    // valuation, including higher-order cancellation.
    if a.coefficient(3) == P - 1 {
        divisor.infinity_plus = (6 - norm_degree) as u8;
    } else if a.coefficient(3) == 1 {
        divisor.infinity_minus = (6 - norm_degree) as u8;
    } else {
        assert_eq!(norm_degree, 6);
    }
    assert_eq!(divisor.degree(), 6);
    divisor
}

/// Complete zero divisor of `a(x)`, after adding `3D_0`.
///
/// A nonsplit x-place cannot equal a sum of graph places from canonical
/// balanced representatives. Such a function is omitted from the lookup,
/// rather than weakened to a support-only congruence.
fn zeros_polynomial(a: &Poly) -> Option<EffectiveDivisor> {
    let degree = a.degree().unwrap();
    let mut divisor = EffectiveDivisor {
        finite: BTreeMap::new(),
        infinity_plus: (3 - degree) as u8,
        infinity_minus: (3 - degree) as u8,
    };
    for (factor, multiplicity) in factor_small(a) {
        let roots = residue_y_roots(&factor);
        match roots.len() {
            0 => return None,
            1 => {
                assert!(roots[0].is_zero(), "unique residue root must be ramified");
                divisor.add_place(
                    Place {
                        h: factor,
                        v: Poly::zero(),
                    },
                    2 * multiplicity,
                );
            }
            2 => {
                for root in roots {
                    divisor.add_place(
                        Place {
                            h: factor.clone(),
                            v: root,
                        },
                        multiplicity,
                    );
                }
            }
            count => panic!("quadratic cover had {count} residue roots"),
        }
    }
    assert_eq!(divisor.degree(), 6);
    Some(divisor)
}

fn principal_zero_divisors() -> BTreeSet<EffectiveDivisor> {
    let mut divisors = BTreeSet::new();

    // Projective functions with nonzero y coefficient normalize to y+a(x).
    for code in 0..usize::from(P).pow(4) {
        let mut digits = code;
        let mut coefficients = Vec::with_capacity(4);
        for _ in 0..4 {
            coefficients.push((digits % usize::from(P)) as u8);
            digits /= usize::from(P);
        }
        divisors.insert(zeros_y_plus_a(&Poly::new(coefficients)));
    }

    // With zero y coefficient, normalize the leading coefficient of a(x).
    // Together the loops cover p^4 + sum_{d=0}^3 p^d projective functions.
    for degree in 0..=3 {
        for polynomial in monic_polynomials(degree) {
            if let Some(divisor) = zeros_polynomial(&polynomial) {
                divisors.insert(divisor);
            }
        }
    }
    divisors
}

fn oracle_group_table(
    effective: &[EffectiveDivisor],
    principal: &BTreeSet<EffectiveDivisor>,
) -> Vec<Vec<usize>> {
    let mut table = vec![vec![usize::MAX; effective.len()]; effective.len()];
    for (left_index, left) in effective.iter().enumerate() {
        for (right_index, right) in effective.iter().enumerate() {
            let partial = left.add(right);
            let matches = effective
                .iter()
                .enumerate()
                .filter_map(|(candidate_index, candidate)| {
                    // This is exact equality of every prime-place valuation
                    // (and both infinity valuations), hence of product ideals.
                    principal
                        .contains(&partial.add(&candidate.involution()))
                        .then_some(candidate_index)
                })
                .collect::<Vec<_>>();
            assert_eq!(
                matches.len(),
                1,
                "Picard oracle lacked a unique sum for {left_index}+{right_index}"
            );
            table[left_index][right_index] = matches[0];
        }
    }
    table
}

fn oracle_scalar_mul(
    table: &[Vec<usize>],
    identity: usize,
    point: usize,
    mut scalar: u32,
) -> usize {
    let mut accumulator = identity;
    let mut addend = point;
    while scalar != 0 {
        if scalar & 1 != 0 {
            accumulator = table[accumulator][addend];
        }
        scalar >>= 1;
        if scalar != 0 {
            addend = table[addend][addend];
        }
    }
    accumulator
}

/// `F_(p^2) = F_p[t]/(t^2-EXTENSION_NON_SQUARE)`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
struct Fp2 {
    a: u8,
    b: u8,
}

impl Fp2 {
    fn new(a: u8, b: u8) -> Self {
        Self { a: a % P, b: b % P }
    }

    fn base(value: u8) -> Self {
        Self::new(value, 0)
    }

    fn is_zero(self) -> bool {
        self == Self::default()
    }

    fn add(self, other: Self) -> Self {
        Self::new((self.a + other.a) % P, (self.b + other.b) % P)
    }

    fn neg(self) -> Self {
        Self::new(fp(-i16::from(self.a)), fp(-i16::from(self.b)))
    }

    fn sub(self, other: Self) -> Self {
        self.add(other.neg())
    }

    fn mul(self, other: Self) -> Self {
        Self::new(
            (self.a * other.a + EXTENSION_NON_SQUARE * self.b * other.b) % P,
            (self.a * other.b + self.b * other.a) % P,
        )
    }

    fn square(self) -> Self {
        self.mul(self)
    }

    fn inv(self) -> Self {
        let norm = fp(i16::from(self.a * self.a)
            - i16::from(EXTENSION_NON_SQUARE) * i16::from(self.b * self.b));
        assert_ne!(norm, 0);
        let inverse_norm = fp_inv(norm);
        Self::new(
            self.a * inverse_norm % P,
            fp(-i16::from(self.b)) * inverse_norm % P,
        )
    }
}

fn eval_fp2(polynomial: &Poly, value: Fp2) -> Fp2 {
    polynomial
        .0
        .iter()
        .rev()
        .fold(Fp2::default(), |accumulator, coefficient| {
            accumulator.mul(value).add(Fp2::base(*coefficient))
        })
}

fn roots_fp2(polynomial: &Poly) -> Vec<Fp2> {
    (0..P)
        .flat_map(|a| (0..P).map(move |b| Fp2::new(a, b)))
        .filter(|value| eval_fp2(polynomial, *value) == Fp2::default())
        .collect()
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum OraclePoint {
    Infinity,
    Affine { x: Fp2, y: Fp2 },
}

/// Independent arithmetic for `y^2=x^3+a2*x^2+a4*x+a6`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct OracleCubic {
    a2: u8,
    a4: u8,
    a6: u8,
}

impl OracleCubic {
    fn rhs(self, x: Fp2) -> Fp2 {
        x.add(Fp2::base(self.a2))
            .mul(x)
            .add(Fp2::base(self.a4))
            .mul(x)
            .add(Fp2::base(self.a6))
    }

    fn on_curve(self, point: OraclePoint) -> bool {
        match point {
            OraclePoint::Infinity => true,
            OraclePoint::Affine { x, y } => y.square() == self.rhs(x),
        }
    }

    fn add(self, left: OraclePoint, right: OraclePoint) -> OraclePoint {
        let (x1, y1, x2, y2) = match (left, right) {
            (OraclePoint::Infinity, point) | (point, OraclePoint::Infinity) => return point,
            (OraclePoint::Affine { x: x1, y: y1 }, OraclePoint::Affine { x: x2, y: y2 }) => {
                (x1, y1, x2, y2)
            }
        };
        let slope = if x1 == x2 {
            if y1.add(y2).is_zero() {
                return OraclePoint::Infinity;
            }
            Fp2::base(3)
                .mul(x1.square())
                .add(Fp2::base(2 * self.a2 % P).mul(x1))
                .add(Fp2::base(self.a4))
                .mul(Fp2::base(2).mul(y1).inv())
        } else {
            y2.sub(y1).mul(x2.sub(x1).inv())
        };
        let x3 = slope.square().sub(Fp2::base(self.a2)).sub(x1).sub(x2);
        let y3 = slope.mul(x1.sub(x3)).sub(y1);
        let result = OraclePoint::Affine { x: x3, y: y3 };
        assert!(self.on_curve(result));
        result
    }

    fn points(self) -> Vec<OraclePoint> {
        let mut points = vec![OraclePoint::Infinity];
        for x in 0..P {
            for y in 0..P {
                let point = OraclePoint::Affine {
                    x: Fp2::base(x),
                    y: Fp2::base(y),
                };
                if self.on_curve(point) {
                    points.push(point);
                }
            }
        }
        points
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum EdwardsFixture {
    Twisted { a: u8, d: u8 },
    Scaled { c: u8, d: u8 },
}

fn edwards_fixture() -> Option<EdwardsFixture> {
    match (TWISTED_EDWARDS_MODEL, SCALED_EDWARDS_MODEL) {
        (Some((a, d)), None) => Some(EdwardsFixture::Twisted { a, d }),
        (None, Some((c, d))) => Some(EdwardsFixture::Scaled { c, d }),
        (None, None) => None,
        (Some(_), Some(_)) => panic!("a fixture cannot be both twisted and scaled Edwards"),
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct OracleEdwardsPoint {
    x: u8,
    y: u8,
    z: u8,
    t: u8,
}

fn field_add(left: u8, right: u8) -> u8 {
    (left + right) % P
}

fn field_sub(left: u8, right: u8) -> u8 {
    fp(i16::from(left) - i16::from(right))
}

fn field_mul(left: u8, right: u8) -> u8 {
    left * right % P
}

fn field_square(value: u8) -> u8 {
    field_mul(value, value)
}

fn edwards_parameters(fixture: EdwardsFixture) -> (u8, u8, u8, u8, u8) {
    let (scale, effective_a, effective_d) = match fixture {
        EdwardsFixture::Twisted { a, d } => (1, a, d),
        EdwardsFixture::Scaled { c, d } => {
            let c_fourth = field_square(field_square(c));
            (c, 1, field_mul(d, c_fourth))
        }
    };
    let difference = field_sub(effective_a, effective_d);
    assert_ne!(difference, 0);
    let inverse_difference = fp_inv(difference);
    let montgomery_a = field_mul(
        2 % P,
        field_mul(field_add(effective_a, effective_d), inverse_difference),
    );
    let montgomery_b = field_mul(4 % P, inverse_difference);
    (scale, effective_a, effective_d, montgomery_a, montgomery_b)
}

fn edwards_quadrics(point: OracleEdwardsPoint, fixture: EdwardsFixture) -> (bool, bool) {
    let x_squared = field_square(point.x);
    let y_squared = field_square(point.y);
    let z_squared = field_square(point.z);
    let t_squared = field_square(point.t);
    let first_quadric = match fixture {
        EdwardsFixture::Twisted { a, d } => {
            field_add(field_mul(a, x_squared), y_squared)
                == field_add(z_squared, field_mul(d, t_squared))
        }
        EdwardsFixture::Scaled { c, d } => {
            field_add(x_squared, y_squared)
                == field_mul(
                    field_square(c),
                    field_add(z_squared, field_mul(d, t_squared)),
                )
        }
    };
    (
        first_quadric,
        field_mul(point.x, point.y) == field_mul(point.z, point.t),
    )
}

fn edwards_on_curve(point: OracleEdwardsPoint, fixture: EdwardsFixture) -> bool {
    if point.x == 0 && point.y == 0 && point.z == 0 && point.t == 0 {
        return false;
    }
    let (first_quadric, graph_quadric) = edwards_quadrics(point, fixture);
    first_quadric && graph_quadric
}

fn canonical_edwards(point: OracleEdwardsPoint, fixture: EdwardsFixture) -> OracleEdwardsPoint {
    assert!(edwards_on_curve(point, fixture));
    let pivot = if point.z != 0 {
        point.z
    } else if point.x != 0 {
        point.x
    } else {
        assert_ne!(point.y, 0);
        point.y
    };
    let inverse = fp_inv(pivot);
    let canonical = OracleEdwardsPoint {
        x: field_mul(point.x, inverse),
        y: field_mul(point.y, inverse),
        z: field_mul(point.z, inverse),
        t: field_mul(point.t, inverse),
    };
    assert!(edwards_on_curve(canonical, fixture));
    canonical
}

fn enumerate_edwards_points(fixture: EdwardsFixture) -> BTreeSet<OracleEdwardsPoint> {
    let mut points = BTreeSet::new();
    for x in 0..P {
        for y in 0..P {
            for z in 0..P {
                for t in 0..P {
                    let point = OracleEdwardsPoint { x, y, z, t };
                    if edwards_on_curve(point, fixture) {
                        points.insert(canonical_edwards(point, fixture));
                    }
                }
            }
        }
    }
    points
}

fn short_to_oracle_edwards_raw_with_parameters(
    point: OraclePoint,
    scale: u8,
    montgomery_a: u8,
    montgomery_b: u8,
) -> OracleEdwardsPoint {
    match point {
        OraclePoint::Infinity => OracleEdwardsPoint {
            x: 0,
            y: scale,
            z: 1,
            t: 0,
        },
        OraclePoint::Affine { x, y } => {
            assert_eq!(x.b, 0);
            assert_eq!(y.b, 0);
            let a_over_three = field_mul(montgomery_a, fp_inv(3 % P));
            let u = field_sub(field_mul(montgomery_b, x.a), a_over_three);
            let w = field_mul(montgomery_b, y.a);
            if u == 0 && w == 0 {
                OracleEdwardsPoint {
                    x: 0,
                    y: field_sub(0, scale),
                    z: 1,
                    t: 0,
                }
            } else {
                let u_plus_one = field_add(u, 1);
                let u_minus_one = field_sub(u, 1);
                OracleEdwardsPoint {
                    x: field_mul(scale, field_mul(u, u_plus_one)),
                    y: field_mul(scale, field_mul(w, u_minus_one)),
                    z: field_mul(w, u_plus_one),
                    t: field_mul(field_square(scale), field_mul(u, u_minus_one)),
                }
            }
        }
    }
}

fn short_to_oracle_edwards_with_parameters(
    point: OraclePoint,
    fixture: EdwardsFixture,
    scale: u8,
    montgomery_a: u8,
    montgomery_b: u8,
) -> OracleEdwardsPoint {
    canonical_edwards(
        short_to_oracle_edwards_raw_with_parameters(point, scale, montgomery_a, montgomery_b),
        fixture,
    )
}

fn short_to_oracle_edwards(point: OraclePoint, fixture: EdwardsFixture) -> OracleEdwardsPoint {
    let (scale, _, _, montgomery_a, montgomery_b) = edwards_parameters(fixture);
    short_to_oracle_edwards_with_parameters(point, fixture, scale, montgomery_a, montgomery_b)
}

fn production_edwards_point(point: OracleEdwardsPoint) -> PrimeEdwardsProjectivePointP {
    PrimeEdwardsProjectivePointP {
        x: BigUint::from(point.x),
        y: BigUint::from(point.y),
        z: BigUint::from(point.z),
        t: BigUint::from(point.t),
    }
}

fn oracle_edwards_point(point: &PrimeEdwardsProjectivePointP) -> OracleEdwardsPoint {
    OracleEdwardsPoint {
        x: point.x.to_u8().unwrap(),
        y: point.y.to_u8().unwrap(),
        z: point.z.to_u8().unwrap(),
        t: point.t.to_u8().unwrap(),
    }
}

fn target_add(left: OraclePoint, right: OraclePoint) -> OraclePoint {
    let (x1, y1, x2, y2) = match (left, right) {
        (OraclePoint::Infinity, point) | (point, OraclePoint::Infinity) => return point,
        (OraclePoint::Affine { x: x1, y: y1 }, OraclePoint::Affine { x: x2, y: y2 }) => {
            (x1, y1, x2, y2)
        }
    };
    let slope = if x1 == x2 {
        if y1.add(y2) == Fp2::default() {
            return OraclePoint::Infinity;
        }
        Fp2::base(3)
            .mul(x1.square())
            .add(Fp2::base(TARGET_A))
            .mul(Fp2::base(2).mul(y1).inv())
    } else {
        y2.sub(y1).mul(x2.sub(x1).inv())
    };
    let x3 = slope.square().sub(x1).sub(x2);
    let y3 = slope.mul(x1.sub(x3)).sub(y1);
    OraclePoint::Affine { x: x3, y: y3 }
}

fn target_neg(point: OraclePoint) -> OraclePoint {
    match point {
        OraclePoint::Infinity => OraclePoint::Infinity,
        OraclePoint::Affine { x, y } => OraclePoint::Affine { x, y: y.neg() },
    }
}

fn target_scalar_mul(point: OraclePoint, mut scalar: usize) -> OraclePoint {
    let mut accumulator = OraclePoint::Infinity;
    let mut addend = point;
    while scalar != 0 {
        if scalar & 1 != 0 {
            accumulator = target_add(accumulator, addend);
        }
        scalar >>= 1;
        if scalar != 0 {
            addend = target_add(addend, addend);
        }
    }
    accumulator
}

fn target_points() -> Vec<OraclePoint> {
    let mut points = vec![OraclePoint::Infinity];
    for x in 0..P {
        for y in 0..P {
            let rhs = (x * x % P * x + TARGET_A * x + TARGET_B) % P;
            if y * y % P == rhs {
                points.push(OraclePoint::Affine {
                    x: Fp2::base(x),
                    y: Fp2::base(y),
                });
            }
        }
    }
    points
}

fn raw_source_point_counts() -> (usize, usize) {
    // The smooth projective even-degree model has the two independently
    // labelled rational infinity points over both fields.
    let n1 = 2
        + (0..P)
            .flat_map(|x| (0..P).map(move |y| (x, y)))
            .filter(|(x, y)| y * y % P == curve_polynomial().eval_base(*x))
            .count();

    let elements = (0..P)
        .flat_map(|a| (0..P).map(move |b| Fp2::new(a, b)))
        .collect::<Vec<_>>();
    let n2 = 2 + elements
        .iter()
        .flat_map(|x| elements.iter().map(move |y| (*x, *y)))
        .filter(|(x, y)| y.square() == eval_fp2(&curve_polynomial(), *x))
        .count();
    (n1, n2)
}

fn oracle_pushforward(divisor: &EffectiveDivisor) -> OraclePoint {
    let mut sum = OraclePoint::Infinity;
    for (place, multiplicity) in &divisor.finite {
        let degree = place.h.degree().unwrap();
        assert!(degree <= 2, "canonical support must split over F_(p^2)");
        let roots = roots_fp2(&place.h);
        assert_eq!(roots.len(), degree);
        for root in roots {
            let y = eval_fp2(&place.v, root);
            let source_rhs = eval_fp2(&curve_polynomial(), root);
            assert_eq!(y.square(), source_rhs);
            let point = OraclePoint::Affine {
                x: root.square().add(Fp2::base(COVER_SHIFT)),
                y,
            };
            for _ in 0..*multiplicity {
                sum = target_add(sum, point);
            }
        }
    }
    match sum {
        OraclePoint::Infinity => {}
        OraclePoint::Affine { x, y } => {
            assert_eq!(x.b, 0, "pushforward x-coordinate did not descend to F_p");
            assert_eq!(y.b, 0, "pushforward y-coordinate did not descend to F_p");
        }
    }
    sum
}

fn class_index(classes: &[ClassTriple], sought: &ClassTriple) -> usize {
    classes
        .iter()
        .position(|candidate| candidate == sought)
        .expect("canonical class must occur in independent enumeration")
}

fn effective_index(effective: &[EffectiveDivisor], sought: &EffectiveDivisor) -> usize {
    effective
        .iter()
        .position(|candidate| candidate == sought)
        .expect("effective divisor must have a canonical representative")
}

fn oracle_pullback(point: OraclePoint, classes: &[ClassTriple]) -> usize {
    let triple = match point {
        OraclePoint::Infinity => ClassTriple {
            u: Poly::one(),
            v: Poly::zero(),
            n_plus: 1,
        },
        OraclePoint::Affine { x, y } => {
            assert_eq!(x.b, 0);
            assert_eq!(y.b, 0);
            ClassTriple {
                u: Poly::new(vec![fp(i16::from(COVER_SHIFT) - i16::from(x.a)), 0, 1]),
                v: Poly::new(vec![y.a]),
                n_plus: 0,
            }
        }
    };
    class_index(classes, &triple)
}

fn companion_curve(coefficients: [u8; 3]) -> OracleCubic {
    OracleCubic {
        a2: coefficients[0],
        a4: coefficients[1],
        a6: coefficients[2],
    }
}

fn companion_affine_image(source_x: Fp2, source_y: Fp2, scale: u8) -> OraclePoint {
    if source_x.is_zero() {
        return OraclePoint::Infinity;
    }
    let x2 = source_x.square();
    let x3 = x2.mul(source_x);
    OraclePoint::Affine {
        x: Fp2::base(scale).mul(x2.inv()),
        y: Fp2::base(scale).mul(source_y).mul(x3.inv()),
    }
}

fn oracle_companion_pushforward_with_infinities(
    divisor: &EffectiveDivisor,
    curve: OracleCubic,
    g0: u8,
    include_infinities: bool,
) -> OraclePoint {
    let mut sum = OraclePoint::Infinity;
    for (place, multiplicity) in &divisor.finite {
        let degree = place.h.degree().unwrap();
        assert!(degree <= 2, "canonical support must split over F_(p^2)");
        let roots = roots_fp2(&place.h);
        assert_eq!(roots.len(), degree);
        for root in roots {
            let source_y = eval_fp2(&place.v, root);
            assert_eq!(source_y.square(), eval_fp2(&curve_polynomial(), root));
            let image = companion_affine_image(root, source_y, g0);
            assert!(curve.on_curve(image));
            for _ in 0..*multiplicity {
                sum = curve.add(sum, image);
            }
        }
    }
    if include_infinities {
        let plus = OraclePoint::Affine {
            x: Fp2::default(),
            y: Fp2::base(g0),
        };
        let minus = OraclePoint::Affine {
            x: Fp2::default(),
            y: Fp2::base(fp(-i16::from(g0))),
        };
        assert!(curve.on_curve(plus));
        assert!(curve.on_curve(minus));
        for _ in 0..divisor.infinity_plus {
            sum = curve.add(sum, plus);
        }
        for _ in 0..divisor.infinity_minus {
            sum = curve.add(sum, minus);
        }
    }
    match sum {
        OraclePoint::Infinity => {}
        OraclePoint::Affine { x, y } => {
            assert_eq!(x.b, 0, "companion pushforward x did not descend to F_p");
            assert_eq!(y.b, 0, "companion pushforward y did not descend to F_p");
        }
    }
    sum
}

fn oracle_companion_pushforward(
    divisor: &EffectiveDivisor,
    curve: OracleCubic,
    g0: u8,
) -> OraclePoint {
    oracle_companion_pushforward_with_infinities(divisor, curve, g0, true)
}

fn oracle_companion_pullback(
    point: OraclePoint,
    classes: &[ClassTriple],
    curve: OracleCubic,
    g0: u8,
) -> usize {
    assert!(curve.on_curve(point));
    let triple = match point {
        OraclePoint::Infinity => ClassTriple {
            u: Poly::one(),
            v: Poly::zero(),
            n_plus: 1,
        },
        OraclePoint::Affine { x, y } => {
            assert_eq!(x.b, 0);
            assert_eq!(y.b, 0);
            if x.is_zero() {
                assert_eq!(y.square(), Fp2::base(g0).square());
                ClassTriple {
                    u: Poly::one(),
                    v: Poly::zero(),
                    n_plus: if y == Fp2::base(g0) { 2 } else { 0 },
                }
            } else {
                let reciprocal_x = x.inv();
                let source_square = Fp2::base(g0).mul(reciprocal_x);
                let ordinate_slope = y.mul(reciprocal_x);
                assert_eq!(source_square.b, 0);
                assert_eq!(ordinate_slope.b, 0);
                ClassTriple {
                    u: Poly::new(vec![fp(-i16::from(source_square.a)), 0, 1]),
                    v: Poly::new(vec![0, ordinate_slope.a]),
                    n_plus: 0,
                }
            }
        }
    };
    assert!(valid_class(&triple));
    class_index(classes, &triple)
}

fn fp_poly(polynomial: &Poly) -> FpPoly {
    FpPoly::from_coeffs(
        polynomial
            .0
            .iter()
            .map(|coefficient| BigUint::from(*coefficient))
            .collect(),
        BigUint::from(P),
    )
}

fn production_divisor(cover: &PrimeQuadraticCoverP, triple: &ClassTriple) -> BalancedDivisorP {
    BalancedDivisorP::try_from_polynomials(
        cover.source_curve(),
        fp_poly(&triple.u),
        fp_poly(&triple.v),
        u32::from(triple.n_plus),
    )
    .unwrap()
}

fn production_class(divisor: &BalancedDivisorP) -> ClassTriple {
    ClassTriple {
        u: Poly::new(
            divisor
                .u
                .coeffs
                .iter()
                .map(|coefficient| coefficient.to_u8().unwrap())
                .collect(),
        ),
        v: Poly::new(
            divisor
                .v
                .coeffs
                .iter()
                .map(|coefficient| coefficient.to_u8().unwrap())
                .collect(),
        ),
        n_plus: divisor.n_plus as u8,
    }
}

fn production_point(point: &PrimeEllipticPointP) -> OraclePoint {
    match point {
        PrimeEllipticPointP::Infinity => OraclePoint::Infinity,
        PrimeEllipticPointP::Affine { x, y } => OraclePoint::Affine {
            x: Fp2::base(x.to_u8().unwrap()),
            y: Fp2::base(y.to_u8().unwrap()),
        },
    }
}

fn to_production_point(point: OraclePoint) -> PrimeEllipticPointP {
    match point {
        OraclePoint::Infinity => PrimeEllipticPointP::Infinity,
        OraclePoint::Affine { x, y } => {
            assert_eq!(x.b, 0);
            assert_eq!(y.b, 0);
            PrimeEllipticPointP::Affine {
                x: BigUint::from(x.a),
                y: BigUint::from(y.a),
            }
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum SourceGeometricPoint {
    InfinityMinus,
    InfinityPlus,
    Affine { x: Fp2, y: Fp2 },
}

fn effective_signature(divisor: &EffectiveDivisor) -> Vec<SourceGeometricPoint> {
    let mut signature = Vec::with_capacity(2);
    for _ in 0..divisor.infinity_minus {
        signature.push(SourceGeometricPoint::InfinityMinus);
    }
    for _ in 0..divisor.infinity_plus {
        signature.push(SourceGeometricPoint::InfinityPlus);
    }
    for (place, multiplicity) in &divisor.finite {
        let roots = roots_fp2(&place.h);
        assert_eq!(roots.len(), place.h.degree().unwrap());
        for root in roots {
            let point = SourceGeometricPoint::Affine {
                x: root,
                y: eval_fp2(&place.v, root),
            };
            for _ in 0..*multiplicity {
                signature.push(point);
            }
        }
    }
    signature.sort();
    assert_eq!(signature.len(), 2);
    signature
}

fn quintic_point_to_source(t: Fp2, ordinate: Fp2, x0: u8) -> SourceGeometricPoint {
    if t.is_zero() {
        assert_eq!(ordinate.square(), Fp2::base(1));
        return if ordinate == Fp2::base(1) {
            SourceGeometricPoint::InfinityPlus
        } else {
            assert_eq!(ordinate, Fp2::base(P - 1));
            SourceGeometricPoint::InfinityMinus
        };
    }
    let t_inverse = t.inv();
    SourceGeometricPoint::Affine {
        x: Fp2::base(x0).add(t_inverse),
        y: ordinate.mul(t_inverse.square().mul(t_inverse)),
    }
}

fn production_support_signature(divisor: &ProductionDivisor, x0: u8) -> Vec<SourceGeometricPoint> {
    let degree = divisor.degree();
    if degree == 0 {
        return Vec::new();
    }
    let support = Poly::new(
        divisor
            .u_coeffs()
            .into_iter()
            .map(|coefficient| coefficient as u8)
            .collect(),
    );
    let ordinate = Poly::new(
        divisor
            .v_coeffs()
            .into_iter()
            .map(|coefficient| coefficient as u8)
            .collect(),
    );
    let roots = roots_fp2(&support);
    assert!(!roots.is_empty());
    let repetitions = match (degree, roots.len()) {
        (1, 1) | (2, 2) => 1,
        (2, 1) => 2,
        _ => panic!("unexpected production support splitting"),
    };
    let mut signature = Vec::with_capacity(degree);
    for root in roots {
        let point = quintic_point_to_source(root, eval_fp2(&ordinate, root), x0);
        for _ in 0..repetitions {
            signature.push(point);
        }
    }
    signature.sort();
    assert_eq!(signature.len(), degree);
    signature
}

fn production_class_index(
    divisor: &ProductionDivisor,
    effective: &[EffectiveDivisor],
    identity: usize,
    x0: u8,
) -> usize {
    if divisor.is_identity() {
        return identity;
    }
    let mut signature = production_support_signature(divisor, x0);
    if divisor.degree() == 1 {
        signature.push(SourceGeometricPoint::Affine {
            x: Fp2::base(x0),
            y: Fp2::default(),
        });
        signature.sort();
    }
    assert_eq!(signature.len(), 2);
    effective
        .iter()
        .position(|candidate| effective_signature(candidate) == signature)
        .expect("production odd-chart class must have an independent balanced representative")
}

fn enumerate_production_divisors(bielliptic: &Bielliptic) -> Vec<ProductionDivisor> {
    let mut divisors = bielliptic.jac.divisors_with_u(&[1]).unwrap();
    for constant in 0..u64::from(P) {
        divisors.extend(bielliptic.jac.divisors_with_u(&[constant, 1]).unwrap());
    }
    for constant in 0..u64::from(P) {
        for linear in 0..u64::from(P) {
            divisors.extend(
                bielliptic
                    .jac
                    .divisors_with_u(&[constant, linear, 1])
                    .unwrap(),
            );
        }
    }
    divisors.sort();
    divisors.dedup();
    divisors
}

fn chained_point(point: OraclePoint) -> Option<(ProductionF2, ProductionF2)> {
    match point {
        OraclePoint::Infinity => None,
        OraclePoint::Affine { x, y } => {
            assert_eq!(x.b, 0);
            assert_eq!(y.b, 0);
            Some((
                ProductionF2::base(u64::from(x.a)),
                ProductionF2::base(u64::from(y.a)),
            ))
        }
    }
}

fn oracle_chained_point(point: &Option<(ProductionF2, ProductionF2)>) -> OraclePoint {
    match point {
        None => OraclePoint::Infinity,
        Some((x, y)) => {
            assert_eq!(x.b, 0);
            assert_eq!(y.b, 0);
            OraclePoint::Affine {
                x: Fp2::base(x.a as u8),
                y: Fp2::base(y.a as u8),
            }
        }
    }
}

fn original_to_shifted(point: OraclePoint) -> OraclePoint {
    match point {
        OraclePoint::Infinity => OraclePoint::Infinity,
        OraclePoint::Affine { x, y } => OraclePoint::Affine {
            x: x.sub(Fp2::base(COVER_SHIFT)),
            y,
        },
    }
}

fn shifted_to_original(point: OraclePoint) -> OraclePoint {
    match point {
        OraclePoint::Infinity => OraclePoint::Infinity,
        OraclePoint::Affine { x, y } => OraclePoint::Affine {
            x: x.add(Fp2::base(COVER_SHIFT)),
            y,
        },
    }
}

fn short_to_montgomery_coordinates(
    point: OraclePoint,
    montgomery_a: u8,
    montgomery_b: u8,
) -> PrimeMontgomeryPointP {
    match point {
        OraclePoint::Infinity => PrimeMontgomeryPointP::Infinity,
        OraclePoint::Affine { x, y } => {
            assert_eq!(x.b, 0);
            assert_eq!(y.b, 0);
            let shift_a_over_3 = montgomery_a * fp_inv(3) % P;
            PrimeMontgomeryPointP::Affine {
                x: BigUint::from(fp(i16::from(montgomery_b * x.a) - i16::from(shift_a_over_3))),
                y: BigUint::from(montgomery_b * y.a % P),
            }
        }
    }
}

fn montgomery_on_curve(point: &PrimeMontgomeryPointP, a: u8, b: u8) -> bool {
    match point {
        PrimeMontgomeryPointP::Infinity => true,
        PrimeMontgomeryPointP::Affine { x, y } => {
            let x = x.to_u8().unwrap();
            let y = y.to_u8().unwrap();
            b * y % P * y % P == (x * x % P * x + a * x % P * x + x) % P
        }
    }
}

fn verify_independent_companion(
    classes: &[ClassTriple],
    effective: &[EffectiveDivisor],
    table: &[Vec<usize>],
    identity: usize,
) -> (OracleCubic, u8) {
    let (expected_g, expected_companion, expected_order, _) =
        COMPANION_EXPECTATION.expect("companion expectation is configured");
    let actual_g = [
        CURVE_COEFFICIENTS[0],
        CURVE_COEFFICIENTS[2],
        CURVE_COEFFICIENTS[4],
        CURVE_COEFFICIENTS[6],
    ];
    assert_eq!(actual_g, expected_g);
    assert_eq!(actual_g[3], 1);
    let g0 = actual_g[0];
    assert_ne!(g0, 0);
    let actual_companion = [actual_g[1], actual_g[2] * g0 % P, g0 * g0 % P];
    assert_eq!(actual_companion, expected_companion);
    let curve = companion_curve(actual_companion);
    let points = curve.points();
    assert_eq!(points.len(), expected_order);

    // Independently close the tiny target law before using it in a map check.
    for left in points.iter().copied() {
        for right in points.iter().copied() {
            let sum = curve.add(left, right);
            assert!(points.contains(&sum));
            assert_eq!(curve.add(left, right), curve.add(right, left));
            for third in points.iter().copied() {
                assert_eq!(
                    curve.add(curve.add(left, right), third),
                    curve.add(left, curve.add(right, third))
                );
            }
        }
    }

    let pushes = effective
        .iter()
        .map(|divisor| oracle_companion_pushforward(divisor, curve, g0))
        .collect::<Vec<_>>();
    let deck = effective
        .iter()
        .map(|divisor| effective_index(effective, &divisor.companion_deck_transform()))
        .collect::<Vec<_>>();

    for point in points.iter().copied() {
        let pulled = oracle_companion_pullback(point, classes, curve, g0);
        assert_eq!(
            pushes[pulled],
            curve.add(point, point),
            "independent companion pi_* pi^* = [2] failed"
        );
        assert_eq!(
            oracle_pushforward(&effective[pulled]),
            OraclePoint::Infinity,
            "independent primary pi_* companion_pi^* cross composite was nonzero"
        );
    }
    for point in target_points() {
        let pulled = oracle_pullback(point, classes);
        assert_eq!(
            pushes[pulled],
            OraclePoint::Infinity,
            "independent companion_pi_* primary_pi^* cross composite was nonzero"
        );
    }

    let mut wrong_deck_rejected = false;
    let mut missing_infinity_rejected = false;
    for (index, divisor) in effective.iter().enumerate() {
        let pulled = oracle_companion_pullback(pushes[index], classes, curve, g0);
        assert_eq!(
            pulled, table[index][deck[index]],
            "independent companion pi^* pi_* = 1 + deck_* failed for class {index}"
        );
        assert_eq!(
            divisor
                .companion_deck_transform()
                .companion_deck_transform(),
            *divisor
        );
        assert_eq!(
            divisor.companion_deck_transform(),
            divisor.deck_transform().involution()
        );
        let wrong_deck = effective_index(effective, &divisor.deck_transform());
        wrong_deck_rejected |= table[index][wrong_deck] != pulled;

        let primary_component = oracle_pullback(oracle_pushforward(divisor), classes);
        let companion_component = pulled;
        assert_eq!(
            table[primary_component][companion_component],
            oracle_scalar_mul(table, identity, index, 2),
            "independent full-J decomposition failed for class {index}"
        );

        if divisor.infinity_plus != 0 || divisor.infinity_minus != 0 {
            missing_infinity_rejected |=
                oracle_companion_pushforward_with_infinities(divisor, curve, g0, false)
                    != pushes[index];
        }
    }
    assert!(
        wrong_deck_rejected,
        "forgetting the companion ordinate sign was not rejected"
    );
    assert!(
        missing_infinity_rejected,
        "dropping the companion infinity correction was not rejected"
    );

    for left in 0..effective.len() {
        for right in 0..effective.len() {
            assert_eq!(
                pushes[table[left][right]],
                curve.add(pushes[left], pushes[right]),
                "independent companion pushforward was not additive for {left}+{right}"
            );
        }
    }

    // The reciprocal map must use g0 in both coordinates. This fixture has
    // g0 != 1, so the tempting unscaled formula is a genuine known-false arm.
    let wrong_scale_rejected = (1..P).any(|source_x| {
        (0..P).any(|source_y| {
            let source_x_fp2 = Fp2::base(source_x);
            let source_y_fp2 = Fp2::base(source_y);
            source_y_fp2.square() == eval_fp2(&curve_polynomial(), source_x_fp2)
                && !curve.on_curve(companion_affine_image(source_x_fp2, source_y_fp2, 1))
        })
    });
    assert!(
        wrong_scale_rejected,
        "the unscaled reciprocal mutation unexpectedly survived"
    );

    // z=0 is the pair of ramified infinity images, not an absent fibre.
    let zero_points = points
        .iter()
        .copied()
        .filter(|point| matches!(point, OraclePoint::Affine { x, .. } if x.is_zero()))
        .collect::<Vec<_>>();
    assert_eq!(zero_points.len(), 2);
    for point in zero_points {
        let pulled = oracle_companion_pullback(point, classes, curve, g0);
        assert_ne!(pulled, identity);
        assert!(matches!(classes[pulled].u.degree(), Some(0)));
        assert!(matches!(classes[pulled].n_plus, 0 | 2));
    }

    eprintln!(
        "independent companion counters: source_classes={}, primary_target_self={}, primary_source_self={}, companion_target_self={}, companion_source_self={}, cross_compositions={}, full_j_classes={}",
        effective.len(),
        target_points().len(),
        effective.len(),
        points.len(),
        effective.len(),
        points.len() + target_points().len(),
        effective.len(),
    );
    (curve, g0)
}

fn verify_production_companion(
    classes: &[ClassTriple],
    effective: &[EffectiveDivisor],
    table: &[Vec<usize>],
    identity: usize,
    companion_curve: OracleCubic,
    g0: u8,
) {
    let (expected_g, expected_companion, expected_order, expected_x0) =
        COMPANION_EXPECTATION.expect("companion expectation is configured");
    let geometry = CompanionQuotientGeometry::try_new(
        BigUint::from(P),
        BigUint::from(TARGET_A),
        BigUint::from(TARGET_B),
        BigUint::from(COVER_SHIFT),
    )
    .unwrap();
    assert_eq!(
        geometry
            .shifted_cubic()
            .each_ref()
            .map(|value| value.to_u8().unwrap()),
        expected_g
    );
    assert_eq!(
        geometry
            .companion_coefficients()
            .each_ref()
            .map(|value| value.to_u8().unwrap()),
        expected_companion
    );

    let bielliptic = Bielliptic::new(u64::from(P), expected_g.map(u64::from)).unwrap();
    assert_eq!(bielliptic.x0, u64::from(expected_x0));
    assert_eq!(
        bielliptic.jac.jacobian_order().unwrap() as usize,
        EXPECTED_JACOBIAN_ORDER
    );
    assert_eq!(bielliptic.e1.order() as usize, EXPECTED_TARGET_ORDER);
    assert_eq!(bielliptic.e2.order() as usize, expected_order);
    assert_eq!(
        [bielliptic.e2.a2, bielliptic.e2.a4, bielliptic.e2.a6],
        expected_companion.map(u64::from)
    );

    let production = enumerate_production_divisors(&bielliptic);
    assert_eq!(production.len(), EXPECTED_JACOBIAN_ORDER);
    let mapping = production
        .iter()
        .map(|divisor| production_class_index(divisor, effective, identity, expected_x0))
        .collect::<Vec<_>>();
    assert_eq!(
        mapping.iter().copied().collect::<BTreeSet<_>>().len(),
        effective.len()
    );

    // The explicit chart bridge is checked before production map outputs.
    // No production group operation participates in this class bijection.
    for left in 0..production.len() {
        for right in 0..production.len() {
            let sum = bielliptic.jac.add(&production[left], &production[right]);
            assert_eq!(
                production_class_index(&sum, effective, identity, expected_x0),
                table[mapping[left]][mapping[right]],
                "production odd-chart group law mismatch for {left}+{right}"
            );
        }
    }

    for (position, divisor) in production.iter().enumerate() {
        let index = mapping[position];
        let primary_push = shifted_to_original(oracle_chained_point(
            &bielliptic.push(Quotient::E1, divisor),
        ));
        let companion_push = oracle_chained_point(&bielliptic.push(Quotient::E2, divisor));
        assert_eq!(primary_push, oracle_pushforward(&effective[index]));
        assert_eq!(
            companion_push,
            oracle_companion_pushforward(&effective[index], companion_curve, g0)
        );

        let primary_pull = bielliptic.pull(Quotient::E1, &bielliptic.push(Quotient::E1, divisor));
        let companion_pull = bielliptic.pull(Quotient::E2, &bielliptic.push(Quotient::E2, divisor));
        let primary_index = production_class_index(&primary_pull, effective, identity, expected_x0);
        let companion_index =
            production_class_index(&companion_pull, effective, identity, expected_x0);
        assert_eq!(
            primary_index,
            oracle_pullback(oracle_pushforward(&effective[index]), classes)
        );
        assert_eq!(
            companion_index,
            oracle_companion_pullback(
                oracle_companion_pushforward(&effective[index], companion_curve, g0),
                classes,
                companion_curve,
                g0,
            )
        );
        assert_eq!(
            production_class_index(
                &bielliptic.jac.add(&primary_pull, &companion_pull),
                effective,
                identity,
                expected_x0,
            ),
            oracle_scalar_mul(table, identity, index, 2)
        );
    }

    for point in target_points() {
        let shifted = original_to_shifted(point);
        let production_point = chained_point(shifted);
        let pulled = bielliptic.pull(Quotient::E1, &production_point);
        assert_eq!(
            production_class_index(&pulled, effective, identity, expected_x0),
            oracle_pullback(point, classes)
        );
        assert_eq!(bielliptic.push(Quotient::E2, &pulled), None);
    }
    for point in companion_curve.points() {
        let production_point = chained_point(point);
        let pulled = bielliptic.pull(Quotient::E2, &production_point);
        assert_eq!(
            production_class_index(&pulled, effective, identity, expected_x0),
            oracle_companion_pullback(point, classes, companion_curve, g0)
        );
        assert_eq!(bielliptic.push(Quotient::E1, &pulled), None);
    }
}

#[test]
fn exhaustive_picard_oracle_checks_arithmetic_and_both_transfer_compositions() {
    assert!(
        (1..P).all(|value| value * value % P != EXTENSION_NON_SQUARE),
        "configured quadratic-extension constant must be a nonsquare"
    );
    let c = COVER_SHIFT;
    let expected_curve = Poly::new(vec![
        (c * c % P * c + TARGET_A * c + TARGET_B) % P,
        0,
        (3 * c % P * c + TARGET_A) % P,
        0,
        3 * c % P,
        0,
        1,
    ]);
    assert_eq!(curve_polynomial(), expected_curve);
    assert_eq!(
        curve_polynomial().gcd_monic(&curve_polynomial().derivative()),
        Poly::one(),
        "source sextic must be squarefree"
    );
    let (n1, n2) = raw_source_point_counts();
    assert_eq!(
        (n1, n2),
        (EXPECTED_SOURCE_FQ_POINTS, EXPECTED_SOURCE_FQ2_POINTS)
    );
    let independent_jacobian_order = (n1 * n1 + n2) / 2 - usize::from(P);
    assert_eq!(independent_jacobian_order, EXPECTED_JACOBIAN_ORDER);

    let classes = enumerate_classes();
    assert_eq!(classes.len(), independent_jacobian_order);
    assert_eq!(
        classes.iter().collect::<BTreeSet<_>>().len(),
        EXPECTED_JACOBIAN_ORDER
    );

    let effective = classes.iter().map(effective_divisor).collect::<Vec<_>>();
    assert_eq!(
        effective.iter().collect::<BTreeSet<_>>().len(),
        EXPECTED_JACOBIAN_ORDER
    );
    let irreducible_quadratic_classes = effective
        .iter()
        .filter(|divisor| {
            divisor.finite.keys().any(|place| {
                place.h.degree() == Some(2) && (0..P).all(|x| place.h.eval_base(x) != 0)
            })
        })
        .count();
    assert!(irreducible_quadratic_classes > 0);

    let principal = principal_zero_divisors();
    // Functions a(x) with a nonsplit x-place are intentionally absent.
    if let Some(expected) = EXPECTED_PRINCIPAL_ZERO_DIVISORS {
        assert_eq!(principal.len(), expected);
    }

    // Known-false controls: preserving the same infinity support while
    // changing its valuations must not pass a support-only comparison.
    let constant_zeros = EffectiveDivisor {
        finite: BTreeMap::new(),
        infinity_plus: 3,
        infinity_minus: 3,
    };
    assert!(principal.contains(&constant_zeros));
    let mut wrong_infinity_multiplicity = constant_zeros.clone();
    wrong_infinity_multiplicity.infinity_plus -= 1;
    wrong_infinity_multiplicity.infinity_minus += 1;
    assert!(!principal.contains(&wrong_infinity_multiplicity));

    // Also seek a same-support finite mutation: move one valuation between
    // two equal-degree places while retaining both places in the support.
    let finite_multiplicity_control = principal.iter().any(|divisor| {
        let places = divisor.finite.keys().cloned().collect::<Vec<_>>();
        places.iter().any(|from| {
            divisor.finite[from] >= 2
                && places.iter().any(|to| {
                    if from == to || from.h.degree() != to.h.degree() {
                        return false;
                    }
                    let mut mutation = divisor.clone();
                    *mutation.finite.get_mut(from).unwrap() -= 1;
                    *mutation.finite.get_mut(to).unwrap() += 1;
                    !principal.contains(&mutation)
                })
        })
    });
    assert!(finite_multiplicity_control);
    let table = oracle_group_table(&effective, &principal);

    let identity = class_index(
        &classes,
        &ClassTriple {
            u: Poly::one(),
            v: Poly::zero(),
            n_plus: 1,
        },
    );
    for index in 0..classes.len() {
        assert_eq!(table[identity][index], index);
        assert_eq!(table[index][identity], index);
        let inverse = effective_index(&effective, &effective[index].involution());
        assert_eq!(table[index][inverse], identity);
    }
    for left in 0..classes.len() {
        for right in 0..classes.len() {
            assert_eq!(table[left][right], table[right][left]);
            for third in 0..classes.len() {
                assert_eq!(
                    table[table[left][right]][third], table[left][table[right][third]],
                    "oracle table was not associative for ({left},{right},{third})"
                );
            }
        }
    }

    // Confirm that the exhaustive pair comparison includes the exceptional
    // support patterns that motivated this independent oracle.
    let repeated_support = effective
        .iter()
        .filter(|divisor| {
            divisor
                .finite
                .values()
                .any(|multiplicity| *multiplicity > 1)
        })
        .count();
    let shared_support_pairs = effective
        .iter()
        .flat_map(|left| effective.iter().map(move |right| (left, right)))
        .filter(|(left, right)| {
            left.finite
                .keys()
                .any(|place| right.finite.contains_key(place))
        })
        .count();
    let conjugate_support_pairs = effective
        .iter()
        .flat_map(|left| effective.iter().map(move |right| (left, right)))
        .filter(|(left, right)| {
            left.finite.keys().any(|place| {
                right.finite.contains_key(&Place {
                    h: place.h.clone(),
                    v: place.v.neg().rem(&place.h),
                })
            })
        })
        .count();
    let support_counters = (
        irreducible_quadratic_classes,
        repeated_support,
        shared_support_pairs,
        conjugate_support_pairs,
    );
    eprintln!(
        "independent split-sextic counters: principal={}, irreducible_quadratic_classes={}, repeated_support_classes={}, shared_support_pairs={}, conjugate_support_pairs={}",
        principal.len(),
        irreducible_quadratic_classes,
        repeated_support,
        shared_support_pairs,
        conjugate_support_pairs,
    );
    // A fixture with no rational affine source points can legitimately have
    // zero repeated finite support. Pinned counters distinguish that absence
    // from a weakened or accidentally skipped coverage check; unpinned
    // fixtures retain the historical positive-support discovery gate.
    let require_repeated_support = match EXPECTED_SUPPORT_COUNTERS {
        Some(expected) => expected.1 > 0,
        None => true,
    };
    if require_repeated_support {
        assert!(repeated_support > 0);
    }
    assert!(shared_support_pairs > 0);
    assert!(conjugate_support_pairs > 0);
    if let Some(expected) = EXPECTED_SUPPORT_COUNTERS {
        assert_eq!(support_counters, expected);
    }

    // Both identities are established using only the independent Picard
    // table, divisor maps, deck action, and target arithmetic.
    for point in target_points() {
        let pullback = oracle_pullback(point, &classes);
        assert_eq!(
            oracle_pushforward(&effective[pullback]),
            target_add(point, point),
            "independent pi_* pi^* = [2] failed"
        );
    }
    for (index, divisor) in effective.iter().enumerate() {
        let pushed = oracle_pushforward(divisor);
        let pulled = oracle_pullback(pushed, &classes);
        let deck = effective_index(&effective, &divisor.deck_transform());
        assert_eq!(
            pulled, table[index][deck],
            "independent pi^* pi_* = 1 + deck_* failed for class {index}"
        );
        assert_eq!(effective[deck].deck_transform(), *divisor);
    }

    for left in 0..effective.len() {
        for right in 0..effective.len() {
            assert_eq!(
                oracle_pushforward(&effective[table[left][right]]),
                target_add(
                    oracle_pushforward(&effective[left]),
                    oracle_pushforward(&effective[right])
                ),
                "independent pushforward was not additive for {left}+{right}"
            );
        }
    }

    assert_eq!(target_points().len(), EXPECTED_TARGET_ORDER);

    // Optional paired-quotient fixture: complete every independent
    // companion and full-J assertion before constructing production objects.
    let independent_companion = COMPANION_EXPECTATION
        .map(|_| verify_independent_companion(&classes, &effective, &table, identity));

    // Only now compare production code against the complete oracle above.
    if let Some(fixture) = edwards_fixture() {
        assert_edwards_production_matches(fixture, &classes, &effective, &table, identity);
    } else if let Some((montgomery_a, montgomery_b)) = MONTGOMERY_MODEL {
        assert_montgomery_production_matches(
            montgomery_a,
            montgomery_b,
            &classes,
            &effective,
            &table,
            identity,
        );
    } else {
        assert_direct_production_matches(&classes, &effective, &table, identity);
    }
    if let Some((curve, g0)) = independent_companion {
        verify_production_companion(&classes, &effective, &table, identity, curve, g0);
    }
}

fn assert_edwards_production_matches(
    fixture: EdwardsFixture,
    classes: &[ClassTriple],
    effective: &[EffectiveDivisor],
    table: &[Vec<usize>],
    identity: usize,
) {
    let (scale, effective_a, effective_d, montgomery_a, montgomery_b) = edwards_parameters(fixture);
    assert_eq!(MONTGOMERY_MODEL, Some((montgomery_a, montgomery_b)));

    let short_points = target_points();
    let mapped_points = short_points
        .iter()
        .copied()
        .map(|point| short_to_oracle_edwards(point, fixture))
        .collect::<BTreeSet<_>>();
    let enumerated_points = enumerate_edwards_points(fixture);
    assert_eq!(mapped_points, enumerated_points);
    assert_eq!(mapped_points.len(), EXPECTED_TARGET_ORDER);

    let boundary_points = mapped_points.iter().filter(|point| point.z == 0).count();
    eprintln!(
        "independent Edwards counters: points={}, boundary_points={boundary_points}",
        mapped_points.len()
    );

    // Known-false projective controls are checked before constructing the
    // production adapter. Each individual quadric admits tuples that the
    // other rejects, so neither equation may be used as the full model.
    let all_tuples = (0..P).flat_map(|x| {
        (0..P).flat_map(move |y| {
            (0..P).flat_map(move |z| (0..P).map(move |t| OracleEdwardsPoint { x, y, z, t }))
        })
    });
    let mut first_only = false;
    let mut graph_only = false;
    for point in all_tuples {
        if point.x == 0 && point.y == 0 && point.z == 0 && point.t == 0 {
            continue;
        }
        let (first, graph) = edwards_quadrics(point, fixture);
        first_only |= first && !graph;
        graph_only |= graph && !first;
    }
    assert!(first_only);
    assert!(graph_only);

    let confused_fixture = match fixture {
        EdwardsFixture::Twisted { d, .. } => EdwardsFixture::Scaled { c: 2, d },
        EdwardsFixture::Scaled { d, .. } => EdwardsFixture::Twisted { a: 1, d },
    };
    assert!(
        mapped_points
            .iter()
            .copied()
            .any(|point| !edwards_on_curve(point, confused_fixture)),
        "model-tag confusion unexpectedly preserved every target point"
    );

    let corrupted_t = mapped_points
        .iter()
        .copied()
        .find_map(|point| {
            (0..P)
                .filter(|candidate| *candidate != point.t)
                .find_map(|t| {
                    let mutation = OracleEdwardsPoint { t, ..point };
                    (!edwards_on_curve(mutation, fixture)).then_some(mutation)
                })
        })
        .expect("a T-coordinate mutation must be rejected");

    assert_eq!(
        short_to_oracle_edwards(OraclePoint::Infinity, fixture),
        OracleEdwardsPoint {
            x: 0,
            y: scale,
            z: 1,
            t: 0,
        }
    );
    let two_torsion = short_points
        .iter()
        .copied()
        .find(|point| {
            *point != OraclePoint::Infinity && target_add(*point, *point) == OraclePoint::Infinity
        })
        .expect("the normalized Edwards fixture has rational two-torsion");
    assert_eq!(
        short_to_oracle_edwards(two_torsion, fixture),
        OracleEdwardsPoint {
            x: 0,
            y: field_sub(0, scale),
            z: 1,
            t: 0,
        }
    );

    if let EdwardsFixture::Scaled { c, d } = fixture {
        let mistaken_effective_d = field_mul(d, field_square(c));
        assert_ne!(mistaken_effective_d, effective_d);
        let mistaken_difference = field_sub(1, mistaken_effective_d);
        let mistaken_inverse = fp_inv(mistaken_difference);
        let mistaken_a = field_mul(
            2 % P,
            field_mul(field_add(1, mistaken_effective_d), mistaken_inverse),
        );
        let mistaken_b = field_mul(4 % P, mistaken_inverse);
        assert_ne!((mistaken_a, mistaken_b), (montgomery_a, montgomery_b));
        assert!(short_points.iter().copied().any(|point| {
            let mutation =
                short_to_oracle_edwards_raw_with_parameters(point, scale, mistaken_a, mistaken_b);
            !edwards_on_curve(mutation, fixture)
        }));
    }

    // This independently parameterized Montgomery replay checks the shared
    // source arithmetic and divisor maps before the composed Edwards wrapper.
    assert_montgomery_production_matches(
        montgomery_a,
        montgomery_b,
        classes,
        effective,
        table,
        identity,
    );

    let cover = match fixture {
        EdwardsFixture::Twisted { a, d } => PrimeEdwardsQuadraticCoverP::try_new_twisted(
            BigUint::from(P),
            BigUint::from(a),
            BigUint::from(d),
            BigUint::from(COVER_SHIFT),
        ),
        EdwardsFixture::Scaled { c, d } => PrimeEdwardsQuadraticCoverP::try_new_scaled(
            BigUint::from(P),
            BigUint::from(c),
            BigUint::from(d),
            BigUint::from(COVER_SHIFT),
        ),
    }
    .unwrap();
    cover.validate().unwrap();
    assert_eq!(cover.adapter().effective_a(), &BigUint::from(effective_a));
    assert_eq!(cover.adapter().effective_d(), &BigUint::from(effective_d));
    assert_eq!(
        cover.adapter().montgomery_adapter().montgomery_a(),
        &BigUint::from(montgomery_a)
    );
    assert_eq!(
        cover.adapter().montgomery_adapter().montgomery_b(),
        &BigUint::from(montgomery_b)
    );
    assert_eq!(cover.adapter().short_a(), &BigUint::from(TARGET_A));
    assert_eq!(cover.adapter().short_b(), &BigUint::from(TARGET_B));
    assert_eq!(cover.source_curve().f, fp_poly(&curve_polynomial()));

    let production = classes
        .iter()
        .map(|triple| production_divisor(cover.short_cover(), triple))
        .collect::<Vec<_>>();

    for (index, divisor) in production.iter().enumerate() {
        let oracle_push = oracle_pushforward(&effective[index]);
        let expected_push = short_to_oracle_edwards(oracle_push, fixture);
        let production_push = cover.pushforward_arbitrary_balanced_class(divisor).unwrap();
        assert_eq!(oracle_edwards_point(&production_push), expected_push);

        let oracle_deck = effective_index(effective, &effective[index].deck_transform());
        assert_eq!(
            production_class(&cover.deck_transform(divisor).unwrap()),
            classes[oracle_deck]
        );
        let certificate = cover.push_pull_composition_certificate(divisor).unwrap();
        assert!(certificate.identity_holds);
        assert_eq!(
            production_class(&certificate.pullback),
            classes[table[index][oracle_deck]]
        );
        assert_eq!(
            production_class(&certificate.input_plus_deck),
            classes[table[index][oracle_deck]]
        );

        let oracle_pull = oracle_pullback(oracle_push, classes);
        assert_eq!(
            production_class(
                &cover
                    .pullback_point_class(&production_edwards_point(expected_push))
                    .unwrap()
            ),
            classes[oracle_pull]
        );
        assert_eq!(oracle_pull, table[index][oracle_deck]);
    }

    let mapped = short_points
        .iter()
        .copied()
        .map(|point| short_to_oracle_edwards(point, fixture))
        .collect::<Vec<_>>();
    for (index, point) in short_points.iter().copied().enumerate() {
        let production_point = production_edwards_point(mapped[index]);
        cover.validate_target_point(&production_point).unwrap();
        let oracle_pull = oracle_pullback(point, classes);
        assert_eq!(
            production_class(&cover.pullback_point_class(&production_point).unwrap()),
            classes[oracle_pull]
        );
        let certificate = cover
            .pull_push_composition_certificate(&production_point)
            .unwrap();
        assert!(certificate.identity_holds);
        assert_eq!(
            oracle_edwards_point(&certificate.pushforward),
            short_to_oracle_edwards(target_add(point, point), fixture)
        );
        assert_eq!(
            oracle_edwards_point(&cover.checked_target_neg(&production_point).unwrap()),
            short_to_oracle_edwards(target_neg(point), fixture)
        );
        for scalar in 0..=EXPECTED_TARGET_ORDER {
            assert_eq!(
                oracle_edwards_point(
                    &cover
                        .checked_target_scalar_mul(&production_point, &BigUint::from(scalar))
                        .unwrap()
                ),
                short_to_oracle_edwards(target_scalar_mul(point, scalar), fixture)
            );
        }

        for scalar in 1..P {
            let scaled = PrimeEdwardsProjectivePointP {
                x: BigUint::from(field_mul(mapped[index].x, scalar)),
                y: BigUint::from(field_mul(mapped[index].y, scalar)),
                z: BigUint::from(field_mul(mapped[index].z, scalar)),
                t: BigUint::from(field_mul(mapped[index].t, scalar)),
            };
            cover.validate_target_point(&scaled).unwrap();
            assert_eq!(
                production_class(&cover.pullback_point_class(&scaled).unwrap()),
                classes[oracle_pull]
            );
            assert_eq!(
                oracle_edwards_point(&cover.adapter().canonicalize_projective(&scaled).unwrap()),
                mapped[index]
            );
        }
    }

    for (left_index, left) in short_points.iter().copied().enumerate() {
        for (right_index, right) in short_points.iter().copied().enumerate() {
            let production_sum = cover
                .checked_target_add(
                    &production_edwards_point(mapped[left_index]),
                    &production_edwards_point(mapped[right_index]),
                )
                .unwrap();
            assert_eq!(
                oracle_edwards_point(&production_sum),
                short_to_oracle_edwards(target_add(left, right), fixture)
            );
        }
    }

    let all_zero = PrimeEdwardsProjectivePointP {
        x: BigUint::from(0u8),
        y: BigUint::from(0u8),
        z: BigUint::from(0u8),
        t: BigUint::from(0u8),
    };
    assert!(cover.validate_target_point(&all_zero).is_err());
    let out_of_range = PrimeEdwardsProjectivePointP {
        x: BigUint::from(P),
        y: BigUint::from(0u8),
        z: BigUint::from(1u8),
        t: BigUint::from(0u8),
    };
    assert!(cover.validate_target_point(&out_of_range).is_err());
    assert!(cover
        .validate_target_point(&production_edwards_point(corrupted_t))
        .is_err());
}

fn assert_direct_production_matches(
    classes: &[ClassTriple],
    effective: &[EffectiveDivisor],
    table: &[Vec<usize>],
    identity: usize,
) {
    let cover = PrimeQuadraticCoverP::try_new(
        BigUint::from(P),
        BigUint::from(TARGET_A),
        BigUint::from(TARGET_B),
        BigUint::from(COVER_SHIFT),
    )
    .unwrap();
    let production = classes
        .iter()
        .map(|triple| production_divisor(&cover, triple))
        .collect::<Vec<_>>();

    for left in 0..classes.len() {
        for right in 0..classes.len() {
            let sum = production[left]
                .checked_add(&production[right], cover.source_curve())
                .unwrap();
            assert_eq!(production_class(&sum), classes[table[left][right]]);
        }
    }

    for (index, divisor) in production.iter().enumerate() {
        let inverse = effective_index(effective, &effective[index].involution());
        assert_eq!(
            production_class(&divisor.checked_neg(cover.source_curve()).unwrap()),
            classes[inverse]
        );
        for scalar in 0..=EXPECTED_JACOBIAN_ORDER as u32 {
            let expected = oracle_scalar_mul(table, identity, index, scalar);
            assert_eq!(
                production_class(
                    &divisor
                        .checked_scalar_mul(&BigUint::from(scalar), cover.source_curve())
                        .unwrap()
                ),
                classes[expected],
                "production scalar multiplication mismatch for class {index}, scalar {scalar}"
            );
        }
    }

    for (index, divisor) in production.iter().enumerate() {
        let oracle_push = oracle_pushforward(&effective[index]);
        let production_push = cover.pushforward_arbitrary_balanced_class(divisor).unwrap();
        assert_eq!(production_point(&production_push), oracle_push);

        let oracle_deck = effective_index(effective, &effective[index].deck_transform());
        assert_eq!(
            production_class(&cover.deck_transform(divisor).unwrap()),
            classes[oracle_deck]
        );

        let oracle_pull = oracle_pullback(oracle_push, classes);
        assert_eq!(
            production_class(&cover.pullback_point_class(&production_push).unwrap()),
            classes[oracle_pull]
        );
        assert_eq!(oracle_pull, table[index][oracle_deck]);
    }

    for point in target_points() {
        let production_point_value = to_production_point(point);
        cover
            .validate_target_point(&production_point_value)
            .unwrap();
        let oracle_pull = oracle_pullback(point, classes);
        assert_eq!(
            production_class(&cover.pullback_point_class(&production_point_value).unwrap()),
            classes[oracle_pull]
        );
        assert_eq!(
            production_point(
                &cover
                    .checked_target_add(&production_point_value, &production_point_value)
                    .unwrap()
            ),
            target_add(point, point)
        );
    }

    let points = target_points();
    for left in &points {
        for right in &points {
            let production_left = to_production_point(*left);
            let production_right = to_production_point(*right);
            assert_eq!(
                production_point(
                    &cover
                        .checked_target_add(&production_left, &production_right)
                        .unwrap()
                ),
                target_add(*left, *right)
            );
        }
    }
}

fn assert_montgomery_production_matches(
    montgomery_a: u8,
    montgomery_b: u8,
    classes: &[ClassTriple],
    effective: &[EffectiveDivisor],
    table: &[Vec<usize>],
    identity: usize,
) {
    // These controls use only the independently enumerated short-model
    // points and the explicit projective-isomorphism formulas. They run
    // before any production cover or adapter is constructed.
    let points = target_points();
    let mapped = points
        .iter()
        .copied()
        .map(|point| short_to_montgomery_coordinates(point, montgomery_a, montgomery_b))
        .collect::<Vec<_>>();
    assert!(mapped
        .iter()
        .all(|point| montgomery_on_curve(point, montgomery_a, montgomery_b)));

    let altered_b = if montgomery_b == 1 { 2 } else { 1 };
    assert!(points.iter().copied().any(|point| {
        matches!(point, OraclePoint::Affine { .. })
            && !montgomery_on_curve(
                &short_to_montgomery_coordinates(point, montgomery_a, altered_b),
                montgomery_a,
                montgomery_b,
            )
    }));

    let altered_shift = (COVER_SHIFT + 1) % P;
    assert!(points.iter().copied().any(|point| {
        let OraclePoint::Affine { x, y } = point else {
            return false;
        };
        let wrong_pullback = ClassTriple {
            u: Poly::new(vec![fp(i16::from(altered_shift) - i16::from(x.a)), 0, 1]),
            v: Poly::new(vec![y.a]),
            n_plus: 0,
        };
        !valid_class(&wrong_pullback)
    }));

    let wrong_infinity = class_index(
        classes,
        &ClassTriple {
            u: Poly::one(),
            v: Poly::zero(),
            n_plus: 0,
        },
    );
    assert_ne!(wrong_infinity, identity);
    assert_eq!(
        oracle_pushforward(&effective[wrong_infinity]),
        OraclePoint::Infinity
    );
    assert_eq!(table[identity][wrong_infinity], wrong_infinity);

    // Production comparisons begin only after the independent group law,
    // maps, compositions, and altered-parameter controls have passed.
    let cover = PrimeMontgomeryQuadraticCoverP::try_new(
        BigUint::from(P),
        BigUint::from(montgomery_a),
        BigUint::from(montgomery_b),
        BigUint::from(COVER_SHIFT),
    )
    .unwrap();
    assert_eq!(cover.adapter().short_a(), &BigUint::from(TARGET_A));
    assert_eq!(cover.adapter().short_b(), &BigUint::from(TARGET_B));
    assert_eq!(cover.source_curve().f, fp_poly(&curve_polynomial()));

    let production = classes
        .iter()
        .map(|triple| production_divisor(cover.short_cover(), triple))
        .collect::<Vec<_>>();

    for left in 0..classes.len() {
        for right in 0..classes.len() {
            let sum = production[left]
                .checked_add(&production[right], cover.source_curve())
                .unwrap();
            assert_eq!(production_class(&sum), classes[table[left][right]]);
        }
    }

    for (index, divisor) in production.iter().enumerate() {
        let inverse = effective_index(effective, &effective[index].involution());
        assert_eq!(
            production_class(&divisor.checked_neg(cover.source_curve()).unwrap()),
            classes[inverse]
        );
        for scalar in 0..=EXPECTED_JACOBIAN_ORDER as u32 {
            let expected = oracle_scalar_mul(table, identity, index, scalar);
            assert_eq!(
                production_class(
                    &divisor
                        .checked_scalar_mul(&BigUint::from(scalar), cover.source_curve())
                        .unwrap()
                ),
                classes[expected],
                "production scalar multiplication mismatch for class {index}, scalar {scalar}"
            );
        }
    }

    for (index, divisor) in production.iter().enumerate() {
        let oracle_push = oracle_pushforward(&effective[index]);
        let production_push = cover.pushforward_arbitrary_balanced_class(divisor).unwrap();
        assert_eq!(
            production_push,
            short_to_montgomery_coordinates(oracle_push, montgomery_a, montgomery_b)
        );

        let oracle_deck = effective_index(effective, &effective[index].deck_transform());
        assert_eq!(
            production_class(&cover.deck_transform(divisor).unwrap()),
            classes[oracle_deck]
        );

        let oracle_pull = oracle_pullback(oracle_push, classes);
        assert_eq!(
            production_class(&cover.pullback_point_class(&production_push).unwrap()),
            classes[oracle_pull]
        );
        assert_eq!(oracle_pull, table[index][oracle_deck]);
    }

    for point in points.iter().copied() {
        let production_point = short_to_montgomery_coordinates(point, montgomery_a, montgomery_b);
        cover.validate_target_point(&production_point).unwrap();
        let oracle_pull = oracle_pullback(point, classes);
        assert_eq!(
            production_class(&cover.pullback_point_class(&production_point).unwrap()),
            classes[oracle_pull]
        );
        assert_eq!(
            cover
                .checked_target_add(&production_point, &production_point)
                .unwrap(),
            short_to_montgomery_coordinates(target_add(point, point), montgomery_a, montgomery_b,)
        );
    }

    for (left_index, left) in points.iter().copied().enumerate() {
        for (right_index, right) in points.iter().copied().enumerate() {
            assert_eq!(
                cover
                    .checked_target_add(&mapped[left_index], &mapped[right_index])
                    .unwrap(),
                short_to_montgomery_coordinates(
                    target_add(left, right),
                    montgomery_a,
                    montgomery_b,
                )
            );
        }
    }
}

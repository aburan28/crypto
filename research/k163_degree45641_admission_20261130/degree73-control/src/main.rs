//! Independent degree-73 control for the K-163 forward/dual admission lane.
//!
//! This executable deliberately does not link the repository's binary-field,
//! point, division-polynomial, or Vélu implementations.  It reconstructs the
//! archived GF(2^37) forward kernel, derives the normalized dual kernel from a
//! resultant, and checks both signed compositions and a wrong-b=1 mutation.

use flate2::read::GzDecoder;
use serde_json::json;
use sha2::{Digest, Sha256};
use std::collections::HashMap;
use std::io::Read;
use std::path::{Path, PathBuf};

const M: u32 = 37;
const FIELD_MASK: u64 = (1u64 << M) - 1;
const MODULUS_LOW: u64 = 0b11_1111; // x^37 + x^5 + ... + x + 1
const FIELD_ORDER_MINUS_ONE: u64 = (1u64 << M) - 1;
const CURVE_ORDER: u64 = 137_439_487_532;
const SUBGROUP_ORDER: u64 = 230_603_167;
const DEGREE: u64 = 73;
const EXPECTED_DUAL_SHA256: &str =
    "8eee83b3e91d960164c50f62560a3918f53f7f455b941d0c7b5c50ee39ff3db3";

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct F(u64);

impl F {
    const ZERO: Self = Self(0);
    const ONE: Self = Self(1);

    fn new(value: u64) -> Self {
        Self(value & FIELD_MASK)
    }

    fn add(self, other: Self) -> Self {
        Self(self.0 ^ other.0)
    }

    fn mul(self, other: Self) -> Self {
        let mut product = 0u128;
        for bit in 0..M {
            if ((other.0 >> bit) & 1) != 0 {
                product ^= (self.0 as u128) << bit;
            }
        }
        for bit in (M..=(2 * M - 2)).rev() {
            if ((product >> bit) & 1) != 0 {
                product ^= 1u128 << bit;
                product ^= (MODULUS_LOW as u128) << (bit - M);
            }
        }
        Self::new(product as u64)
    }

    fn square(self) -> Self {
        self.mul(self)
    }

    fn pow(self, mut exponent: u64) -> Self {
        let mut base = self;
        let mut result = Self::ONE;
        while exponent != 0 {
            if exponent & 1 != 0 {
                result = result.mul(base);
            }
            base = base.square();
            exponent >>= 1;
        }
        result
    }

    fn inverse(self) -> Self {
        assert_ne!(self, Self::ZERO, "field inverse of zero");
        self.pow(FIELD_ORDER_MINUS_ONE - 1)
    }

    fn div(self, other: Self) -> Self {
        self.mul(other.inverse())
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct Poly(Vec<F>);

impl Poly {
    fn new(mut coefficients: Vec<F>) -> Self {
        while coefficients.last() == Some(&F::ZERO) {
            coefficients.pop();
        }
        Self(coefficients)
    }

    fn zero() -> Self {
        Self(Vec::new())
    }

    fn one() -> Self {
        Self(vec![F::ONE])
    }

    fn x() -> Self {
        Self(vec![F::ZERO, F::ONE])
    }

    fn monomial(degree: usize, coefficient: F) -> Self {
        if coefficient == F::ZERO {
            return Self::zero();
        }
        let mut coefficients = vec![F::ZERO; degree + 1];
        coefficients[degree] = coefficient;
        Self(coefficients)
    }

    fn is_zero(&self) -> bool {
        self.0.is_empty()
    }

    fn degree(&self) -> Option<usize> {
        self.0.len().checked_sub(1)
    }

    fn coefficient(&self, degree: usize) -> F {
        self.0.get(degree).copied().unwrap_or(F::ZERO)
    }

    fn leading(&self) -> F {
        *self.0.last().expect("nonzero polynomial")
    }

    fn add(&self, other: &Self) -> Self {
        let length = self.0.len().max(other.0.len());
        Self::new(
            (0..length)
                .map(|index| self.coefficient(index).add(other.coefficient(index)))
                .collect(),
        )
    }

    fn scale(&self, scalar: F) -> Self {
        Self::new(
            self.0
                .iter()
                .map(|coefficient| coefficient.mul(scalar))
                .collect(),
        )
    }

    fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut coefficients = vec![F::ZERO; self.0.len() + other.0.len() - 1];
        for (left_degree, left) in self.0.iter().copied().enumerate() {
            if left == F::ZERO {
                continue;
            }
            for (right_degree, right) in other.0.iter().copied().enumerate() {
                if right != F::ZERO {
                    coefficients[left_degree + right_degree] =
                        coefficients[left_degree + right_degree].add(left.mul(right));
                }
            }
        }
        Self::new(coefficients)
    }

    fn square(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let mut coefficients = vec![F::ZERO; 2 * self.0.len() - 1];
        for (degree, coefficient) in self.0.iter().copied().enumerate() {
            coefficients[2 * degree] = coefficient.square();
        }
        Self::new(coefficients)
    }

    fn eval(&self, value: F) -> F {
        self.0
            .iter()
            .rev()
            .copied()
            .fold(F::ZERO, |accumulator, coefficient| {
                accumulator.mul(value).add(coefficient)
            })
    }

    fn divrem(&self, divisor: &Self) -> (Self, Self) {
        let divisor_degree = divisor.degree().expect("polynomial division by zero");
        let divisor_inverse = divisor.leading().inverse();
        let mut remainder = self.clone();
        let quotient_length = self
            .degree()
            .and_then(|degree| degree.checked_sub(divisor_degree))
            .map_or(0, |degree| degree + 1);
        let mut quotient = vec![F::ZERO; quotient_length];
        while let Some(remainder_degree) = remainder.degree() {
            if remainder_degree < divisor_degree {
                break;
            }
            let shift = remainder_degree - divisor_degree;
            let coefficient = remainder.leading().mul(divisor_inverse);
            quotient[shift] = coefficient;
            let subtraction = divisor.mul(&Self::monomial(shift, coefficient));
            remainder = remainder.add(&subtraction);
        }
        (Self::new(quotient), remainder)
    }

    fn monic(&self) -> Self {
        self.scale(self.leading().inverse())
    }
}

fn derivative(polynomial: &Poly) -> Poly {
    let Some(degree) = polynomial.degree() else {
        return Poly::zero();
    };
    let mut coefficients = vec![F::ZERO; degree];
    for index in 1..=degree {
        if index & 1 == 1 {
            coefficients[index - 1] = polynomial.coefficient(index);
        }
    }
    Poly::new(coefficients)
}

fn hasse_eval(polynomial: &Poly, order: usize, value: F) -> F {
    let Some(degree) = polynomial.degree() else {
        return F::ZERO;
    };
    (order..=degree).rev().fold(F::ZERO, |accumulator, index| {
        let coefficient = if index & order == order {
            polynomial.coefficient(index)
        } else {
            F::ZERO
        };
        accumulator.mul(value).add(coefficient)
    })
}

fn division_polynomial(a6: F, index: u32) -> Poly {
    fn recurse(index: u32, a6: F, cache: &mut HashMap<u32, Poly>) -> Poly {
        if let Some(polynomial) = cache.get(&index) {
            return polynomial.clone();
        }
        let polynomial = if index & 1 == 1 {
            let k = (index - 1) / 2;
            let a = recurse(k + 2, a6, cache);
            let b = recurse(k, a6, cache);
            let c = recurse(k - 1, a6, cache);
            let d = recurse(k + 1, a6, cache);
            a.mul(&b.mul(&b).mul(&b)).add(&c.mul(&d.mul(&d).mul(&d)))
        } else {
            let k = index / 2;
            let a = recurse(k + 2, a6, cache);
            let b = recurse(k - 1, a6, cache);
            let c = recurse(k - 2, a6, cache);
            let d = recurse(k + 1, a6, cache);
            let e = recurse(k, a6, cache);
            let numerator = e.mul(&a.mul(&b.square()).add(&c.mul(&d.square())));
            let (quotient, remainder) = numerator.divrem(&Poly::x());
            assert!(remainder.is_zero(), "psi_2 divides even recurrence");
            quotient
        };
        cache.insert(index, polynomial.clone());
        polynomial
    }

    let mut cache = HashMap::from([
        (0, Poly::zero()),
        (1, Poly::one()),
        (2, Poly::x()),
        (
            3,
            Poly::monomial(4, F::ONE)
                .add(&Poly::monomial(3, F::ONE))
                .add(&Poly::monomial(0, a6)),
        ),
        (4, Poly::monomial(6, F::ONE).add(&Poly::monomial(2, a6))),
    ]);
    recurse(index, a6, &mut cache)
}

fn resultant(mut left: Poly, mut right: Poly) -> F {
    assert!(!left.is_zero() && !right.is_zero());
    let mut accumulator = F::ONE;
    loop {
        let left_degree = left.degree().expect("nonzero resultant operand");
        let right_degree = right.degree().expect("nonzero resultant operand");
        if right_degree == 0 {
            return accumulator.mul(right.leading().pow(left_degree as u64));
        }
        let (_, remainder) = left.divrem(&right);
        if remainder.is_zero() {
            return F::ZERO;
        }
        let remainder_degree = remainder.degree().expect("nonzero remainder");
        accumulator = accumulator.mul(right.leading().pow((left_degree - remainder_degree) as u64));
        left = right;
        right = remainder;
    }
}

fn modular_inverse(value: u64, modulus: u64) -> u64 {
    let (mut old_r, mut r) = (value as i128, modulus as i128);
    let (mut old_s, mut s) = (1i128, 0i128);
    while r != 0 {
        let quotient = old_r / r;
        (old_r, r) = (r, old_r - quotient * r);
        (old_s, s) = (s, old_s - quotient * s);
    }
    assert_eq!(old_r, 1, "requested modular inverse is not defined");
    old_s.rem_euclid(modulus as i128) as u64
}

fn interpolate(points: &[(F, F)]) -> Poly {
    let mut polynomial = Poly::zero();
    let mut basis = Poly::one();
    for &(x, y) in points {
        let coefficient = y.add(polynomial.eval(x)).div(basis.eval(x));
        polynomial = polynomial.add(&basis.scale(coefficient));
        basis = basis.mul(&Poly(vec![x, F::ONE]));
    }
    polynomial
}

fn velu_codomain(a6: F, kernel: &Poly) -> F {
    let degree = kernel.degree().expect("nonconstant kernel");
    let sum = kernel.coefficient(degree - 1);
    a6.add(sum).add(sum.square())
}

fn x_map_numerator_and_denominator(kernel: &Poly) -> (Poly, Poly) {
    let h2 = kernel.square();
    let derivative = derivative(kernel);
    let numerator = Poly::x()
        .mul(&h2)
        .add(&Poly::x().mul(kernel).mul(&derivative))
        .add(&Poly::monomial(2, F::ONE).mul(&derivative.square()));
    (numerator, h2)
}

fn derive_dual_kernel(source_a6: F, forward: &Poly) -> Poly {
    let source_psi = division_polynomial(source_a6, DEGREE as u32);
    assert_eq!(source_psi.degree(), Some(2664));
    let (complement, remainder) = source_psi.divrem(forward);
    assert!(remainder.is_zero(), "forward kernel divides source psi_73");
    assert_eq!(complement.degree(), Some(2628));

    let (numerator, denominator) = x_map_numerator_and_denominator(forward);
    assert_eq!(numerator.degree(), Some(73));
    assert_eq!(denominator.degree(), Some(72));
    let inverse_degree = modular_inverse(DEGREE, FIELD_ORDER_MINUS_ONE);
    let samples: Vec<_> = (0..=36)
        .map(|value| {
            let x = F::new(value);
            let fibre = numerator.add(&denominator.scale(x));
            let norm = resultant(complement.clone(), fibre);
            (x, norm.pow(inverse_degree))
        })
        .collect();
    let dual = interpolate(&samples).monic();
    assert_eq!(dual.degree(), Some(36));
    dual
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Point {
    Infinity,
    Affine { x: F, y: F },
}

#[derive(Clone, Copy)]
struct Curve {
    a2: F,
    a6: F,
}

impl Curve {
    fn is_on_curve(self, point: Point) -> bool {
        let Point::Affine { x, y } = point else {
            return true;
        };
        y.square().add(x.mul(y)) == x.square().mul(x).add(self.a2.mul(x.square())).add(self.a6)
    }

    fn negate(self, point: Point) -> Point {
        match point {
            Point::Infinity => Point::Infinity,
            Point::Affine { x, y } => Point::Affine { x, y: x.add(y) },
        }
    }

    fn double(self, point: Point) -> Point {
        let Point::Affine { x, y } = point else {
            return Point::Infinity;
        };
        if x == F::ZERO {
            return Point::Infinity;
        }
        let lambda = x.add(y.div(x));
        let image_x = lambda.square().add(lambda).add(self.a2);
        let image_y = x.square().add(lambda.add(F::ONE).mul(image_x));
        let image = Point::Affine {
            x: image_x,
            y: image_y,
        };
        assert!(self.is_on_curve(image));
        image
    }

    fn add(self, left: Point, right: Point) -> Point {
        let (
            Point::Affine {
                x: left_x,
                y: left_y,
            },
            Point::Affine {
                x: right_x,
                y: right_y,
            },
        ) = (left, right)
        else {
            return if left == Point::Infinity { right } else { left };
        };
        if left_x == right_x {
            return if left_y == right_y {
                self.double(left)
            } else {
                Point::Infinity
            };
        }
        let lambda = left_y.add(right_y).div(left_x.add(right_x));
        let image_x = lambda
            .square()
            .add(lambda)
            .add(left_x)
            .add(right_x)
            .add(self.a2);
        let image_y = lambda.mul(left_x.add(image_x)).add(image_x).add(left_y);
        let image = Point::Affine {
            x: image_x,
            y: image_y,
        };
        assert!(self.is_on_curve(image));
        image
    }

    fn multiply(self, point: Point, scalar: u64) -> Point {
        let mut result = Point::Infinity;
        for bit in (0..(64 - scalar.leading_zeros())).rev() {
            result = self.double(result);
            if (scalar >> bit) & 1 != 0 {
                result = self.add(result, point);
            }
        }
        result
    }

    fn points_with_x(self, x: F) -> Vec<Point> {
        if x == F::ZERO {
            let y = self.a6.pow(1u64 << (M - 1));
            return vec![Point::Affine { x, y }];
        }
        let c = x.add(self.a2).add(self.a6.div(x.square()));
        let mut half_trace = F::ZERO;
        let mut term = c;
        for _ in 0..=((M - 1) / 2) {
            half_trace = half_trace.add(term);
            term = term.square().square();
        }
        if half_trace.square().add(half_trace) != c {
            return Vec::new();
        }
        let first = Point::Affine {
            x,
            y: x.mul(half_trace),
        };
        vec![first, self.negate(first)]
    }
}

fn velu_point_map(point: Point, kernel: &Poly) -> Point {
    let Point::Affine { x, y } = point else {
        return Point::Infinity;
    };
    let h = kernel.eval(x);
    if h == F::ZERO {
        return Point::Infinity;
    }
    let h_inverse = h.inverse();
    let logarithmic = derivative(kernel).eval(x).mul(h_inverse);
    let logarithmic_square = logarithmic.square();
    let e2 = hasse_eval(kernel, 2, x).mul(h_inverse);
    let e3 = hasse_eval(kernel, 3, x).mul(h_inverse);
    let power_sum_3 = logarithmic_square
        .mul(logarithmic)
        .add(logarithmic.mul(e2))
        .add(e3);
    let parity = if kernel.degree().expect("kernel degree") & 1 == 1 {
        F::ONE
    } else {
        F::ZERO
    };
    let a = parity.add(x.mul(logarithmic));
    let a2 = a.square();
    let image_x = x.add(a).add(a2);
    let y_coefficient = F::ONE.add(logarithmic).add(x.mul(logarithmic_square));
    let z3_sum = parity
        .add(x.mul(logarithmic))
        .add(x.square().mul(logarithmic_square))
        .add(x.square().mul(x).mul(power_sum_3));
    let image_y = y_coefficient
        .mul(y)
        .add(x.mul(a2.add(a)))
        .add(a)
        .add(z3_sum);
    Point::Affine {
        x: image_x,
        y: image_y,
    }
}

fn archive_field_element(expression: &str) -> F {
    let mut value = 0u64;
    for monomial in expression.trim_matches(['(', ')']).split(" + ") {
        let bit = match monomial {
            "1" => 0,
            "a" => 1,
            power => power
                .strip_prefix("a^")
                .expect("archived field monomial")
                .parse::<u32>()
                .expect("archived field exponent"),
        };
        assert!(bit < M, "archived coefficient exceeds field degree");
        value ^= 1u64 << bit;
    }
    F::new(value)
}

fn archive_x_degree(suffix: &str) -> usize {
    if suffix.is_empty() {
        1
    } else {
        suffix
            .strip_prefix('^')
            .expect("archived x power")
            .parse()
            .expect("archived x exponent")
    }
}

fn archive_kernel(expression: &str) -> Poly {
    let mut terms = Vec::new();
    let mut start = 0;
    let mut depth = 0;
    for (index, symbol) in expression.char_indices() {
        match symbol {
            '(' => depth += 1,
            ')' => depth -= 1,
            '+' if depth == 0 => {
                terms.push(expression[start..index].trim());
                start = index + 1;
            }
            _ => {}
        }
    }
    assert_eq!(depth, 0, "balanced archived polynomial");
    terms.push(expression[start..].trim());
    let mut coefficients = vec![F::ZERO; 37];
    for term in terms {
        let (coefficient, degree) = if let Some((coefficient, suffix)) = term.rsplit_once("*x") {
            (archive_field_element(coefficient), archive_x_degree(suffix))
        } else if let Some(suffix) = term.strip_prefix('x') {
            (F::ONE, archive_x_degree(suffix))
        } else {
            (archive_field_element(term), 0)
        };
        assert!(degree <= 36, "degree-36 archived kernel");
        coefficients[degree] = coefficients[degree].add(coefficient);
    }
    Poly::new(coefficients)
}

fn read_archive(repo: &Path) -> serde_json::Value {
    let bytes = std::fs::read(
        repo.join("research/koblitz_isogeny_descent_37_results_20260925/raw.json.gz"),
    )
    .expect("frozen degree-73 archive");
    let mut raw = String::new();
    GzDecoder::new(&bytes[..])
        .read_to_string(&mut raw)
        .expect("frozen descent archive is gzip JSON");
    serde_json::from_str(&raw).expect("frozen descent JSON")
}

fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../..")
        .canonicalize()
        .expect("repository root")
}

fn main() {
    assert_eq!(CURVE_ORDER % SUBGROUP_ORDER, 0);
    let repo = repo_root();
    let archive = read_archive(&repo);
    let certificate = &archive["isogeny_certificate"];
    assert_eq!(certificate["degree"], DEGREE);
    let forward_kernel = archive_kernel(
        certificate["kernel_polynomial"]
            .as_str()
            .expect("archived forward kernel"),
    );
    assert_eq!(forward_kernel.degree(), Some(36));
    assert_eq!(forward_kernel.leading(), F::ONE);

    let source_a6 = F::ONE;
    let endpoint_a6 = velu_codomain(source_a6, &forward_kernel);
    let expected_endpoint = archive_field_element(
        certificate["target_normalized_coefficients"]["a6"]
            .as_str()
            .expect("archived normalized endpoint"),
    );
    assert_eq!(endpoint_a6, expected_endpoint);
    assert_ne!(endpoint_a6, source_a6, "wrong-b=1 control must differ");

    let dual_kernel = derive_dual_kernel(source_a6, &forward_kernel);
    let endpoint_psi = division_polynomial(endpoint_a6, DEGREE as u32);
    let (_, dual_remainder) = endpoint_psi.divrem(&dual_kernel);
    assert!(
        dual_remainder.is_zero(),
        "dual kernel divides endpoint psi_73"
    );
    assert_eq!(velu_codomain(endpoint_a6, &dual_kernel), source_a6);

    let source = Curve {
        a2: F::ZERO,
        a6: source_a6,
    };
    let endpoint = Curve {
        a2: F::ZERO,
        a6: endpoint_a6,
    };
    let mut source_points = Vec::new();
    let mut wrong_endpoint_rejections = 0usize;
    for x in 1..128 {
        let Some(point) = source.points_with_x(F::new(x)).into_iter().next() else {
            continue;
        };
        let point = source.multiply(point, CURVE_ORDER / SUBGROUP_ORDER);
        if point == Point::Infinity || source_points.contains(&point) {
            continue;
        }
        assert_eq!(source.multiply(point, SUBGROUP_ORDER), Point::Infinity);
        let image = velu_point_map(point, &forward_kernel);
        assert_ne!(image, Point::Infinity);
        assert!(endpoint.is_on_curve(image));
        assert!(!source.is_on_curve(image));
        wrong_endpoint_rejections += 1;
        assert_eq!(endpoint.multiply(image, SUBGROUP_ORDER), Point::Infinity);
        assert_eq!(
            velu_point_map(source.negate(point), &forward_kernel),
            endpoint.negate(image)
        );
        let dual_image = velu_point_map(image, &dual_kernel);
        assert_eq!(dual_image, source.multiply(point, DEGREE));
        assert_eq!(
            velu_point_map(dual_image, &forward_kernel),
            endpoint.multiply(image, DEGREE)
        );
        source_points.push(point);
        if source_points.len() == 8 {
            break;
        }
    }
    assert_eq!(source_points.len(), 8);
    assert_eq!(wrong_endpoint_rejections, 8);

    for pair in source_points.windows(2) {
        let left = pair[0];
        let right = pair[1];
        assert_eq!(
            velu_point_map(source.add(left, right), &forward_kernel),
            endpoint.add(
                velu_point_map(left, &forward_kernel),
                velu_point_map(right, &forward_kernel)
            )
        );
    }
    let known_scalar = 12_345_678;
    let generator = source_points[0];
    assert_eq!(
        velu_point_map(source.multiply(generator, known_scalar), &forward_kernel),
        endpoint.multiply(velu_point_map(generator, &forward_kernel), known_scalar)
    );

    let dual_coefficients: Vec<String> = dual_kernel
        .0
        .iter()
        .map(|coefficient| format!("{:010x}", coefficient.0))
        .collect();
    let canonical = serde_json::to_vec(&dual_coefficients).expect("canonical dual coefficients");
    let dual_sha256 = format!("{:x}", Sha256::digest(&canonical));
    assert_eq!(dual_sha256, EXPECTED_DUAL_SHA256, "frozen dual kernel");
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "schema": "degree73-independent-forward-dual-control-v1",
            "field_modulus": "x^37+x^5+x^4+x^3+x^2+x+1",
            "degree": DEGREE,
            "forward_endpoint_a6_hex": format!("{:x}", endpoint_a6.0),
            "dual_kernel_coefficients_low_to_high_hex": dual_coefficients,
            "dual_kernel_sha256": dual_sha256,
            "dual_returns_to_source_b1": true,
            "dual_divides_endpoint_psi73": true,
            "positive_subgroup_samples": source_points.len(),
            "wrong_b1_rejections": wrong_endpoint_rejections,
            "adjacent_homomorphism_pairs": source_points.len() - 1,
            "signed_compositions_equal_degree": true,
            "known_scalar": known_scalar,
            "known_scalar_transport_matches": true
        }))
        .expect("control JSON")
    );
}

//! Exact two-leaf control for one unshifted, nine-monomial lattice slice.
//!
//! This is s=1 for a cleared S3 equation, not an m=4 small-root algorithm.
//! Every certificate is checked using integer arithmetic. Extraction is allowed
//! only after two exact nonzero resultants certify a finite affine common-zero
//! set. The subsequent bounded-grid extraction is deliberately explicit and
//! charged; it is not asserted to be fast.

use std::collections::BTreeMap;

use interval_hint_decoder::curve::{Curve, Point};
use num_bigint::BigInt;
use num_traits::{One, Signed, Zero};

use crate::factor_base::{self, FactorBase};
use crate::lll::{self, LllWork};
use crate::rational::{ArithmeticStats, Fraction, RationalHeight};

pub const MONOMIALS: usize = 9;
pub const MAX_RAW_FRACTIONS: usize = 64;
// N_6=47 and N_7=71. Monotonicity of the primitive-fraction support makes
// H<=6 the exact height restriction corresponding to this support cap.
pub const MAX_AUDIT_HEIGHT: u64 = 6;

/// Coefficient i*3+j belongs to u^i v^(2-i) s^j t^(2-j).
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct BiQuadratic {
    pub coefficients: [BigInt; MONOMIALS],
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum NormSolverStatus {
    TargetInfinity,
    NoCertifiedPolynomial,
    TooFewCertificates,
    /// A failed pair test does not assert that the entire ideal has dimension >0.
    NoZeroDimensionalPair,
    ExtractedRelation,
    ExhaustedBoundedGrid,
}

#[derive(Clone, Debug, Default)]
pub struct NormSolverWork {
    pub transform_verifications: u64,
    pub reduced_basis_verifications: u64,
    /// Number of entries copied into exported integer matrices. This does not
    /// count hidden BigInt-library allocation or arithmetic temporaries.
    pub exported_integer_entries: u64,
    pub coefficient_congruence_tests: u64,
    pub polynomial_evaluations: u64,
    pub integer_multiplications: u64,
    pub resultant_calls: u64,
    pub resultant_pair_tests: u64,
    pub determinant_terms: u64,
    pub polynomial_multiplications: u64,
    pub polynomial_coefficient_products: u64,
    pub grid_pairs: u64,
    pub certificate_grid_survivors: u64,
    pub modular_equation_tests: u64,
    pub modular_equation_survivors: u64,
    pub point_pair_checks: u64,
    pub target_validations: u64,
    pub validation_arithmetic: ArithmeticStats,
    pub extraction_arithmetic: ArithmeticStats,
}

/// Both vectors are exact Sylvester determinants over Z in the other variable.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PairResultants {
    pub first: usize,
    pub second: usize,
    pub resultant_x: Vec<BigInt>,
    pub resultant_y: Vec<BigInt>,
}

impl PairResultants {
    pub fn both_nonzero(&self) -> bool {
        !self.resultant_x.is_empty() && !self.resultant_y.is_empty()
    }
}

#[derive(Clone, Debug)]
pub struct NormSolverReport {
    pub status: NormSolverStatus,
    pub lll_complete: bool,
    pub transform_verified: bool,
    pub lll_reduced: bool,
    pub input_basis: Vec<Vec<BigInt>>,
    pub reduced_basis: Vec<Vec<BigInt>>,
    pub transformation: Vec<Vec<BigInt>>,
    pub source_coefficients: [BigInt; MONOMIALS],
    /// These are norms of the scaled rows, compared strictly with p.
    pub candidate_l1_norms: Vec<BigInt>,
    pub certified_polynomials: Vec<BiQuadratic>,
    pub zero_dimensional_pair: Option<(usize, usize)>,
    pub resultant_x: Option<Vec<BigInt>>,
    pub resultant_y: Option<Vec<BigInt>>,
    pub pair_certificates: Vec<PairResultants>,
    pub first_witness: Option<Vec<Point>>,
    /// All verified ordered point pairs. Export storage is separate from the
    /// historical work counters so existing diagnostic traces remain stable.
    pub recovered_relations: Vec<Vec<Point>>,
    pub verified_relations: u64,
    pub raw_fraction_count: usize,
    pub lll_work: LllWork,
    pub work: NormSolverWork,
}

fn centered(value: BigInt, prime: u64) -> BigInt {
    let modulus = BigInt::from(prime);
    let mut residue = value % &modulus;
    if residue.is_negative() {
        residue += &modulus;
    }
    if residue > BigInt::from(prime / 2) {
        residue -= modulus;
    }
    residue
}

/// Clear v²t² in S3(u/v,s/t,r), then choose centered integer coefficients.
pub fn cleared_s3(prime: u64, a: u64, b: u64, r: u64) -> Result<BiQuadratic, String> {
    if prime < 5 || prime > u64::from(u32::MAX) || a >= prime || b >= prime || r >= prime {
        return Err(
            "cleared S3 expects canonical parameters with modulus between 5 and u32::MAX".into(),
        );
    }
    let a = BigInt::from(a);
    let b = BigInt::from(b);
    let r = BigInt::from(r);
    let r_squared = &r * &r;
    let common = -BigInt::from(2) * &a * &r - BigInt::from(4) * &b;
    let values = [
        &a * &a - BigInt::from(4) * &b * &r,
        common.clone(),
        r_squared.clone(),
        common,
        -BigInt::from(2) * &r_squared - BigInt::from(2) * &a,
        -BigInt::from(2) * &r,
        r_squared,
        -BigInt::from(2) * r,
        BigInt::one(),
    ];
    Ok(BiQuadratic {
        coefficients: values.map(|value| centered(value, prime)),
    })
}

fn scaled_basis(polynomial: &BiQuadratic, prime: u64, height: u64) -> Vec<Vec<BigInt>> {
    let weight = BigInt::from(height).pow(4);
    let mut basis = vec![polynomial
        .coefficients
        .iter()
        .map(|coefficient| coefficient * &weight)
        .collect()];
    // The u²s² coefficient is exactly one. These nine rows span the degree
    // (2,2) slice of (p,F); the omitted diagonal is recovered from pF.
    for column in 0..MONOMIALS - 1 {
        let mut row = vec![BigInt::zero(); MONOMIALS];
        row[column] = BigInt::from(prime) * &weight;
        basis.push(row);
    }
    basis
}

fn checked_polynomial(
    row: &[BigInt],
    source: &BiQuadratic,
    prime: u64,
    height: u64,
    work: &mut NormSolverWork,
) -> Result<BiQuadratic, String> {
    if row.len() != MONOMIALS {
        return Err("reduced row has the wrong monomial count".into());
    }
    let weight = BigInt::from(height).pow(4);
    let mut coefficients: [BigInt; MONOMIALS] = std::array::from_fn(|_| BigInt::zero());
    for (coefficient, value) in coefficients.iter_mut().zip(row) {
        if !(value % &weight).is_zero() {
            return Err("reduced coordinate does not have its exact monomial scale".into());
        }
        *coefficient = value / &weight;
    }
    let modulus = BigInt::from(prime);
    let scalar = &coefficients[MONOMIALS - 1];
    for (coefficient, original) in coefficients.iter().zip(&source.coefficients) {
        work.coefficient_congruence_tests += 1;
        if !((coefficient - scalar * original) % &modulus).is_zero() {
            return Err("reduced polynomial is outside the asserted degree slice of (p,F)".into());
        }
    }
    Ok(BiQuadratic { coefficients })
}

type UniPoly = Vec<BigInt>;

fn trim(polynomial: &mut UniPoly) {
    while polynomial.last().is_some_and(Zero::is_zero) {
        polynomial.pop();
    }
}

fn poly_multiply(left: &[BigInt], right: &[BigInt], work: &mut NormSolverWork) -> UniPoly {
    work.polynomial_multiplications += 1;
    if left.is_empty() || right.is_empty() {
        return Vec::new();
    }
    let mut product = vec![BigInt::zero(); left.len() + right.len() - 1];
    for (i, x) in left.iter().enumerate() {
        for (j, y) in right.iter().enumerate() {
            work.polynomial_coefficient_products += 1;
            product[i + j] += x * y;
        }
    }
    trim(&mut product);
    product
}

fn poly_add_signed(target: &mut UniPoly, source: &[BigInt], negative: bool) {
    target.resize(target.len().max(source.len()), BigInt::zero());
    for (x, y) in target.iter_mut().zip(source) {
        if negative {
            *x -= y;
        } else {
            *x += y;
        }
    }
    trim(target);
}

fn determinant(matrix: &[Vec<UniPoly>], work: &mut NormSolverWork) -> UniPoly {
    fn enumerate(
        matrix: &[Vec<UniPoly>],
        row: usize,
        permutation: &mut Vec<usize>,
        used: &mut [bool],
        result: &mut UniPoly,
        work: &mut NormSolverWork,
    ) {
        if row == matrix.len() {
            work.determinant_terms += 1;
            let mut product = vec![BigInt::one()];
            let mut inversions = 0;
            for (i, &column) in permutation.iter().enumerate() {
                inversions += permutation[..i]
                    .iter()
                    .filter(|&&previous| previous > column)
                    .count();
                product = poly_multiply(&product, &matrix[i][column], work);
            }
            poly_add_signed(result, &product, inversions % 2 != 0);
            return;
        }
        for column in 0..matrix.len() {
            if !used[column] {
                used[column] = true;
                permutation.push(column);
                enumerate(matrix, row + 1, permutation, used, result, work);
                permutation.pop();
                used[column] = false;
            }
        }
    }
    if matrix.is_empty() {
        return vec![BigInt::one()];
    }
    let mut result = Vec::new();
    enumerate(
        matrix,
        0,
        &mut Vec::new(),
        &mut vec![false; matrix.len()],
        &mut result,
        work,
    );
    result
}

fn resultant(
    first: &BiQuadratic,
    second: &BiQuadratic,
    eliminate_x: bool,
    work: &mut NormSolverWork,
) -> UniPoly {
    work.resultant_calls += 1;
    let coefficient_polynomials = |polynomial: &BiQuadratic| {
        let mut result: Vec<UniPoly> = (0..3)
            .map(|degree| {
                let mut coefficient: UniPoly = (0..3)
                    .map(|other| {
                        if eliminate_x {
                            polynomial.coefficients[degree * 3 + other].clone()
                        } else {
                            polynomial.coefficients[other * 3 + degree].clone()
                        }
                    })
                    .collect();
                trim(&mut coefficient);
                coefficient
            })
            .collect();
        while result.last().is_some_and(Vec::is_empty) {
            result.pop();
        }
        result
    };
    let f = coefficient_polynomials(first);
    let g = coefficient_polynomials(second);
    if f.is_empty() || g.is_empty() {
        return Vec::new();
    }
    let m = f.len() - 1;
    let n = g.len() - 1;
    let size = m + n;
    let mut sylvester = vec![vec![Vec::new(); size]; size];
    for (shift, row) in sylvester.iter_mut().take(n).enumerate() {
        for (degree, coefficient) in f.iter().rev().enumerate() {
            row[shift + degree] = coefficient.clone();
        }
    }
    for (shift, row) in sylvester.iter_mut().skip(n).enumerate() {
        for (degree, coefficient) in g.iter().rev().enumerate() {
            row[shift + degree] = coefficient.clone();
        }
    }
    determinant(&sylvester, work)
}

/// Exact two-projection certificate. Nonzero resultants prove that the affine
/// common-zero set has finite coordinate projections, hence is finite (possibly empty).
pub fn pair_resultants(
    first: &BiQuadratic,
    second: &BiQuadratic,
    work: &mut NormSolverWork,
) -> PairResultants {
    work.resultant_pair_tests += 1;
    PairResultants {
        first: 0,
        second: 1,
        resultant_x: resultant(first, second, true, work),
        resultant_y: resultant(first, second, false, work),
    }
}

fn fraction_monomials(fraction: Fraction, work: &mut NormSolverWork) -> [BigInt; 3] {
    let numerator = BigInt::from(fraction.numerator);
    let denominator = BigInt::from(fraction.denominator);
    work.integer_multiplications += 3;
    [
        &denominator * &denominator,
        &numerator * &denominator,
        &numerator * &numerator,
    ]
}

fn evaluate(
    polynomial: &BiQuadratic,
    left: &[BigInt; 3],
    right: &[BigInt; 3],
    work: &mut NormSolverWork,
) -> BigInt {
    work.polynomial_evaluations += 1;
    let mut value = BigInt::zero();
    for (i, x) in left.iter().enumerate() {
        for (j, y) in right.iter().enumerate() {
            let coefficient = &polynomial.coefficients[i * 3 + j];
            if !coefficient.is_zero() {
                work.integer_multiplications += 2;
                value += coefficient * x * y;
            }
        }
    }
    value
}

fn extract_grid(
    curve: &Curve,
    base: &FactorBase,
    target: Point,
    source: &BiQuadratic,
    certificates: &[BiQuadratic],
    fractions: &[(u64, Fraction)],
    work: &mut NormSolverWork,
) -> (Option<Vec<Point>>, u64, Vec<Vec<Point>>) {
    let monomials: Vec<_> = fractions
        .iter()
        .map(|(_, fraction)| fraction_monomials(*fraction, work))
        .collect();
    let mut by_x = BTreeMap::<u64, Vec<Point>>::new();
    for leaf in &base.points {
        if let Point::Affine { x, .. } = leaf.point {
            by_x.entry(x).or_default().push(leaf.point);
        }
    }
    let mut first_witness = None;
    let mut verified_relations = 0;
    let mut recovered_relations = Vec::new();
    for (i, (left_x, _)) in fractions.iter().enumerate() {
        for (j, (right_x, _)) in fractions.iter().enumerate() {
            work.grid_pairs += 1;
            if certificates.iter().any(|polynomial| {
                !evaluate(polynomial, &monomials[i], &monomials[j], work).is_zero()
            }) {
                continue;
            }
            work.certificate_grid_survivors += 1;
            work.modular_equation_tests += 1;
            if !(evaluate(source, &monomials[i], &monomials[j], work) % BigInt::from(base.modulus))
                .is_zero()
            {
                continue;
            }
            work.modular_equation_survivors += 1;
            if let (Some(left), Some(right)) = (by_x.get(left_x), by_x.get(right_x)) {
                for &p in left {
                    for &q in right {
                        work.point_pair_checks += 1;
                        if curve.add(p, q) == target {
                            verified_relations += 1;
                            recovered_relations.push(vec![p, q]);
                            if first_witness.is_none() {
                                first_witness = Some(vec![p, q]);
                            }
                        }
                    }
                }
            }
        }
    }
    (first_witness, verified_relations, recovered_relations)
}

/// Run the bounded finite s=1 control on the full factor base supplied by build.
/// A no-certificate status concerns this returned reduced basis, not every vector
/// in the ideal-power module. A successful grid stage is explicitly quadratic in
/// the raw fraction support and is not a claimed fast extraction algorithm.
pub fn solve_two_leaf(
    curve: &Curve,
    a: u64,
    b: u64,
    base: &FactorBase,
    target: Point,
    max_lll_steps: u64,
) -> Result<NormSolverReport, String> {
    if base.modulus != curve.field_modulus() {
        return Err("norm solver factor-base modulus differs from its curve".into());
    }
    if base.height > MAX_AUDIT_HEIGHT {
        return Err("norm solver height exceeds its 64-fraction finite cap".into());
    }
    if max_lll_steps > lll::MAX_STEPS {
        return Err("norm solver LLL budget exceeds its finite cap".into());
    }
    let mut work = NormSolverWork::default();
    let rebuilt = factor_base::build(curve, a, b, base.height, &mut work.validation_arithmetic)?;
    if rebuilt != *base {
        return Err("norm solver requires the complete canonical constructed factor base".into());
    }
    let fractions = RationalHeight::new(base.modulus, base.height)?
        .fractions(&mut work.extraction_arithmetic)?;
    if fractions.len() > MAX_RAW_FRACTIONS {
        return Err("norm solver raw fraction support exceeds its finite cap".into());
    }
    let mut report = NormSolverReport {
        status: NormSolverStatus::TargetInfinity,
        lll_complete: false,
        transform_verified: false,
        lll_reduced: false,
        input_basis: Vec::new(),
        reduced_basis: Vec::new(),
        transformation: Vec::new(),
        source_coefficients: std::array::from_fn(|_| BigInt::zero()),
        candidate_l1_norms: Vec::new(),
        certified_polynomials: Vec::new(),
        zero_dimensional_pair: None,
        resultant_x: None,
        resultant_y: None,
        pair_certificates: Vec::new(),
        first_witness: None,
        recovered_relations: Vec::new(),
        verified_relations: 0,
        raw_fraction_count: fractions.len(),
        lll_work: LllWork::default(),
        work,
    };
    let Point::Affine { x: target_x, y } = target else {
        return Ok(report);
    };
    report.work.target_validations += 1;
    curve.point(target_x, y)?;
    let source = cleared_s3(base.modulus, a, b, target_x)?;
    if source.coefficients[MONOMIALS - 1] != BigInt::one() {
        return Err("cleared S3 pivot is not one".into());
    }
    report.source_coefficients = source.coefficients.clone();
    let basis = scaled_basis(&source, base.modulus, base.height);
    let reduced = lll::reduce(&basis, max_lll_steps)?;
    report.work.transform_verifications += 1;
    lll::verify_transform(&basis, &reduced)?;
    report.transform_verified = true;
    report.lll_complete = reduced.complete;
    report.work.reduced_basis_verifications += 1;
    report.lll_reduced = lll::is_reduced(&reduced.basis)?;
    if reduced.complete && !report.lll_reduced {
        return Err("completed reduction failed independent LLL inequalities".into());
    }
    report.lll_work = reduced.work;
    report.input_basis = basis;
    report.reduced_basis = reduced.basis.clone();
    report.transformation = reduced.transform;
    report.work.exported_integer_entries = report
        .input_basis
        .iter()
        .chain(&report.reduced_basis)
        .chain(&report.transformation)
        .map(|row| row.len() as u64)
        .sum();
    for row in &reduced.basis {
        let polynomial =
            checked_polynomial(row, &source, base.modulus, base.height, &mut report.work)?;
        let norm: BigInt = row.iter().map(Signed::abs).sum();
        if norm < BigInt::from(base.modulus)
            && polynomial
                .coefficients
                .iter()
                .any(|coefficient| !coefficient.is_zero())
        {
            report.certified_polynomials.push(polynomial);
        }
        report.candidate_l1_norms.push(norm);
    }
    report.status = if report.certified_polynomials.is_empty() {
        NormSolverStatus::NoCertifiedPolynomial
    } else {
        NormSolverStatus::TooFewCertificates
    };
    if report.certified_polynomials.len() < 2 {
        return Ok(report);
    }
    for first in 0..report.certified_polynomials.len() {
        for second in first + 1..report.certified_polynomials.len() {
            let mut certificate = pair_resultants(
                &report.certified_polynomials[first],
                &report.certified_polynomials[second],
                &mut report.work,
            );
            certificate.first = first;
            certificate.second = second;
            if certificate.both_nonzero() && report.zero_dimensional_pair.is_none() {
                report.zero_dimensional_pair = Some((first, second));
                report.resultant_x = Some(certificate.resultant_x.clone());
                report.resultant_y = Some(certificate.resultant_y.clone());
            }
            report.pair_certificates.push(certificate);
        }
    }
    if report.zero_dimensional_pair.is_none() {
        report.status = NormSolverStatus::NoZeroDimensionalPair;
        return Ok(report);
    }
    let (witness, count, recovered_relations) = extract_grid(
        curve,
        base,
        target,
        &source,
        &report.certified_polynomials,
        &fractions,
        &mut report.work,
    );
    report.first_witness = witness;
    report.recovered_relations = recovered_relations;
    report.verified_relations = count;
    report.status = if count != 0 {
        NormSolverStatus::ExtractedRelation
    } else {
        NormSolverStatus::ExhaustedBoundedGrid
    };
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> Curve {
        Curve::new(101, 6, 9, 83, Point::Affine { x: 0, y: 3 }).unwrap()
    }

    fn from_coefficients(values: [i64; 9]) -> BiQuadratic {
        BiQuadratic {
            coefficients: values.map(BigInt::from),
        }
    }

    #[test]
    fn cleared_formula_matches_direct_modular_s3_on_all_control_fractions() {
        let prime = 101_u64;
        let fractions = RationalHeight::new(prime, 3)
            .unwrap()
            .fractions(&mut ArithmeticStats::default())
            .unwrap();
        for r in [0, 1, 7, 50, 100] {
            let polynomial = cleared_s3(prime, 6, 9, r).unwrap();
            for &(x, left) in &fractions {
                for &(y, right) in &fractions {
                    let p = i128::from(prime);
                    let (x, y, r) = (i128::from(x), i128::from(y), i128::from(r));
                    let direct = ((x - y).pow(2) * r * r - 2 * ((x + y) * (x * y + 6) + 18) * r
                        + (x * y - 6).pow(2)
                        - 36 * (x + y))
                        .rem_euclid(p);
                    let denominator = (i128::from(left.denominator)
                        * i128::from(right.denominator))
                    .pow(2)
                    .rem_euclid(p);
                    let mut work = NormSolverWork::default();
                    let lm = fraction_monomials(left, &mut work);
                    let rm = fraction_monomials(right, &mut work);
                    let actual = centered(evaluate(&polynomial, &lm, &rm, &mut work), prime);
                    assert_eq!(actual, centered(BigInt::from(direct * denominator), prime));
                }
            }
        }
    }

    #[test]
    fn both_resultants_are_required_to_reject_vertical_and_common_curve_components() {
        // x and x*y have a whole vertical line of common zeros.
        let x = from_coefficients([0, 0, 0, 1, 0, 0, 0, 0, 0]);
        let xy = from_coefficients([0, 0, 0, 0, 1, 0, 0, 0, 0]);
        let mut work = NormSolverWork::default();
        let vertical = pair_resultants(&x, &xy, &mut work);
        assert!(!vertical.resultant_y.is_empty());
        assert!(vertical.resultant_x.is_empty());
        assert!(!vertical.both_nonzero());
        let twice_xy = from_coefficients([0, 0, 0, 0, 2, 0, 0, 0, 0]);
        let curve = pair_resultants(&xy, &twice_xy, &mut work);
        assert!(!curve.both_nonzero());
        // x and y intersect in one affine point.
        let y = from_coefficients([0, 1, 0, 0, 0, 0, 0, 0, 0]);
        let point = pair_resultants(&x, &y, &mut work);
        assert!(point.both_nonzero());
        assert_eq!(point.resultant_x, vec![BigInt::zero(), BigInt::one()]);
        assert_eq!(point.resultant_y, vec![BigInt::zero(), BigInt::one()]);
    }

    #[test]
    fn supplied_short_certificates_have_finite_roots_and_recover_a_real_point_tuple() {
        let curve = fixture();
        let base = factor_base::build(&curve, 6, 9, 1, &mut ArithmeticStats::default()).unwrap();
        let target = curve.mul(2, curve.generator());
        let source = cleared_s3(101, 6, 9, 1).unwrap();
        let g2 = from_coefficients([0, 5, 2, 5, -28, -4, 2, -4, 2]);
        let g6 = from_coefficients([0, 15, 6, 15, 17, -12, 6, -12, 6]);
        assert_eq!(
            g2.coefficients.iter().map(Signed::abs).sum::<BigInt>(),
            BigInt::from(52)
        );
        assert_eq!(
            g6.coefficients.iter().map(Signed::abs).sum::<BigInt>(),
            BigInt::from(89)
        );
        for polynomial in [&g2, &g6] {
            checked_polynomial(
                &polynomial.coefficients,
                &source,
                101,
                1,
                &mut NormSolverWork::default(),
            )
            .unwrap();
        }
        let mut work = NormSolverWork::default();
        assert!(pair_resultants(&g2, &g6, &mut work).both_nonzero());
        let fractions = RationalHeight::new(101, 1)
            .unwrap()
            .fractions(&mut ArithmeticStats::default())
            .unwrap();
        let (witness, count, recovered) = extract_grid(
            &curve,
            &base,
            target,
            &source,
            &[g2, g6],
            &fractions,
            &mut work,
        );
        assert_eq!(count, 1);
        assert_eq!(recovered.len(), 1);
        let witness = witness.unwrap();
        assert_eq!(witness, vec![curve.generator(), curve.generator()]);
        assert_eq!(curve.add(witness[0], witness[1]), target);
        assert_eq!(work.grid_pairs, 9);
    }

    #[test]
    fn exact_solver_preserves_valid_outputs_and_explicit_budget_status() {
        let curve = fixture();
        let base = factor_base::build(&curve, 6, 9, 1, &mut ArithmeticStats::default()).unwrap();
        let target = curve.mul(2, curve.generator());
        let report = solve_two_leaf(&curve, 6, 9, &base, target, 10_000).unwrap();
        assert!(report.transform_verified);
        assert!(report.lll_complete);
        assert!(report.lll_reduced);
        assert!(report.first_witness.is_some(), "{report:?}");
        assert_eq!(report.verified_relations, 1);
        assert_eq!(
            report.recovered_relations.len() as u64,
            report.verified_relations
        );
        for pair in &report.recovered_relations {
            assert_eq!(pair.len(), 2);
            assert_eq!(curve.add(pair[0], pair[1]), target);
        }
        assert_eq!(report.input_basis.len(), 9);
        assert_eq!(report.work.exported_integer_entries, 243);
        assert_eq!(report.work.transform_verifications, 1);
        assert_eq!(report.work.reduced_basis_verifications, 1);
        let mut replay = lll::LllReport {
            basis: report.reduced_basis.clone(),
            transform: report.transformation.clone(),
            complete: report.lll_complete,
            work: report.lll_work.clone(),
        };
        lll::verify_transform(&report.input_basis, &replay).unwrap();
        replay.basis[0][0] += 1;
        assert!(lll::verify_transform(&report.input_basis, &replay).is_err());
        for polynomial in &report.certified_polynomials {
            let scaled_norm: BigInt = polynomial.coefficients.iter().map(Signed::abs).sum();
            assert!(scaled_norm < BigInt::from(101));
        }
        if let Some(witness) = report.first_witness {
            assert_eq!(curve.add(witness[0], witness[1]), target);
            assert!(report.zero_dimensional_pair.is_some());
        }
        let interrupted = solve_two_leaf(&curve, 6, 9, &base, target, 0).unwrap();
        assert!(!interrupted.lll_complete);
        assert!(interrupted.transform_verified);
    }

    #[test]
    fn invalid_parameters_and_noncanonical_bases_are_rejected() {
        let curve = fixture();
        let base = factor_base::build(&curve, 6, 9, 1, &mut ArithmeticStats::default()).unwrap();
        assert!(solve_two_leaf(&curve, 7, 9, &base, curve.generator(), 10).is_err());
        assert!(solve_two_leaf(&curve, 6, 9, &base, Point::Affine { x: 101, y: 3 }, 10).is_err());
        let mut missing = base.clone();
        missing.points.pop();
        assert!(solve_two_leaf(&curve, 6, 9, &missing, curve.generator(), 10).is_err());
        let infinity = solve_two_leaf(&curve, 6, 9, &base, Point::Infinity, 10).unwrap();
        assert_eq!(infinity.status, NormSolverStatus::TargetInfinity);
        assert!(!infinity.transform_verified);
        assert!(infinity.input_basis.is_empty());
        let mut oversized = base.clone();
        oversized.height = 7;
        let before = interval_hint_decoder::curve::field_multiplication_count();
        assert!(solve_two_leaf(&curve, 6, 9, &oversized, curve.generator(), 10).is_err());
        assert_eq!(
            interval_hint_decoder::curve::field_multiplication_count(),
            before
        );
        assert!(cleared_s3(101, 101, 9, 1).is_err());
    }
}

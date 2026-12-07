//! Sequential stage-one control for R=Z+P with a small centered integer x(Z).
//!
//! The S3 lattice has weights C^i H², not the common H⁴ weights of the
//! two-rational-leaf control. Strict integer norm certificates, exact lattice
//! transforms, two directional resultants, and complete integer-root isolation
//! precede coordinate extraction. No scalar label enters this module.

use std::collections::{BTreeMap, BTreeSet};

use interval_hint_decoder::curve::{Curve, Point};
use num_bigint::BigInt;
use num_traits::{One, Signed, Zero};

use crate::factor_base::{self, FactorBase};
use crate::lll::{self, LllWork};
use crate::norm_solver::{
    cleared_s3, pair_resultants, BiQuadratic, NormSolverWork, PairResultants, MAX_AUDIT_HEIGHT,
    MONOMIALS,
};
use crate::rational::{ArithmeticStats, Fraction, RationalHeight};
use crate::sturm::{isolate_integer_roots, RootReport};

pub const MAX_LLL_STEPS: u64 = 10_000;
pub const MAX_ROOT_STEPS: u64 = 100_000;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum MixedSolverStatus {
    TargetInfinity,
    /// This is a certificate-class obstruction, not a no-relation statement.
    BlockedByNormClass,
    NoCertifiedPolynomial,
    TooFewCertificates,
    /// No pair supplied the required certificate; the whole ideal's dimension
    /// is not inferred from this conservative pair test.
    NoZeroDimensionalPair,
    RootIsolationIncomplete,
    NoIntegerRoots,
    NoVerifiedIntermediate,
    ExtractedIntermediates,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct MixedWitness {
    pub intermediate: Point,
    pub leaf: Point,
    pub z: i64,
    pub fraction: Fraction,
}

#[derive(Clone, Debug, Default)]
pub struct MixedSolverWork {
    pub base_rebuilds: u64,
    pub target_validations: u64,
    pub norm_preflights: u64,
    pub transform_verifications: u64,
    pub reduced_basis_verifications: u64,
    pub coefficient_congruence_tests: u64,
    pub exported_integer_entries: u64,
    pub root_records_checked: u64,
    pub polynomial_evaluations: u64,
    pub integer_multiplications: u64,
    pub root_fraction_pairs: u64,
    pub certificate_scan_survivors: u64,
    pub modular_equation_tests: u64,
    pub modular_equation_survivors: u64,
    pub leaf_index_entries: u64,
    pub leaf_candidates: u64,
    pub curve_subtractions: u64,
    pub infinity_intermediate_rejections: u64,
    pub coordinate_mismatches: u64,
    pub witness_verifications: u64,
    pub duplicate_witnesses: u64,
    pub exported_witness_points: u64,
    pub validation_arithmetic: ArithmeticStats,
    pub extraction_arithmetic: ArithmeticStats,
    /// Only the resultant fields of this existing work ledger are used here.
    pub resultant_work: NormSolverWork,
}

#[derive(Debug)]
pub struct MixedSolverReport {
    pub status: MixedSolverStatus,
    pub height: u64,
    pub centered_bound: u64,
    pub norm_class_weight: BigInt,
    pub lll_complete: bool,
    pub transform_verified: bool,
    pub lll_reduced: bool,
    pub root_isolation_complete: bool,
    pub extraction_complete: bool,
    pub column_weights: Vec<BigInt>,
    pub input_basis: Vec<Vec<BigInt>>,
    pub reduced_basis: Vec<Vec<BigInt>>,
    pub transformation: Vec<Vec<BigInt>>,
    pub source_coefficients: [BigInt; MONOMIALS],
    pub candidate_l1_norms: Vec<BigInt>,
    pub certified_polynomials: Vec<BiQuadratic>,
    pub pair_certificates: Vec<PairResultants>,
    pub selected_pair: Option<(usize, usize)>,
    /// resultant_y eliminates the rational leaf coordinate; this is in z.
    pub resultant_z: Option<Vec<BigInt>>,
    pub root_report: Option<RootReport>,
    pub witnesses: Vec<MixedWitness>,
    pub lll_work: LllWork,
    pub work: MixedSolverWork,
}

fn weights(height: u64, centered_bound: u64) -> Vec<BigInt> {
    let h_squared = BigInt::from(height).pow(2);
    (0..MONOMIALS)
        .map(|index| &h_squared * BigInt::from(centered_bound).pow((index / 3) as u32))
        .collect()
}

fn lattice_basis(source: &BiQuadratic, prime: u64, weights: &[BigInt]) -> Vec<Vec<BigInt>> {
    let mut basis = vec![source
        .coefficients
        .iter()
        .zip(weights)
        .map(|(coefficient, weight)| coefficient * weight)
        .collect()];
    // The z²u² coefficient is one. These rows span the declared nine-column
    // slice of (p,F); no extra shift or noninteger row scaling is used.
    for column in 0..MONOMIALS - 1 {
        let mut row = vec![BigInt::zero(); MONOMIALS];
        row[column] = BigInt::from(prime) * &weights[column];
        basis.push(row);
    }
    basis
}

fn unscale_and_check(
    row: &[BigInt],
    source: &BiQuadratic,
    prime: u64,
    weights: &[BigInt],
    work: &mut MixedSolverWork,
) -> Result<BiQuadratic, String> {
    if row.len() != MONOMIALS || weights.len() != MONOMIALS {
        return Err("mixed lattice row has incorrect dimension".into());
    }
    let mut coefficients = std::array::from_fn(|_| BigInt::zero());
    for ((coefficient, value), weight) in coefficients.iter_mut().zip(row).zip(weights) {
        if weight <= &BigInt::zero() || !(value % weight).is_zero() {
            return Err("mixed reduced row lost an exact monomial weight".into());
        }
        *coefficient = value / weight;
    }
    let scalar = &coefficients[MONOMIALS - 1];
    for (coefficient, original) in coefficients.iter().zip(&source.coefficients) {
        work.coefficient_congruence_tests += 1;
        if !((coefficient - scalar * original) % BigInt::from(prime)).is_zero() {
            return Err("mixed reduced polynomial is outside the declared slice of (p,F)".into());
        }
    }
    Ok(BiQuadratic { coefficients })
}

fn fraction_monomials(fraction: Fraction, work: &mut MixedSolverWork) -> [BigInt; 3] {
    let u = BigInt::from(fraction.numerator);
    let v = BigInt::from(fraction.denominator);
    work.integer_multiplications += 3;
    [&v * &v, &u * &v, &u * &u]
}

fn z_monomials(z: i64, work: &mut MixedSolverWork) -> [BigInt; 3] {
    let z = BigInt::from(z);
    work.integer_multiplications += 1;
    [BigInt::one(), z.clone(), &z * &z]
}

fn evaluate(
    polynomial: &BiQuadratic,
    first: &[BigInt; 3],
    second: &[BigInt; 3],
    work: &mut MixedSolverWork,
) -> BigInt {
    work.polynomial_evaluations += 1;
    let mut value = BigInt::zero();
    for (i, x) in first.iter().enumerate() {
        for (j, y) in second.iter().enumerate() {
            let coefficient = &polynomial.coefficients[i * 3 + j];
            if !coefficient.is_zero() {
                work.integer_multiplications += 2;
                value += coefficient * x * y;
            }
        }
    }
    value
}

fn evaluate_univariate(coefficients: &[BigInt], z: i64, work: &mut MixedSolverWork) -> BigInt {
    work.polynomial_evaluations += 1;
    let z = BigInt::from(z);
    let mut value = BigInt::zero();
    for coefficient in coefficients.iter().rev() {
        work.integer_multiplications += 1;
        value = value * &z + coefficient;
    }
    value
}

fn negate(point: Point, prime: u64) -> Point {
    match point {
        Point::Infinity => Point::Infinity,
        Point::Affine { x, y } => Point::Affine {
            x,
            y: if y == 0 { 0 } else { prime - y },
        },
    }
}

fn extract_intermediates(
    curve: &Curve,
    base: &FactorBase,
    target: Point,
    source: &BiQuadratic,
    certificates: &[BiQuadratic],
    roots: &[i64],
    work: &mut MixedSolverWork,
) -> Result<Vec<MixedWitness>, String> {
    let prime = base.modulus;
    let fractions =
        RationalHeight::new(prime, base.height)?.fractions(&mut work.extraction_arithmetic)?;
    let monomials: Vec<_> = fractions
        .iter()
        .map(|(_, fraction)| fraction_monomials(*fraction, work))
        .collect();
    let mut leaves_by_x = BTreeMap::<u64, Vec<Point>>::new();
    for entry in &base.points {
        work.leaf_index_entries += 1;
        let Point::Affine { x, .. } = entry.point else {
            return Err("validated mixed factor base contains infinity".into());
        };
        leaves_by_x.entry(x).or_default().push(entry.point);
    }
    let mut output = Vec::new();
    let mut seen = BTreeSet::new();
    for &z in roots {
        let first = z_monomials(z, work);
        let z_residue = z.rem_euclid(prime as i64) as u64;
        for (index, &(leaf_x, fraction)) in fractions.iter().enumerate() {
            work.root_fraction_pairs += 1;
            if certificates
                .iter()
                .any(|polynomial| !evaluate(polynomial, &first, &monomials[index], work).is_zero())
            {
                continue;
            }
            work.certificate_scan_survivors += 1;
            work.modular_equation_tests += 1;
            if !(evaluate(source, &first, &monomials[index], work) % BigInt::from(prime)).is_zero()
            {
                continue;
            }
            work.modular_equation_survivors += 1;
            if let Some(leaves) = leaves_by_x.get(&leaf_x) {
                for &leaf in leaves {
                    work.leaf_candidates += 1;
                    work.curve_subtractions += 1;
                    let intermediate = curve.add(target, negate(leaf, prime));
                    let Point::Affine { x, .. } = intermediate else {
                        work.infinity_intermediate_rejections += 1;
                        continue;
                    };
                    if x != z_residue {
                        work.coordinate_mismatches += 1;
                        continue;
                    }
                    work.witness_verifications += 1;
                    if curve.add(intermediate, leaf) != target {
                        return Err("mixed intermediate fails exact point-sum verification".into());
                    }
                    if !seen.insert((intermediate, leaf)) {
                        work.duplicate_witnesses += 1;
                        continue;
                    }
                    output.push(MixedWitness {
                        intermediate,
                        leaf,
                        z,
                        fraction,
                    });
                    work.exported_witness_points += 2;
                }
            }
        }
    }
    Ok(output)
}

/// Solve only the affine first stage R=Z+P3. The integer coordinate z is
/// isolated from an exact resultant, then raw primitive leaf fractions are
/// scanned explicitly. An incomplete isolation does not produce an exhaustive
/// extraction claim. No second-stage decomposition is performed here.
#[allow(clippy::too_many_arguments)]
pub fn solve_mixed_stage(
    curve: &Curve,
    a: u64,
    b: u64,
    base: &FactorBase,
    target: Point,
    centered_bound: u64,
    max_lll_steps: u64,
    max_root_steps: u64,
) -> Result<MixedSolverReport, String> {
    let prime = curve.field_modulus();
    if base.modulus != prime || base.height > MAX_AUDIT_HEIGHT {
        return Err("mixed factor-base modulus or height is outside its finite scope".into());
    }
    if centered_bound == 0 || centered_bound > prime / 2 {
        return Err("mixed centered bound must be between one and floor(p/2)".into());
    }
    if max_lll_steps > MAX_LLL_STEPS || max_root_steps > MAX_ROOT_STEPS {
        return Err("mixed reduction or root-isolation budget exceeds its cap".into());
    }
    RationalHeight::new(prime, base.height)?;
    let mut work = MixedSolverWork::default();
    work.base_rebuilds += 1;
    let rebuilt = factor_base::build(curve, a, b, base.height, &mut work.validation_arithmetic)?;
    if rebuilt != *base {
        return Err("mixed solver requires the complete canonical constructed factor base".into());
    }
    let column_weights = weights(base.height, centered_bound);
    let norm_class_weight = column_weights[MONOMIALS - 1].clone();
    let mut report = MixedSolverReport {
        status: MixedSolverStatus::TargetInfinity,
        height: base.height,
        centered_bound,
        norm_class_weight,
        lll_complete: false,
        transform_verified: false,
        lll_reduced: false,
        root_isolation_complete: false,
        extraction_complete: false,
        column_weights,
        input_basis: Vec::new(),
        reduced_basis: Vec::new(),
        transformation: Vec::new(),
        source_coefficients: std::array::from_fn(|_| BigInt::zero()),
        candidate_l1_norms: Vec::new(),
        certified_polynomials: Vec::new(),
        pair_certificates: Vec::new(),
        selected_pair: None,
        resultant_z: None,
        root_report: None,
        witnesses: Vec::new(),
        lll_work: LllWork::default(),
        work,
    };
    let Point::Affine { x: target_x, y } = target else {
        return Ok(report);
    };
    report.work.target_validations += 1;
    curve.point(target_x, y)?;
    let source = cleared_s3(prime, a, b, target_x)?;
    if source.coefficients[MONOMIALS - 1] != BigInt::one() {
        return Err("mixed source's highest coefficient is not one".into());
    }
    report.source_coefficients = source.coefficients.clone();
    report.work.norm_preflights += 1;
    if report.norm_class_weight >= BigInt::from(prime) {
        report.status = MixedSolverStatus::BlockedByNormClass;
        return Ok(report);
    }
    let basis = lattice_basis(&source, prime, &report.column_weights);
    let reduced = lll::reduce(&basis, max_lll_steps)?;
    report.work.transform_verifications += 1;
    lll::verify_transform(&basis, &reduced)?;
    report.transform_verified = true;
    report.lll_complete = reduced.complete;
    report.work.reduced_basis_verifications += 1;
    report.lll_reduced = lll::is_reduced(&reduced.basis)?;
    if report.lll_complete && !report.lll_reduced {
        return Err("completed mixed reduction fails the exact reduced-basis inequalities".into());
    }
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
    report.lll_work = reduced.work;
    for row in &reduced.basis {
        let polynomial = unscale_and_check(
            row,
            &source,
            prime,
            &report.column_weights,
            &mut report.work,
        )?;
        let norm: BigInt = row.iter().map(Signed::abs).sum();
        if norm < BigInt::from(prime)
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
        MixedSolverStatus::NoCertifiedPolynomial
    } else {
        MixedSolverStatus::TooFewCertificates
    };
    if report.certified_polynomials.len() < 2 {
        return Ok(report);
    }
    for first in 0..report.certified_polynomials.len() {
        for second in first + 1..report.certified_polynomials.len() {
            let mut pair = pair_resultants(
                &report.certified_polynomials[first],
                &report.certified_polynomials[second],
                &mut report.work.resultant_work,
            );
            pair.first = first;
            pair.second = second;
            if pair.both_nonzero() && report.selected_pair.is_none() {
                report.selected_pair = Some((first, second));
                // resultant_y eliminates the SECOND coordinate, retaining z.
                report.resultant_z = Some(pair.resultant_y.clone());
            }
            report.pair_certificates.push(pair);
        }
    }
    let Some(resultant_z) = &report.resultant_z else {
        report.status = MixedSolverStatus::NoZeroDimensionalPair;
        return Ok(report);
    };
    let root_report = isolate_integer_roots(resultant_z, centered_bound, max_root_steps)?;
    report.root_isolation_complete = root_report.complete;
    report.root_report = Some(root_report);
    if !report.root_isolation_complete {
        report.status = MixedSolverStatus::RootIsolationIncomplete;
        return Ok(report);
    }
    let roots = &report
        .root_report
        .as_ref()
        .expect("root report was stored")
        .roots;
    let mut distinct = BTreeSet::new();
    for &root in roots {
        report.work.root_records_checked += 1;
        if root.unsigned_abs() > centered_bound
            || !distinct.insert(root)
            || !evaluate_univariate(resultant_z, root, &mut report.work).is_zero()
        {
            return Err(
                "mixed root isolation returned a repeated, invalid, or out-of-range root".into(),
            );
        }
    }
    if roots.is_empty() {
        report.status = MixedSolverStatus::NoIntegerRoots;
        report.extraction_complete = true;
        return Ok(report);
    }
    report.witnesses = extract_intermediates(
        curve,
        base,
        target,
        &source,
        &report.certified_polynomials,
        roots,
        &mut report.work,
    )?;
    report.extraction_complete = true;
    report.status = if report.witnesses.is_empty() {
        MixedSolverStatus::NoVerifiedIntermediate
    } else {
        MixedSolverStatus::ExtractedIntermediates
    };
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> Curve {
        Curve::new(101, 6, 9, 83, Point::Affine { x: 0, y: 3 }).unwrap()
    }

    #[test]
    fn mixed_source_and_column_weights_match_the_declared_integer_variables() {
        let curve = fixture();
        let source = cleared_s3(101, 6, 9, 1).unwrap();
        let fractions = RationalHeight::new(101, 2)
            .unwrap()
            .fractions(&mut ArithmeticStats::default())
            .unwrap();
        let weights = weights(2, 3);
        assert_eq!(
            weights,
            [4, 4, 4, 12, 12, 12, 36, 36, 36].map(BigInt::from).to_vec()
        );
        for z in -3..=3 {
            for &(x, fraction) in &fractions {
                let mut work = MixedSolverWork::default();
                let first = z_monomials(z, &mut work);
                let second = fraction_monomials(fraction, &mut work);
                let actual = evaluate(&source, &first, &second, &mut work);
                let p = 101_i128;
                let (z, x) = (i128::from(z), i128::from(x));
                let direct = ((z - x).pow(2) - 2 * ((z + x) * (z * x + 6) + 18)
                    + (z * x - 6).pow(2)
                    - 36 * (z + x))
                    .rem_euclid(p);
                let expected = direct * i128::from(fraction.denominator).pow(2);
                assert!((actual - BigInt::from(expected)) % BigInt::from(p) == BigInt::zero());
            }
        }
        assert_eq!(curve.field_modulus(), 101);
    }

    #[test]
    fn norm_preflight_is_not_a_no_relation_claim() {
        let curve = fixture();
        let base = factor_base::build(&curve, 6, 9, 1, &mut ArithmeticStats::default()).unwrap();
        let target = curve.mul(2, curve.generator());
        let report = solve_mixed_stage(&curve, 6, 9, &base, target, 11, 10_000, 100_000).unwrap();
        assert_eq!(report.status, MixedSolverStatus::BlockedByNormClass);
        assert_eq!(report.norm_class_weight, BigInt::from(121));
        assert_eq!(report.work.norm_preflights, 1);
        assert!(report.input_basis.is_empty());
        assert!(!report.extraction_complete);
        assert!(report.root_report.is_none());
        // G+G=target has intermediate x=0, which is inside the blocked band.
        assert_eq!(curve.add(curve.generator(), curve.generator()), target);
    }

    #[test]
    fn positive_mixed_control_returns_a_verified_intermediate_without_scanning_z() {
        let curve = fixture();
        let base = factor_base::build(&curve, 6, 9, 1, &mut ArithmeticStats::default()).unwrap();
        let target = curve.mul(2, curve.generator());
        let report = solve_mixed_stage(&curve, 6, 9, &base, target, 1, 10_000, 100_000).unwrap();
        assert_eq!(
            report.status,
            MixedSolverStatus::ExtractedIntermediates,
            "{report:?}"
        );
        assert!(report.transform_verified && report.lll_complete && report.lll_reduced);
        assert!(report.root_isolation_complete && report.extraction_complete);
        assert_eq!(report.work.exported_integer_entries, 243);
        assert!(report.selected_pair.is_some());
        assert_eq!(report.witnesses.len(), 1);
        let witness = &report.witnesses[0];
        assert_eq!(witness.intermediate, curve.generator());
        assert_eq!(witness.leaf, curve.generator());
        assert_eq!(witness.z, 0);
        assert_eq!(curve.add(witness.intermediate, witness.leaf), target);
        let replay = lll::LllReport {
            basis: report.reduced_basis.clone(),
            transform: report.transformation.clone(),
            complete: report.lll_complete,
            work: report.lll_work.clone(),
        };
        lll::verify_transform(&report.input_basis, &replay).unwrap();
        assert_eq!(
            report.work.root_fraction_pairs,
            report.root_report.as_ref().unwrap().roots.len() as u64 * base.raw_residue_count as u64
        );
        for (row, norm) in report.reduced_basis.iter().zip(&report.candidate_l1_norms) {
            assert_eq!(row.iter().map(Signed::abs).sum::<BigInt>(), *norm);
        }
    }

    #[test]
    fn separate_positive_three_leaf_control_replays_both_certificate_stages() {
        let curve = fixture();
        let base = factor_base::build(&curve, 6, 9, 1, &mut ArithmeticStats::default()).unwrap();
        let target = curve.mul(2, curve.generator());
        let outer = solve_mixed_stage(&curve, 6, 9, &base, target, 1, 10_000, 100_000).unwrap();
        assert!(outer.extraction_complete && !outer.witnesses.is_empty());
        let mut verified = 0;
        for witness in &outer.witnesses {
            let inner = crate::norm_solver::solve_two_leaf(
                &curve,
                6,
                9,
                &base,
                witness.intermediate,
                10_000,
            )
            .unwrap();
            assert!(inner.zero_dimensional_pair.is_some(), "{inner:?}");
            for pair in &inner.recovered_relations {
                assert_eq!(curve.add(curve.add(pair[0], pair[1]), witness.leaf), target);
                assert!(pair
                    .iter()
                    .all(|point| base.points.iter().any(|entry| entry.point == *point)));
                verified += 1;
            }
        }
        assert_eq!(verified, 2);
    }

    #[test]
    fn invalid_bounds_bases_and_partial_reduction_are_visible() {
        let curve = fixture();
        let base = factor_base::build(&curve, 6, 9, 1, &mut ArithmeticStats::default()).unwrap();
        let target = curve.mul(2, curve.generator());
        for bound in [0, 51] {
            assert!(solve_mixed_stage(&curve, 6, 9, &base, target, bound, 10, 10).is_err());
        }
        assert!(solve_mixed_stage(&curve, 6, 9, &base, target, 1, 10_001, 10).is_err());
        assert!(solve_mixed_stage(&curve, 6, 9, &base, target, 1, 10, 100_001).is_err());
        assert!(solve_mixed_stage(&curve, 7, 9, &base, target, 1, 10, 10).is_err());
        let mut bad = base.clone();
        bad.points.pop();
        assert!(solve_mixed_stage(&curve, 6, 9, &bad, target, 1, 10, 10).is_err());
        let partial = solve_mixed_stage(&curve, 6, 9, &base, target, 1, 0, 100_000).unwrap();
        assert!(!partial.lll_complete);
        assert!(partial.transform_verified);
        assert!(partial.root_report.is_none());
        let root_partial = solve_mixed_stage(&curve, 6, 9, &base, target, 1, 10_000, 0).unwrap();
        assert_eq!(
            root_partial.status,
            MixedSolverStatus::RootIsolationIncomplete
        );
        assert!(!root_partial.extraction_complete);
        assert!(!root_partial.root_isolation_complete);
        assert!(root_partial.root_report.is_some());
        assert!(root_partial.witnesses.is_empty());
        let infinity = solve_mixed_stage(&curve, 6, 9, &base, Point::Infinity, 1, 10, 10).unwrap();
        assert_eq!(infinity.status, MixedSolverStatus::TargetInfinity);
        assert!(!infinity.extraction_complete);
    }
}

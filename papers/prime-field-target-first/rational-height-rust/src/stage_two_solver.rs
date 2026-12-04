//! Exact, deliberately finite stage-two relation finder.
//!
//! The 25-column lattice is the grade-(4,4) component of `(p,F)^2` supplied
//! by `power_module`.  Shortness and ideal membership are checked again after
//! LLL.  A pair is sent to the bounded grid only after modular evaluations of
//! both Sylvester resultants prove that both integer resultants are nonzero.
//! Exhausting the fixed evaluations is not a dimension statement.

use std::collections::BTreeMap;

use interval_hint_decoder::curve::{Curve, Point};
use num_bigint::BigInt;
use num_traits::{Signed, ToPrimitive, Zero};

use crate::factor_base::{self, FactorBase};
use crate::lll::{self, LllWork};
use crate::norm_solver::{cleared_s3, MONOMIALS};
use crate::power_module::{self, PowerModuleWork};
use crate::rational::{ArithmeticStats, Fraction, RationalHeight};

pub const GRADE: usize = 4;
pub const COEFFICIENTS: usize = 25;
pub const MAX_LLL_STEPS: u64 = 2_000;
pub const MAX_PAIR_TESTS: usize = 64;
pub const AUXILIARY_PRIMES: [u64; 3] = [97, 103, 107];
pub const MAX_EVALUATION: u64 = 32;

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct BiQuartic {
    /// Entry `5*i+j` multiplies `u^i v^(4-i) s^j t^(4-j)`.
    pub coefficients: [BigInt; COEFFICIENTS],
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ProjectionDirection {
    EliminateFirst,
    EliminateSecond,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ModularResultantWitness {
    pub prime: u64,
    pub evaluation: u64,
    pub direction: ProjectionDirection,
    pub generic_degrees: (usize, usize),
    pub determinant: u64,
    /// The evaluated Sylvester matrix; retained so the determinant is replayable.
    pub matrix: Option<Vec<Vec<u64>>>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PairCertificate {
    pub first: usize,
    pub second: usize,
    pub first_projection: Option<ModularResultantWitness>,
    pub second_projection: Option<ModularResultantWitness>,
}

impl PairCertificate {
    fn has_both_witnesses(&self) -> bool {
        self.first_projection.as_ref().is_some_and(|witness| {
            witness.direction == ProjectionDirection::EliminateFirst && witness.determinant != 0
        }) && self.second_projection.as_ref().is_some_and(|witness| {
            witness.direction == ProjectionDirection::EliminateSecond && witness.determinant != 0
        })
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum StageTwoStatus {
    TargetInfinity,
    NoCertifiedPolynomial,
    TooFewCertificates,
    /// Fixed pair/evaluation budgets found no pair; this is not an absence theorem.
    NoFinitePairWitnessFound,
    ExtractedRelation,
    ExhaustedBoundedGrid,
}

#[derive(Clone, Debug, Default)]
pub struct StageTwoWork {
    pub transform_verifications: u64,
    pub reduced_basis_verifications: u64,
    pub membership_reductions: u64,
    pub membership_row_updates: u64,
    pub divisibility_tests: u64,
    pub polynomial_evaluations: u64,
    pub integer_multiplications: u64,
    pub pair_tests: u64,
    pub modular_probes: u64,
    pub modular_determinants: u64,
    pub modular_row_updates: u64,
    pub grid_pairs: u64,
    pub certificate_grid_survivors: u64,
    pub modular_equation_tests: u64,
    pub modular_equation_survivors: u64,
    pub point_pair_checks: u64,
    pub exported_integer_entries: u64,
    pub copied_integer_entries: u64,
    pub stored_integer_entries: u64,
    pub validation_arithmetic: ArithmeticStats,
    pub extraction_arithmetic: ArithmeticStats,
}

#[derive(Clone, Debug)]
pub struct StageTwoReport {
    pub status: StageTwoStatus,
    pub lll_complete: bool,
    pub transform_verified: bool,
    pub lll_reduced: bool,
    pub pair_search_complete: bool,
    pub input_basis: Vec<Vec<BigInt>>,
    pub reduced_basis: Vec<Vec<BigInt>>,
    pub transformation: Vec<Vec<BigInt>>,
    pub source_coefficients: [BigInt; MONOMIALS],
    pub triangular_basis: Vec<Vec<BigInt>>,
    pub scaled_module_basis: Vec<Vec<BigInt>>,
    pub module_exponents: Vec<u32>,
    pub module_triangular_verified: bool,
    pub module_containments_verified: bool,
    pub candidate_weighted_l1_norms: Vec<BigInt>,
    pub certified_polynomials: Vec<BiQuartic>,
    pub tested_pairs: Vec<PairCertificate>,
    pub finite_pair: Option<(usize, usize)>,
    pub first_witness: Option<Vec<Point>>,
    pub recovered_relations: Vec<Vec<Point>>,
    pub verified_relations: u64,
    pub raw_fraction_count: usize,
    pub lll_work: LllWork,
    pub module_work: PowerModuleWork,
    pub work: StageTwoWork,
}

fn mod_u64(value: &BigInt, modulus: u64) -> u64 {
    let modulus_big = BigInt::from(modulus);
    let mut residue = value % &modulus_big;
    if residue.is_negative() {
        residue += modulus_big;
    }
    residue
        .to_u64()
        .expect("residue is smaller than u64 modulus")
}

fn mul_mod(left: u64, right: u64, modulus: u64) -> u64 {
    ((left as u128 * right as u128) % modulus as u128) as u64
}

fn pow_mod(mut base: u64, mut exponent: u64, modulus: u64) -> u64 {
    let mut result = 1;
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = mul_mod(result, base, modulus);
        }
        base = mul_mod(base, base, modulus);
        exponent >>= 1;
    }
    result
}

fn determinant_mod(matrix: &[Vec<u64>], prime: u64, work: &mut StageTwoWork) -> u64 {
    work.modular_determinants += 1;
    let mut matrix = matrix.to_vec();
    let mut determinant = 1;
    let dimension = matrix.len();
    for column in 0..dimension {
        let Some(pivot) = (column..dimension).find(|&row| matrix[row][column] != 0) else {
            return 0;
        };
        if pivot != column {
            matrix.swap(pivot, column);
            determinant = if determinant == 0 {
                0
            } else {
                prime - determinant
            };
        }
        let pivot_value = matrix[column][column];
        determinant = mul_mod(determinant, pivot_value, prime);
        let inverse = pow_mod(pivot_value, prime - 2, prime);
        let pivot_row = matrix[column].clone();
        for row in matrix.iter_mut().skip(column + 1) {
            if row[column] == 0 {
                continue;
            }
            let multiple = mul_mod(row[column], inverse, prime);
            for entry in column..dimension {
                work.modular_row_updates += 1;
                let product = mul_mod(multiple, pivot_row[entry], prime);
                row[entry] = (row[entry] + prime - product) % prime;
            }
        }
    }
    determinant
}

/// Coefficients in the eliminated variable after evaluating the other affine
/// variable at `evaluation` (the corresponding homogeneous denominator is 1).
fn evaluated_coefficients(
    polynomial: &BiQuartic,
    direction: ProjectionDirection,
    prime: u64,
    evaluation: u64,
) -> Vec<u64> {
    let mut coefficients = vec![0; GRADE + 1];
    for (eliminated_degree, coefficient) in coefficients.iter_mut().enumerate() {
        for other_degree in 0..=GRADE {
            let index = match direction {
                ProjectionDirection::EliminateFirst => 5 * eliminated_degree + other_degree,
                ProjectionDirection::EliminateSecond => 5 * other_degree + eliminated_degree,
            };
            let term = mul_mod(
                mod_u64(&polynomial.coefficients[index], prime),
                pow_mod(evaluation % prime, other_degree as u64, prime),
                prime,
            );
            *coefficient = (*coefficient + term) % prime;
        }
    }
    coefficients
}

fn generic_degree(polynomial: &BiQuartic, direction: ProjectionDirection) -> usize {
    (0..=GRADE)
        .rev()
        .find(|&degree| {
            (0..=GRADE).any(|other| {
                let index = match direction {
                    ProjectionDirection::EliminateFirst => 5 * degree + other,
                    ProjectionDirection::EliminateSecond => 5 * other + degree,
                };
                !polynomial.coefficients[index].is_zero()
            })
        })
        .unwrap_or(0)
}

fn sylvester(first: &[u64], second: &[u64]) -> Vec<Vec<u64>> {
    let m = first.len() - 1;
    let n = second.len() - 1;
    let size = m + n;
    let mut matrix = vec![vec![0; size]; size];
    for (shift, row) in matrix.iter_mut().take(n).enumerate() {
        for (degree, &coefficient) in first.iter().rev().enumerate() {
            row[shift + degree] = coefficient;
        }
    }
    for (shift, row) in matrix.iter_mut().skip(n).enumerate() {
        for (degree, &coefficient) in second.iter().rev().enumerate() {
            row[shift + degree] = coefficient;
        }
    }
    matrix
}

/// Independently replay a modular nonvanishing certificate.  The witness is
/// evidence about an integer resultant, so no trust is placed in its exported
/// degree, matrix, or determinant fields.
pub fn verify_resultant_witness(
    first: &BiQuartic,
    second: &BiQuartic,
    witness: &ModularResultantWitness,
) -> Result<(), String> {
    if !AUXILIARY_PRIMES.contains(&witness.prime) {
        return Err("resultant witness uses an unregistered auxiliary prime".into());
    }
    if witness.evaluation > MAX_EVALUATION {
        return Err("resultant witness evaluation exceeds the fixed probe range".into());
    }
    let degrees = (
        generic_degree(first, witness.direction),
        generic_degree(second, witness.direction),
    );
    if degrees == (0, 0) || degrees != witness.generic_degrees {
        return Err("resultant witness has invalid generic eliminated degrees".into());
    }
    let mut first_coefficients =
        evaluated_coefficients(first, witness.direction, witness.prime, witness.evaluation);
    let mut second_coefficients =
        evaluated_coefficients(second, witness.direction, witness.prime, witness.evaluation);
    // Keep the generic Sylvester size even when a leading coefficient happens
    // to vanish at this specialization.  Its zero is part of the evaluated
    // matrix, not a license to lower the polynomial degree.
    first_coefficients.truncate(degrees.0 + 1);
    second_coefficients.truncate(degrees.1 + 1);
    let matrix = sylvester(&first_coefficients, &second_coefficients);
    if witness.matrix.as_ref() != Some(&matrix) {
        return Err("resultant witness matrix does not replay".into());
    }
    let determinant = determinant_mod(&matrix, witness.prime, &mut StageTwoWork::default());
    if determinant == 0 || determinant != witness.determinant {
        return Err("resultant witness determinant does not replay as nonzero".into());
    }
    Ok(())
}

fn modular_witness(
    first: &BiQuartic,
    second: &BiQuartic,
    direction: ProjectionDirection,
    actual_prime: u64,
    work: &mut StageTwoWork,
) -> Option<ModularResultantWitness> {
    let degrees = (
        generic_degree(first, direction),
        generic_degree(second, direction),
    );
    // A 0-by-0 determinant does not certify simultaneous coefficient
    // vanishing.  If exactly one polynomial has eliminated degree zero, the
    // ordinary Sylvester determinant (constant^positive_degree) is sound.
    if degrees == (0, 0) {
        return None;
    }
    for prime in AUXILIARY_PRIMES.into_iter().filter(|&q| q != actual_prime) {
        for evaluation in 0..=MAX_EVALUATION {
            work.modular_probes += 1;
            let mut first_coefficients =
                evaluated_coefficients(first, direction, prime, evaluation);
            let mut second_coefficients =
                evaluated_coefficients(second, direction, prime, evaluation);
            first_coefficients.truncate(degrees.0 + 1);
            second_coefficients.truncate(degrees.1 + 1);
            let matrix = sylvester(&first_coefficients, &second_coefficients);
            let determinant = determinant_mod(&matrix, prime, work);
            if determinant != 0 {
                let witness = ModularResultantWitness {
                    prime,
                    evaluation,
                    direction,
                    generic_degrees: degrees,
                    determinant,
                    matrix: Some(matrix),
                };
                // Fail closed even for internally constructed evidence: this
                // keeps the acceptance boundary identical to external replay.
                if verify_resultant_witness(first, second, &witness).is_ok() {
                    return Some(witness);
                }
            }
        }
    }
    None
}

fn check_membership(
    polynomial: &BiQuartic,
    triangular: &[Vec<BigInt>],
    exponents: &[u32],
    prime: u64,
    work: &mut StageTwoWork,
) -> Result<(), String> {
    if triangular.len() != COEFFICIENTS || exponents.len() != COEFFICIENTS {
        return Err("stage-two module has the wrong dimension".into());
    }
    work.membership_reductions += 1;
    let mut remainder = polynomial.coefficients.to_vec();
    let mut coordinates = vec![BigInt::zero(); COEFFICIENTS];
    for pivot in (0..COEFFICIENTS).rev() {
        let coefficient = remainder[pivot].clone();
        coordinates[pivot] = coefficient.clone();
        if coefficient.is_zero() {
            continue;
        }
        work.membership_row_updates += 1;
        for column in 0..=pivot {
            remainder[column] -= &coefficient * &triangular[pivot][column];
        }
    }
    if remainder.iter().any(|value| !value.is_zero()) {
        return Err("stage-two triangular membership reduction left a remainder".into());
    }
    let modulus = BigInt::from(prime);
    for (coordinate, &exponent) in coordinates.iter().zip(exponents) {
        work.divisibility_tests += 1;
        if !(coordinate % modulus.pow(exponent)).is_zero() {
            return Err("polynomial is outside the asserted grade-(4,4) slice of (p,F)^2".into());
        }
    }
    Ok(())
}

fn checked_candidate(
    row: &[BigInt],
    height: u64,
    prime: u64,
    triangular: &[Vec<BigInt>],
    exponents: &[u32],
    work: &mut StageTwoWork,
) -> Result<(BigInt, Option<BiQuartic>), String> {
    if row.len() != COEFFICIENTS {
        return Err("stage-two reduced row has the wrong dimension".into());
    }
    let weight = BigInt::from(height).pow(8);
    let norm: BigInt = row.iter().map(|value| value.abs()).sum();
    if row.iter().all(Zero::is_zero) || norm >= BigInt::from(prime).pow(2) {
        return Ok((norm, None));
    }
    let mut coefficients: [BigInt; COEFFICIENTS] = std::array::from_fn(|_| BigInt::zero());
    for (coefficient, value) in coefficients.iter_mut().zip(row) {
        if !(value % &weight).is_zero() {
            return Err("stage-two row lost its exact H^8 scale".into());
        }
        *coefficient = value / &weight;
    }
    let polynomial = BiQuartic { coefficients };
    check_membership(&polynomial, triangular, exponents, prime, work)?;
    Ok((norm, Some(polynomial)))
}

fn fraction_monomials(fraction: Fraction, work: &mut StageTwoWork) -> [BigInt; 5] {
    let numerator = BigInt::from(fraction.numerator);
    let denominator = BigInt::from(fraction.denominator);
    let mut result: [BigInt; 5] = std::array::from_fn(|_| BigInt::zero());
    for (degree, value) in result.iter_mut().enumerate() {
        work.integer_multiplications += 1;
        *value = numerator.pow(degree as u32) * denominator.pow((GRADE - degree) as u32);
    }
    result
}

fn evaluate_quartic(
    polynomial: &BiQuartic,
    first: &[BigInt; 5],
    second: &[BigInt; 5],
    work: &mut StageTwoWork,
) -> BigInt {
    work.polynomial_evaluations += 1;
    let mut result = BigInt::zero();
    for i in 0..=GRADE {
        for j in 0..=GRADE {
            if !polynomial.coefficients[5 * i + j].is_zero() {
                work.integer_multiplications += 2;
                result += &polynomial.coefficients[5 * i + j] * &first[i] * &second[j];
            }
        }
    }
    result
}

fn evaluate_source_mod(
    coefficients: &[BigInt; MONOMIALS],
    first: &[BigInt; 5],
    second: &[BigInt; 5],
    prime: u64,
    work: &mut StageTwoWork,
) -> bool {
    let mut value = BigInt::zero();
    for i in 0..3 {
        for j in 0..3 {
            if !coefficients[3 * i + j].is_zero() {
                work.integer_multiplications += 2;
                value += &coefficients[3 * i + j] * &first[2 * i] * &second[2 * j];
            }
        }
    }
    (value % BigInt::from(prime)).is_zero()
}

type ExtractedPairs = (Option<Vec<Point>>, Vec<Vec<Point>>);

fn extract_grid(
    curve: &Curve,
    base: &FactorBase,
    target: Point,
    source: &[BigInt; MONOMIALS],
    certificates: &[BiQuartic],
    work: &mut StageTwoWork,
) -> Result<ExtractedPairs, String> {
    let fractions = RationalHeight::new(base.modulus, base.height)?
        .fractions(&mut work.extraction_arithmetic)?;
    let monomials: Vec<_> = fractions
        .iter()
        .map(|(_, fraction)| fraction_monomials(*fraction, work))
        .collect();
    let mut points = BTreeMap::<u64, Vec<Point>>::new();
    for leaf in &base.points {
        let Point::Affine { x, .. } = leaf.point else {
            continue;
        };
        points.entry(x).or_default().push(leaf.point);
    }
    let mut recovered = Vec::new();
    for (i, (first_x, _)) in fractions.iter().enumerate() {
        for (j, (second_x, _)) in fractions.iter().enumerate() {
            work.grid_pairs += 1;
            if certificates.iter().any(|polynomial| {
                !evaluate_quartic(polynomial, &monomials[i], &monomials[j], work).is_zero()
            }) {
                continue;
            }
            work.certificate_grid_survivors += 1;
            work.modular_equation_tests += 1;
            if !evaluate_source_mod(source, &monomials[i], &monomials[j], base.modulus, work) {
                continue;
            }
            work.modular_equation_survivors += 1;
            if let (Some(first_points), Some(second_points)) =
                (points.get(first_x), points.get(second_x))
            {
                for &first in first_points {
                    for &second in second_points {
                        work.point_pair_checks += 1;
                        if curve.add(first, second) == target {
                            recovered.push(vec![first, second]);
                        }
                    }
                }
            }
        }
    }
    Ok((recovered.first().cloned(), recovered))
}

fn validate_inputs(
    curve: &Curve,
    a: u64,
    b: u64,
    base: &FactorBase,
    target: Point,
    work: &mut StageTwoWork,
) -> Result<Option<u64>, String> {
    let prime = curve.field_modulus();
    let rebuilt_curve = Curve::new(prime, a, b, curve.order(), curve.generator())?;
    if rebuilt_curve != *curve {
        return Err("stage-two coefficients do not describe the supplied curve".into());
    }
    if base.modulus != prime || !matches!(base.height, 1 | 2) {
        return Err("stage-two factor base is outside the preregistered H=1,2 scope".into());
    }
    let rebuilt = factor_base::build(curve, a, b, base.height, &mut work.validation_arithmetic)?;
    if rebuilt != *base {
        return Err("stage-two factor base failed exact reconstruction".into());
    }
    match target {
        Point::Infinity => Ok(None),
        Point::Affine { x, y } => {
            curve.point(x, y)?;
            Ok(Some(x))
        }
    }
}

fn target_infinity_report(base: &FactorBase, work: StageTwoWork) -> Result<StageTwoReport, String> {
    let raw_fraction_count = RationalHeight::new(base.modulus, base.height)?
        .fractions(&mut ArithmeticStats::default())?
        .len();
    Ok(StageTwoReport {
        status: StageTwoStatus::TargetInfinity,
        lll_complete: false,
        transform_verified: false,
        lll_reduced: false,
        pair_search_complete: false,
        input_basis: Vec::new(),
        reduced_basis: Vec::new(),
        transformation: Vec::new(),
        source_coefficients: std::array::from_fn(|_| BigInt::zero()),
        triangular_basis: Vec::new(),
        scaled_module_basis: Vec::new(),
        module_exponents: Vec::new(),
        module_triangular_verified: false,
        module_containments_verified: false,
        candidate_weighted_l1_norms: Vec::new(),
        certified_polynomials: Vec::new(),
        tested_pairs: Vec::new(),
        finite_pair: None,
        first_witness: None,
        recovered_relations: Vec::new(),
        verified_relations: 0,
        raw_fraction_count,
        lll_work: LllWork::default(),
        module_work: PowerModuleWork::default(),
        work,
    })
}

fn test_pairs(
    certificates: &[BiQuartic],
    actual_prime: u64,
    max_pair_tests: usize,
    work: &mut StageTwoWork,
) -> (Vec<PairCertificate>, Option<(usize, usize)>, bool) {
    let possible = certificates
        .len()
        .saturating_mul(certificates.len().saturating_sub(1))
        / 2;
    let mut tested = Vec::new();
    let mut selected = None;
    'outer: for first in 0..certificates.len() {
        for second in first + 1..certificates.len() {
            if tested.len() == max_pair_tests {
                break 'outer;
            }
            work.pair_tests += 1;
            let first_projection = modular_witness(
                &certificates[first],
                &certificates[second],
                ProjectionDirection::EliminateFirst,
                actual_prime,
                work,
            );
            let second_projection = modular_witness(
                &certificates[first],
                &certificates[second],
                ProjectionDirection::EliminateSecond,
                actual_prime,
                work,
            );
            let pair = PairCertificate {
                first,
                second,
                first_projection,
                second_projection,
            };
            if selected.is_none() && pair.has_both_witnesses() {
                selected = Some((first, second));
            }
            tested.push(pair);
            if selected.is_some() {
                break 'outer;
            }
        }
    }
    let complete = tested.len() == possible;
    (tested, selected, complete)
}

#[allow(clippy::too_many_arguments)]
fn finish_report(
    curve: &Curve,
    base: &FactorBase,
    target: Point,
    source: [BigInt; MONOMIALS],
    module: power_module::PowerModuleReport,
    input_basis: Vec<Vec<BigInt>>,
    reduced_basis: Vec<Vec<BigInt>>,
    transformation: Vec<Vec<BigInt>>,
    lll_complete: bool,
    transform_verified: bool,
    lll_reduced: bool,
    lll_work: LllWork,
    norms: Vec<BigInt>,
    certificates: Vec<BiQuartic>,
    max_pair_tests: usize,
    mut work: StageTwoWork,
) -> Result<StageTwoReport, String> {
    let (tested_pairs, finite_pair, pair_search_complete) =
        test_pairs(&certificates, base.modulus, max_pair_tests, &mut work);
    let (status, first_witness, recovered_relations) = if certificates.is_empty() {
        (StageTwoStatus::NoCertifiedPolynomial, None, Vec::new())
    } else if certificates.len() < 2 {
        (StageTwoStatus::TooFewCertificates, None, Vec::new())
    } else if finite_pair.is_none() {
        (StageTwoStatus::NoFinitePairWitnessFound, None, Vec::new())
    } else {
        let (first, recovered) =
            extract_grid(curve, base, target, &source, &certificates, &mut work)?;
        let status = if recovered.is_empty() {
            StageTwoStatus::ExhaustedBoundedGrid
        } else {
            StageTwoStatus::ExtractedRelation
        };
        (status, first, recovered)
    };
    let raw_fraction_count = RationalHeight::new(base.modulus, base.height)?
        .fractions(&mut ArithmeticStats::default())?
        .len();
    work.exported_integer_entries = (input_basis.len() * COEFFICIENTS
        + reduced_basis.len() * COEFFICIENTS
        + transformation.iter().map(Vec::len).sum::<usize>()
        + certificates.len() * COEFFICIENTS) as u64;
    work.copied_integer_entries =
        work.exported_integer_entries + module.work.copied_integer_entries;
    work.stored_integer_entries =
        work.exported_integer_entries + module.work.stored_integer_entries;
    Ok(StageTwoReport {
        status,
        lll_complete,
        transform_verified,
        lll_reduced,
        pair_search_complete,
        input_basis,
        reduced_basis,
        transformation,
        source_coefficients: source,
        triangular_basis: module.triangular_basis,
        scaled_module_basis: module.scaled_basis,
        module_exponents: module.exponents,
        module_triangular_verified: module.triangular_verified,
        module_containments_verified: module.all_containments_verified,
        candidate_weighted_l1_norms: norms,
        certified_polynomials: certificates,
        tested_pairs,
        finite_pair,
        first_witness,
        verified_relations: recovered_relations.len() as u64,
        recovered_relations,
        raw_fraction_count,
        lll_work,
        module_work: module.work,
        work,
    })
}

pub fn solve_stage_two(
    curve: &Curve,
    a: u64,
    b: u64,
    base: &FactorBase,
    target: Point,
    max_lll_steps: u64,
    max_pair_tests: usize,
) -> Result<StageTwoReport, String> {
    if max_lll_steps > MAX_LLL_STEPS || max_pair_tests > MAX_PAIR_TESTS {
        return Err("stage-two work cap exceeds the preregistered bound".into());
    }
    let mut work = StageTwoWork::default();
    let Some(target_x) = validate_inputs(curve, a, b, base, target, &mut work)? else {
        return target_infinity_report(base, work);
    };
    let module = power_module::audit_power_module(curve, a, b, target, 2)?;
    let source = cleared_s3(base.modulus, a, b, target_x)?.coefficients;
    if source != module.source_coefficients {
        return Err("stage-two source disagrees with its module audit".into());
    }
    let weight = BigInt::from(base.height).pow(8);
    let input_basis: Vec<_> = module
        .scaled_basis
        .iter()
        .map(|row| row.iter().map(|value| value * &weight).collect())
        .collect();
    let reduced = lll::reduce(&input_basis, max_lll_steps)?;
    lll::verify_transform(&input_basis, &reduced)?;
    work.transform_verifications += 1;
    let lll_reduced = lll::is_reduced(&reduced.basis)?;
    work.reduced_basis_verifications += 1;
    let mut norms = Vec::with_capacity(reduced.basis.len());
    let mut certificates = Vec::new();
    for row in &reduced.basis {
        let (norm, polynomial) = checked_candidate(
            row,
            base.height,
            base.modulus,
            &module.triangular_basis,
            &module.exponents,
            &mut work,
        )?;
        norms.push(norm);
        if let Some(polynomial) = polynomial {
            certificates.push(polynomial);
        }
    }
    finish_report(
        curve,
        base,
        target,
        source,
        module,
        input_basis,
        reduced.basis,
        reduced.transform,
        reduced.complete,
        true,
        lll_reduced,
        reduced.work,
        norms,
        certificates,
        max_pair_tests,
        work,
    )
}

/// Verify an externally supplied pair.  This is intentionally separate from
/// the reduced-basis search and is used to replay known unit certificates.
pub fn verify_stage_two_pair(
    curve: &Curve,
    a: u64,
    b: u64,
    base: &FactorBase,
    target: Point,
    polynomials: &[BiQuartic; 2],
    max_pair_tests: usize,
) -> Result<StageTwoReport, String> {
    if max_pair_tests > MAX_PAIR_TESTS {
        return Err("stage-two pair cap exceeds the preregistered bound".into());
    }
    let mut work = StageTwoWork::default();
    let Some(target_x) = validate_inputs(curve, a, b, base, target, &mut work)? else {
        return target_infinity_report(base, work);
    };
    let module = power_module::audit_power_module(curve, a, b, target, 2)?;
    let source = cleared_s3(base.modulus, a, b, target_x)?.coefficients;
    if source != module.source_coefficients {
        return Err("stage-two source disagrees with its module audit".into());
    }
    let weight = BigInt::from(base.height).pow(8);
    let bound = BigInt::from(base.modulus).pow(2);
    let mut norms = Vec::new();
    for polynomial in polynomials {
        if polynomial.coefficients.iter().all(Zero::is_zero) {
            return Err("supplied stage-two certificate is zero".into());
        }
        check_membership(
            polynomial,
            &module.triangular_basis,
            &module.exponents,
            base.modulus,
            &mut work,
        )?;
        let l1: BigInt = polynomial
            .coefficients
            .iter()
            .map(|value| value.abs())
            .sum();
        let norm = &weight * l1;
        if norm >= bound {
            return Err("supplied stage-two certificate fails strict H^8 l1 < p^2".into());
        }
        norms.push(norm);
    }
    finish_report(
        curve,
        base,
        target,
        source,
        module,
        Vec::new(),
        Vec::new(),
        Vec::new(),
        false,
        false,
        false,
        LllWork::default(),
        norms,
        polynomials.to_vec(),
        max_pair_tests,
        work,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn polynomial(terms: &[(usize, usize, i64)]) -> BiQuartic {
        let mut coefficients = std::array::from_fn(|_| BigInt::zero());
        for &(first, second, coefficient) in terms {
            coefficients[5 * first + second] = BigInt::from(coefficient);
        }
        BiQuartic { coefficients }
    }

    #[test]
    fn zero_by_zero_projection_is_not_a_witness() {
        let zero = polynomial(&[]);
        let constant = polynomial(&[(0, 0, 1)]);
        let mut work = StageTwoWork::default();
        assert!(modular_witness(
            &zero,
            &constant,
            ProjectionDirection::EliminateFirst,
            101,
            &mut work,
        )
        .is_none());
    }

    #[test]
    fn one_constant_eliminated_degree_has_a_sound_sylvester_witness() {
        let constant = polynomial(&[(0, 0, 2)]);
        let linear = polynomial(&[(1, 0, 1), (0, 1, 1)]);
        let mut work = StageTwoWork::default();
        let witness = modular_witness(
            &constant,
            &linear,
            ProjectionDirection::EliminateFirst,
            101,
            &mut work,
        )
        .unwrap();
        assert_eq!(witness.generic_degrees, (0, 1));
        verify_resultant_witness(&constant, &linear, &witness).unwrap();
    }

    #[test]
    fn later_auxiliary_prime_recovers_content_lost_modulo_97() {
        // Res_x(x, x+97y)=97y: every probe vanishes modulo 97, but not modulo 103.
        let first = polynomial(&[(1, 0, 1)]);
        let second = polynomial(&[(1, 0, 1), (0, 1, 97)]);
        let witness = modular_witness(
            &first,
            &second,
            ProjectionDirection::EliminateFirst,
            101,
            &mut StageTwoWork::default(),
        )
        .unwrap();
        assert_eq!(witness.prime, 103);
        assert!(witness.evaluation > 0);
    }

    #[test]
    fn replay_rejects_tampered_resultant_evidence() {
        let first = polynomial(&[(1, 0, 1)]);
        let second = polynomial(&[(1, 0, 1), (0, 1, 1)]);
        let witness = modular_witness(
            &first,
            &second,
            ProjectionDirection::EliminateFirst,
            101,
            &mut StageTwoWork::default(),
        )
        .unwrap();
        let mut tampered = witness.clone();
        tampered.determinant = (tampered.determinant + 1) % tampered.prime;
        assert!(verify_resultant_witness(&first, &second, &tampered).is_err());
        let mut tampered = witness;
        tampered.generic_degrees.1 += 1;
        assert!(verify_resultant_witness(&first, &second, &tampered).is_err());
    }

    #[test]
    fn common_eliminated_factor_produces_no_nonzero_probe() {
        let first = polynomial(&[(1, 0, 1), (1, 1, 1)]);
        let second = polynomial(&[(1, 0, 1), (1, 2, 1)]);
        assert!(modular_witness(
            &first,
            &second,
            ProjectionDirection::EliminateFirst,
            101,
            &mut StageTwoWork::default(),
        )
        .is_none());
    }

    #[test]
    fn partial_lll_on_the_real_stage_two_module_keeps_exact_certificates() {
        let curve = Curve::new(101, 6, 9, 83, Point::Affine { x: 0, y: 3 }).unwrap();
        let base = factor_base::build(&curve, 6, 9, 1, &mut ArithmeticStats::default()).unwrap();
        let target = curve.mul(2, curve.generator());
        let report = solve_stage_two(&curve, 6, 9, &base, target, 8, MAX_PAIR_TESTS).unwrap();
        assert!(!report.lll_complete);
        assert!(report.transform_verified);
        assert!(report.module_triangular_verified && report.module_containments_verified);
        assert_eq!(report.input_basis.len(), COEFFICIENTS);
        assert_eq!(report.reduced_basis.len(), COEFFICIENTS);
        assert_eq!(report.transformation.len(), COEFFICIENTS);
        for pair in &report.tested_pairs {
            if let Some(witness) = &pair.first_projection {
                verify_resultant_witness(
                    &report.certified_polynomials[pair.first],
                    &report.certified_polynomials[pair.second],
                    witness,
                )
                .unwrap();
            }
            if let Some(witness) = &pair.second_projection {
                verify_resultant_witness(
                    &report.certified_polynomials[pair.first],
                    &report.certified_polynomials[pair.second],
                    witness,
                )
                .unwrap();
            }
        }
    }
}

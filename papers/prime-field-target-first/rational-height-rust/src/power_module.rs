//! Exact integral basis audit for the homogeneous component
//! `((p,F)^s)_(2s,2s)`, for the deliberately finite stages `s=1,2,3`.
//!
//! This module constructs an explicit monic triangular F-adic basis and checks
//! both containments against every raw ideal-power generator.  It does not run
//! lattice reduction or assert that a short certificate exists.

use interval_hint_decoder::curve::{Curve, Point};
use num_bigint::BigInt;
use num_traits::{One, Zero};

use crate::norm_solver::{cleared_s3, MONOMIALS};

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct PowerModuleWork {
    pub polynomial_products: u64,
    pub coefficient_products: u64,
    pub coefficient_additions: u64,
    pub elimination_row_updates: u64,
    pub divisibility_tests: u64,
    pub copied_integer_entries: u64,
    pub stored_integer_entries: u64,
    pub peak_integer_bits: u64,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PowerModuleReport {
    pub stage: u32,
    pub grade: usize,
    pub dimension: usize,
    pub raw_rows: usize,
    pub source_coefficients: [BigInt; MONOMIALS],
    pub triangular_basis: Vec<Vec<BigInt>>,
    pub scaled_basis: Vec<Vec<BigInt>>,
    pub exponents: Vec<u32>,
    /// Index in the canonical raw-generator order for each scaled basis row.
    pub raw_generator_index_for_basis: Vec<usize>,
    pub triangular_verified: bool,
    pub all_containments_verified: bool,
    pub determinant_p_valuation: u64,
    /// Prefix sums of the sorted elementary-divisor exponents.  Entry zero is
    /// E_0=0; in particular every supported stage has E_2=1.
    pub cumulative_exponents: Vec<u64>,
    pub work: PowerModuleWork,
}

#[derive(Clone)]
struct HomogeneousPolynomial {
    degree: usize,
    coefficients: Vec<BigInt>,
}

fn index(degree: usize, first: usize, second: usize) -> usize {
    first * (degree + 1) + second
}

fn observe(value: &BigInt, work: &mut PowerModuleWork) {
    work.peak_integer_bits = work.peak_integer_bits.max(value.bits());
}

fn monomial(degree: usize, first: usize, second: usize) -> HomogeneousPolynomial {
    let mut coefficients = vec![BigInt::zero(); (degree + 1) * (degree + 1)];
    coefficients[index(degree, first, second)] = BigInt::one();
    HomogeneousPolynomial {
        degree,
        coefficients,
    }
}

fn multiply(
    left: &HomogeneousPolynomial,
    right: &HomogeneousPolynomial,
    work: &mut PowerModuleWork,
) -> HomogeneousPolynomial {
    work.polynomial_products += 1;
    let degree = left.degree + right.degree;
    let mut coefficients = vec![BigInt::zero(); (degree + 1) * (degree + 1)];
    for i in 0..=left.degree {
        for j in 0..=left.degree {
            let left_value = &left.coefficients[index(left.degree, i, j)];
            if left_value.is_zero() {
                continue;
            }
            for k in 0..=right.degree {
                for l in 0..=right.degree {
                    let right_value = &right.coefficients[index(right.degree, k, l)];
                    if right_value.is_zero() {
                        continue;
                    }
                    work.coefficient_products += 1;
                    let product = left_value * right_value;
                    let destination = index(degree, i + k, j + l);
                    work.coefficient_additions += 1;
                    coefficients[destination] += product;
                    observe(&coefficients[destination], work);
                }
            }
        }
    }
    HomogeneousPolynomial {
        degree,
        coefficients,
    }
}

fn power(
    polynomial: &HomogeneousPolynomial,
    exponent: u32,
    work: &mut PowerModuleWork,
) -> HomogeneousPolynomial {
    let mut result = monomial(0, 0, 0);
    for _ in 0..exponent {
        result = multiply(&result, polynomial, work);
    }
    result
}

fn scale(mut row: Vec<BigInt>, scalar: &BigInt, work: &mut PowerModuleWork) -> Vec<BigInt> {
    for value in &mut row {
        work.coefficient_products += 1;
        *value *= scalar;
        observe(value, work);
    }
    row
}

fn raw_index(stage: u32, ell: u32, first: usize, second: usize) -> usize {
    let preceding: usize = (0..ell)
        .map(|level| {
            let side = 2 * level as usize + 1;
            side * side
        })
        .sum();
    let side = 2 * ell as usize + 1;
    debug_assert!(ell <= stage && first < side && second < side);
    preceding + first * side + second
}

/// Construct and independently check the exact degree-window module.
pub fn audit_power_module(
    curve: &Curve,
    a: u64,
    b: u64,
    target: Point,
    stage: u32,
) -> Result<PowerModuleReport, String> {
    if !(1..=3).contains(&stage) {
        return Err("power-module stage must be in 1..=3".into());
    }
    let prime = curve.field_modulus();
    if prime > u64::from(u32::MAX) {
        return Err("power-module modulus must fit in u32".into());
    }
    let rebuilt = Curve::new(prime, a, b, curve.order(), curve.generator())?;
    if rebuilt != *curve {
        return Err("power-module coefficients do not describe the supplied curve".into());
    }
    let Point::Affine { x, y } = target else {
        return Err("power-module target must be finite".into());
    };
    curve.point(x, y)?;

    let source = cleared_s3(prime, a, b, x)?;
    if source.coefficients[MONOMIALS - 1] != BigInt::one() {
        return Err("power-module source lost its unit U1^2 U2^2 corner".into());
    }
    let source_polynomial = HomogeneousPolynomial {
        degree: 2,
        coefficients: source.coefficients.to_vec(),
    };
    let grade = 2 * stage as usize;
    let dimension = (grade + 1) * (grade + 1);
    let mut work = PowerModuleWork::default();
    for coefficient in &source.coefficients {
        observe(coefficient, &mut work);
    }

    let powers: Vec<_> = (0..=stage)
        .map(|exponent| power(&source_polynomial, exponent, &mut work))
        .collect();

    let mut triangular_basis = Vec::with_capacity(dimension);
    let mut exponents = Vec::with_capacity(dimension);
    let mut basis_raw_indices = Vec::with_capacity(dimension);
    for first in 0..=grade {
        for second in 0..=grade {
            let k = (first / 2).min(second / 2) as u32;
            let ell = stage - k;
            let residual_first = first - 2 * k as usize;
            let residual_second = second - 2 * k as usize;
            if residual_first >= 2 && residual_second >= 2 {
                return Err("power-module F-adic index reduction failed".into());
            }
            let padding_degree = 2 * ell as usize;
            let padded = monomial(padding_degree, residual_first, residual_second);
            let row = multiply(&powers[k as usize], &padded, &mut work);
            if row.degree != grade || row.coefficients.len() != dimension {
                return Err("power-module basis row has the wrong grade".into());
            }
            triangular_basis.push(row.coefficients);
            exponents.push(ell);
            basis_raw_indices.push(raw_index(stage, ell, residual_first, residual_second));
        }
    }

    let triangular_verified = triangular_basis.iter().enumerate().all(|(row_index, row)| {
        row[row_index].is_one() && row[row_index + 1..].iter().all(Zero::is_zero)
    });
    if !triangular_verified {
        return Err("power-module F-adic matrix is not unit lower triangular".into());
    }

    let modulus = BigInt::from(prime);
    let scaled_basis: Vec<_> = triangular_basis
        .iter()
        .zip(&exponents)
        .map(|(row, &ell)| scale(row.clone(), &modulus.pow(ell), &mut work))
        .collect();

    // Enumerate every p^ell F^(s-ell) monomial generator, then expand it in
    // the monic triangular basis by descending leading coordinate.
    let mut raw_rows = 0_usize;
    let mut raw_copies = Vec::new();
    for ell in 0..=stage {
        let polynomial_power = &powers[(stage - ell) as usize];
        let multiplier_degree = 2 * ell as usize;
        let scalar = modulus.pow(ell);
        for first in 0..=multiplier_degree {
            for second in 0..=multiplier_degree {
                let raw = multiply(
                    polynomial_power,
                    &monomial(multiplier_degree, first, second),
                    &mut work,
                );
                let raw = scale(raw.coefficients, &scalar, &mut work);
                let raw_id = raw_index(stage, ell, first, second);
                if raw_id != raw_rows {
                    return Err("power-module raw-generator ordering is inconsistent".into());
                }
                raw_rows += 1;
                raw_copies.push(raw.clone());
                let mut remainder = raw;
                let mut coordinates = vec![BigInt::zero(); dimension];
                for pivot in (0..dimension).rev() {
                    let coefficient = remainder[pivot].clone();
                    coordinates[pivot] = coefficient.clone();
                    if coefficient.is_zero() {
                        continue;
                    }
                    work.elimination_row_updates += 1;
                    for column in 0..=pivot {
                        work.coefficient_products += 1;
                        let product = &coefficient * &triangular_basis[pivot][column];
                        work.coefficient_additions += 1;
                        remainder[column] -= product;
                        observe(&remainder[column], &mut work);
                    }
                }
                if remainder.iter().any(|value| !value.is_zero()) {
                    return Err("power-module triangular reduction left a remainder".into());
                }
                for (coordinate, &basis_exponent) in coordinates.iter().zip(&exponents) {
                    work.divisibility_tests += 1;
                    if !(coordinate % modulus.pow(basis_exponent)).is_zero() {
                        return Err(
                            "raw ideal-power generator is outside the scaled F-adic basis".into(),
                        );
                    }
                }
            }
        }
    }

    // The reverse containment has a particularly strong witness: each scaled
    // basis row is byte-for-byte one canonical raw generator.
    for (basis_row, &raw_id) in scaled_basis.iter().zip(&basis_raw_indices) {
        if raw_copies.get(raw_id) != Some(basis_row) {
            return Err("scaled F-adic basis row lacks its exact raw-generator witness".into());
        }
    }

    let mut sorted_exponents = exponents.clone();
    sorted_exponents.sort_unstable();
    let mut cumulative_exponents = Vec::with_capacity(dimension + 1);
    cumulative_exponents.push(0);
    for exponent in &sorted_exponents {
        let next = cumulative_exponents.last().copied().unwrap_or(0) + u64::from(*exponent);
        cumulative_exponents.push(next);
    }
    if cumulative_exponents.get(2) != Some(&1) {
        return Err("power-module cumulative exponent invariant E_2=1 failed".into());
    }
    let determinant_p_valuation = exponents.iter().map(|&value| u64::from(value)).sum();

    work.copied_integer_entries = (raw_rows * dimension
        + triangular_basis.len() * dimension
        + scaled_basis.len() * dimension) as u64;
    work.stored_integer_entries = (raw_copies.len() * dimension
        + triangular_basis.len() * dimension
        + scaled_basis.len() * dimension) as u64;

    Ok(PowerModuleReport {
        stage,
        grade,
        dimension,
        raw_rows,
        source_coefficients: source.coefficients,
        triangular_basis,
        scaled_basis,
        exponents,
        raw_generator_index_for_basis: basis_raw_indices,
        triangular_verified,
        all_containments_verified: true,
        determinant_p_valuation,
        cumulative_exponents,
        work,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> Curve {
        Curve::new(101, 6, 9, 83, Point::Affine { x: 0, y: 3 }).unwrap()
    }

    #[test]
    fn exact_modules_have_the_declared_dimensions_and_valuations() {
        for (p, a, b, n, generator) in [
            (101, 6, 9, 83, Point::Affine { x: 0, y: 3 }),
            (509, 2, 10, 479, Point::Affine { x: 3, y: 68 }),
            (1009, 4, 10, 1069, Point::Affine { x: 0, y: 162 }),
        ] {
            let curve = Curve::new(p, a, b, n, generator).unwrap();
            for (stage, dimension, valuation) in [(1, 9, 8), (2, 25, 40), (3, 49, 112)] {
                let report = audit_power_module(&curve, a, b, curve.generator(), stage).unwrap();
                assert_eq!(report.dimension, dimension);
                assert_eq!(report.determinant_p_valuation, valuation);
                assert_eq!(report.cumulative_exponents[2], 1);
                assert!(report.triangular_verified && report.all_containments_verified);
                assert_eq!(report.exponents.iter().filter(|&&e| e == 0).count(), 1);
                for ell in 1..=stage {
                    assert_eq!(
                        report.exponents.iter().filter(|&&e| e == ell).count(),
                        8 * ell as usize
                    );
                }
            }
        }
    }

    #[test]
    fn invalid_stage_curve_parameters_and_targets_are_rejected() {
        let curve = fixture();
        for stage in [0, 4] {
            assert!(audit_power_module(&curve, 6, 9, curve.generator(), stage).is_err());
        }
        assert!(audit_power_module(&curve, 7, 9, curve.generator(), 1).is_err());
        assert!(audit_power_module(&curve, 6, 9, Point::Infinity, 1).is_err());
        assert!(audit_power_module(&curve, 6, 9, Point::Affine { x: 101, y: 3 }, 1).is_err());
    }
}

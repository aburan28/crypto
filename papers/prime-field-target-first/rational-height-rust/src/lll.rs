//! Small, exact LLL controls with independently checkable integer transforms.
//!
//! This implementation deliberately recomputes rational Gram--Schmidt data.
//! Its counters name logical operations, not total bit complexity or wall time.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Signed, Zero};

pub const MAX_ROWS: usize = 32;
pub const MAX_COLUMNS: usize = 64;
pub const MAX_STEPS: u64 = 100_000;

#[derive(Clone, Debug, Default)]
pub struct LllWork {
    /// Complete LLL main passes, each containing at most MAX_ROWS reductions.
    pub steps: u64,
    pub swaps: u64,
    pub size_reductions: u64,
    pub gram_schmidt_recomputations: u64,
    /// Exact rational vector dot products.
    pub dot_products: u64,
    /// Largest observed integer coefficient or stored rational numerator /
    /// denominator. Hidden bigint-library normalization temporaries are excluded.
    pub peak_integer_bits: u64,
}

#[derive(Clone, Debug)]
pub struct LllReport {
    pub basis: Vec<Vec<BigInt>>,
    /// Row transformation: basis = transform * input.
    pub transform: Vec<Vec<BigInt>>,
    /// False means the work cap ended a valid sequence of lattice operations.
    pub complete: bool,
    pub work: LllWork,
}

struct GramSchmidt {
    mu: Vec<Vec<BigRational>>,
    norms: Vec<BigRational>,
}

fn dimensions(basis: &[Vec<BigInt>]) -> Result<(usize, usize), String> {
    let rows = basis.len();
    if rows == 0 || rows > MAX_ROWS {
        return Err(format!("LLL input must have between 1 and {MAX_ROWS} rows"));
    }
    let columns = basis[0].len();
    if columns == 0 || columns > MAX_COLUMNS || rows > columns {
        return Err("LLL input must have at most 64 columns and no more rows than columns".into());
    }
    if basis.iter().any(|row| row.len() != columns) {
        return Err("LLL input rows must have equal lengths".into());
    }
    Ok((rows, columns))
}

fn observe_integer(value: &BigInt, work: &mut LllWork) {
    work.peak_integer_bits = work.peak_integer_bits.max(value.bits());
}

fn observe_rational(value: &BigRational, work: &mut LllWork) {
    observe_integer(value.numer(), work);
    observe_integer(value.denom(), work);
}

fn rational_dot(left: &[BigRational], right: &[BigRational], work: &mut LllWork) -> BigRational {
    work.dot_products += 1;
    let mut sum = BigRational::zero();
    for (a, b) in left.iter().zip(right) {
        let product = a * b;
        observe_rational(&product, work);
        sum += product;
        observe_rational(&sum, work);
    }
    sum
}

fn gram_schmidt(basis: &[Vec<BigInt>], work: &mut LllWork) -> Result<GramSchmidt, String> {
    let (rows, _) = dimensions(basis)?;
    work.gram_schmidt_recomputations += 1;
    let mut mu = vec![vec![BigRational::zero(); rows]; rows];
    let mut norms = Vec::<BigRational>::with_capacity(rows);
    let mut orthogonal = Vec::<Vec<BigRational>>::with_capacity(rows);
    for (i, row) in basis.iter().enumerate() {
        for coefficient in row {
            observe_integer(coefficient, work);
        }
        let original: Vec<_> = row.iter().cloned().map(BigRational::from_integer).collect();
        let mut current = original.clone();
        for j in 0..i {
            let inner = rational_dot(&original, &orthogonal[j], work);
            mu[i][j] = inner / &norms[j];
            observe_rational(&mu[i][j], work);
            for (coordinate, orthogonal_coordinate) in current.iter_mut().zip(&orthogonal[j]) {
                let projection = &mu[i][j] * orthogonal_coordinate;
                observe_rational(&projection, work);
                *coordinate -= projection;
                observe_rational(coordinate, work);
            }
        }
        let norm = rational_dot(&current, &current, work);
        if norm <= BigRational::zero() {
            return Err("LLL input rows must be linearly independent".into());
        }
        norms.push(norm);
        orthogonal.push(current);
    }
    Ok(GramSchmidt { mu, norms })
}

/// Nearest integer, breaking exact half ties toward zero.
fn nearest_integer(value: &BigRational) -> BigInt {
    let mut quotient = value.numer() / value.denom();
    let remainder = value.numer() % value.denom();
    if remainder.abs() * 2_u8 > *value.denom() {
        if value.is_negative() {
            quotient -= 1;
        } else {
            quotient += 1;
        }
    }
    quotient
}

fn subtract_multiple(
    matrix: &mut [Vec<BigInt>],
    target: usize,
    source: usize,
    multiple: &BigInt,
    work: &mut LllWork,
) {
    let source_row = matrix[source].clone();
    for (value, source_value) in matrix[target].iter_mut().zip(source_row) {
        let product = multiple * source_value;
        observe_integer(&product, work);
        *value -= product;
        observe_integer(value, work);
    }
}

/// LLL with delta = 3/4 and exact rational Gram--Schmidt arithmetic.
///
/// A zero budget returns the original valid basis and an incomplete report
/// (except a single-row basis, which is already reduced). Every size reduction
/// and swap is performed on the integer transformation matrix as well.
pub fn reduce(input: &[Vec<BigInt>], max_steps: u64) -> Result<LllReport, String> {
    let (rows, _) = dimensions(input)?;
    if max_steps > MAX_STEPS {
        return Err("LLL main-pass budget exceeds 100000".into());
    }
    let mut basis = input.to_vec();
    let mut transform = vec![vec![BigInt::zero(); rows]; rows];
    for (i, row) in transform.iter_mut().enumerate() {
        row[i] = BigInt::one();
    }
    let mut work = LllWork::default();
    observe_integer(&BigInt::one(), &mut work);
    let mut gs = gram_schmidt(&basis, &mut work)?;
    let delta = BigRational::new(BigInt::from(3_u8), BigInt::from(4_u8));
    let mut k = 1;
    while k < rows && work.steps < max_steps {
        work.steps += 1;
        for j in (0..k).rev() {
            let multiple = nearest_integer(&gs.mu[k][j]);
            if !multiple.is_zero() {
                observe_integer(&multiple, &mut work);
                subtract_multiple(&mut basis, k, j, &multiple, &mut work);
                subtract_multiple(&mut transform, k, j, &multiple, &mut work);
                work.size_reductions += 1;
                gs = gram_schmidt(&basis, &mut work)?;
            }
        }
        let adjacent = &gs.mu[k][k - 1];
        let right = (&delta - adjacent * adjacent) * &gs.norms[k - 1];
        observe_rational(&right, &mut work);
        if gs.norms[k] >= right {
            k += 1;
        } else {
            basis.swap(k, k - 1);
            transform.swap(k, k - 1);
            work.swaps += 1;
            gs = gram_schmidt(&basis, &mut work)?;
            k = (k - 1).max(1);
        }
    }
    Ok(LllReport {
        basis,
        transform,
        complete: k == rows,
        work,
    })
}

/// Independently test the exact size and Lovasz inequalities.
///
/// Its verification arithmetic is not included in a previous report's work.
pub fn is_reduced(basis: &[Vec<BigInt>]) -> Result<bool, String> {
    let gs = gram_schmidt(basis, &mut LllWork::default())?;
    let half = BigRational::new(BigInt::one(), BigInt::from(2_u8));
    let delta = BigRational::new(BigInt::from(3_u8), BigInt::from(4_u8));
    for i in 0..basis.len() {
        for coefficient in gs.mu[i].iter().take(i) {
            if coefficient.abs() > half {
                return Ok(false);
            }
        }
        if i > 0 {
            let adjacent = &gs.mu[i][i - 1];
            if gs.norms[i] < (&delta - adjacent * adjacent) * &gs.norms[i - 1] {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Fraction-free determinant with exact division and row pivoting.
fn determinant(matrix: &[Vec<BigInt>]) -> Result<BigInt, String> {
    let n = matrix.len();
    if n == 0 || matrix.iter().any(|row| row.len() != n) {
        return Err("determinant input must be nonempty and square".into());
    }
    if n == 1 {
        return Ok(matrix[0][0].clone());
    }
    let mut current = matrix.to_vec();
    let mut previous = BigInt::one();
    let mut sign = BigInt::one();
    for k in 0..n - 1 {
        if current[k][k].is_zero() {
            let Some(pivot_row) = (k + 1..n).find(|&i| !current[i][k].is_zero()) else {
                return Ok(BigInt::zero());
            };
            current.swap(k, pivot_row);
            sign = -sign;
        }
        let pivot = current[k][k].clone();
        let pivot_row = current[k].clone();
        for row in current.iter_mut().skip(k + 1) {
            let pivot_column = row[k].clone();
            for j in k + 1..n {
                let numerator = &row[j] * &pivot - &pivot_column * &pivot_row[j];
                if &numerator % &previous != BigInt::zero() {
                    return Err("fraction-free determinant lost exact divisibility".into());
                }
                row[j] = numerator / &previous;
            }
            row[k] = BigInt::zero();
        }
        previous = pivot;
    }
    Ok(sign * &current[n - 1][n - 1])
}

/// Independently verify lattice equality, not merely containment.
///
/// Checks U*input=basis and det(U)=+1 or -1. The `complete` flag is separate;
/// callers can certify it using `is_reduced`. This verification work is not
/// included in the reduction report's logical counters.
pub fn verify_transform(input: &[Vec<BigInt>], report: &LllReport) -> Result<(), String> {
    let (rows, columns) = dimensions(input)?;
    gram_schmidt(input, &mut LllWork::default())?;
    if report.basis.len() != rows
        || report.basis.iter().any(|row| row.len() != columns)
        || report.transform.len() != rows
        || report.transform.iter().any(|row| row.len() != rows)
    {
        return Err("LLL report dimensions differ from its input".into());
    }
    if determinant(&report.transform)?.abs() != BigInt::one() {
        return Err("LLL transform must be unimodular".into());
    }
    for (i, row) in report.basis.iter().enumerate() {
        for (column, value) in row.iter().enumerate() {
            let mut reconstructed = BigInt::zero();
            for (coefficient, source) in report.transform[i].iter().zip(input) {
                reconstructed += coefficient * &source[column];
            }
            if &reconstructed != value {
                return Err("LLL report fails its exact integer transform identity".into());
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn matrix(rows: &[&[i64]]) -> Vec<Vec<BigInt>> {
        rows.iter()
            .map(|row| row.iter().copied().map(BigInt::from).collect())
            .collect()
    }

    #[test]
    fn exact_reduction_preserves_the_lattice_and_known_short_vector() {
        let input = matrix(&[&[105, 821], &[37, 289]]);
        let report = reduce(&input, 10_000).unwrap();
        assert!(report.complete);
        assert!(is_reduced(&report.basis).unwrap());
        verify_transform(&input, &report).unwrap();
        let shortest_norm: BigInt = report.basis[0].iter().map(|x| x * x).sum();
        assert_eq!(shortest_norm, BigInt::from(26));
        assert!(report.work.swaps > 0);
        assert!(report.work.size_reductions > 0);
        assert!(report.work.gram_schmidt_recomputations > 1);
    }

    #[test]
    fn rational_reduction_handles_rectangular_and_nonorthogonal_inputs() {
        for input in [
            matrix(&[&[1, 1, 1], &[-1, 0, 2], &[3, 5, 6]]),
            matrix(&[&[1, 0, 0, 0], &[100, 1, 0, 0], &[77, 43, 1, 0]]),
            matrix(&[&[2, 0], &[0, 3]]),
        ] {
            let report = reduce(&input, 10_000).unwrap();
            assert!(report.complete);
            assert!(is_reduced(&report.basis).unwrap());
            verify_transform(&input, &report).unwrap();
        }
    }

    #[test]
    fn twenty_five_row_triangular_basis_reduces_with_exact_transform() {
        let rows = 25_usize;
        let mut input = vec![vec![BigInt::zero(); rows]; rows];
        for (i, row) in input.iter_mut().enumerate() {
            row[i] = BigInt::one();
            for (j, coordinate) in row.iter_mut().take(i).enumerate() {
                *coordinate = BigInt::from(((7 * i + 3 * j) % 9) as i64 - 4);
            }
        }

        let report = reduce(&input, 32).unwrap();
        assert!(report.complete);
        assert_eq!(report.work.steps, 24);
        assert!(report.work.size_reductions > rows as u64);
        assert!(is_reduced(&report.basis).unwrap());
        verify_transform(&input, &report).unwrap();
        let mut identity = vec![vec![BigInt::zero(); rows]; rows];
        for (i, row) in identity.iter_mut().enumerate() {
            row[i] = BigInt::one();
        }
        assert_eq!(report.basis, identity);
        assert_ne!(report.transform, identity);
    }

    #[test]
    fn budget_exhaustion_retains_valid_partial_integer_transforms() {
        let input = matrix(&[&[100, 1], &[1, 0]]);
        let zero = reduce(&input, 0).unwrap();
        assert!(!zero.complete);
        assert_eq!(zero.basis, input);
        assert_eq!(zero.work.steps, 0);
        verify_transform(&input, &zero).unwrap();

        let partial = reduce(&input, 1).unwrap();
        assert!(!partial.complete);
        assert_eq!(partial.work.steps, 1);
        assert_eq!(partial.work.swaps, 1);
        verify_transform(&input, &partial).unwrap();
        assert!(!is_reduced(&partial.basis).unwrap());
        let singleton = reduce(&matrix(&[&[7, 11]]), 0).unwrap();
        assert!(singleton.complete);
        assert!(is_reduced(&singleton.basis).unwrap());
    }

    #[test]
    fn arbitrary_precision_cancellation_survives_a_partial_reduction_and_swap() {
        let large = BigInt::one() << 256_usize;
        let input = vec![
            vec![large.clone(), BigInt::one()],
            vec![&large + 1_u8, BigInt::one()],
        ];
        let report = reduce(&input, 1).unwrap();
        assert!(!report.complete);
        assert_eq!(report.work.steps, 1);
        assert_eq!(report.work.size_reductions, 1);
        assert_eq!(report.work.swaps, 1);
        assert_eq!(
            report.basis,
            vec![
                vec![BigInt::one(), BigInt::zero()],
                vec![large, BigInt::one()],
            ]
        );
        assert!(report.work.peak_integer_bits >= 513);
        verify_transform(&input, &report).unwrap();
    }

    #[test]
    fn verification_rejects_containment_and_forged_transform_claims() {
        let input = matrix(&[&[1, 0], &[0, 1]]);
        let mut report = reduce(&input, 10).unwrap();
        report.basis[0][0] += 1;
        assert!(verify_transform(&input, &report).is_err());

        let containment = LllReport {
            basis: matrix(&[&[2, 0], &[0, 2]]),
            transform: matrix(&[&[2, 0], &[0, 2]]),
            complete: false,
            work: LllWork::default(),
        };
        assert!(verify_transform(&input, &containment).is_err());
    }

    #[test]
    fn invalid_and_dependent_inputs_fail_closed() {
        for input in [
            Vec::new(),
            vec![Vec::new()],
            matrix(&[&[1, 2], &[3]]),
            matrix(&[&[1, 2], &[2, 4]]),
            matrix(&[&[0, 0]]),
            matrix(&[&[1], &[2]]),
        ] {
            assert!(reduce(&input, 100).is_err());
            assert!(is_reduced(&input).is_err());
        }
        assert!(reduce(&matrix(&[&[1, 0], &[0, 1]]), MAX_STEPS + 1).is_err());

        let too_many_rows = vec![vec![BigInt::zero(); MAX_ROWS + 1]; MAX_ROWS + 1];
        assert_eq!(
            reduce(&too_many_rows, 0).unwrap_err(),
            format!("LLL input must have between 1 and {MAX_ROWS} rows")
        );
        let too_many_columns = vec![vec![BigInt::zero(); MAX_COLUMNS + 1]];
        assert_eq!(
            reduce(&too_many_columns, 0).unwrap_err(),
            format!(
                "LLL input must have at most {MAX_COLUMNS} columns and no more rows than columns"
            )
        );
    }

    #[test]
    fn nearest_integer_and_pivoted_determinant_are_exact() {
        for (numerator, denominator, expected) in [
            (1, 2, 0),
            (-1, 2, 0),
            (3, 2, 1),
            (-3, 2, -1),
            (8, 3, 3),
            (-8, 3, -3),
        ] {
            assert_eq!(
                nearest_integer(&BigRational::new(numerator.into(), denominator.into())),
                BigInt::from(expected)
            );
        }
        assert_eq!(
            determinant(&matrix(&[&[0, 1, 0], &[0, 0, 1], &[1, 0, 0]])).unwrap(),
            BigInt::one()
        );
        assert_eq!(
            determinant(&matrix(&[&[0, 1, 0], &[1, 0, 0], &[0, 0, 1]])).unwrap(),
            BigInt::from(-1)
        );
        assert_eq!(
            determinant(&matrix(&[&[1, 2], &[2, 4]])).unwrap(),
            BigInt::zero()
        );
        // The second pivot needs a row exchange after a nonunit first pivot.
        assert_eq!(
            determinant(&matrix(&[&[2, 1, 0], &[4, 2, 1], &[1, 0, 1]])).unwrap(),
            BigInt::one()
        );
    }
}

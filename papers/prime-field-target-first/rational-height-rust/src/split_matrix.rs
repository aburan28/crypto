//! Exact finite elimination of an affine two-S3 split.
//!
//! This is a multihomogeneous Sylvester/Macaulay slice, not a root solver.
//! The intermediate-positive columns come first, so their pivot count and
//! the remaining leaf-only rank are visible independently.

use interval_hint_decoder::curve::{Curve, Point};
use num_bigint::BigInt;

pub const ROWS: usize = 240;
pub const LEAF_COLUMNS: usize = 125;
pub const INTERMEDIATE_COLUMNS: usize = 375;
pub const COLUMNS: usize = 500;
pub const SMALL_ROWS: usize = 12;
pub const SMALL_LEAF_COLUMNS: usize = 27;
pub const SMALL_COLUMNS: usize = 81;

#[derive(Clone, Debug, Default)]
pub struct SplitMatrixWork {
    pub modular_multiplications: u64,
    pub modular_additions: u64,
    pub modular_subtractions: u64,
    pub pivot_inversions: u64,
    pub row_swaps: u64,
    pub row_scalings: u64,
    pub row_eliminations: u64,
    pub coefficient_scans: u64,
    pub polynomial_products: u64,
    pub certificate_checks: u64,
    /// Named storage only; allocator metadata and helper temporaries excluded.
    pub matrix_field_elements: u64,
    pub reduced_matrix_field_elements: u64,
    pub transform_field_elements: u64,
    pub copied_row_field_elements: u64,
    pub exported_field_elements: u64,
}

#[derive(Clone, Debug)]
pub struct SplitMatrixReport {
    pub row_count: usize,
    pub column_count: usize,
    pub intermediate_columns: usize,
    pub leaf_columns: usize,
    pub rank: usize,
    pub intermediate_rank: usize,
    pub elimination_rank: usize,
    pub pivot_columns: Vec<usize>,
    /// Coefficient e1*25+e2*5+e3 belongs to prod Ui^ei Vi^(4-ei).
    pub eliminant: Vec<u64>,
    pub eliminant_combination: Vec<u64>,
    pub determinant_eliminant: Vec<u64>,
    pub certificate_verified: bool,
    pub resultant_verified: bool,
    pub work: SplitMatrixWork,
}

/// A support/norm diagnostic for one fixed twelve-row slice, not every shift
/// window, ideal power, or extraction method. The lower bound is asserted only
/// when `hypotheses_verified` is true.
#[derive(Clone, Debug)]
pub struct SmallWindowReport {
    pub modulus: u64,
    pub height: u64,
    pub radius: u64,
    pub row_count: usize,
    pub column_count: usize,
    pub rank: usize,
    pub quadratic_projection_rank: usize,
    pub positive_projection_rank: usize,
    pub quadratic_kernel_dimension: usize,
    /// Blocks are Z^1, Z^2, Z^0. Within each block e1*9+e2*3+e3 belongs
    /// to prod Ui^ei Vi^(2-ei); thus constant all-numerator index is 80.
    pub g0: Vec<u64>,
    pub g0_combination: Vec<u64>,
    pub certificate_verified: bool,
    pub quadratic_projection_zero: bool,
    pub linear_projection_nonzero: bool,
    pub constant_projection_nonzero: bool,
    pub hypotheses_verified: bool,
    pub homogeneous_weight: BigInt,
    pub norm_lower_bound: BigInt,
    /// Sufficient exclusion only: false does not assert a certificate exists.
    pub no_strict_norm_certificate: bool,
    pub work: SplitMatrixWork,
}

fn mul(x: u64, y: u64, p: u64, work: &mut SplitMatrixWork) -> u64 {
    work.modular_multiplications += 1;
    (u128::from(x) * u128::from(y) % u128::from(p)) as u64
}

fn add(x: u64, y: u64, p: u64, work: &mut SplitMatrixWork) -> u64 {
    work.modular_additions += 1;
    (x + y) % p
}

fn sub(x: u64, y: u64, p: u64, work: &mut SplitMatrixWork) -> u64 {
    work.modular_subtractions += 1;
    (x + p - y) % p
}

fn negative(x: u64, p: u64) -> u64 {
    if x == 0 {
        0
    } else {
        p - x
    }
}

fn pow(mut x: u64, mut exponent: u64, p: u64, work: &mut SplitMatrixWork) -> u64 {
    let mut result = 1;
    while exponent != 0 {
        if exponent & 1 != 0 {
            result = mul(result, x, p, work);
        }
        exponent >>= 1;
        if exponent != 0 {
            x = mul(x, x, p, work);
        }
    }
    result
}

fn inverse(x: u64, p: u64, work: &mut SplitMatrixWork) -> u64 {
    work.pivot_inversions += 1;
    pow(x, p - 2, p, work)
}

#[derive(Clone)]
struct HomPoly {
    degrees: [usize; 3],
    coefficients: Vec<u64>,
}

impl HomPoly {
    fn zero(degrees: [usize; 3]) -> Self {
        Self {
            degrees,
            coefficients: vec![0; degrees.into_iter().map(|d| d + 1).product()],
        }
    }

    fn index(&self, e: [usize; 3]) -> usize {
        (e[0] * (self.degrees[1] + 1) + e[1]) * (self.degrees[2] + 1) + e[2]
    }

    fn exponents(&self, index: usize) -> [usize; 3] {
        let third = self.degrees[2] + 1;
        let second = self.degrees[1] + 1;
        [
            index / (third * second),
            index / third % second,
            index % third,
        ]
    }

    fn set(&mut self, exponents: [usize; 3], coefficient: u64) {
        let index = self.index(exponents);
        self.coefficients[index] = coefficient;
    }
}

fn polynomial_sub(
    left: &HomPoly,
    right: &HomPoly,
    p: u64,
    work: &mut SplitMatrixWork,
) -> Result<HomPoly, String> {
    if left.degrees != right.degrees {
        return Err("incompatible homogeneous polynomial grades".into());
    }
    Ok(HomPoly {
        degrees: left.degrees,
        coefficients: left
            .coefficients
            .iter()
            .zip(&right.coefficients)
            .map(|(&x, &y)| sub(x, y, p, work))
            .collect(),
    })
}

fn polynomial_mul(
    left: &HomPoly,
    right: &HomPoly,
    p: u64,
    work: &mut SplitMatrixWork,
) -> Result<HomPoly, String> {
    let degrees = std::array::from_fn(|i| left.degrees[i] + right.degrees[i]);
    if degrees.iter().any(|&degree| degree > 4) {
        return Err("quadratic resultant exceeded its fixed grade cap".into());
    }
    work.polynomial_products += 1;
    let mut result = HomPoly::zero(degrees);
    for (i, &x) in left
        .coefficients
        .iter()
        .enumerate()
        .filter(|(_, x)| **x != 0)
    {
        let ei = left.exponents(i);
        for (j, &y) in right
            .coefficients
            .iter()
            .enumerate()
            .filter(|(_, y)| **y != 0)
        {
            let ej = right.exponents(j);
            let index = result.index(std::array::from_fn(|k| ei[k] + ej[k]));
            let product = mul(x, y, p, work);
            result.coefficients[index] = add(result.coefficients[index], product, p, work);
        }
    }
    Ok(result)
}

/// Coefficients are ordered by Z power, constant first.
fn split_quadratics(
    a: u64,
    b: u64,
    r: u64,
    p: u64,
    work: &mut SplitMatrixWork,
) -> ([HomPoly; 3], [HomPoly; 3]) {
    let minus_two = p - 2;
    let minus_two_a = negative(mul(2, a, p, work), p);
    let minus_four_b = negative(mul(4, b, p, work), p);
    let a_squared = mul(a, a, p, work);
    let mut first = std::array::from_fn(|_| HomPoly::zero([2, 2, 0]));
    first[0].set([0, 0, 0], a_squared);
    first[0].set([0, 1, 0], minus_four_b);
    first[0].set([1, 0, 0], minus_four_b);
    first[0].set([1, 1, 0], minus_two_a);
    first[0].set([2, 2, 0], 1);
    first[1].set([0, 0, 0], minus_four_b);
    first[1].set([0, 1, 0], minus_two_a);
    first[1].set([1, 0, 0], minus_two_a);
    first[1].set([1, 2, 0], minus_two);
    first[1].set([2, 1, 0], minus_two);
    first[2].set([0, 2, 0], 1);
    first[2].set([1, 1, 0], minus_two);
    first[2].set([2, 0, 0], 1);

    let r_squared = mul(r, r, p, work);
    let two_ar = mul(2, mul(a, r, p, work), p, work);
    let four_b = mul(4, b, p, work);
    let mixed = negative(add(two_ar, four_b, p, work), p);
    let mut second = std::array::from_fn(|_| HomPoly::zero([0, 0, 2]));
    second[0].set([0, 0, 0], sub(a_squared, mul(four_b, r, p, work), p, work));
    second[0].set([0, 0, 1], mixed);
    second[0].set([0, 0, 2], r_squared);
    second[1].set([0, 0, 0], mixed);
    second[1].set(
        [0, 0, 1],
        negative(
            add(mul(2, r_squared, p, work), mul(2, a, p, work), p, work),
            p,
        ),
    );
    second[1].set([0, 0, 2], negative(mul(2, r, p, work), p));
    second[2].set([0, 0, 0], r_squared);
    second[2].set([0, 0, 1], negative(mul(2, r, p, work), p));
    second[2].set([0, 0, 2], 1);
    (first, second)
}

fn column(z_degree: usize, leaf: [usize; 3]) -> usize {
    let leaf_index = leaf[0] * 25 + leaf[1] * 5 + leaf[2];
    if z_degree == 0 {
        INTERMEDIATE_COLUMNS + leaf_index
    } else {
        (z_degree - 1) * LEAF_COLUMNS + leaf_index
    }
}

fn append_shifted_rows(matrix: &mut Vec<Vec<u64>>, equation: &[HomPoly; 3], shifts: [usize; 3]) {
    for i in 0..=shifts[0] {
        for j in 0..=shifts[1] {
            for k in 0..=shifts[2] {
                for z_shift in 0..=1 {
                    let mut row = vec![0; COLUMNS];
                    for (z_degree, coefficient) in equation.iter().enumerate() {
                        for (index, &value) in coefficient.coefficients.iter().enumerate() {
                            if value != 0 {
                                let e = coefficient.exponents(index);
                                row[column(z_degree + z_shift, [e[0] + i, e[1] + j, e[2] + k])] =
                                    value;
                            }
                        }
                    }
                    matrix.push(row);
                }
            }
        }
    }
}

fn build_matrix(first: &[HomPoly; 3], second: &[HomPoly; 3]) -> Vec<Vec<u64>> {
    let mut matrix = Vec::with_capacity(ROWS);
    append_shifted_rows(&mut matrix, first, [2, 2, 4]);
    append_shifted_rows(&mut matrix, second, [4, 4, 2]);
    matrix
}

fn small_column(z_degree: usize, exponents: [usize; 3]) -> usize {
    let leaf = exponents[0] * 9 + exponents[1] * 3 + exponents[2];
    match z_degree {
        0 => 2 * SMALL_LEAF_COLUMNS + leaf,
        1 => leaf,
        2 => SMALL_LEAF_COLUMNS + leaf,
        _ => unreachable!("small window has intermediate degree at most two"),
    }
}

fn append_small_rows(matrix: &mut Vec<Vec<u64>>, equation: &[HomPoly; 3], shifts: [usize; 3]) {
    for i in 0..=shifts[0] {
        for j in 0..=shifts[1] {
            for k in 0..=shifts[2] {
                let mut row = vec![0; SMALL_COLUMNS];
                for (z_degree, coefficient) in equation.iter().enumerate() {
                    for (index, &value) in coefficient.coefficients.iter().enumerate() {
                        if value != 0 {
                            let e = coefficient.exponents(index);
                            row[small_column(z_degree, [e[0] + i, e[1] + j, e[2] + k])] = value;
                        }
                    }
                }
                matrix.push(row);
            }
        }
    }
}

fn build_small_matrix(first: &[HomPoly; 3], second: &[HomPoly; 3]) -> Vec<Vec<u64>> {
    let mut matrix = Vec::with_capacity(SMALL_ROWS);
    append_small_rows(&mut matrix, first, [0, 0, 2]);
    append_small_rows(&mut matrix, second, [2, 2, 0]);
    matrix
}

fn small_witness(
    first: &[HomPoly; 3],
    second: &[HomPoly; 3],
    p: u64,
    work: &mut SplitMatrixWork,
) -> Result<(Vec<u64>, Vec<u64>), String> {
    let mut combination = second[2].coefficients.clone();
    combination.extend(
        first[2]
            .coefficients
            .iter()
            .map(|&value| negative(value, p)),
    );
    let mut polynomial = vec![0; SMALL_COLUMNS];
    // If f1=aZ²+bZ+c and f2=dZ²+eZ+f, this is d*f1-a*f2.
    // Products here are independent of the matrix row-combination verifier.
    for z_degree in 0..=2 {
        let left = polynomial_mul(&second[2], &first[z_degree], p, work)?;
        let right = polynomial_mul(&first[2], &second[z_degree], p, work)?;
        let coefficient = polynomial_sub(&left, &right, p, work)?;
        for (index, &value) in coefficient.coefficients.iter().enumerate() {
            polynomial[small_column(z_degree, coefficient.exponents(index))] = value;
        }
    }
    Ok((polynomial, combination))
}

fn check_small_combination(
    matrix: &[Vec<u64>],
    combination: &[u64],
    polynomial: &[u64],
    p: u64,
    work: &mut SplitMatrixWork,
) -> bool {
    work.certificate_checks += 1;
    let mut actual = vec![0; SMALL_COLUMNS];
    for (row, &factor) in matrix.iter().zip(combination) {
        if factor == 0 {
            continue;
        }
        for (entry, &coefficient) in actual.iter_mut().zip(row) {
            if coefficient != 0 {
                *entry = add(*entry, mul(factor, coefficient, p, work), p, work);
            }
        }
    }
    actual == polynomial
}

fn determinant_resultant(
    first: &[HomPoly; 3],
    second: &[HomPoly; 3],
    p: u64,
    work: &mut SplitMatrixWork,
) -> Result<Vec<u64>, String> {
    // Res(aZ²+bZ+c,dZ²+eZ+f)=(af-cd)²-(ae-bd)(bf-ce).
    let af = polynomial_mul(&first[2], &second[0], p, work)?;
    let cd = polynomial_mul(&first[0], &second[2], p, work)?;
    let ae = polynomial_mul(&first[2], &second[1], p, work)?;
    let bd = polynomial_mul(&first[1], &second[2], p, work)?;
    let bf = polynomial_mul(&first[1], &second[0], p, work)?;
    let ce = polynomial_mul(&first[0], &second[1], p, work)?;
    let left = polynomial_sub(&af, &cd, p, work)?;
    let right0 = polynomial_sub(&ae, &bd, p, work)?;
    let right1 = polynomial_sub(&bf, &ce, p, work)?;
    let left_squared = polynomial_mul(&left, &left, p, work)?;
    let right = polynomial_mul(&right0, &right1, p, work)?;
    Ok(polynomial_sub(&left_squared, &right, p, work)?.coefficients)
}

fn rref(
    matrix: &[Vec<u64>],
    p: u64,
    work: &mut SplitMatrixWork,
) -> (Vec<Vec<u64>>, Vec<Vec<u64>>, Vec<usize>) {
    let rows = matrix.len();
    let columns = matrix[0].len();
    let mut reduced = matrix.to_vec();
    let mut transform = vec![vec![0; rows]; rows];
    for (i, row) in transform.iter_mut().enumerate() {
        row[i] = 1;
    }
    work.reduced_matrix_field_elements = (rows * columns) as u64;
    work.transform_field_elements = (rows * rows) as u64;
    let mut pivots = Vec::new();
    for col in 0..columns {
        let rank = pivots.len();
        if rank == rows {
            break;
        }
        let found = (rank..rows).find(|&row| {
            work.coefficient_scans += 1;
            reduced[row][col] != 0
        });
        let Some(found) = found else {
            continue;
        };
        if found != rank {
            reduced.swap(found, rank);
            transform.swap(found, rank);
            work.row_swaps += 1;
        }
        let reciprocal = inverse(reduced[rank][col], p, work);
        work.row_scalings += 1;
        for value in &mut reduced[rank][col..] {
            if *value != 0 {
                *value = mul(*value, reciprocal, p, work);
            }
        }
        for value in &mut transform[rank] {
            if *value != 0 {
                *value = mul(*value, reciprocal, p, work);
            }
        }
        let pivot = reduced[rank].clone();
        let pivot_transform = transform[rank].clone();
        work.copied_row_field_elements += (columns + rows) as u64;
        for row in 0..rows {
            if row == rank || reduced[row][col] == 0 {
                continue;
            }
            let factor = reduced[row][col];
            work.row_eliminations += 1;
            for (entry, &pivot_entry) in reduced[row][col..].iter_mut().zip(&pivot[col..]) {
                if pivot_entry != 0 {
                    *entry = sub(*entry, mul(factor, pivot_entry, p, work), p, work);
                }
            }
            for (entry, &pivot_entry) in transform[row].iter_mut().zip(&pivot_transform) {
                if pivot_entry != 0 {
                    *entry = sub(*entry, mul(factor, pivot_entry, p, work), p, work);
                }
            }
        }
        pivots.push(col);
    }
    (reduced, transform, pivots)
}

fn check_combination(
    matrix: &[Vec<u64>],
    combination: &[u64],
    leaf: &[u64],
    p: u64,
    work: &mut SplitMatrixWork,
) -> bool {
    work.certificate_checks += 1;
    let mut actual = vec![0; COLUMNS];
    for (row, &factor) in matrix.iter().zip(combination) {
        if factor == 0 {
            continue;
        }
        for (entry, &value) in actual.iter_mut().zip(row) {
            if value != 0 {
                *entry = add(*entry, mul(factor, value, p, work), p, work);
            }
        }
    }
    actual[..INTERMEDIATE_COLUMNS]
        .iter()
        .all(|&entry| entry == 0)
        && actual[INTERMEDIATE_COLUMNS..] == *leaf
}

fn validate(curve: &Curve, a: u64, b: u64, target: Point) -> Result<(u64, u64), String> {
    if curve.order() < 5 || curve.order() % 2 == 0 {
        return Err(
            "split matrix expects a selected odd prime subgroup of order at least five".into(),
        );
    }
    let p = curve.field_modulus();
    if Curve::new(p, a, b, curve.order(), curve.generator())? != *curve {
        return Err("split-matrix coefficients differ from the supplied curve".into());
    }
    let Point::Affine { x, y } = target else {
        return Err("split matrix expects a finite nonidentity target".into());
    };
    curve.point(x, y)?;
    Ok((p, x))
}

/// Compute the exact finite slice; the returned ranks are observed, not assumed.
pub fn analyze_three_leaf(
    curve: &Curve,
    a: u64,
    b: u64,
    target: Point,
) -> Result<SplitMatrixReport, String> {
    let (p, r) = validate(curve, a, b, target)?;
    let mut work = SplitMatrixWork::default();
    let (first, second) = split_quadratics(a, b, r, p, &mut work);
    let matrix = build_matrix(&first, &second);
    work.matrix_field_elements = (ROWS * COLUMNS) as u64;
    let determinant_eliminant = determinant_resultant(&first, &second, p, &mut work)?;
    if determinant_eliminant.len() != LEAF_COLUMNS || determinant_eliminant[LEAF_COLUMNS - 1] != 1 {
        return Err("direct resultant lost its unit all-numerator coefficient".into());
    }
    let (reduced, transform, pivot_columns) = rref(&matrix, p, &mut work);
    let rank = pivot_columns.len();
    let intermediate_rank = pivot_columns
        .iter()
        .filter(|&&col| col < INTERMEDIATE_COLUMNS)
        .count();
    let elimination_rank = rank - intermediate_rank;
    let selected = (intermediate_rank..rank).find(|&row| reduced[row][COLUMNS - 1] != 0);
    let (eliminant, eliminant_combination, certificate_verified, resultant_verified) =
        if let Some(row) = selected {
            let reciprocal = inverse(reduced[row][COLUMNS - 1], p, &mut work);
            let leaf: Vec<_> = reduced[row][INTERMEDIATE_COLUMNS..]
                .iter()
                .map(|&value| mul(value, reciprocal, p, &mut work))
                .collect();
            let combination: Vec<_> = transform[row]
                .iter()
                .map(|&value| mul(value, reciprocal, p, &mut work))
                .collect();
            let certificate = check_combination(&matrix, &combination, &leaf, p, &mut work);
            if !certificate || leaf != determinant_eliminant {
                return Err(
                    "matrix eliminant certificate or direct resultant comparison failed".into(),
                );
            }
            (leaf, combination, true, true)
        } else if elimination_rank == 0 {
            (Vec::new(), Vec::new(), false, false)
        } else {
            return Err("elimination rows have no unit all-numerator normalization".into());
        };
    work.exported_field_elements = (eliminant.len()
        + eliminant_combination.len()
        + determinant_eliminant.len()
        + pivot_columns.len()) as u64;
    Ok(SplitMatrixReport {
        row_count: matrix.len(),
        column_count: COLUMNS,
        intermediate_columns: INTERMEDIATE_COLUMNS,
        leaf_columns: LEAF_COLUMNS,
        rank,
        intermediate_rank,
        elimination_rank,
        pivot_columns,
        eliminant,
        eliminant_combination,
        determinant_eliminant,
        certificate_verified,
        resultant_verified,
        work,
    })
}

/// Independently rebuild and test a retained, nonzero normalized certificate.
pub fn verify_eliminant_combination(
    curve: &Curve,
    a: u64,
    b: u64,
    target: Point,
    combination: &[u64],
    eliminant: &[u64],
    work: &mut SplitMatrixWork,
) -> Result<bool, String> {
    let (p, r) = validate(curve, a, b, target)?;
    if combination.len() != ROWS
        || eliminant.len() != LEAF_COLUMNS
        || combination.iter().chain(eliminant).any(|&value| value >= p)
    {
        return Err("split-matrix certificate has invalid dimensions or field coefficients".into());
    }
    if eliminant[LEAF_COLUMNS - 1] != 1 {
        return Err(
            "split-matrix certificate must retain its unit all-numerator coefficient".into(),
        );
    }
    let (first, second) = split_quadratics(a, b, r, p, work);
    Ok(check_combination(
        &build_matrix(&first, &second),
        combination,
        eliminant,
        p,
        work,
    ))
}

/// Audit the unshifted leaf-(2,2,2), Z-degree<=2 joint window.
///
/// The three field ranks and the explicit top-degree-cancelling vector are
/// computed on every call. If they verify the declared support properties,
/// any nonzero integer lift of its mod-p row space plus p*Z^81 has scaled l1
/// norm at least H^6*min(C²,C+1). The same lower bound applies to the stated
/// sqrt(N)*l2 certificate. This does not concern larger shift windows.
pub fn audit_small_window(
    curve: &Curve,
    a: u64,
    b: u64,
    target: Point,
    height: u64,
    radius: u64,
) -> Result<SmallWindowReport, String> {
    let p = curve.field_modulus();
    if !(1..=6).contains(&height) || 2 * u128::from(height) * u128::from(height) >= u128::from(p) {
        return Err("small-window height must be in 1..=6 with 2H²<p".into());
    }
    if radius == 0 || radius > p / 2 {
        return Err("small-window radius must be in 1..=floor(p/2)".into());
    }
    let (p, r) = validate(curve, a, b, target)?;
    let mut work = SplitMatrixWork::default();
    let (first, second) = split_quadratics(a, b, r, p, &mut work);
    let matrix = build_small_matrix(&first, &second);
    work.matrix_field_elements = (SMALL_ROWS * SMALL_COLUMNS) as u64;

    // Run projections before the full matrix so the named reduced-matrix
    // storage counter describes the largest RREF; projection temporaries are
    // helper storage, not a claimed complete allocator ledger.
    let quadratic_projection_rank = {
        let projection: Vec<_> = matrix
            .iter()
            .map(|row| row[SMALL_LEAF_COLUMNS..2 * SMALL_LEAF_COLUMNS].to_vec())
            .collect();
        rref(&projection, p, &mut work).2.len()
    };
    let positive_projection_rank = {
        let projection: Vec<_> = matrix
            .iter()
            .map(|row| row[..2 * SMALL_LEAF_COLUMNS].to_vec())
            .collect();
        rref(&projection, p, &mut work).2.len()
    };
    let rank = rref(&matrix, p, &mut work).2.len();
    let quadratic_kernel_dimension = rank
        .checked_sub(quadratic_projection_rank)
        .ok_or("quadratic projection rank exceeds full row-space rank")?;
    let (g0, g0_combination) = small_witness(&first, &second, p, &mut work)?;
    let certificate_verified = check_small_combination(&matrix, &g0_combination, &g0, p, &mut work);
    if !certificate_verified {
        return Err("small-window cancelling-vector identity failed".into());
    }
    let quadratic_projection_zero = g0[SMALL_LEAF_COLUMNS..2 * SMALL_LEAF_COLUMNS]
        .iter()
        .all(|&coefficient| coefficient == 0);
    let linear_projection_nonzero = g0[..SMALL_LEAF_COLUMNS]
        .iter()
        .any(|&coefficient| coefficient != 0);
    let constant_projection_nonzero = g0[2 * SMALL_LEAF_COLUMNS..]
        .iter()
        .any(|&coefficient| coefficient != 0);
    let hypotheses_verified = rank == SMALL_ROWS
        && quadratic_projection_rank == SMALL_ROWS - 1
        && positive_projection_rank == SMALL_ROWS
        && quadratic_kernel_dimension == 1
        && certificate_verified
        && quadratic_projection_zero
        && linear_projection_nonzero
        && constant_projection_nonzero
        && g0[SMALL_COLUMNS - 1] == 1;
    let homogeneous_weight = BigInt::from(height).pow(6);
    let c = BigInt::from(radius);
    let norm_lower_bound = &homogeneous_weight * (&c * &c).min(&c + 1_u8);
    let no_strict_norm_certificate = hypotheses_verified && norm_lower_bound >= BigInt::from(p);
    work.exported_field_elements = (g0.len() + g0_combination.len()) as u64;
    Ok(SmallWindowReport {
        modulus: p,
        height,
        radius,
        row_count: matrix.len(),
        column_count: SMALL_COLUMNS,
        rank,
        quadratic_projection_rank,
        positive_projection_rank,
        quadratic_kernel_dimension,
        g0,
        g0_combination,
        certificate_verified,
        quadratic_projection_zero,
        linear_projection_nonzero,
        constant_projection_nonzero,
        hypotheses_verified,
        homogeneous_weight,
        norm_lower_bound,
        no_strict_norm_certificate,
        work,
    })
}

/// Rebuild the twelve rows and verify a retained normalized small-window identity.
pub fn verify_small_window_combination(
    curve: &Curve,
    a: u64,
    b: u64,
    target: Point,
    combination: &[u64],
    polynomial: &[u64],
    work: &mut SplitMatrixWork,
) -> Result<bool, String> {
    let (p, r) = validate(curve, a, b, target)?;
    if combination.len() != SMALL_ROWS
        || polynomial.len() != SMALL_COLUMNS
        || combination
            .iter()
            .chain(polynomial)
            .any(|&value| value >= p)
        || polynomial[SMALL_COLUMNS - 1] != 1
    {
        return Err(
            "small-window identity has invalid dimensions, coefficients, or normalization".into(),
        );
    }
    let (first, second) = split_quadratics(a, b, r, p, work);
    Ok(check_small_combination(
        &build_small_matrix(&first, &second),
        combination,
        polynomial,
        p,
        work,
    ))
}

/// Evaluate the normalized leaf eliminant at affine abscissas (Vi=1).
pub fn eval_eliminant(
    coefficients: &[u64],
    xs: [u64; 3],
    prime: u64,
    work: &mut SplitMatrixWork,
) -> Result<u64, String> {
    if !(5..=u64::from(u32::MAX)).contains(&prime)
        || coefficients.len() != LEAF_COLUMNS
        || xs.iter().chain(coefficients).any(|&value| value >= prime)
    {
        return Err(
            "eliminant evaluation expects canonical field data and 125 coefficients".into(),
        );
    }
    let mut powers = [[1_u64; 5]; 3];
    for (row, &x) in powers.iter_mut().zip(&xs) {
        for degree in 1..=4 {
            row[degree] = mul(row[degree - 1], x, prime, work);
        }
    }
    let mut value = 0;
    for i in 0..=4 {
        for j in 0..=4 {
            for k in 0..=4 {
                let coefficient = coefficients[i * 25 + j * 5 + k];
                if coefficient != 0 {
                    let term = mul(
                        mul(
                            mul(coefficient, powers[0][i], prime, work),
                            powers[1][j],
                            prime,
                            work,
                        ),
                        powers[2][k],
                        prime,
                        work,
                    );
                    value = add(value, term, prime, work);
                }
            }
        }
    }
    Ok(value)
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_bigint::BigInt;
    use num_traits::ToPrimitive;

    fn fixture() -> Curve {
        Curve::new(101, 6, 9, 83, Point::Affine { x: 0, y: 3 }).unwrap()
    }

    fn direct_s3(x: u64, y: u64, z: u64, a: u64, b: u64, p: u64) -> u64 {
        let mut w = SplitMatrixWork::default();
        let difference = sub(x, y, p, &mut w);
        let sum = add(x, y, p, &mut w);
        let xy = mul(x, y, p, &mut w);
        let first = mul(
            mul(difference, difference, p, &mut w),
            mul(z, z, p, &mut w),
            p,
            &mut w,
        );
        let middle = mul(
            2,
            mul(
                add(
                    mul(sum, add(xy, a, p, &mut w), p, &mut w),
                    mul(2, b, p, &mut w),
                    p,
                    &mut w,
                ),
                z,
                p,
                &mut w,
            ),
            p,
            &mut w,
        );
        let xy_a = sub(xy, a, p, &mut w);
        let last = sub(
            mul(xy_a, xy_a, p, &mut w),
            mul(mul(4, b, p, &mut w), sum, p, &mut w),
            p,
            &mut w,
        );
        add(sub(first, middle, p, &mut w), last, p, &mut w)
    }

    #[test]
    fn quadratic_templates_match_independent_s3_evaluation() {
        let p = 101;
        for r in [0, 1, 17, 100] {
            let mut w = SplitMatrixWork::default();
            let (first, second) = split_quadratics(6, 9, r, p, &mut w);
            let existing = crate::norm_solver::cleared_s3(p, 6, 9, r).unwrap();
            for i in 0..=2 {
                for j in 0..=2 {
                    let coefficient = ((&existing.coefficients[i * 3 + j] % BigInt::from(p))
                        + BigInt::from(p))
                        % BigInt::from(p);
                    assert_eq!(second[i].coefficients[j], coefficient.to_u64().unwrap());
                }
            }
            for x in [0_u64, 1, 33, 100] {
                for y in [0_u64, 2, 97] {
                    for z in [0_u64, 3, 72] {
                        let mut evaluated = 0;
                        for (degree, poly) in first.iter().enumerate() {
                            for i in 0..=2 {
                                for j in 0..=2 {
                                    let c = poly.coefficients[i * 3 + j];
                                    let term = mul(
                                        mul(
                                            mul(c, pow(x, i as u64, p, &mut w), p, &mut w),
                                            pow(y, j as u64, p, &mut w),
                                            p,
                                            &mut w,
                                        ),
                                        pow(z, degree as u64, p, &mut w),
                                        p,
                                        &mut w,
                                    );
                                    evaluated = add(evaluated, term, p, &mut w);
                                }
                            }
                        }
                        assert_eq!(evaluated, direct_s3(x, y, z, 6, 9, p));
                    }
                }
            }
        }
    }

    #[test]
    fn ranks_and_certificate_match_the_direct_quadratic_resultant() {
        let curve = fixture();
        let report = analyze_three_leaf(&curve, 6, 9, curve.generator()).unwrap();
        assert_eq!((report.row_count, report.column_count), (240, 500));
        assert_eq!(
            (
                report.rank,
                report.intermediate_rank,
                report.elimination_rank
            ),
            (240, 239, 1)
        );
        assert!(report.certificate_verified && report.resultant_verified);
        assert_eq!(report.eliminant, report.determinant_eliminant);
        assert_eq!(report.eliminant[124], 1);
        let mut work = SplitMatrixWork::default();
        assert!(verify_eliminant_combination(
            &curve,
            6,
            9,
            curve.generator(),
            &report.eliminant_combination,
            &report.eliminant,
            &mut work
        )
        .unwrap());
        let mut altered = report.eliminant_combination.clone();
        altered[0] = (altered[0] + 1) % 101;
        assert!(!verify_eliminant_combination(
            &curve,
            6,
            9,
            curve.generator(),
            &altered,
            &report.eliminant,
            &mut work
        )
        .unwrap());
    }

    #[test]
    fn opposite_targets_have_the_same_abscissa_eliminant_and_verify_group_triples() {
        let curve = fixture();
        let positive = analyze_three_leaf(&curve, 6, 9, curve.generator()).unwrap();
        let negative_target = curve.mul(82, curve.generator());
        let negative = analyze_three_leaf(&curve, 6, 9, negative_target).unwrap();
        assert_eq!(positive.eliminant, negative.eliminant);
        let mut work = SplitMatrixWork::default();
        let mut verified = 0;
        for i in 1..8 {
            for j in 1..8 {
                let first = curve.mul(i, curve.generator());
                let second = curve.mul(j, curve.generator());
                let remaining = (84 - i - j) % 83;
                let third = curve.mul(remaining, curve.generator());
                if let (
                    Point::Affine { x: x1, .. },
                    Point::Affine { x: x2, .. },
                    Point::Affine { x: x3, .. },
                ) = (first, second, third)
                {
                    assert_eq!(
                        eval_eliminant(&positive.eliminant, [x1, x2, x3], 101, &mut work).unwrap(),
                        0
                    );
                    verified += 1;
                }
            }
        }
        assert!(verified > 40);
        let mut nonzero = false;
        'outer: for x in 0..5 {
            for y in 0..5 {
                for z in 0..5 {
                    if eval_eliminant(&positive.eliminant, [x, y, z], 101, &mut work).unwrap() != 0
                    {
                        nonzero = true;
                        break 'outer;
                    }
                }
            }
        }
        assert!(nonzero);
    }

    #[test]
    fn invalid_inputs_and_malformed_certificates_are_rejected() {
        let curve = fixture();
        assert!(analyze_three_leaf(&curve, 6, 9, Point::Infinity).is_err());
        assert!(analyze_three_leaf(&curve, 7, 9, curve.generator()).is_err());
        assert!(analyze_three_leaf(&curve, 6, 9, Point::Affine { x: 101, y: 3 }).is_err());
        let order_two = Curve::new(5, 0, 1, 2, Point::Affine { x: 4, y: 0 }).unwrap();
        assert!(analyze_three_leaf(&order_two, 0, 1, order_two.generator()).is_err());
        let mut work = SplitMatrixWork::default();
        assert!(
            verify_eliminant_combination(&curve, 6, 9, curve.generator(), &[], &[], &mut work)
                .is_err()
        );
        assert!(verify_eliminant_combination(
            &curve,
            6,
            9,
            curve.generator(),
            &vec![0; ROWS],
            &vec![0; LEAF_COLUMNS],
            &mut work,
        )
        .is_err());
        assert!(eval_eliminant(&vec![0; 125], [101, 0, 0], 101, &mut work).is_err());
    }

    #[test]
    fn small_window_ranks_and_cancelling_identity_verify_across_fields_and_signs() {
        for (p, a, b, n, x, y) in [
            (101, 6, 9, 83, 0, 3),
            (509, 2, 10, 479, 3, 68),
            (1009, 4, 10, 1069, 0, 162),
        ] {
            let curve = Curve::new(p, a, b, n, Point::Affine { x, y }).unwrap();
            let positive = audit_small_window(&curve, a, b, curve.generator(), 1, 1).unwrap();
            let negative =
                audit_small_window(&curve, a, b, curve.mul(n - 1, curve.generator()), 1, 1)
                    .unwrap();
            assert_eq!(positive.g0, negative.g0);
            assert_eq!(positive.g0_combination, negative.g0_combination);
            for report in [positive, negative] {
                assert_eq!((report.row_count, report.column_count), (12, 81));
                assert_eq!(
                    (
                        report.rank,
                        report.quadratic_projection_rank,
                        report.positive_projection_rank,
                        report.quadratic_kernel_dimension,
                    ),
                    (12, 11, 12, 1)
                );
                assert!(report.hypotheses_verified);
                assert!(report.certificate_verified && report.quadratic_projection_zero);
                assert!(report.linear_projection_nonzero && report.constant_projection_nonzero);
                assert_eq!(report.g0[80], 1);
                assert_eq!(report.homogeneous_weight, BigInt::from(1));
                assert_eq!(report.norm_lower_bound, BigInt::from(1));
                assert!(!report.no_strict_norm_certificate);
                let mut work = SplitMatrixWork::default();
                assert!(verify_small_window_combination(
                    &curve,
                    a,
                    b,
                    curve.generator(),
                    &report.g0_combination,
                    &report.g0,
                    &mut work,
                )
                .unwrap());
                let mut altered = report.g0_combination.clone();
                altered[0] = (altered[0] + 1) % p;
                assert!(!verify_small_window_combination(
                    &curve,
                    a,
                    b,
                    curve.generator(),
                    &altered,
                    &report.g0,
                    &mut work,
                )
                .unwrap());
            }
        }
    }

    #[test]
    fn small_window_norm_exclusion_is_sufficient_only_and_uses_exact_weights() {
        let curve = Curve::new(1009, 4, 10, 1069, Point::Affine { x: 0, y: 162 }).unwrap();
        let excluded = audit_small_window(&curve, 4, 10, curve.generator(), 2, 15).unwrap();
        assert!(excluded.hypotheses_verified);
        assert_eq!(excluded.homogeneous_weight, BigInt::from(64));
        assert_eq!(excluded.norm_lower_bound, BigInt::from(1024));
        assert!(excluded.no_strict_norm_certificate);
        let inconclusive = audit_small_window(&curve, 4, 10, curve.generator(), 1, 1).unwrap();
        assert!(!inconclusive.no_strict_norm_certificate);
        // Radius two chooses min(C^2,C+1)=3 rather than C^2=4.
        let radius_two = audit_small_window(&curve, 4, 10, curve.generator(), 2, 2).unwrap();
        assert_eq!(radius_two.norm_lower_bound, BigInt::from(192));
        assert!(!radius_two.no_strict_norm_certificate);
    }

    #[test]
    fn small_window_rejects_invalid_ranges_points_and_certificates() {
        let curve = fixture();
        for (height, radius) in [(0, 1), (7, 1), (1, 0), (1, 51)] {
            assert!(audit_small_window(&curve, 6, 9, curve.generator(), height, radius).is_err());
        }
        let small = Curve::new(5, 0, 1, 2, Point::Affine { x: 4, y: 0 }).unwrap();
        assert!(audit_small_window(&small, 0, 1, small.generator(), 2, 1).is_err());
        assert!(audit_small_window(&curve, 6, 9, Point::Infinity, 1, 1).is_err());
        assert!(audit_small_window(&curve, 7, 9, curve.generator(), 1, 1).is_err());
        assert!(audit_small_window(&curve, 6, 9, Point::Affine { x: 101, y: 3 }, 1, 1).is_err());
        let mut work = SplitMatrixWork::default();
        assert!(verify_small_window_combination(
            &curve,
            6,
            9,
            curve.generator(),
            &[],
            &[],
            &mut work,
        )
        .is_err());
        assert!(verify_small_window_combination(
            &curve,
            6,
            9,
            curve.generator(),
            &[0; SMALL_ROWS],
            &[0; SMALL_COLUMNS],
            &mut work,
        )
        .is_err());
    }
}

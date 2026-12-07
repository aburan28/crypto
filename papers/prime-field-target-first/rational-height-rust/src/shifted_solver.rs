//! Exhaustive control for the bidegree-(3,3) shifted two-leaf module.
//!
//! This module does not use LLL.  When enumeration is complete, the pivot-box
//! argument covers every strict certificate in the declared 16-column slice.

use std::collections::{BTreeMap, BTreeSet};

use interval_hint_decoder::curve::{Curve, Point};
use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Signed, ToPrimitive, Zero};

use crate::factor_base::{self, FactorBase};
use crate::norm_solver;
use crate::rational::{ArithmeticStats, Fraction, RationalHeight};

pub const SHIFTED_MONOMIALS: usize = 16;
pub const SHIFT_ROWS: usize = 4;
pub const MAX_SHORT_CLASSES: usize = 100_000;
pub const MAX_ENUMERATION_BUDGET: u64 = 1_000_000;
pub const MAX_PAIR_BUDGET: u64 = 100_000;
type Matrix4 = [[u64; 4]; 4];
type ValidatedContext = (u64, [BigInt; 9], Vec<(u64, Fraction)>);

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ShiftedStatus {
    TargetInfinity,
    EnumerationIncomplete,
    StorageExceeded,
    CertificateIndependenceFailure,
    TooFewCertificates,
    PairSearchIncomplete,
    NoFinitePairInCompleteList,
    FinitePairNoRelation,
    ExtractedRelation,
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct ShiftedWork {
    pub possible_pivot_box: u64,
    pub visited_pivot_tuples: u64,
    pub pivot_l1_pruned: u64,
    pub reconstructed_vectors: u64,
    pub retained_before_rays: u64,
    pub duplicate_rays: u64,
    pub retained_coefficient_slots: u64,
    pub exported_coefficient_copies: u64,
    pub modular_additions: u64,
    pub modular_multiplications: u64,
    pub modular_inverse_calls: u64,
    pub rational_rank_pivots: u64,
    pub pair_tests: u64,
    pub resultant_calls: u64,
    pub determinant_terms: u64,
    pub polynomial_products: u64,
    pub grid_pairs: u64,
    pub certificate_evaluations: u64,
    pub source_modular_tests: u64,
    pub point_pair_checks: u64,
    pub validation_arithmetic: ArithmeticStats,
    pub extraction_arithmetic: ArithmeticStats,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ShiftedPairResultants {
    pub first: usize,
    pub second: usize,
    pub resultant_left: Vec<BigInt>,
    pub resultant_right: Vec<BigInt>,
}

impl ShiftedPairResultants {
    pub fn both_nonzero(&self) -> bool {
        !self.resultant_left.is_empty() && !self.resultant_right.is_empty()
    }
}

#[derive(Clone, Debug)]
pub struct ShiftedReport {
    pub status: ShiftedStatus,
    pub enumeration_complete: bool,
    pub pair_search_complete: bool,
    pub modulus: u64,
    pub height: u64,
    pub common_weight: BigInt,
    pub unscaled_l1_budget: u64,
    pub source_coefficients: [BigInt; 9],
    pub shift_rows_mod_p: Vec<Vec<u64>>,
    pub pivot_columns: [usize; 4],
    pub pivot_matrix: [[u64; 4]; 4],
    pub pivot_inverse: [[u64; 4]; 4],
    pub pivot_inverse_verified: bool,
    pub short_certificates: Vec<Vec<BigInt>>,
    pub short_l1_norms: Vec<BigInt>,
    pub rational_span_rank: usize,
    pub finite_pair: Option<ShiftedPairResultants>,
    pub first_witness: Option<Vec<Point>>,
    pub recovered_relations: Vec<Vec<Point>>,
    pub raw_fraction_count: usize,
    pub work: ShiftedWork,
}

#[derive(Clone, Debug)]
pub struct ShiftedPairVerification {
    pub independent: bool,
    pub first_l1_norm: BigInt,
    pub second_l1_norm: BigInt,
    pub resultants: ShiftedPairResultants,
    pub first_witness: Option<Vec<Point>>,
    pub recovered_relations: Vec<Vec<Point>>,
    pub raw_fraction_count: usize,
    pub work: ShiftedWork,
}

fn add_mod(x: u64, y: u64, p: u64) -> u64 {
    ((u128::from(x) + u128::from(y)) % u128::from(p)) as u64
}

fn mul_mod(x: u64, y: u64, p: u64) -> u64 {
    (u128::from(x) * u128::from(y) % u128::from(p)) as u64
}

fn pow_mod(mut x: u64, mut e: u64, p: u64) -> u64 {
    let mut y = 1;
    while e != 0 {
        if e & 1 != 0 {
            y = mul_mod(y, x, p);
        }
        x = mul_mod(x, x, p);
        e >>= 1;
    }
    y
}

fn residue(value: &BigInt, p: u64) -> u64 {
    let modulus = BigInt::from(p);
    let mut r = value % &modulus;
    if r.is_negative() {
        r += modulus;
    }
    r.to_u64().expect("canonical residue fits u64")
}

fn centered_u64(value: u64, p: u64) -> i64 {
    if value > p / 2 {
        i64::try_from(value).unwrap() - i64::try_from(p).unwrap()
    } else {
        i64::try_from(value).unwrap()
    }
}

fn shifted_rows(source: &[BigInt; 9], p: u64) -> Vec<Vec<u64>> {
    let mut rows = Vec::with_capacity(4);
    for (left, right) in [(1, 1), (1, 0), (0, 1), (0, 0)] {
        let mut row = vec![0; SHIFTED_MONOMIALS];
        for i in 0..3 {
            for j in 0..3 {
                row[(i + left) * 4 + j + right] = residue(&source[i * 3 + j], p);
            }
        }
        rows.push(row);
    }
    rows
}

fn invert(matrix: [[u64; 4]; 4], p: u64, work: &mut ShiftedWork) -> Option<[[u64; 4]; 4]> {
    let mut a = [[0_u64; 8]; 4];
    for i in 0..4 {
        for j in 0..4 {
            a[i][j] = matrix[i][j];
        }
        a[i][4 + i] = 1;
    }
    for col in 0..4 {
        let pivot = (col..4).find(|&row| a[row][col] != 0)?;
        a.swap(col, pivot);
        work.modular_inverse_calls += 1;
        // Binary powering performs one square per exponent bit and one extra
        // multiplication per set bit.
        work.modular_multiplications +=
            u64::from(64 - (p - 2).leading_zeros()) + u64::from((p - 2).count_ones());
        let inverse = pow_mod(a[col][col], p - 2, p);
        for value in &mut a[col] {
            work.modular_multiplications += 1;
            *value = mul_mod(*value, inverse, p);
        }
        for row in 0..4 {
            if row == col {
                continue;
            }
            let factor = a[row][col];
            for j in 0..8 {
                work.modular_multiplications += 1;
                work.modular_additions += 1;
                a[row][j] = add_mod(a[row][j], p - mul_mod(factor, a[col][j], p), p);
            }
        }
    }
    Some(std::array::from_fn(|i| {
        std::array::from_fn(|j| a[i][4 + j])
    }))
}

fn pivot_data(
    rows: &[Vec<u64>],
    p: u64,
    work: &mut ShiftedWork,
) -> Result<([usize; 4], Matrix4, Matrix4), String> {
    for a in 0..13 {
        for b in a + 1..14 {
            for c in b + 1..15 {
                for d in c + 1..16 {
                    let columns = [a, b, c, d];
                    // Pivot coordinates a=lambda*P, so rows index lambda and columns index coordinates.
                    let matrix =
                        std::array::from_fn(|i| std::array::from_fn(|j| rows[i][columns[j]]));
                    if let Some(inverse) = invert(matrix, p, work) {
                        let inverse_columns: Matrix4 = std::array::from_fn(|column| {
                            std::array::from_fn(|row| inverse[row][column])
                        });
                        for (i, matrix_row) in matrix.iter().enumerate() {
                            for (j, inverse_column) in inverse_columns.iter().enumerate() {
                                let product = matrix_row.iter().zip(inverse_column).fold(
                                    0,
                                    |sum, (&left, &right)| {
                                        work.modular_multiplications += 1;
                                        work.modular_additions += 1;
                                        add_mod(sum, mul_mod(left, right, p), p)
                                    },
                                );
                                if product != u64::from(i == j) {
                                    return Err("pivot inverse verification failed".into());
                                }
                            }
                        }
                        return Ok((columns, matrix, inverse));
                    }
                }
            }
        }
    }
    Err("the four shifted source rows have no invertible 4-column minor".into())
}

fn gcd(mut a: i64, mut b: i64) -> i64 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

fn canonical_ray(values: &[i64]) -> Vec<BigInt> {
    let divisor = values.iter().fold(0, |g, &x| gcd(g, x));
    let sign = if values.iter().find(|&&x| x != 0).is_some_and(|&x| x < 0) {
        -1
    } else {
        1
    };
    // Every retained nonzero coordinate has absolute value < p, so this gcd
    // is nonzero modulo p.  Scaling by its modular inverse preserves membership
    // in the mod-p row space; the difference is supplied by p-diagonal rows.
    values
        .iter()
        .map(|&x| BigInt::from(sign * x / divisor))
        .collect()
}

fn rational_rank(rows: &[Vec<BigInt>], work: &mut ShiftedWork) -> usize {
    let mut a: Vec<Vec<BigRational>> = rows
        .iter()
        .map(|row| row.iter().cloned().map(BigRational::from).collect())
        .collect();
    let mut rank = 0;
    for col in 0..SHIFTED_MONOMIALS {
        let Some(pivot) = (rank..a.len()).find(|&r| !a[r][col].is_zero()) else {
            continue;
        };
        a.swap(rank, pivot);
        let value = a[rank][col].clone();
        for entry in a[rank].iter_mut().skip(col) {
            *entry /= &value;
        }
        for row in 0..a.len() {
            if row == rank || a[row][col].is_zero() {
                continue;
            }
            let factor = a[row][col].clone();
            for j in col..SHIFTED_MONOMIALS {
                let x = a[rank][j].clone();
                a[row][j] -= &factor * x;
            }
        }
        rank += 1;
        work.rational_rank_pivots += 1;
        if rank == a.len() {
            break;
        }
    }
    rank
}

type Poly = Vec<BigInt>;
fn trim(poly: &mut Poly) {
    while poly.last().is_some_and(Zero::is_zero) {
        poly.pop();
    }
}
fn poly_mul(a: &[BigInt], b: &[BigInt], work: &mut ShiftedWork) -> Poly {
    work.polynomial_products += 1;
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![BigInt::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] += x * y;
        }
    }
    trim(&mut out);
    out
}
fn determinant(matrix: &[Vec<Poly>], work: &mut ShiftedWork) -> Poly {
    fn visit(
        matrix: &[Vec<Poly>],
        row: usize,
        used: &mut [bool],
        permutation: &mut Vec<usize>,
        out: &mut Poly,
        work: &mut ShiftedWork,
    ) {
        if row == matrix.len() {
            work.determinant_terms += 1;
            let mut term = vec![BigInt::one()];
            let mut inversions = 0;
            for (i, &column) in permutation.iter().enumerate() {
                inversions += permutation[..i].iter().filter(|&&x| x > column).count();
                term = poly_mul(&term, &matrix[i][column], work);
            }
            out.resize(out.len().max(term.len()), BigInt::zero());
            for (x, y) in out.iter_mut().zip(term) {
                if inversions % 2 == 0 {
                    *x += y
                } else {
                    *x -= y
                }
            }
            trim(out);
            return;
        }
        for column in 0..matrix.len() {
            if !used[column] {
                used[column] = true;
                permutation.push(column);
                visit(matrix, row + 1, used, permutation, out, work);
                permutation.pop();
                used[column] = false;
            }
        }
    }
    if matrix.is_empty() {
        return vec![BigInt::one()];
    }
    let mut out = Vec::new();
    visit(
        matrix,
        0,
        &mut vec![false; matrix.len()],
        &mut Vec::new(),
        &mut out,
        work,
    );
    out
}
fn resultant(
    first: &[BigInt],
    second: &[BigInt],
    eliminate_left: bool,
    work: &mut ShiftedWork,
) -> Poly {
    work.resultant_calls += 1;
    let coefficients = |polynomial: &[BigInt]| {
        let mut out: Vec<Poly> = (0..4)
            .map(|degree| {
                let mut p: Poly = (0..4)
                    .map(|other| {
                        polynomial[if eliminate_left {
                            degree * 4 + other
                        } else {
                            other * 4 + degree
                        }]
                        .clone()
                    })
                    .collect();
                trim(&mut p);
                p
            })
            .collect();
        while out.last().is_some_and(Vec::is_empty) {
            out.pop();
        }
        out
    };
    let f = coefficients(first);
    let g = coefficients(second);
    if f.is_empty() || g.is_empty() {
        return Vec::new();
    }
    let m = f.len() - 1;
    let n = g.len() - 1;
    let size = m + n;
    let mut matrix = vec![vec![Vec::new(); size]; size];
    for (shift, row) in matrix.iter_mut().take(n).enumerate() {
        for (degree, c) in f.iter().rev().enumerate() {
            row[shift + degree] = c.clone();
        }
    }
    for (shift, row) in matrix.iter_mut().skip(n).enumerate() {
        for (degree, c) in g.iter().rev().enumerate() {
            row[shift + degree] = c.clone();
        }
    }
    determinant(&matrix, work)
}

fn independent(first: &[BigInt], second: &[BigInt]) -> bool {
    for i in 0..SHIFTED_MONOMIALS {
        for j in i + 1..SHIFTED_MONOMIALS {
            if &first[i] * &second[j] != &first[j] * &second[i] {
                return true;
            }
        }
    }
    false
}

fn validate_member(
    polynomial: &[BigInt],
    rows: &[Vec<u64>],
    pivots: [usize; 4],
    inverse: [[u64; 4]; 4],
    p: u64,
    budget: u64,
    work: &mut ShiftedWork,
) -> Result<BigInt, String> {
    if polynomial.len() != SHIFTED_MONOMIALS {
        return Err("shifted polynomial must have 16 coefficients".into());
    }
    let norm: BigInt = polynomial.iter().map(Signed::abs).sum();
    if norm > BigInt::from(budget) {
        return Err("shifted polynomial violates the strict norm budget".into());
    }
    let pivot: Vec<u64> = pivots.iter().map(|&c| residue(&polynomial[c], p)).collect();
    let lambda: [u64; 4] = std::array::from_fn(|i| {
        (0..4).fold(0, |sum, j| {
            work.modular_multiplications += 1;
            work.modular_additions += 1;
            add_mod(sum, mul_mod(pivot[j], inverse[j][i], p), p)
        })
    });
    for c in 0..16 {
        let expected = (0..4).fold(0, |sum, i| {
            work.modular_multiplications += 1;
            work.modular_additions += 1;
            add_mod(sum, mul_mod(lambda[i], rows[i][c], p), p)
        });
        if expected != residue(&polynomial[c], p) {
            return Err("shifted polynomial is outside the declared module".into());
        }
    }
    Ok(norm)
}

fn fraction_cubics(f: Fraction) -> [BigInt; 4] {
    let u = BigInt::from(f.numerator);
    let v = BigInt::from(f.denominator);
    [&v * &v * &v, &u * &v * &v, &u * &u * &v, &u * &u * &u]
}
fn evaluate16(p: &[BigInt], left: &[BigInt; 4], right: &[BigInt; 4]) -> BigInt {
    let mut x = BigInt::zero();
    for i in 0..4 {
        for j in 0..4 {
            x += &p[i * 4 + j] * &left[i] * &right[j];
        }
    }
    x
}

fn extract(
    curve: &Curve,
    base: &FactorBase,
    target: Point,
    source: &[BigInt; 9],
    certificates: &[Vec<BigInt>],
    fractions: &[(u64, Fraction)],
    work: &mut ShiftedWork,
) -> Vec<Vec<Point>> {
    let monomials: Vec<_> = fractions.iter().map(|(_, f)| fraction_cubics(*f)).collect();
    let mut by_x = BTreeMap::<u64, Vec<Point>>::new();
    for leaf in &base.points {
        if let Point::Affine { x, .. } = leaf.point {
            by_x.entry(x).or_default().push(leaf.point);
        }
    }
    let p = BigInt::from(base.modulus);
    let mut out = Vec::new();
    for (i, (lx, _)) in fractions.iter().enumerate() {
        for (j, (rx, _)) in fractions.iter().enumerate() {
            work.grid_pairs += 1;
            let mut ok = true;
            for c in certificates {
                work.certificate_evaluations += 1;
                if !evaluate16(c, &monomials[i], &monomials[j]).is_zero() {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            work.source_modular_tests += 1;
            let left2 = [
                &monomials[i][0] / BigInt::from(fractions[i].1.denominator),
                &monomials[i][1] / BigInt::from(fractions[i].1.denominator),
                &monomials[i][2] / BigInt::from(fractions[i].1.denominator),
            ];
            let right2 = [
                &monomials[j][0] / BigInt::from(fractions[j].1.denominator),
                &monomials[j][1] / BigInt::from(fractions[j].1.denominator),
                &monomials[j][2] / BigInt::from(fractions[j].1.denominator),
            ];
            let mut value = BigInt::zero();
            for x in 0..3 {
                for y in 0..3 {
                    value += &source[x * 3 + y] * &left2[x] * &right2[y];
                }
            }
            if !(value % &p).is_zero() {
                continue;
            }
            if let (Some(ls), Some(rs)) = (by_x.get(lx), by_x.get(rx)) {
                for &l in ls {
                    for &r in rs {
                        work.point_pair_checks += 1;
                        if curve.add(l, r) == target {
                            out.push(vec![l, r]);
                        }
                    }
                }
            }
        }
    }
    out
}

fn validated_context(
    curve: &Curve,
    a: u64,
    b: u64,
    base: &FactorBase,
    target: Point,
    work: &mut ShiftedWork,
) -> Result<ValidatedContext, String> {
    if base.modulus != curve.field_modulus() {
        return Err("shifted solver factor-base modulus differs from curve".into());
    }
    let rebuilt = factor_base::build(curve, a, b, base.height, &mut work.validation_arithmetic)?;
    if rebuilt != *base {
        return Err("shifted solver requires the complete canonical factor base".into());
    }
    let Point::Affine { x, y } = target else {
        return Err("target is infinity".into());
    };
    curve.point(x, y)?;
    let source = norm_solver::cleared_s3(base.modulus, a, b, x)?.coefficients;
    let fractions = RationalHeight::new(base.modulus, base.height)?
        .fractions(&mut work.extraction_arithmetic)?;
    Ok((x, source, fractions))
}

pub fn solve_shifted_two_leaf(
    curve: &Curve,
    a: u64,
    b: u64,
    base: &FactorBase,
    target: Point,
    max_pivot_tuples: u64,
    max_pair_tests: u64,
) -> Result<ShiftedReport, String> {
    if max_pivot_tuples > MAX_ENUMERATION_BUDGET || max_pair_tests > MAX_PAIR_BUDGET {
        return Err("shifted solver budget exceeds its audited cap".into());
    }
    if base.modulus != curve.field_modulus() {
        return Err("shifted solver factor-base modulus differs from curve".into());
    }
    if !(1..=6).contains(&base.height)
        || 2_u128 * u128::from(base.height) * u128::from(base.height) >= u128::from(base.modulus)
    {
        return Err("shifted solver requires 1<=H<=6 and 2H^2<p".into());
    }
    let p = base.modulus;
    let weight = BigInt::from(base.height).pow(6);
    let budget = ((BigInt::from(p) - 1u8) / &weight)
        .to_u64()
        .ok_or("shifted norm budget does not fit u64")?;
    if budget > 15 {
        return Err("shifted exhaustive solver requires unscaled l1 budget at most 15".into());
    }
    let mut work = ShiftedWork::default();
    if target == Point::Infinity {
        return Ok(ShiftedReport {
            status: ShiftedStatus::TargetInfinity,
            enumeration_complete: false,
            pair_search_complete: false,
            modulus: p,
            height: base.height,
            common_weight: weight,
            unscaled_l1_budget: budget,
            source_coefficients: std::array::from_fn(|_| BigInt::zero()),
            shift_rows_mod_p: Vec::new(),
            pivot_columns: [0; 4],
            pivot_matrix: [[0; 4]; 4],
            pivot_inverse: [[0; 4]; 4],
            pivot_inverse_verified: false,
            short_certificates: Vec::new(),
            short_l1_norms: Vec::new(),
            rational_span_rank: 0,
            finite_pair: None,
            first_witness: None,
            recovered_relations: Vec::new(),
            raw_fraction_count: 0,
            work,
        });
    }
    let (_, source, fractions) = validated_context(curve, a, b, base, target, &mut work)?;
    let rows = shifted_rows(&source, p);
    let (pivot_columns, pivot_matrix, pivot_inverse) = pivot_data(&rows, p, &mut work)?;
    let side = 2 * budget + 1;
    work.possible_pivot_box = side.checked_pow(4).ok_or("pivot box overflow")?;
    let mut rays = BTreeSet::new();
    let mut stopped = false;
    'outer: for a0 in -(budget as i64)..=budget as i64 {
        for a1 in -(budget as i64)..=budget as i64 {
            for a2 in -(budget as i64)..=budget as i64 {
                for a3 in -(budget as i64)..=budget as i64 {
                    if work.visited_pivot_tuples == max_pivot_tuples {
                        stopped = true;
                        break 'outer;
                    }
                    work.visited_pivot_tuples += 1;
                    let tuple = [a0, a1, a2, a3];
                    if tuple.iter().map(|x| x.unsigned_abs()).sum::<u64>() > budget {
                        work.pivot_l1_pruned += 1;
                        continue;
                    }
                    let pivot = tuple.map(|x| x.rem_euclid(p as i64) as u64);
                    let lambda: [u64; 4] = std::array::from_fn(|i| {
                        (0..4).fold(0, |sum, j| {
                            work.modular_multiplications += 1;
                            work.modular_additions += 1;
                            add_mod(sum, mul_mod(pivot[j], pivot_inverse[j][i], p), p)
                        })
                    });
                    let vector: Vec<i64> = (0..16)
                        .map(|c| {
                            centered_u64(
                                (0..4).fold(0, |sum, i| {
                                    work.modular_multiplications += 1;
                                    work.modular_additions += 1;
                                    add_mod(sum, mul_mod(lambda[i], rows[i][c], p), p)
                                }),
                                p,
                            )
                        })
                        .collect();
                    work.reconstructed_vectors += 1;
                    let norm: u64 = vector.iter().map(|x| x.unsigned_abs()).sum();
                    if norm == 0 || norm > budget {
                        continue;
                    }
                    work.retained_before_rays += 1;
                    let ray = canonical_ray(&vector);
                    if !rays.contains(&ray) && rays.len() == MAX_SHORT_CLASSES {
                        return Ok(ShiftedReport {
                            status: ShiftedStatus::StorageExceeded,
                            enumeration_complete: false,
                            pair_search_complete: false,
                            modulus: p,
                            height: base.height,
                            common_weight: weight,
                            unscaled_l1_budget: budget,
                            source_coefficients: source,
                            shift_rows_mod_p: rows,
                            pivot_columns,
                            pivot_matrix,
                            pivot_inverse,
                            pivot_inverse_verified: true,
                            short_certificates: rays.into_iter().collect(),
                            short_l1_norms: Vec::new(),
                            rational_span_rank: 0,
                            finite_pair: None,
                            first_witness: None,
                            recovered_relations: Vec::new(),
                            raw_fraction_count: fractions.len(),
                            work,
                        });
                    }
                    if rays.insert(ray) {
                        work.retained_coefficient_slots += SHIFTED_MONOMIALS as u64;
                        work.exported_coefficient_copies += SHIFTED_MONOMIALS as u64;
                    }
                }
            }
        }
    }
    work.duplicate_rays = work.retained_before_rays - rays.len() as u64;
    let certificates: Vec<Vec<BigInt>> = rays.into_iter().collect();
    let norms = certificates
        .iter()
        .map(|v| v.iter().map(Signed::abs).sum())
        .collect();
    let rank = rational_rank(&certificates, &mut work);
    let enumeration_complete = !stopped && work.visited_pivot_tuples == work.possible_pivot_box;
    let mut finite_pair = None;
    let mut pair_capped = false;
    'pairs: for i in 0..certificates.len() {
        for j in i + 1..certificates.len() {
            if !independent(&certificates[i], &certificates[j]) {
                continue;
            }
            if work.pair_tests == max_pair_tests {
                pair_capped = true;
                break 'pairs;
            }
            work.pair_tests += 1;
            let pair = ShiftedPairResultants {
                first: i,
                second: j,
                resultant_left: resultant(&certificates[i], &certificates[j], true, &mut work),
                resultant_right: resultant(&certificates[i], &certificates[j], false, &mut work),
            };
            if pair.both_nonzero() {
                finite_pair = Some(pair);
                break 'pairs;
            }
        }
    }
    let pair_search_complete = enumeration_complete && !pair_capped && finite_pair.is_none();
    let mut recovered = Vec::new();
    if let Some(pair) = &finite_pair {
        recovered = extract(
            curve,
            base,
            target,
            &source,
            &certificates,
            &fractions,
            &mut work,
        );
        debug_assert!(pair.both_nonzero());
    }
    let status = if !enumeration_complete {
        ShiftedStatus::EnumerationIncomplete
    } else if rank < 2 {
        ShiftedStatus::CertificateIndependenceFailure
    } else if certificates.len() < 2 {
        ShiftedStatus::TooFewCertificates
    } else if pair_capped {
        ShiftedStatus::PairSearchIncomplete
    } else if finite_pair.is_none() {
        ShiftedStatus::NoFinitePairInCompleteList
    } else if recovered.is_empty() {
        ShiftedStatus::FinitePairNoRelation
    } else {
        ShiftedStatus::ExtractedRelation
    };
    Ok(ShiftedReport {
        status,
        enumeration_complete,
        pair_search_complete,
        modulus: p,
        height: base.height,
        common_weight: weight,
        unscaled_l1_budget: budget,
        source_coefficients: source,
        shift_rows_mod_p: rows,
        pivot_columns,
        pivot_matrix,
        pivot_inverse,
        pivot_inverse_verified: true,
        short_certificates: certificates,
        short_l1_norms: norms,
        rational_span_rank: rank,
        finite_pair,
        first_witness: recovered.first().cloned(),
        recovered_relations: recovered,
        raw_fraction_count: fractions.len(),
        work,
    })
}

pub fn verify_shifted_pair(
    curve: &Curve,
    a: u64,
    b: u64,
    base: &FactorBase,
    target: Point,
    first: &[BigInt],
    second: &[BigInt],
) -> Result<ShiftedPairVerification, String> {
    let mut work = ShiftedWork::default();
    let (_, source, fractions) = validated_context(curve, a, b, base, target, &mut work)?;
    let p = base.modulus;
    let weight = BigInt::from(base.height).pow(6);
    let budget = ((BigInt::from(p) - 1u8) / weight)
        .to_u64()
        .ok_or("shifted norm budget overflow")?;
    let rows = shifted_rows(&source, p);
    let (pivots, _, inverse) = pivot_data(&rows, p, &mut work)?;
    let first_norm = validate_member(first, &rows, pivots, inverse, p, budget, &mut work)?;
    let second_norm = validate_member(second, &rows, pivots, inverse, p, budget, &mut work)?;
    let is_independent = independent(first, second);
    if !is_independent {
        return Err("shifted pair is rationally dependent".into());
    }
    work.pair_tests = 1;
    let resultants = ShiftedPairResultants {
        first: 0,
        second: 1,
        resultant_left: resultant(first, second, true, &mut work),
        resultant_right: resultant(first, second, false, &mut work),
    };
    if !resultants.both_nonzero() {
        return Err("shifted pair does not have both nonzero affine resultants".into());
    }
    let certificates = vec![first.to_vec(), second.to_vec()];
    let recovered = extract(
        curve,
        base,
        target,
        &source,
        &certificates,
        &fractions,
        &mut work,
    );
    Ok(ShiftedPairVerification {
        independent: is_independent,
        first_l1_norm: first_norm,
        second_l1_norm: second_norm,
        resultants,
        first_witness: recovered.first().cloned(),
        recovered_relations: recovered,
        raw_fraction_count: fractions.len(),
        work,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> Curve {
        Curve::new(101, 6, 9, 83, Point::Affine { x: 0, y: 3 }).unwrap()
    }

    fn base(curve: &Curve, height: u64) -> FactorBase {
        factor_base::build(curve, 6, 9, height, &mut ArithmeticStats::default()).unwrap()
    }

    #[test]
    fn source_multiplication_has_the_declared_column_order() {
        let source = norm_solver::cleared_s3(101, 6, 9, 1).unwrap().coefficients;
        let rows = shifted_rows(&source, 101);
        for (row, (left, right)) in rows.iter().zip([(1, 1), (1, 0), (0, 1), (0, 0)]) {
            for i in 0..4 {
                for j in 0..4 {
                    let expected = if i >= left && i - left < 3 && j >= right && j - right < 3 {
                        residue(&source[(i - left) * 3 + j - right], 101)
                    } else {
                        0
                    };
                    assert_eq!(row[i * 4 + j], expected);
                }
            }
        }
    }

    #[test]
    fn budget_one_traversal_matches_the_complete_three_to_fourth_box() {
        let curve = fixture();
        let base = base(&curve, 2);
        let report =
            solve_shifted_two_leaf(&curve, 6, 9, &base, curve.generator(), 81, 100_000).unwrap();
        assert_eq!(report.unscaled_l1_budget, 1);
        assert!(report.enumeration_complete);
        assert_eq!(report.work.possible_pivot_box, 81);
        assert_eq!(report.work.visited_pivot_tuples, 81);
        assert_eq!(report.work.reconstructed_vectors, 9);
        assert_eq!(report.work.pivot_l1_pruned, 72);
        assert!(report.pivot_inverse_verified);
        for polynomial in &report.short_certificates {
            validate_member(
                polynomial,
                &report.shift_rows_mod_p,
                report.pivot_columns,
                report.pivot_inverse,
                101,
                1,
                &mut ShiftedWork::default(),
            )
            .unwrap();
        }
    }

    #[test]
    fn zero_cap_is_visible_and_cannot_prove_absence() {
        let curve = fixture();
        let report =
            solve_shifted_two_leaf(&curve, 6, 9, &base(&curve, 2), curve.generator(), 0, 0)
                .unwrap();
        assert_eq!(report.status, ShiftedStatus::EnumerationIncomplete);
        assert!(!report.enumeration_complete);
        assert!(!report.pair_search_complete);
        assert_eq!(report.work.visited_pivot_tuples, 0);
    }

    #[test]
    fn padded_known_certificates_replay_through_the_shifted_verifier() {
        let curve = fixture();
        let base = base(&curve, 1);
        let old_first = [0, 5, 2, 5, -28, -4, 2, -4, 2];
        let old_second = [0, 15, 6, 15, 17, -12, 6, -12, 6];
        let pad = |old: [i64; 9]| {
            let mut shifted = vec![BigInt::zero(); 16];
            for i in 0..3 {
                for j in 0..3 {
                    shifted[i * 4 + j] = BigInt::from(old[i * 3 + j]);
                }
            }
            shifted
        };
        let verified = verify_shifted_pair(
            &curve,
            6,
            9,
            &base,
            curve.mul(2, curve.generator()),
            &pad(old_first),
            &pad(old_second),
        )
        .unwrap();
        assert!(verified.independent);
        assert!(verified.resultants.both_nonzero());
        assert_eq!(verified.recovered_relations.len(), 1);
        assert_eq!(
            curve.add(
                verified.recovered_relations[0][0],
                verified.recovered_relations[0][1]
            ),
            curve.mul(2, curve.generator())
        );
    }

    #[test]
    fn rejects_noncanonical_base_and_distinguishes_affine_common_components() {
        let curve = fixture();
        let mut incomplete = base(&curve, 2);
        incomplete.points.pop();
        assert!(
            solve_shifted_two_leaf(&curve, 6, 9, &incomplete, curve.generator(), 81, 1).is_err()
        );
        let mut zero_height = base(&curve, 2);
        zero_height.height = 0;
        assert!(
            solve_shifted_two_leaf(&curve, 6, 9, &zero_height, curve.generator(), 81, 1).is_err()
        );
        assert!(
            solve_shifted_two_leaf(&curve, 6, 9, &zero_height, Point::Infinity, 81, 1).is_err()
        );

        // U1^3 and U1^2 V1 have a common affine vertical component.  A
        // one-direction determinant is not promoted to a finite-pair proof.
        let mut first = vec![BigInt::zero(); 16];
        let mut second = vec![BigInt::zero(); 16];
        first[12] = BigInt::one();
        second[8] = BigInt::one();
        let mut work = ShiftedWork::default();
        let left = resultant(&first, &second, true, &mut work);
        let right = resultant(&first, &second, false, &mut work);
        assert!(left.is_empty() || right.is_empty());
    }
}

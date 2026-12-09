//! Reduced lexicographic bases for one polynomial on explicitly split domains.
//! The domain polynomials are products of distinct linear factors. The returned
//! basis generates their ideal together with the input polynomial.
use super::{normalise, Ordering, Poly};
use std::collections::{BTreeMap, BTreeSet};

const MAX_GRID: usize = 200_000;
const MAX_POINTS: usize = 256;
const MAX_VARS: usize = 8;

/// Resource bounds for split-domain basis construction.
///
/// [`Limits::default`] preserves the original bounds. [`Limits::scaled`]
/// permits larger grids and interpolation matrices at a higher memory and
/// computation cost; it does not remove the limits altogether.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Limits {
    max_grid: usize,
    max_points: usize,
}

impl Limits {
    /// Allow up to 4,200,000 grid cells and 600 solution points.
    pub const fn scaled() -> Self {
        Self {
            max_grid: 4_200_000,
            max_points: 600,
        }
    }
}

impl Default for Limits {
    fn default() -> Self {
        Self {
            max_grid: MAX_GRID,
            max_points: MAX_POINTS,
        }
    }
}

fn mul(a: u64, b: u64, p: u64) -> u64 {
    // All operands are reduced and the public entry point requires p < 2^32.
    (a * b) % p
}
fn sub(a: u64, b: u64, p: u64) -> u64 {
    (a + p - b) % p
}
fn power(mut a: u64, mut e: u32, p: u64) -> u64 {
    let mut r = 1;
    while e > 0 {
        if e & 1 != 0 {
            r = mul(r, a, p);
        }
        a = mul(a, a, p);
        e >>= 1;
    }
    r
}

fn staircase(points: &[Vec<u64>]) -> Vec<Vec<u32>> {
    if points[0].is_empty() {
        return vec![vec![]];
    }
    let mut counts = BTreeMap::new();
    for point in points {
        *counts.entry(point[1..].to_vec()).or_insert(0usize) += 1;
    }
    let mut result = Vec::new();
    for i in 0..*counts.values().max().unwrap() {
        let suffixes: Vec<Vec<u64>> = counts
            .iter()
            .filter(|(_, count)| **count > i)
            .map(|(p, _)| p.clone())
            .collect();
        for suffix in staircase(&suffixes) {
            let mut monomial = vec![i as u32];
            monomial.extend(suffix);
            result.push(monomial);
        }
    }
    result
}

fn corners(standard: &[Vec<u32>]) -> Vec<Vec<u32>> {
    let set: BTreeSet<_> = standard.iter().cloned().collect();
    let mut border = BTreeSet::new();
    for monomial in standard {
        for i in 0..monomial.len() {
            let mut m = monomial.clone();
            m[i] += 1;
            if !set.contains(&m) {
                border.insert(m);
            }
        }
    }
    border
        .into_iter()
        .filter(|m| {
            (0..m.len()).all(|i| {
                if m[i] == 0 {
                    return true;
                }
                let mut lower = m.clone();
                lower[i] -= 1;
                set.contains(&lower)
            })
        })
        .collect()
}

fn value(point: &[u64], monomial: &[u32], p: u64) -> u64 {
    point
        .iter()
        .zip(monomial)
        .fold(1, |v, (&x, &e)| mul(v, power(x, e, p), p))
}

// For a dense symmetric degree-four polynomial on three identical ordered
// domains, every permutation of an index triple has the same value. Check
// the coefficients rather than relying on the polynomial's origin: callers
// may pass an arbitrary polynomial to this module.
fn symmetric_grid(
    tensor: &[u64],
    shape: &[usize],
    domains: &[Vec<u64>],
    p: u64,
    grid_size: usize,
) -> Option<Vec<u64>> {
    if shape != [5, 5, 5]
        || domains.len() != 3
        || domains[0].len() < 32
        || domains[0] != domains[1]
        || domains[1] != domains[2]
        || tensor
            .iter()
            .filter(|&&coefficient| coefficient != 0)
            .count()
            < 100
    {
        return None;
    }
    const DEGREE: usize = 5;
    for a in 0..DEGREE {
        for b in 0..DEGREE {
            for c in 0..DEGREE {
                let coefficient = tensor[(a * DEGREE + b) * DEGREE + c];
                if tensor[(b * DEGREE + a) * DEGREE + c] != coefficient
                    || tensor[(a * DEGREE + c) * DEGREE + b] != coefficient
                {
                    return None;
                }
            }
        }
    }
    let width = domains[0].len();
    let mut powers = vec![[1u64; DEGREE]; width];
    for (x, row) in powers.iter_mut().enumerate() {
        for exponent in 1..DEGREE {
            row[exponent] = mul(row[exponent - 1], domains[0][x], p);
        }
    }
    let mut result = vec![0; grid_size];
    for i in 0..width {
        for j in i..width {
            let mut coefficients = [0u64; DEGREE];
            for a in 0..DEGREE {
                for b in 0..DEGREE {
                    if (0..DEGREE).all(|k| tensor[(a * DEGREE + b) * DEGREE + k] == 0) {
                        continue;
                    }
                    let xy = mul(powers[i][a], powers[j][b], p);
                    for k in 0..DEGREE {
                        let coefficient = tensor[(a * DEGREE + b) * DEGREE + k];
                        if coefficient != 0 {
                            coefficients[k] = (coefficients[k] + mul(coefficient, xy, p)) % p;
                        }
                    }
                }
            }
            for k in j..width {
                let mut v = coefficients[DEGREE - 1];
                for exponent in (0..DEGREE - 1).rev() {
                    v = (mul(v, domains[0][k], p) + coefficients[exponent]) % p;
                }
                for [x, y, z] in [
                    [i, j, k],
                    [i, k, j],
                    [j, i, k],
                    [j, k, i],
                    [k, i, j],
                    [k, j, i],
                ] {
                    result[(x * width + y) * width + z] = v;
                }
            }
        }
    }
    Some(result)
}

/// Compute an exact reduced lex basis. Refuses oversized or malformed inputs.
/// `polynomial` uses the same exponent-vector representation as [`super::f4`].
/// Every `domains[i]` must contain the distinct field elements of the monic
/// membership polynomial for variable i. No other equations are implied.
pub fn basis(
    polynomial: &Poly,
    domains: &[Vec<u64>],
    p: u64,
) -> Result<(Vec<Poly>, usize), &'static str> {
    basis_with_limits(polynomial, domains, p, Limits::default())
}

/// Compute an exact reduced lex basis with an explicit resource preset.
/// Use [`Limits::scaled`] to opt in to larger grids and solution sets.
pub fn basis_with_limits(
    polynomial: &Poly,
    domains: &[Vec<u64>],
    p: u64,
    limits: Limits,
) -> Result<(Vec<Poly>, usize), &'static str> {
    let n = domains.len();
    if n == 0
        || n > MAX_VARS
        || p >= (1u64 << 32)
        || !crate::cryptanalysis::challenge_ladder::is_prime_u64(p)
    {
        return Err("unsupported variables or non-prime field");
    }
    let mut grid_size = 1usize;
    for domain in domains {
        if domain.is_empty()
            || domain.iter().any(|&x| x >= p)
            || domain.iter().copied().collect::<BTreeSet<_>>().len() != domain.len()
        {
            return Err("invalid domain");
        }
        grid_size = grid_size
            .checked_mul(domain.len())
            .ok_or("grid too large")?;
        if grid_size > limits.max_grid {
            return Err("grid too large");
        }
    }
    if polynomial.iter().any(|(e, c)| e.len() != n || *c >= p) {
        return Err("invalid polynomial");
    }
    // Contract a dense coefficient tensor against a Vandermonde matrix on
    // each axis, reducing after every multiply-add.
    let mut shape = vec![1usize; n];
    for (exponents, _) in polynomial {
        for (size, &exponent) in shape.iter_mut().zip(exponents) {
            let needed = usize::try_from(exponent)
                .ok()
                .and_then(|e| e.checked_add(1))
                .ok_or("coefficient tensor too large")?;
            *size = (*size).max(needed);
        }
    }
    let tensor_size = shape
        .iter()
        .try_fold(1usize, |a, &b| a.checked_mul(b))
        .filter(|&size| size <= limits.max_grid)
        .ok_or("coefficient tensor too large")?;
    let mut tensor = vec![0u64; tensor_size];
    for (exponents, coefficient) in polynomial {
        let index = exponents
            .iter()
            .zip(&shape)
            .fold(0usize, |i, (&e, &size)| i * size + e as usize);
        tensor[index] = (tensor[index] + coefficient) % p;
    }
    if let Some(values) = symmetric_grid(&tensor, &shape, domains, p, grid_size) {
        tensor = values;
    } else {
        for axis in 0..n {
            let before: usize = shape[..axis].iter().product();
            let after: usize = shape[axis + 1..].iter().product();
            let old = shape[axis];
            let new = domains[axis].len();
            let length = before
                .checked_mul(new)
                .and_then(|v| v.checked_mul(after))
                .filter(|&size| size <= limits.max_grid)
                .ok_or("intermediate tensor too large")?;
            let mut transformed = vec![0u64; length];
            // Every tensor coefficient and power is below p. Only defer the
            // reductions when the sum of `old` maximal products fits in u64.
            let max_product = (p - 1) as u128 * (p - 1) as u128;
            let batch_safe = max_product * old as u128 <= u64::MAX as u128;
            // Each power depends only on x and the exponent, so reuse it across
            // prefixes. The accumulation order for every output remains unchanged.
            for (j, &x) in domains[axis].iter().enumerate() {
                let mut x_power = 1;
                if batch_safe {
                    for exponent in 0..old {
                        for prefix in 0..before {
                            let target_start = (prefix * new + j) * after;
                            for suffix in 0..after {
                                let source = (prefix * old + exponent) * after + suffix;
                                transformed[target_start + suffix] += tensor[source] * x_power;
                            }
                        }
                        x_power = mul(x_power, x, p);
                    }
                    for prefix in 0..before {
                        let target_start = (prefix * new + j) * after;
                        for value in &mut transformed[target_start..target_start + after] {
                            *value %= p;
                        }
                    }
                } else {
                    for exponent in 0..old {
                        for prefix in 0..before {
                            let target_start = (prefix * new + j) * after;
                            for suffix in 0..after {
                                let source = (prefix * old + exponent) * after + suffix;
                                let target = target_start + suffix;
                                transformed[target] =
                                    (transformed[target] + tensor[source] * x_power) % p;
                            }
                        }
                        x_power = mul(x_power, x, p);
                    }
                }
            }
            shape[axis] = new;
            tensor = transformed;
        }
    }
    let mut points = Vec::new();
    for (mut index, &v) in tensor.iter().enumerate() {
        if v != 0 {
            continue;
        }
        let mut point = vec![0; n];
        for i in (0..n).rev() {
            point[i] = domains[i][index % domains[i].len()];
            index /= domains[i].len();
        }
        points.push(point);
        if points.len() > limits.max_points {
            return Err("too many points for interpolation");
        }
    }
    if points.is_empty() {
        return Ok((vec![vec![(vec![0; n], 1)]], 0));
    }
    let standard = staircase(&points);
    let leading = corners(&standard);
    let count = points.len();
    let cols = count + leading.len();
    let mut rows: Vec<Vec<u64>> = points
        .iter()
        .map(|point| {
            standard
                .iter()
                .chain(&leading)
                .map(|m| value(point, m, p))
                .collect()
        })
        .collect();
    for col in 0..count {
        let pivot = (col..count)
            .find(|&row| rows[row][col] != 0)
            .ok_or("singular interpolation matrix")?;
        rows.swap(col, pivot);
        let inverse =
            crate::gcd::int::inv_mod_u64(rows[col][col], p).ok_or("non-invertible pivot")?;
        for j in col..cols {
            rows[col][j] = mul(rows[col][j], inverse, p);
        }
        for row in 0..count {
            if row == col {
                continue;
            }
            let factor = rows[row][col];
            if factor == 0 {
                continue;
            }
            for j in col..cols {
                rows[row][j] = sub(rows[row][j], mul(factor, rows[col][j], p), p);
            }
        }
    }
    let mut result = Vec::new();
    for (j, lead) in leading.iter().enumerate() {
        let mut terms = vec![(lead.clone(), 1)];
        for (i, monomial) in standard.iter().enumerate() {
            let c = rows[i][count + j];
            if c != 0 {
                if monomial >= lead {
                    return Err("invalid interpolation ordering");
                }
                terms.push((monomial.clone(), p - c));
            }
        }
        result.push(normalise(&terms, p, Ordering::Lex));
    }
    Ok((result, count))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::f4_fp::{f4, reduce, F4Options};

    fn membership(variable: usize, roots: &[u64], n: usize, p: u64) -> Poly {
        let mut coefficients = vec![1u64];
        for &root in roots {
            let mut next = vec![0; coefficients.len() + 1];
            for (i, &c) in coefficients.iter().enumerate() {
                next[i] = sub(next[i], mul(c, root, p), p);
                next[i + 1] = (next[i + 1] + c) % p;
            }
            coefficients = next;
        }
        normalise(
            &coefficients
                .iter()
                .enumerate()
                .map(|(i, &c)| {
                    let mut e = vec![0; n];
                    e[variable] = i as u32;
                    (e, c)
                })
                .collect::<Vec<_>>(),
            p,
            Ordering::Lex,
        )
    }

    #[test]
    fn symmetric_grid_matches_direct_evaluation_and_checks_fallbacks() {
        for p in [101u64, 4_294_967_291] {
            let domain: Vec<_> = (p - 32..p).collect();
            let domains = vec![domain.clone(); 3];
            let shape = [5, 5, 5];
            let mut tensor = vec![0; 125];
            for a in 0..5 {
                for b in 0..5 {
                    for c in 0..5 {
                        tensor[(a * 5 + b) * 5 + c] = (a + b + c + 1) as u64;
                    }
                }
            }
            let values = symmetric_grid(&tensor, &shape, &domains, p, 32usize.pow(3)).unwrap();
            let mut powers = vec![[1u128; 5]; 32];
            for (i, row) in powers.iter_mut().enumerate() {
                for e in 1..5 {
                    row[e] = row[e - 1] * domain[i] as u128 % p as u128;
                }
            }
            for i in 0..32 {
                for j in 0..32 {
                    for k in 0..32 {
                        let mut expected = 0u128;
                        for a in 0..5 {
                            for b in 0..5 {
                                for c in 0..5 {
                                    let coefficient = tensor[(a * 5 + b) * 5 + c] as u128;
                                    let xy = powers[i][a] * powers[j][b] % p as u128;
                                    let term = xy * powers[k][c] % p as u128;
                                    expected = (expected + term * coefficient) % p as u128;
                                }
                            }
                        }
                        assert_eq!(values[(i * 32 + j) * 32 + k], expected as u64);
                    }
                }
            }
            let mut asymmetric = tensor.clone();
            asymmetric[25] = (asymmetric[25] + 1) % p;
            assert!(symmetric_grid(&asymmetric, &shape, &domains, p, 32usize.pow(3)).is_none());
            let mut reordered = domains.clone();
            reordered[1].reverse();
            assert!(symmetric_grid(&tensor, &shape, &reordered, p, 32usize.pow(3)).is_none());
            assert!(symmetric_grid(&vec![0; 125], &shape, &domains, p, 32usize.pow(3)).is_none());
        }
    }

    #[test]
    fn symmetric_basis_matches_general_fallback() {
        let p = 4_294_967_291;
        let domain: Vec<_> = (0..32).collect();
        let domains = vec![domain; 3];
        let mut polynomial = Vec::new();
        for a in 0..5 {
            for b in 0..5 {
                for c in 0..5 {
                    if a + b + c != 0 {
                        polynomial.push((vec![a, b, c], u64::from(a + b + c + 1)));
                    }
                }
            }
        }
        let fast = basis(&polynomial, &domains, p).unwrap();
        let mut reordered = domains.clone();
        reordered[1].reverse();
        let general = basis(&polynomial, &reordered, p).unwrap();
        assert_eq!(fast, general);
        assert!(fast.1 > 0);
    }

    #[test]
    fn scaled_limits_are_opt_in_and_remain_bounded() {
        let p = 65_519;
        let roots: Vec<_> = (0..257).collect();
        let domains = vec![roots.clone()];
        assert_eq!(
            basis(&vec![], &domains, p),
            Err("too many points for interpolation")
        );
        let (result, count) = basis_with_limits(&vec![], &domains, p, Limits::scaled()).unwrap();
        assert_eq!(count, roots.len());
        assert_eq!(result, vec![membership(0, &roots, 1, p)]);
        let too_many = vec![(0..601).collect()];
        assert_eq!(
            basis_with_limits(&vec![], &too_many, p, Limits::scaled()),
            Err("too many points for interpolation")
        );

        let big_grid = vec![(0..200_001).collect()];
        let one = vec![(vec![0], 1)];
        assert_eq!(basis(&one, &big_grid, 2_147_483_647), Err("grid too large"));
        let (result, count) =
            basis_with_limits(&one, &big_grid, 2_147_483_647, Limits::scaled()).unwrap();
        assert_eq!((result, count), (vec![one], 0));
        let too_big = vec![(0..162).collect(); 3];
        assert_eq!(
            basis_with_limits(&vec![], &too_big, p, Limits::scaled()),
            Err("grid too large")
        );
    }

    #[test]
    fn agrees_with_f4_on_split_domains() {
        let p = 101;
        let domains = vec![vec![0, 1, 2], vec![0, 1, 2], vec![0, 1]];
        let examples = vec![
            vec![],
            vec![(vec![0, 0, 0], 1)],
            vec![(vec![1, 0, 0], 1), (vec![0, 1, 0], 100)],
            vec![(vec![1, 1, 0], 1), (vec![0, 0, 1], 1), (vec![0, 0, 0], 100)],
        ];
        for poly in examples {
            let poly = normalise(&poly, p, Ordering::Lex);
            let (actual, count) = basis(&poly, &domains, p).unwrap();
            let mut equations = vec![poly.clone()];
            for (i, roots) in domains.iter().enumerate() {
                equations.push(membership(i, roots, 3, p));
            }
            let reference = f4(&equations, 3, p, &F4Options::new(Ordering::Lex, 30));
            assert!(!reference.timed_out && reference.pairs_above_bound == 0);
            for f in &actual {
                assert!(reduce(f, &reference.basis, p, Ordering::Lex).is_empty());
            }
            for f in &reference.basis {
                assert!(reduce(f, &actual, p, Ordering::Lex).is_empty());
            }
            let mut brute = 0;
            for &x in &domains[0] {
                for &y in &domains[1] {
                    for &z in &domains[2] {
                        let point = [x, y, z];
                        let v = poly
                            .iter()
                            .fold(0, |sum, (e, c)| (sum + mul(*c, value(&point, e, p), p)) % p);
                        brute += usize::from(v == 0);
                    }
                }
            }
            assert_eq!(count, brute);
        }
    }

    #[test]
    fn refuses_invalid_and_oversized_inputs() {
        assert!(basis(&vec![], &[vec![0, 0]], 101).is_err());
        assert!(basis(&vec![], &[vec![0]], 15).is_err());
        assert!(basis(&vec![], &[vec![], vec![0]], 101).is_err());
        assert!(basis(&vec![(vec![1, 0], 1)], &[vec![0]], 101).is_err());
        assert!(basis(&vec![], &[(0..257).collect()], 1009).is_err());
    }

    #[test]
    fn asymmetric_domains_match_direct_grid_evaluation() {
        for p in [2u64, 101, 4_294_967_291] {
            let domains = if p == 2 {
                vec![vec![0, 1], vec![1], vec![0, 1]]
            } else {
                vec![vec![0, 1, p - 1], vec![0, 1], vec![0, p - 1, 1]]
            };
            let poly = normalise(
                &[
                    (vec![2, 0, 1], p - 1),
                    (vec![0, 1, 0], 1),
                    (vec![1, 0, 0], 1),
                    (vec![0, 0, 0], p - 1),
                ],
                p,
                Ordering::Lex,
            );
            let (result, count) = basis(&poly, &domains, p).unwrap();
            let evaluate = |poly: &Poly, point: &[u64; 3]| -> u64 {
                let mut sum = 0u128;
                for (exponents, coefficient) in poly {
                    let mut term = *coefficient as u128;
                    for (&x, &exponent) in point.iter().zip(exponents) {
                        for _ in 0..exponent {
                            term = term * x as u128 % p as u128;
                        }
                    }
                    sum = (sum + term) % p as u128;
                }
                sum as u64
            };
            let mut expected = 0;
            for &x in &domains[0] {
                for &y in &domains[1] {
                    for &z in &domains[2] {
                        let point = [x, y, z];
                        if evaluate(&poly, &point) == 0 {
                            expected += 1;
                            assert!(result.iter().all(|f| evaluate(f, &point) == 0));
                        }
                    }
                }
            }
            assert_eq!(count, expected);
        }
    }

    #[test]
    fn tensor_arithmetic_at_field_boundaries() {
        for p in [2u64, 101, 4_294_967_291] {
            let mut values = vec![0, 1, p - 2, p - 1];
            values.sort_unstable();
            values.dedup();
            let domains = vec![values.clone(); 3];
            let polynomial = normalise(
                &[
                    (vec![2, 1, 0], p - 1),
                    (vec![0, 2, 1], p - 1),
                    (vec![1, 0, 2], 1),
                    (vec![0, 0, 0], p - 1),
                ],
                p,
                Ordering::Lex,
            );
            let (basis, count) = basis(&polynomial, &domains, p).unwrap();
            let evaluate = |poly: &Poly, point: &[u64; 3]| -> u64 {
                let mut sum = 0u128;
                for (exponents, coefficient) in poly {
                    let mut term = *coefficient as u128;
                    for (&x, &exponent) in point.iter().zip(exponents) {
                        for _ in 0..exponent {
                            term = term * x as u128 % p as u128;
                        }
                    }
                    sum = (sum + term) % p as u128;
                }
                sum as u64
            };
            let mut expected = 0;
            for &x in &values {
                for &y in &values {
                    for &z in &values {
                        let point = [x, y, z];
                        if evaluate(&polynomial, &point) == 0 {
                            expected += 1;
                            assert!(basis.iter().all(|f| evaluate(f, &point) == 0));
                        }
                    }
                }
            }
            assert_eq!(count, expected);
        }
    }
}

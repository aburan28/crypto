//! Reduced lexicographic bases for one polynomial on explicitly split domains.
//! The domain polynomials are products of distinct linear factors. The returned
//! basis generates their ideal together with the input polynomial.
use super::{normalise, Ordering, Poly};
use std::collections::{BTreeMap, BTreeSet};

const MAX_GRID: usize = 200_000;
const MAX_POINTS: usize = 256;
const MAX_VARS: usize = 8;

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

/// Compute an exact reduced lex basis. Refuses oversized or malformed inputs.
/// `polynomial` uses the same exponent-vector representation as [`super::f4`].
/// Every `domains[i]` must contain the distinct field elements of the monic
/// membership polynomial for variable i. No other equations are implied.
pub fn basis(
    polynomial: &Poly,
    domains: &[Vec<u64>],
    p: u64,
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
        if grid_size > MAX_GRID {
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
            *size = (*size).max(exponent as usize + 1);
        }
    }
    let tensor_size = shape
        .iter()
        .try_fold(1usize, |a, &b| a.checked_mul(b))
        .filter(|&size| size <= MAX_GRID)
        .ok_or("coefficient tensor too large")?;
    let mut tensor = vec![0u64; tensor_size];
    for (exponents, coefficient) in polynomial {
        let index = exponents
            .iter()
            .zip(&shape)
            .fold(0usize, |i, (&e, &size)| i * size + e as usize);
        tensor[index] = (tensor[index] + coefficient) % p;
    }
    for axis in 0..n {
        let before: usize = shape[..axis].iter().product();
        let after: usize = shape[axis + 1..].iter().product();
        let old = shape[axis];
        let new = domains[axis].len();
        let length = before
            .checked_mul(new)
            .and_then(|v| v.checked_mul(after))
            .filter(|&size| size <= MAX_GRID)
            .ok_or("intermediate tensor too large")?;
        let mut transformed = vec![0u64; length];
        // Every tensor coefficient and power is below p. Only defer the
        // reductions when the sum of `old` maximal products fits in u64.
        let max_product = (p - 1) as u128 * (p - 1) as u128;
        let batch_safe = max_product * old as u128 <= u64::MAX as u128;
        // Precompute a bounded table of coordinate powers, then process one
        // prefix at a time to improve locality without recomputing powers.
        // Large tables and axes with no reuse take the existing path.
        let table_len = new.checked_mul(old).filter(|&size| size <= 8192);
        if let Some(table_len) = table_len.filter(|_| before > 1) {
            let mut powers = vec![1u64; table_len];
            for (j, &x) in domains[axis].iter().enumerate() {
                for exponent in 1..old {
                    powers[j * old + exponent] = mul(powers[j * old + exponent - 1], x, p);
                }
            }
            for prefix in 0..before {
                for j in 0..new {
                    let target_start = (prefix * new + j) * after;
                    if batch_safe {
                        for exponent in 0..old {
                            let x_power = powers[j * old + exponent];
                            for suffix in 0..after {
                                let source = (prefix * old + exponent) * after + suffix;
                                transformed[target_start + suffix] += tensor[source] * x_power;
                            }
                        }
                        for value in &mut transformed[target_start..target_start + after] {
                            *value %= p;
                        }
                    } else {
                        for exponent in 0..old {
                            let x_power = powers[j * old + exponent];
                            for suffix in 0..after {
                                let source = (prefix * old + exponent) * after + suffix;
                                let target = target_start + suffix;
                                transformed[target] =
                                    (transformed[target] + tensor[source] * x_power) % p;
                            }
                        }
                    }
                }
            }
        } else {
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
        }
        shape[axis] = new;
        tensor = transformed;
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
        if points.len() > MAX_POINTS {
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

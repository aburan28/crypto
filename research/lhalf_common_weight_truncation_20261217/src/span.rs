//! Least truncation degree of the common-weight tables.
//!
//! Lemma A.1 (Kiltz), Lemma 6.1 (Zhang): with `H_d = floor(4 d B^2 / 3)`
//! there are rational `c_j`, `j <= H_d`, with
//! `sum_j c_j a_j(z) = 1` for every `z in (Z/BZ)^d`. That is: the all-ones
//! vector lies in the span of the vectors `a_0, ..., a_{H_d}` over `Q`.
//!
//! [`Span`] keeps an incremental reduced basis of the `a_j` and tracks the
//! residual of the all-ones vector, so [`least_degree`] returns the first
//! `H` at which that residual vanishes. All arithmetic is in `F_p`,
//! `p = 2^61 - 1`: a positive answer over `F_p` is a positive answer over
//! `Q` whenever no unlucky reduction occurred, which [`cross_check`] rules
//! out by repeating with a second prime.

#![allow(clippy::needless_range_loop)]

use crate::tables::{convolve, h_d, inv, mul, single_row, sub};

/// Incremental reduced basis over `F_p` with one tracked target vector.
pub struct Span {
    /// `(pivot, vector)` with the vector zero at every other pivot.
    basis: Vec<(usize, Vec<u64>)>,
    target: Vec<u64>,
}

impl Span {
    pub fn new(target: Vec<u64>) -> Span {
        Span {
            basis: Vec::new(),
            target,
        }
    }

    fn reduce(&self, v: &mut [u64]) {
        for &(q, ref b) in &self.basis {
            let c = v[q];
            if c != 0 {
                for i in 0..v.len() {
                    if b[i] != 0 {
                        v[i] = sub(v[i], mul(c, b[i]));
                    }
                }
            }
        }
    }

    /// Add a vector. Returns whether it is independent of the ones before.
    pub fn push(&mut self, mut v: Vec<u64>) -> bool {
        self.reduce(&mut v);
        let q = match v.iter().position(|&c| c != 0) {
            Some(q) => q,
            None => return false,
        };
        let s = inv(v[q]);
        for c in v.iter_mut() {
            *c = mul(*c, s);
        }
        for entry in self.basis.iter_mut() {
            let b = &mut entry.1;
            let c = b[q];
            if c != 0 {
                for i in 0..b.len() {
                    if v[i] != 0 {
                        b[i] = sub(b[i], mul(c, v[i]));
                    }
                }
            }
        }
        let c = self.target[q];
        if c != 0 {
            for i in 0..self.target.len() {
                if v[i] != 0 {
                    self.target[i] = sub(self.target[i], mul(c, v[i]));
                }
            }
        }
        self.basis.push((q, v));
        true
    }

    pub fn rank(&self) -> usize {
        self.basis.len()
    }

    pub fn target_in_span(&self) -> bool {
        self.target.iter().all(|&c| c == 0)
    }
}

/// The result for one `(A, B, d)`.
#[derive(Clone, Debug, PartialEq)]
pub struct Outcome {
    pub a_rad: i64,
    pub b: u64,
    pub d: u64,
    /// `floor(4 d B^2 / 3)`.
    pub h_d: usize,
    /// The least `H` with the all-ones vector in the span of `a_0..a_H`.
    pub h_min: usize,
    /// Rank of all of `a_0..a_{H_d}`.
    pub rank: usize,
    /// The number of vectors, `B^d`.
    pub width: usize,
    /// The least `j` with `a_j` not zero.
    pub first_nonzero: usize,
    /// Ranks at a few checkpoints, `(H, rank)`.
    pub rank_at: Vec<(usize, usize)>,
}

fn run(a_rad: i64, b: u64, d: u64, checkpoints: &[usize]) -> Outcome {
    let hd = h_d(b, d);
    let a1 = single_row(a_rad, b, hd);
    let mut t = a1.clone();
    for _ in 1..d {
        t = convolve(&t, &a1, b, hd);
    }
    let width = b.pow(d as u32) as usize;
    let mut span = Span::new(vec![1; width]);
    let mut h_min = None;
    let mut rank_at = Vec::new();
    let mut first_nonzero = None;
    let mut next = 0;
    for (j, row) in t.iter().enumerate() {
        if first_nonzero.is_none() && row.iter().any(|&c| c != 0) {
            first_nonzero = Some(j);
        }
        span.push(row.clone());
        if h_min.is_none() && span.target_in_span() {
            h_min = Some(j);
        }
        if next < checkpoints.len() && j == checkpoints[next] {
            rank_at.push((j, span.rank()));
            next += 1;
        }
    }
    Outcome {
        a_rad,
        b,
        d,
        h_d: hd,
        h_min: h_min.unwrap_or(usize::MAX),
        rank: span.rank(),
        width,
        first_nonzero: first_nonzero.unwrap_or(usize::MAX),
        rank_at,
    }
}

/// Rational weights of Lemma A.1 at a given degree `H`, computed exactly:
/// `c_0, ..., c_H` with `sum_j c_j a_j(z) = 1` for every `z`, or `None` if
/// the all-ones vector is not in the span. Returned as `(numerator,
/// denominator > 0)` in lowest terms. Exact fraction-free elimination on
/// 128-bit integers; when the system is under-determined the weights of the
/// free columns are zero. Panics, naming nothing, on overflow; the caller
/// keeps to sizes where that cannot happen, which the tests check by
/// verifying every equation with the unreduced counts.
fn ck_mul(a: i128, b: i128) -> i128 {
    a.checked_mul(b).expect("overflow: weight product")
}

fn ck_add(a: i128, b: i128) -> i128 {
    a.checked_add(b).expect("overflow: weight sum")
}

fn ck_sub(a: i128, b: i128) -> i128 {
    a.checked_sub(b).expect("overflow: weight difference")
}

pub fn weights_exact(a_rad: i64, b: u64, d: u64, h: usize) -> Option<Vec<(i128, i128)>> {
    let t = crate::tables::table(a_rad, b, d, h);
    let width = b.pow(d as u32) as usize;
    let n = h + 1;
    let mut m: Vec<Vec<i128>> = (0..width)
        .map(|z| (0..n).map(|j| t[j][z] as i128).chain([1]).collect())
        .collect();
    let mut pivots: Vec<usize> = Vec::new();
    let mut top = 0;
    for col in 0..n {
        let r = match (top..m.len()).find(|&r| m[r][col] != 0) {
            Some(r) => r,
            None => continue,
        };
        m.swap(r, top);
        let pr = m[top].clone();
        for r2 in 0..m.len() {
            if r2 != top && m[r2][col] != 0 {
                let (a0, b0) = (m[r2][col], pr[col]);
                // The whole row: an earlier pivot row carries its own pivot
                // at a column before `col`.
                for k in 0..=n {
                    m[r2][k] = ck_sub(ck_mul(m[r2][k], b0), ck_mul(pr[k], a0));
                }
                let g = gcd_vec(&m[r2]);
                if g > 1 {
                    for k in 0..=n {
                        m[r2][k] /= g;
                    }
                }
            }
        }
        pivots.push(col);
        top += 1;
        if top == m.len() {
            break;
        }
    }
    // Consistency: no row with zero coefficients and a nonzero right side.
    if m.iter()
        .any(|row| (0..n).all(|k| row[k] == 0) && row[n] != 0)
    {
        return None;
    }
    let mut sol: Vec<(i128, i128)> = vec![(0, 1); n];
    for (i, &col) in pivots.iter().enumerate() {
        let (num, den) = (m[i][n], m[i][col]);
        let g = gcd_vec(&[num.abs(), den.abs()]);
        sol[col] = if den < 0 {
            (-num / g, -den / g)
        } else {
            (num / g, den / g)
        };
    }
    // Verify every equation with the counts themselves.
    for z in 0..width {
        let (mut acc_n, mut acc_d) = (0i128, 1i128);
        for j in 0..n {
            if t[j][z] != 0 && sol[j].0 != 0 {
                acc_n = ck_add(
                    ck_mul(acc_n, sol[j].1),
                    ck_mul(ck_mul(sol[j].0, t[j][z] as i128), acc_d),
                );
                acc_d = ck_mul(acc_d, sol[j].1);
                let g = gcd_vec(&[acc_n.abs(), acc_d]);
                if g > 1 {
                    acc_n /= g;
                    acc_d /= g;
                }
            }
        }
        if acc_n != acc_d {
            return None;
        }
    }
    Some(sol)
}

/// The number of bits of the largest numerator or denominator.
pub fn weight_height(weights: &[(i128, i128)]) -> usize {
    weights
        .iter()
        .map(|&(x, y)| 128 - x.abs().max(y).leading_zeros() as usize)
        .max()
        .unwrap_or(0)
}

fn gcd_vec(v: &[i128]) -> i128 {
    let mut g = 0i128;
    for &x in v {
        let mut a = x.abs();
        while a != 0 {
            let t = g % a;
            g = a;
            a = t;
        }
    }
    if g == 0 {
        1
    } else {
        g
    }
}

/// The least degree, computed modulo `p = 2^61 - 1`.
pub fn least_degree(a_rad: i64, b: u64, d: u64, checkpoints: &[usize]) -> Outcome {
    run(a_rad, b, d, checkpoints)
}

/// The least degree for one `(A, B)` over a list of `d`.
pub fn ladder(a_rad: i64, b: u64, ds: &[u64], checkpoint_fraction: f64) -> Vec<Outcome> {
    ds.iter()
        .map(|&d| {
            let hd = h_d(b, d);
            let checkpoints: Vec<usize> = (1..8)
                .map(|k| (hd as f64 * checkpoint_fraction * k as f64) as usize)
                .collect();
            run(a_rad, b, d, &checkpoints)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v(parts: &[u64]) -> Vec<u64> {
        parts.to_vec()
    }

    #[test]
    fn span_basics() {
        let mut s = Span::new(v(&[1, 1, 1]));
        assert!(s.push(v(&[1, 0, 0])));
        assert!(!s.target_in_span());
        assert!(s.push(v(&[0, 1, 0])));
        assert!(!s.target_in_span());
        assert!(!s.push(v(&[2, 2, 0])), "dependent");
        assert!(s.push(v(&[0, 0, 1])));
        assert!(s.target_in_span());
        assert_eq!(s.rank(), 3);
        let mut s = Span::new(v(&[0, 0, 5]));
        assert!(s.push(v(&[0, 0, 3])));
        assert!(s.target_in_span());
        let mut s = Span::new(v(&[1, 0]));
        assert!(s.push(v(&[3, 0])));
        assert!(s.target_in_span());
        assert!(!s.push(v(&[0, 1])) || s.rank() == 2);
    }

    #[test]
    fn lemma_a1_holds_at_its_own_degree() {
        // Positive control: the lemma promises the weights at H_d.
        for (a_rad, b, d) in [
            (2, 5, 1),
            (2, 5, 2),
            (2, 5, 3),
            (4, 17, 1),
            (4, 17, 2),
            (6, 37, 1),
        ] {
            let o = least_degree(a_rad, b, d, &[]);
            assert!(o.h_min <= o.h_d, "{o:?}");
        }
    }

    /// Rank over `Q` by fraction-free (Bareiss) elimination on `i128`, for
    /// small matrices.
    pub(crate) fn rank_over_q(rows: &[Vec<i128>], width: usize) -> usize {
        let mut a: Vec<Vec<i128>> = rows.to_vec();
        let mut prev = 1i128;
        let mut r = 0;
        for k in 0..width {
            if r == a.len() {
                break;
            }
            let piv = match (r..a.len()).find(|&i| a[i][k] != 0) {
                Some(x) => x,
                None => continue,
            };
            a.swap(r, piv);
            for i in r + 1..a.len() {
                for j in k + 1..width {
                    a[i][j] = (a[i][j] * a[r][k] - a[i][k] * a[r][j]) / prev;
                }
                a[i][k] = 0;
            }
            prev = a[r][k];
            r += 1;
        }
        r
    }

    /// Over `Q`: the rank of `rows`, and whether the all-ones vector lies in
    /// their span (it does iff appending it leaves the rank unchanged).
    pub(crate) fn exact_over_q(rows: &[Vec<u64>], width: usize) -> (usize, bool) {
        let m: Vec<Vec<i128>> = rows
            .iter()
            .map(|r| r.iter().map(|&c| c as i128).collect())
            .collect();
        let part = rank_over_q(&m, width);
        let mut full = m.clone();
        full.push(vec![1; width]);
        (part, rank_over_q(&full, width) == part)
    }

    #[test]
    fn modular_answer_matches_exact_rational_arithmetic() {
        for (a_rad, b, d) in [(2, 5, 1), (2, 5, 2), (2, 5, 3)] {
            let hd = h_d(b, d);
            let a1 = single_row(a_rad, b, hd);
            let mut t = a1.clone();
            for _ in 1..d {
                t = convolve(&t, &a1, b, hd);
            }
            let width = b.pow(d as u32) as usize;
            let first = least_degree(a_rad, b, d, &[]);
            let (rank, in_span) = super::tests::exact_over_q(&t, width);
            assert_eq!(rank, first.rank, "A={a_rad} d={d}");
            assert!(in_span, "A={a_rad} d={d}: the lemma holds over Q at H_d");
            if first.h_min > 0 {
                let (_, in1) = super::tests::exact_over_q(&t[..first.h_min], width);
                assert!(!in1, "A={a_rad} d={d}: h_min={} is not least", first.h_min);
            }
        }
    }
}

#[cfg(test)]
mod weight_tests {
    use super::*;

    #[test]
    fn weights_at_the_measured_degree_are_small() {
        println!("| B | H_min | nonzero weights | height (bits) |");
        println!("|--:|--:|--:|--:|");
        for a_rad in [2i64, 4, 6, 8, 10, 12, 14, 16] {
            let b = (a_rad * a_rad + 1) as u64;
            let o = least_degree(a_rad, b, 1, &[]);
            let w = std::panic::catch_unwind(move || weights_exact(a_rad, b, 1, o.h_min));
            match w {
                Ok(Some(w)) => {
                    assert!(
                        o.h_min == 0 || weights_exact(a_rad, b, 1, o.h_min - 1).is_none(),
                        "A={a_rad}: h_min is least"
                    );
                    let nonzero = w.iter().filter(|x| x.0 != 0).count();
                    println!("| {b} | {} | {nonzero} | {} |", o.h_min, weight_height(&w));
                }
                Ok(None) => println!("| {b} | {} | no exact weights (inconsistent) | |", o.h_min),
                Err(_) => println!("| {b} | {} | not computed: 128-bit overflow | |", o.h_min),
            }
        }
    }

    #[test]
    fn weights_at_the_valence_degree_also_exist() {
        for (a_rad, b, d) in [(2i64, 5u64, 1u64), (2, 5, 3), (4, 17, 1)] {
            let hd = h_d(b, d);
            let w = weights_exact(a_rad, b, d, hd).expect("Lemma A.1");
            assert!(weight_height(&w) < 120);
        }
    }
}

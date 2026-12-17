//! The common-weight tables of Lemma A.1 (Kiltz), Lemma 6.1 (Zhang).
//!
//! `B = A^2 + 1`, `A` even. For `z in (Z/BZ)^d`,
//!
//! ```text
//!   a_j(z) = #{ (v, w) in Z^2d : v + A w = z (mod B),  ||v||^2 + ||w||^2 = j }
//! ```
//!
//! [`single_row`] tabulates `d = 1` by enumeration; [`convolve`] builds the
//! `d`-row table from the `(d-1)`-row table and the single-row table. Counts
//! are kept modulo a 61-bit prime; [`marginal`] is an independent oracle for
//! the sum over `z`, the number of representations of `j` as a sum of `2d`
//! squares.

pub const P: u64 = (1u64 << 61) - 1;

pub fn mul(a: u64, b: u64) -> u64 {
    ((a as u128 * b as u128) % P as u128) as u64
}

pub fn add(a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= P {
        s - P
    } else {
        s
    }
}

pub fn sub(a: u64, b: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + P - b
    }
}

pub fn inv(a: u64) -> u64 {
    assert!(a != 0);
    pow(a, P - 2)
}

fn pow(mut a: u64, mut e: u64) -> u64 {
    let mut acc = 1u64;
    while e != 0 {
        if e & 1 == 1 {
            acc = mul(acc, a);
        }
        a = mul(a, a);
        e >>= 1;
    }
    acc
}

/// `floor(4 d B^2 / 3)`: the truncation degree `H_d` of Lemma A.1, with
/// `N0 = 4B`.
pub fn h_d(b: u64, d: u64) -> usize {
    ((4 * d * b * b) / 3) as usize
}

/// The single-row table `a_j(z)` for `j <= h` and `z in Z/BZ`.
pub fn single_row(a_rad: i64, b: u64, h: usize) -> Vec<Vec<u64>> {
    let k = (h as f64).sqrt().ceil() as i64;
    let mut t = vec![vec![0u64; b as usize]; h + 1];
    for v in -k..=k {
        for w in -k..=k {
            let j = (v * v + w * w) as usize;
            if j > h {
                continue;
            }
            let z = (v + a_rad * w).rem_euclid(b as i64) as usize;
            t[j][z] = add(t[j][z], 1);
        }
    }
    t
}

/// The `(k+1)`-row table from the `k`-row table `t` and the single-row
/// table `a1`, truncated at `h`.
pub fn convolve(t: &[Vec<u64>], a1: &[Vec<u64>], b: u64, h: usize) -> Vec<Vec<u64>> {
    let k = t[0].len();
    assert_eq!(a1.len(), h + 1);
    let mut out = vec![vec![0u64; k * b as usize]; h + 1];
    for (j1, row) in t.iter().enumerate() {
        for (z1, &c1) in row.iter().enumerate() {
            if c1 == 0 {
                continue;
            }
            for (j2, row2) in a1.iter().enumerate() {
                if j1 + j2 > h {
                    break;
                }
                let dst = &mut out[j1 + j2];
                for (z2, &c2) in row2.iter().enumerate() {
                    if c2 != 0 {
                        dst[z1 + z2 * k] = add(dst[z1 + z2 * k], mul(c1, c2));
                    }
                }
            }
        }
    }
    out
}

/// The `d`-row table truncated at `h`, by enumeration and convolution.
pub fn table(a_rad: i64, b: u64, d: u64, h: usize) -> Vec<Vec<u64>> {
    let a1 = single_row(a_rad, b, h);
    let mut t = a1.clone();
    for _ in 1..d {
        t = convolve(&t, &a1, b, h);
    }
    t
}

/// The number of representations of `j` as a sum of `2d` squares, for
/// `j <= h`: the coefficients of `(sum_{k in Z} x^{k^2})^{2d}`.
pub fn marginal(d: u64, h: usize) -> Vec<u64> {
    let k = (h as f64).sqrt().ceil() as i64;
    let mut f = vec![0u128; h + 1];
    for i in -k..=k {
        if (i * i) as usize <= h {
            f[(i * i) as usize] += 1;
        }
    }
    let mut acc = vec![0u128; h + 1];
    acc[0] = 1;
    for _ in 0..2 * d {
        let mut out = vec![0u128; h + 1];
        for (i, &c) in acc.iter().enumerate() {
            if c == 0 {
                continue;
            }
            for (j, &e) in f.iter().enumerate() {
                if i + j <= h && e != 0 {
                    out[i + j] += c * e;
                }
            }
        }
        acc = out;
    }
    acc.iter().map(|&c| (c % P as u128) as u64).collect()
}

#[cfg(test)]
#[allow(clippy::needless_range_loop)]
mod tests {
    use super::*;

    #[test]
    fn single_row_marginal_is_sum_of_two_squares() {
        // r_2(j) = 4 (d1(j) - d3(j)).
        let h = 200;
        let t = single_row(2, 5, h);
        for j in 0..=h {
            let mut d1 = 0;
            let mut d3 = 0;
            for k in 1..=j {
                if j % k == 0 {
                    if k % 4 == 1 {
                        d1 += 1;
                    } else if k % 4 == 3 {
                        d3 += 1;
                    }
                }
            }
            let r2 = if j == 0 { 1 } else { 4 * (d1 - d3) };
            let s: u64 = t[j].iter().fold(0u64, |acc, &c| add(acc, c));
            assert_eq!(s, r2 % P, "j={j}");
        }
    }

    #[test]
    fn convolved_marginals_match_the_theta_power() {
        for (a_rad, b, d) in [(2, 5, 2), (2, 5, 4), (4, 17, 2)] {
            let h = h_d(b, d);
            let t = table(a_rad, b, d, h);
            let m = marginal(d, h);
            for j in (0..=h).step_by(7) {
                let s: u64 = t[j].iter().fold(0u64, |acc, &c| add(acc, c));
                assert_eq!(s, m[j], "A={a_rad} B={b} d={d} j={j}");
            }
        }
    }

    #[test]
    fn counts_are_below_the_modulus() {
        // The largest entry of a small table against an exact u128 recount.
        let (a_rad, b, d) = (2, 5, 3);
        let h = 120;
        let t = table(a_rad, b, d, h);
        let k = (h as f64).sqrt().ceil() as i64;
        let mut exact = vec![0u128; b as usize * b as usize * b as usize];
        for v1 in -k..=k {
            for w1 in -k..=k {
                for v2 in -k..=k {
                    for w2 in -k..=k {
                        for v3 in -k..=k {
                            for w3 in -k..=k {
                                let j = v1 * v1 + w1 * w1 + v2 * v2 + w2 * w2 + v3 * v3 + w3 * w3;
                                if j as usize != 50 {
                                    continue;
                                }
                                let z = (v1 + a_rad * w1).rem_euclid(b as i64) as usize
                                    + b as usize
                                        * ((v2 + a_rad * w2).rem_euclid(b as i64) as usize
                                            + b as usize
                                                * (v3 + a_rad * w3).rem_euclid(b as i64) as usize);
                                exact[z] += 1;
                            }
                        }
                    }
                }
            }
        }
        for (z, &e) in exact.iter().enumerate() {
            assert_eq!(t[50][z] as u128, e, "z={z}");
        }
    }
}

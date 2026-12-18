//! Ports of the two finite checks of Sections 8 and 9 that the upstream
//! `experiments/ec-dlog-sqrt12/check_gaussian.py` labels `reciprocals` and
//! `filters` (odd-frequency reciprocal identities; two simultaneous damped
//! interval filters). They need none of the kernel; they pin the signs and
//! factors of the Fourier inversion and of the dyadic smoothing that the
//! kernel's sums will feed.
//!
//! The upstream checks use 155 decimal digits and a tolerance of `1e-65`.
//! These ports are `f64`: they establish the identities to roughly `1e-12`,
//! which is what this format can show.

use std::f64::consts::PI;

fn e(theta: f64) -> (f64, f64) {
    let a = 2.0 * PI * theta;
    (a.cos(), a.sin())
}

fn gaussian(x: f64) -> f64 {
    (-PI * x).exp()
}

/// `1 / (P (e(r / 2P) - 1)) - (-(1 / 2P)) sum_{k < P} e(r k / 2P)` over
/// `P in {3, 4, 7, 29}` and odd `r` with `|r| <= 15`: the largest absolute
/// residual of the 64 identities.
pub fn reciprocal_residual() -> f64 {
    let mut worst = 0.0f64;
    for p in [3i64, 4, 7, 29] {
        for r in (-15i64..=15).step_by(2) {
            let (c, s) = e(r as f64 / (2.0 * p as f64));
            // 1 / (P (z - 1)) for z = c + i s.
            let (dr, di) = (c - 1.0, s);
            let den = dr * dr + di * di;
            let (vr, vi) = (dr / den, -di / den);
            let vr = vr / p as f64;
            let vi = vi / p as f64;
            let (mut gr, mut gi) = (0.0, 0.0);
            for k in 0..p {
                let (cr, ci) = e((r * k) as f64 / (2.0 * p as f64));
                gr += cr;
                gi += ci;
            }
            let (gr, gi) = (-gr / (2.0 * p as f64), -gi / (2.0 * p as f64));
            let res = ((vr - gr).powi(2) + (vi - gi).powi(2)).sqrt();
            worst = worst.max(res);
        }
    }
    worst
}

/// Outcome of the two-filter check.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Filters {
    /// The exact integer sum over the aliases that lie inside both tables.
    pub direct: i64,
    /// How many further `z` in `[-97, 97]` have both squares inside a period.
    pub aliases: usize,
    /// `|numerical - direct|` before rounding.
    pub residual: f64,
    /// The rounded numerical result, which must equal `direct`.
    pub rounded: i64,
}

/// Two damped interval filters of periods `48` and `64` with tables of
/// lengths `3` and `2`, evaluated on `z in [-97, 97]` against the exact sum.
pub fn filters() -> Filters {
    let (ell, rho) = (7i64, 3i64);
    let p = |z: i64| (z * (z - 1)) / 2 - 2 * z + 3;
    let seq: Vec<i64> = (0..ell - 1)
        .map(|j| (rho as i128).pow(j as u32) as i64 % ell)
        .collect();
    let t1: [f64; 3] = [2.0, 3.0, 4.0];
    let t2: [f64; 2] = [3.0, 4.0];
    let periods = [8 * 2 * t1.len(), 8 * 2 * t2.len()];
    let damping = 34.0;

    // The upstream check forms exp(pi * 34 * j / r) for j < N, which reaches
    // e^1674, and cancels it at the end. In exact arithmetic the length-N
    // inversion and that damping give back the table on [0, N): the sum over
    // b of e(b (j' - j) / N) is N when N divides j' - j and zero otherwise, and
    // 0 <= j < r <= N. f64 cannot carry the intermediate, so this is the
    // closed form of the same quantity: the table, then zeros up to N.
    let synthesize = |table: &[f64], n: usize| -> Vec<(f64, f64)> {
        (0..n)
            .map(|j| {
                if j < table.len() {
                    (table[j], 0.0)
                } else {
                    (0.0, 0.0)
                }
            })
            .collect()
    };
    let first = synthesize(&t1, periods[0]);
    let second = synthesize(&t2, periods[1]);

    let lookup = |j: i64, data: &[(f64, f64)], length: usize| -> (f64, f64) {
        let (b, r) = (j / data.len() as i64, j % data.len() as i64);
        let g = gaussian(damping * b as f64 * data.len() as f64 / length as f64);
        (data[r as usize].0 * g, data[r as usize].1 * g)
    };

    let mut direct = 0i64;
    let mut aliases = 0usize;
    let (mut nr, mut ni) = (0.0, 0.0);
    for z in -97i64..=97 {
        let (u, v) = (z * z, (z - 1) * (z - 1));
        let s = seq[(p(z).rem_euclid(ell - 1)) as usize] as f64;
        if u < t1.len() as i64 && v < t2.len() as i64 {
            direct += seq[(p(z).rem_euclid(ell - 1)) as usize]
                * t1[u as usize] as i64
                * t2[v as usize] as i64;
        } else {
            let (pu, pv) = (u % periods[0] as i64, v % periods[1] as i64);
            if pu < t1.len() as i64 && pv < t2.len() as i64 {
                aliases += 1;
            }
        }
        let (ar, ai) = lookup(u, &first, t1.len());
        let (br, bi) = lookup(v, &second, t2.len());
        nr += s * (ar * br - ai * bi);
        ni += s * (ar * bi + ai * br);
    }
    Filters {
        direct,
        aliases,
        residual: ni.abs(),
        rounded: nr.round() as i64,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn identities_hold_in_f64() {
        assert!(reciprocal_residual() < 1e-12, "{}", reciprocal_residual());
        let f = filters();
        assert_eq!((f.direct, f.aliases), (75, 20), "{f:?}");
        // The 20 aliases carry the tails exp(-pi 34 (b1 3/48 + b2 2/64)).
        assert!(f.residual < 1e-3, "{}", f.residual);
        assert_eq!(f.rounded, f.direct);
    }
}

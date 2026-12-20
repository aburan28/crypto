//! Digit recovery by weighted sphere sums (Section 4.2), on the exact port.
//!
//! The preprint recovers a witness from a nonzero sphere sum by trying every
//! value of the top digit and keeping a subsum that is nonzero, at most
//! `a (2 floor(sqrt J_*) + 1)` further queries in all. On a sphere with a
//! single nonzero term the same digits follow from sums weighted by the
//! digit: with `S_0 = sum Omega(i)` and `S_t = sum Omega(i) x_t`, the digits
//! are `S_t / S_0`. The weighted sums are the same pass over the sphere as
//! `S_0` itself.
//!
//! Unit of the counts here: one evaluation of the gate `Omega`. What a
//! weighted sum costs inside the lattice routine of Sections 8 and 9 is not
//! measured.

use crate::port::WeightOracle;

/// A result with the number of gate evaluations that produced it.
#[derive(Clone, Debug)]
pub struct Probed<T> {
    pub value: T,
    pub probes: u64,
}

/// The port's `sphere_sum`, with the gate evaluations counted.
pub fn subsum(o: &mut WeightOracle, c: i64, k: usize, j: u64, b: u64, probes: &mut u64) -> u64 {
    if k == 0 {
        *probes += 1;
        return if j == 0 { o.omega_i(c) } else { 0 };
    }
    let p = o.net.curve.p as u128;
    let r = (j as f64).sqrt().floor() as i64;
    let place = b.pow((k - 1) as u32) as i64;
    let mut total = 0u128;
    for x in -r..=r {
        let xx = (x * x) as u64;
        if xx > j {
            continue;
        }
        total = (total + subsum(o, c + x * place, k - 1, j - xx, b, probes) as u128) % p;
    }
    total as u64
}

/// The preprint's recovery: the port's `extract_witness`, with the gate
/// evaluations counted.
pub fn extract(
    o: &mut WeightOracle,
    c: i64,
    k: usize,
    j: u64,
    b: u64,
) -> Probed<Option<(i64, Vec<i64>)>> {
    let mut probes = 0u64;
    let value = extract_inner(o, c, k, j, b, &mut probes);
    Probed { value, probes }
}

fn extract_inner(
    o: &mut WeightOracle,
    c: i64,
    k: usize,
    j: u64,
    b: u64,
    probes: &mut u64,
) -> Option<(i64, Vec<i64>)> {
    if k == 0 {
        *probes += 1;
        return if j == 0 && o.omega_i(c) != 0 {
            Some((c, vec![]))
        } else {
            None
        };
    }
    let r = (j as f64).sqrt().floor() as i64;
    let place = b.pow((k - 1) as u32) as i64;
    for x in -r..=r {
        let xx = (x * x) as u64;
        if xx > j {
            continue;
        }
        let c2 = c + x * place;
        if subsum(o, c2, k - 1, j - xx, b, probes) != 0 {
            if let Some((i, mut lower)) = extract_inner(o, c2, k - 1, j - xx, b, probes) {
                lower.push(x);
                return Some((i, lower));
            }
        }
    }
    None
}

/// One exhaustive pass over the sphere `|x|^2 = j`: the plain sum and the
/// sums weighted by each digit and by the value `val(x)`, all modulo `p`.
#[derive(Clone, Debug)]
pub struct Weighted {
    pub sum: u64,
    pub digits: Vec<u64>,
    pub value: u64,
    /// The number of terms with a nonzero gate value. The digits are those of
    /// the witness only when this is one (Lemma 4.1 gives such spheres).
    pub nonzero: usize,
}

pub fn weighted(o: &mut WeightOracle, c: i64, k: usize, j: u64, b: u64) -> Probed<Weighted> {
    let mut probes = 0u64;
    let p = o.net.curve.p as i128;
    let mut sum = 0i128;
    let mut value = 0i128;
    let mut nonzero = 0usize;
    let mut digits = vec![0i128; k];
    let mut x = vec![0i64; k];
    sphere(k, j, 0, &mut x, &mut |x| {
        probes += 1;
        let mut val = 0i64;
        let mut place = 1i64;
        for &xt in x.iter() {
            val += xt * place;
            place *= b as i64;
        }
        let omega = o.omega_i(c + val) as i128;
        nonzero += usize::from(omega != 0 && p != 1);
        sum = (sum + omega).rem_euclid(p);
        value = (value + omega * val as i128).rem_euclid(p);
        for (t, &xt) in x.iter().enumerate() {
            digits[t] = (digits[t] + omega * xt as i128).rem_euclid(p);
        }
    });
    Probed {
        value: Weighted {
            sum: sum as u64,
            digits: digits.iter().map(|d| *d as u64).collect(),
            value: value as u64,
            nonzero,
        },
        probes,
    }
}

fn sphere(k: usize, j: u64, pos: usize, x: &mut [i64], f: &mut dyn FnMut(&[i64])) {
    if pos == k {
        if j == 0 {
            f(x);
        }
        return;
    }
    let r = (j as f64).sqrt().floor() as i64;
    for v in -r..=r {
        let vv = (v * v) as u64;
        if vv > j {
            continue;
        }
        x[pos] = v;
        sphere(k, j - vv, pos + 1, x, f);
    }
}

/// The digits from the weighted sums: `S_t / S_0`, or `None` when `S_0 = 0`.
pub fn recover(w: &Weighted, p: u64, b: u64) -> Option<Vec<i64>> {
    if w.sum == 0 {
        return None;
    }
    let inv = pow(w.sum as u128, p as u128 - 2, p as u128);
    let half = ((b - 1) / 2) as i64;
    Some(
        w.digits
            .iter()
            .map(|&d| {
                let r = (d as u128 * inv % p as u128) as i64;
                if r > half {
                    r - p as i64
                } else {
                    r
                }
            })
            .collect(),
    )
}

fn pow(mut x: u128, mut e: u128, p: u128) -> u128 {
    let mut acc = 1u128;
    while e > 0 {
        if e % 2 == 1 {
            acc = acc * x % p;
        }
        x = x * x % p;
        e /= 2;
    }
    acc
}

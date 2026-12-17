//! Section 4 of the preprint over any [`Field`]: the support gate, the sphere
//! sums over digit vectors, and the order and least-logarithm search with the
//! block decomposition of Section 4.1.
//!
//! Everything here is exact and enumerative.  It does not implement the theta
//! and lattice-Gaussian-sum evaluation of Sections 5-10 that gives the
//! `L[1/2]` time bound; it makes the exact path fast:
//!
//! * the gate `Omega(v)` is evaluated through the telescoped product of
//!   Proposition 3.2 instead of the defining sum (3.9), so a probe needs one
//!   net value unless it is a hit;
//! * the probes of a whole centre come from one [`Net::line`] call;
//! * a sphere sum visits only the nonzero terms: a term contributes exactly
//!   when `C + val(x)` is a hit, so the sum is assembled from the hits and the
//!   digit representations of their offsets.

use super::build_chain;
use super::curve::{Curve, Point};
use super::field::Field;
use super::net::{iadd, iscale, isub, Index, Net, E1, E2};

// ---------------------------------------------------------------------------
// Parameters (4.1)
// ---------------------------------------------------------------------------

/// The integer choices (4.1) that the search needs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Params {
    /// `a = ceil(sqrt(n))`; the digit count `k0` runs over `1 <= k0 < a`.
    pub a: u64,
    /// The odd radix `B = A_rad^2 + 1`.
    pub b: u64,
    /// `J_* = a (B-1)^2 / 4`.
    pub j_star: u64,
    /// The group count `g`; the chain radix is `Y = B^g`.
    pub g: u32,
}

impl Params {
    /// The choices (4.1) for `n = 3 + ceil(log2 q)`.
    pub fn from_n(n: u64) -> Params {
        assert!(n >= 2, "n = 3 + ceil(log2 q) is at least 4");
        let a = isqrt_ceil(n);
        let log_n = ceil_log2(n).max(1) as u64;
        let d = smallest_with(|d| d * d * log_n >= 12 * n);
        let g = ceil_div(a, d) as u32;
        let e = ceil_div(n, 2 * a);
        let a_rad = 1u64 << e;
        let b = a_rad.checked_mul(a_rad).expect("radix overflows") + 1;
        Params::j_star_of(a, b, g)
    }

    /// A smaller stand-in for (4.1) with `g = 1`, so that tiny groups reach
    /// the sphere branch: it keeps `B` odd and `J_* = a (B-1)^2 / 4`.
    pub fn toy(a: u64, b: u64) -> Params {
        assert!(
            a >= 2 && b >= 3 && b % 2 == 1,
            "need a >= 2 and an odd B >= 3"
        );
        Params::j_star_of(a, b, 1)
    }

    fn j_star_of(a: u64, b: u64, g: u32) -> Params {
        let half = (b - 1) / 2;
        Params {
            a,
            b,
            j_star: a * half * half,
            g,
        }
    }

    /// Orders up to `8 a B` are found by testing positive multiples directly.
    pub fn direct_limit(&self) -> u64 {
        8 * self.a * self.b
    }

    /// Largest `|val(x)|` over digit vectors of length `k0` with squared
    /// norm at most `J_*`.
    pub fn radius(&self, k0: u32) -> i64 {
        let span = (self.b.pow(k0) - 1) / (self.b - 1);
        (isqrt(self.j_star) * span) as i64
    }

    /// Exclusive upper bound on `k0`.
    pub fn k0_max(&self) -> u32 {
        (self.a - 1) as u32
    }
}

pub fn isqrt(x: u64) -> u64 {
    let mut r = (x as f64).sqrt() as u64;
    while r.saturating_mul(r) > x {
        r -= 1;
    }
    while (r + 1).saturating_mul(r + 1) <= x {
        r += 1;
    }
    r
}

fn isqrt_ceil(x: u64) -> u64 {
    let r = isqrt(x);
    if r * r == x {
        r
    } else {
        r + 1
    }
}

fn ceil_log2(n: u64) -> u32 {
    debug_assert!(n >= 1);
    64 - (n - 1).leading_zeros()
}

fn ceil_div(a: u64, b: u64) -> u64 {
    a.div_ceil(b)
}

fn smallest_with(mut pred: impl FnMut(u64) -> bool) -> u64 {
    let mut x = 1u64;
    while !pred(x) {
        x += 1;
    }
    x
}

// ---------------------------------------------------------------------------
// The support gate
// ---------------------------------------------------------------------------

/// The weight `Omega` of (3.9) for a chain `0 = A_0 < ... < A_t = M` of odd
/// differences, evaluated through Proposition 3.2.
pub struct Gate<F: Field> {
    pub net: Net<F>,
    /// The chain endpoints.
    pub endpoints: Vec<u64>,
}

impl<F: Field> Gate<F> {
    /// `None` unless the endpoints start at zero, strictly increase by odd
    /// steps and end at an odd `M`.
    pub fn new(net: Net<F>, endpoints: Vec<u64>) -> Option<Self> {
        if endpoints.len() < 2 || endpoints[0] != 0 {
            return None;
        }
        if endpoints
            .windows(2)
            .any(|w| w[1] <= w[0] || (w[1] - w[0]) % 2 == 0)
        {
            return None;
        }
        if endpoints.last().copied()? % 2 == 0 {
            return None;
        }
        Some(Self { net, endpoints })
    }

    /// The annihilator `M = A_t`.
    pub fn m(&self) -> u64 {
        self.endpoints[self.endpoints.len() - 1]
    }

    /// The probe vector of the search: `i e_1` for the order (rank 1) and
    /// `i e_1 - e_2` for the logarithm (rank 2).
    pub fn probe(&self, i: i64) -> Index {
        if self.net.rank() == 1 {
            [i, 0]
        } else {
            iadd(iscale(i, E1), iscale(-1, E2))
        }
    }

    /// The regularized quotient `C_{b,v}` for odd positive `b`: `W_{b v} / W_v`
    /// off the zero set, and `b X_v^{(b^2-1)/2}` on it.
    pub fn c_quot(&mut self, b: i64, v: Index) -> F {
        let wv = self.net.w(v);
        if !wv.is_zero() {
            return self.net.w(iscale(b, v)).div(&wv);
        }
        let lb = (b as u64 * b as u64 - 1) / 2;
        // X_v = x_1 W_v^2 - W_{v+e} W_{v-e}, and W_v = 0 here.
        let xv = self.net.w(iadd(v, E1)).mul(&self.net.w(isub(v, E1))).neg();
        xv.pow(lb).mul_i64(b)
    }

    /// `Omega(v)`, nonzero exactly when `R_v = O`.
    ///
    /// By Proposition 3.2 the defining sum telescopes to
    /// `C_{M,v} W_{M v + 2e} prod_{h=1}^{t-1} W_{A_h v + e}^2`.  Off the zero
    /// set of `W_v`, `C_{M,v} = W_{M v} / W_v` vanishes because `M` annihilates
    /// `R_v`; on it, `C_{M,v} = M X_v^{(M^2-1)/2}`.
    pub fn omega(&mut self, v: Index) -> F {
        if !self.net.w(v).is_zero() {
            return self.net.curve.a1.zero();
        }
        let m = self.m();
        let lb = (m * m - 1) / 2;
        let xv = self.net.w(iadd(v, E1)).mul(&self.net.w(isub(v, E1))).neg();
        let mut val = xv.pow(lb).mul_i64(m as i64);
        val = val.mul(&self.net.w(iadd(iscale(m as i64, v), iscale(2, E1))));
        for &ah in &self.endpoints[1..self.endpoints.len() - 1] {
            val = val.mul(&self.net.w(iadd(iscale(ah as i64, v), E1)).square());
        }
        val
    }

    /// `Omega` of the probe vectors for `i0 <= i <= i1`, in order, with the
    /// list of hits (the `i` with a nonzero weight).  One line evaluation
    /// covers the range; the closed form runs at the hits only.
    pub fn omega_range(&mut self, i0: i64, i1: i64) -> OmegaRange<F> {
        let zero = self.net.curve.a1.zero();
        let mut values = self.net.line(E1, self.probe(i0), 0, i1 - i0);
        let mut hits = Vec::new();
        for (k, value) in values.iter_mut().enumerate() {
            if value.is_zero() {
                let i = i0 + k as i64;
                *value = self.omega(self.probe(i));
                if !value.is_zero() {
                    hits.push(i);
                }
            } else {
                // Off the zero set of W_v the gate vanishes.
                *value = zero.clone();
            }
        }
        OmegaRange { i0, values, hits }
    }

    /// `Omega(v)` by the defining sum (3.9).  Slower than [`Gate::omega`];
    /// kept as the reference for differential tests and cost accounting.
    pub fn omega_sum(&mut self, v: Index) -> F {
        let a: Vec<u64> = self.endpoints.clone();
        let mut total = self.net.curve.a1.zero();
        for j in 0..a.len() - 1 {
            let mut term = self.c_quot((a[j + 1] - a[j]) as i64, v);
            let sum = (a[j + 1] + a[j]) as i64;
            term = term.mul(&self.net.w(iadd(iscale(sum, v), iscale(2, E1))));
            for (h, &ah) in a.iter().enumerate() {
                if h != j && h != j + 1 {
                    term = term.mul(&self.net.w(iadd(iscale(ah as i64, v), E1)).square());
                }
            }
            total = total.add(&term);
        }
        total
    }
}

/// The weights of a range of probes.
#[derive(Clone, Debug)]
pub struct OmegaRange<F> {
    /// First probe integer.
    pub i0: i64,
    /// `values[k] = Omega(probe(i0 + k))`.
    pub values: Vec<F>,
    /// The probe integers with a nonzero weight, increasing.
    pub hits: Vec<i64>,
}

// ---------------------------------------------------------------------------
// Sphere sums
// ---------------------------------------------------------------------------

/// Squared norms, with multiplicity, of the digit vectors `x` in `Z^k` with
/// `sum_j x_j B^j = t` and `|x|^2 <= cap`.
pub fn representation_norms(t: i64, k: u32, b: u64, cap: u64) -> Vec<u64> {
    let mut out = Vec::new();
    reps_rec(t, 0, k, b as i64, 0, cap, &mut out);
    out.sort_unstable();
    out
}

fn reps_rec(t: i64, j: u32, k: u32, b: i64, used: u64, cap: u64, out: &mut Vec<u64>) {
    if j == k {
        if t == 0 {
            out.push(used);
        }
        return;
    }
    let max_x = isqrt(cap - used) as i64;
    // The digits still to come can absorb a carry of at most this size.
    let span = (b.pow(k - j - 1) - 1) / (b - 1);
    let carry_cap = max_x * span;
    // x_j = t + b z with |x_j| <= max_x.
    let lo = (-max_x - t).div_euclid(b);
    let hi = (max_x - t).div_euclid(b);
    for z in lo..=hi {
        let x = t + b * z;
        if x.abs() > max_x {
            continue;
        }
        let carry = (t - x) / b;
        if carry.abs() > carry_cap {
            continue;
        }
        reps_rec(carry, j + 1, k, b, used + (x * x) as u64, cap, out);
    }
}

/// The sphere sums `sum_{|x|^2 = J} Omega(C + val(x))` for `0 <= J <= J_*`
/// over digit vectors of length `k0`, assembled from the nonzero terms of
/// `range`, with the least integer that contributes to a nonzero sum.
pub fn sphere_sums<F: Field>(
    range: &OmegaRange<F>,
    c: i64,
    k0: u32,
    prm: &Params,
) -> (Vec<F>, Option<i64>) {
    let mut sums = vec![range.values[0].zero(); prm.j_star as usize + 1];
    let mut least: Vec<Option<i64>> = vec![None; prm.j_star as usize + 1];
    for (k, value) in range.values.iter().enumerate() {
        if value.is_zero() {
            continue;
        }
        let i = range.i0 + k as i64;
        for norm in representation_norms(i - c, k0, prm.b, prm.j_star) {
            sums[norm as usize] = sums[norm as usize].add(value);
            least[norm as usize] = Some(match least[norm as usize] {
                Some(prev) => prev.min(i),
                None => i,
            });
        }
    }
    let witness = (0..=prm.j_star as usize)
        .filter(|&j| !sums[j].is_zero())
        .filter_map(|j| least[j])
        .min();
    (sums, witness)
}

// ---------------------------------------------------------------------------
// Search (4.2)
// ---------------------------------------------------------------------------

/// Work counters of a search; a cost ledger, not a result.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SearchStats {
    /// Centres queried.
    pub centers: u64,
    /// Probe integers evaluated.
    pub probed: u64,
    /// Hits among them.
    pub hits: u64,
    /// Confluent-determinant evaluations.
    pub base_evals: u64,
}

/// Outcome of [`recover_order`].
#[derive(Clone, Debug)]
pub struct OrderSearch {
    /// The order, when the search found a witness.
    pub order: Option<u64>,
    /// The digit count at which the witness appeared; `0` for the direct test.
    pub k0: u32,
    /// Whether the direct test of multiples up to `8 a B` settled it.
    pub direct: bool,
    pub stats: SearchStats,
}

/// Outcome of [`search_log`].
#[derive(Clone, Debug)]
pub struct LogSearch {
    /// The least `x` in `[0, r)` with `[x] P = Q`, verified.
    pub log: Option<u64>,
    pub stats: SearchStats,
}

/// Section 4.2, Order: the order `r` of a point killed by the odd integer
/// `annihilator` and of order prime to the characteristic.
///
/// Positive multiples up to `8 a B` are tested directly.  Otherwise the
/// centres `C = A B^{k0}` with `1 <= k0 < a` and `4 a <= A <= 8 a B + 1` are
/// scanned in increasing order of `k0`, then of `A`.  Every centre before the
/// first one that contains a multiple of `r` represents only integers below
/// `r`, so the least hit of the first hit centre is `r` itself and the scan
/// stops there; with `exhaustive` every centre is queried instead, the sphere
/// sums are formed at each, and the least witness over all nonzero sums is
/// returned.  The two agree whenever a witness exists.
pub fn recover_order<F: Field>(
    curve: &Curve<F>,
    base: &(F, F),
    annihilator: u64,
    prm: &Params,
    exhaustive: bool,
) -> OrderSearch {
    let mut stats = SearchStats::default();
    let base_pt: Point<F> = Some(base.clone());
    let mut acc: Point<F> = Some(base.clone()); // [i] P for i = 1
    for i in 1..=prm.direct_limit() {
        if acc.is_none() {
            return OrderSearch {
                order: Some(i),
                k0: 0,
                direct: true,
                stats,
            };
        }
        acc = curve.add(&acc, &base_pt);
    }
    let net = Net::new(curve.clone(), vec![base.clone()]).expect("admissible base");
    let chain = build_chain(annihilator, prm.b, prm.g as usize);
    let Some(mut gate) = Gate::new(net, chain) else {
        return OrderSearch {
            order: None,
            k0: 0,
            direct: false,
            stats,
        };
    };
    let mut best: Option<u64> = None;
    let mut best_k0 = 0u32;
    let amax = prm.direct_limit() + 1;
    for k0 in 1..=prm.k0_max() {
        let bk = prm.b.pow(k0);
        let radius = prm.radius(k0);
        for big_a in (4 * prm.a)..=amax {
            let c = (big_a * bk) as i64;
            stats.centers += 1;
            let range = gate.omega_range(c - radius, c + radius);
            stats.probed += range.values.len() as u64;
            stats.hits += range.hits.len() as u64;
            if range.hits.is_empty() {
                continue;
            }
            if !exhaustive {
                stats.base_evals = gate.net.base_evals;
                return OrderSearch {
                    order: range
                        .hits
                        .iter()
                        .copied()
                        .filter(|&i| i > 0)
                        .min()
                        .map(|i| i as u64),
                    k0,
                    direct: false,
                    stats,
                };
            }
            if let Some(i) = sphere_sums(&range, c, k0, prm).1 {
                if i > 0 && best.is_none_or(|b| (i as u64) < b) {
                    best = Some(i as u64);
                    best_k0 = k0;
                }
            }
        }
    }
    stats.base_evals = gate.net.base_evals;
    OrderSearch {
        order: best,
        k0: best_k0,
        direct: false,
        stats,
    }
}

/// Section 4.2, Logarithm: the least `x` in `[0, r)` with `[x] P = Q`, for a
/// base of odd order `r` and any target, from the digit count `k0` the order
/// search kept.  `Q = O, +-P` are answered first.  Otherwise the centres
/// `C = A B^{k0}` for `0 <= A <= ceil(r / B^{k0})` cover `[0, r)`, every hit is
/// reduced modulo `r` and verified, and `None` means no solution.
pub fn search_log<F: Field>(
    curve: &Curve<F>,
    base: &(F, F),
    target: &Point<F>,
    order: u64,
    k0: u32,
    annihilator: u64,
    prm: &Params,
) -> LogSearch {
    let base_pt: Point<F> = Some(base.clone());
    if target.is_none() {
        return LogSearch {
            log: Some(0),
            stats: SearchStats::default(),
        };
    }
    if target == &base_pt {
        return LogSearch {
            log: Some(1),
            stats: SearchStats::default(),
        };
    }
    if target == &curve.neg(&base_pt) {
        return LogSearch {
            log: Some(order - 1),
            stats: SearchStats::default(),
        };
    }
    let mut stats = SearchStats::default();
    let q = target.clone().expect("affine target");
    let net = Net::new(curve.clone(), vec![base.clone(), q]).expect("admissible columns");
    let chain = build_chain(annihilator, prm.b, prm.g as usize);
    let Some(mut gate) = Gate::new(net, chain) else {
        return LogSearch { log: None, stats };
    };
    let bk = prm.b.pow(k0);
    let radius = prm.radius(k0);
    let ranges: Vec<(i64, i64)> = if k0 == 0 {
        vec![(0, order as i64)]
    } else {
        (0..=ceil_div(order, bk))
            .map(|big_a| {
                let c = (big_a * bk) as i64;
                (c - radius, c + radius)
            })
            .collect()
    };
    for (lo, hi) in ranges {
        stats.centers += 1;
        let range = gate.omega_range(lo, hi);
        stats.probed += range.values.len() as u64;
        stats.hits += range.hits.len() as u64;
        for &i in &range.hits {
            let x = i.rem_euclid(order as i64) as u64;
            if curve.mul_u64(x, &base_pt) == *target {
                stats.base_evals = gate.net.base_evals;
                return LogSearch {
                    log: Some(x),
                    stats,
                };
            }
        }
    }
    stats.base_evals = gate.net.base_evals;
    LogSearch { log: None, stats }
}

// ---------------------------------------------------------------------------
// Blocks (4.1)
// ---------------------------------------------------------------------------

/// One block of the decomposition of the curve order.
#[derive(Clone, Debug)]
pub struct BlockReport {
    /// The block size `N_j`.
    pub block: u64,
    /// The order of the projected base in this block.
    pub order: u64,
    /// The logarithm in this block, modulo `order`.
    pub log: Option<u64>,
    /// The order search of the odd block, when it was run.
    pub sphere: Option<OrderSearch>,
}

/// The answer for one instance, in the second output format of the preprint.
#[derive(Clone, Debug)]
pub struct Solution {
    /// The least `x >= 0` with `[x] P = Q`; `None` reports absence.
    pub log: Option<u64>,
    /// The order of `P`, computed even when the logarithm is absent.
    pub order: u64,
    pub blocks: Vec<BlockReport>,
}

/// Largest `e` with `ell^e` dividing `n`, and `n / ell^e`.
fn split_power(n: u64, ell: u64) -> (u32, u64) {
    let (mut e, mut rest) = (0u32, n);
    while rest % ell == 0 {
        rest /= ell;
        e += 1;
    }
    (e, rest)
}

/// `c` in `[0, ell)` with `[c] g = lhs`, for a point `g` of prime order `ell`;
/// baby-step giant-step on `key = (index x, index y)`.
fn torsion_digit<F: Field>(curve: &Curve<F>, g: &(F, F), lhs: &Point<F>, ell: u64) -> Option<u64> {
    if lhs.is_none() {
        return Some(0);
    }
    use std::collections::HashMap;
    let s = isqrt_ceil(ell).max(1);
    let g_pt: Point<F> = Some(g.clone());
    let mut table = HashMap::with_capacity(s as usize);
    let mut acc: Point<F> = None;
    for j in 0..s {
        if let Some((x, y)) = &acc {
            table.insert((x.index(), y.index()), j);
        }
        acc = curve.add(&acc, &g_pt);
    }
    let step = curve.neg(&curve.mul_u64(s, &g_pt));
    let mut cur = lhs.clone();
    for i in 0..=s {
        if let Some((x, y)) = &cur {
            if let Some(&j) = table.get(&(x.index(), y.index())) {
                return Some((i * s + j) % ell);
            }
        }
        cur = curve.add(&cur, &step);
    }
    None
}

/// Pohlig–Hellman digit recovery in a block of size `ell^a` with `ell = 2` or
/// `ell = p`: the order of the projected base and its logarithm modulo that
/// order.  Each digit compares against the `ell` candidates; a missing digit
/// or a failed verification reports absence.
pub fn solve_power_block<F: Field>(
    curve: &Curve<F>,
    base: &Point<F>,
    target: &Point<F>,
    ell: u64,
) -> (Option<u64>, u64) {
    let Some(p) = base else {
        return (target.is_none().then_some(0), 1);
    };
    let mut b = 0u32;
    let mut acc: Point<F> = Some(p.clone());
    while acc.is_some() {
        acc = curve.mul_u64(ell, &acc);
        b += 1;
    }
    let order = ell.pow(b);
    if curve.mul_u64(order, target).is_some() {
        return (None, order);
    }
    let mut x = 0u64;
    let base_pt: Point<F> = Some(p.clone());
    for j in 0..b {
        // [ell^{b-1-j}](Q - [x] P) = [c_j]([ell^{b-1}] P)
        let residual = curve.add(target, &curve.neg(&curve.mul_u64(x, &base_pt)));
        let lhs = curve.mul_u64(ell.pow(b - 1 - j), &residual);
        let generator = curve.mul_u64(ell.pow(b - 1), &base_pt);
        let digit = match &generator {
            Some(g) => torsion_digit(curve, g, &lhs, ell),
            None => None,
        };
        match digit {
            Some(c) => x += ell.pow(j) * c,
            None => return (None, order),
        }
    }
    if curve.mul_u64(x, &base_pt) == *target {
        (Some(x), order)
    } else {
        (None, order)
    }
}

/// Chinese remainder of pairwise coprime residues, in `[0, product)`.
fn crt(residues: &[(u64, u64)]) -> u64 {
    let (mut x, mut modulus) = (0u128, 1u128);
    for &(r, m) in residues {
        let inverse = inv_mod((modulus % m as u128) as u64, m);
        let k =
            ((r as i128 - x as i128).rem_euclid(m as i128) as u128 * inverse as u128) % m as u128;
        x += modulus * k;
        modulus *= m as u128;
    }
    x as u64
}

fn inv_mod(a: u64, m: u64) -> u64 {
    let (mut old_r, mut r) = ((a % m) as i128, m as i128);
    let (mut old_s, mut s) = (1i128, 0i128);
    while r != 0 {
        let q = old_r / r;
        (old_r, r) = (r, old_r - q * r);
        (old_s, s) = (s, old_s - q * s);
    }
    debug_assert_eq!(old_r, 1, "moduli are not coprime");
    old_s.rem_euclid(m as i128) as u64
}

/// Section 4.1 end to end: from `P`, `Q` and `#E(F_q)` to the least `x` with
/// `[x] P = Q` (or absence) and `ord(P)`.
///
/// The curve order is an argument, standing in for Schoof's count.  Its exact
/// powers of `2` and of the characteristic are removed (the prime `2` only
/// once when the characteristic is `2`), each block is solved on the points
/// multiplied by `N_E / N_j`, the order is computed in every block even after
/// a block reports absence, and the logarithms combine by CRT.
pub fn solve<F: Field>(
    curve: &Curve<F>,
    base: &Point<F>,
    target: &Point<F>,
    curve_order: u64,
    prm: &Params,
    exhaustive: bool,
) -> Solution {
    assert!(curve_order >= 1);
    if base.is_none() {
        return Solution {
            log: target.is_none().then_some(0),
            order: 1,
            blocks: Vec::new(),
        };
    }
    let characteristic = curve.a1.characteristic();
    let (two_exp, rest) = split_power(curve_order, 2);
    let (char_exp, odd) = if characteristic == 2 {
        (0, rest)
    } else {
        split_power(rest, characteristic)
    };
    let mut blocks: Vec<(u64, u64)> = Vec::new(); // (ell, size); ell == 0 marks the odd block
    if two_exp > 0 {
        blocks.push((2, 1 << two_exp));
    }
    if char_exp > 0 {
        blocks.push((characteristic, characteristic.pow(char_exp)));
    }
    if odd > 1 {
        blocks.push((0, odd));
    }
    let mut order = 1u64;
    let mut absent = false;
    let mut residues: Vec<(u64, u64)> = Vec::new();
    let mut reports = Vec::with_capacity(blocks.len());
    for &(ell, size) in &blocks {
        let multiplier = curve_order / size;
        let projected_base = curve.mul_u64(multiplier, base);
        let projected_target = curve.mul_u64(multiplier, target);
        let (log, block_order, sphere) = if ell == 0 {
            match &projected_base {
                None => (projected_target.is_none().then_some(0), 1, None),
                Some(p) => {
                    let found = recover_order(curve, p, size, prm, exhaustive);
                    let r = found.order.unwrap_or(1);
                    let log = if r <= 1 {
                        projected_target.is_none().then_some(0)
                    } else {
                        search_log(curve, p, &projected_target, r, found.k0, size, prm).log
                    };
                    (log, r, Some(found))
                }
            }
        } else {
            let (log, r) = solve_power_block(curve, &projected_base, &projected_target, ell);
            (log, r, None)
        };
        reports.push(BlockReport {
            block: size,
            order: block_order,
            log,
            sphere,
        });
        order *= block_order;
        match log {
            Some(x) => residues.push((x, block_order)),
            None => absent = true,
        }
    }
    let log = if absent {
        None
    } else {
        let x = crt(&residues);
        debug_assert_eq!(curve.mul_u64(x, base), *target);
        Some(x)
    };
    Solution {
        log,
        order,
        blocks: reports,
    }
}

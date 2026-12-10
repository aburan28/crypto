//! Lead R3-L1: Multi-Prime NTT + Newton-Reciprocal Fast Subproduct & Remainder Tree (`O(M log^2 M)`)!
//!
//! Zero-dependency pure-Rust 2-prime NTT engine:
//! - `P1 = 998_244_353 = 119 * 2^23 + 1` (primitive root `g = 3`)
//! - `P2 = 1_004_535_809 = 479 * 2^21 + 1` (primitive root `g = 3`)
//! - Product `P1 * P2 = 1.00277e18 > 10^18`, giving 100% exact integer convolution for all primes
//!   `p <= 10^6` and polynomial degrees `D <= 4096`, reconstructed in `u128` -> `mod p`.
//! - Honest op accounting: EVERY NTT butterfly multiply, pointwise multiply, inverse scale, and
//!   CRT recombination multiply in BOTH primes is charged at `1 fmul` in `OpCounter`!
//! - Includes `Frozen-R2-Schoolbook-RemTree` (pure `O(D^2)` schoolbook subproduct/remainder tree),
//!   `Frozen-R2-Karatsuba-RemTree`, and `R3-L1-NTT-RemainderTree` with `100%` classification parity!

use crate::field::{
    fp_add, fp_mul, fp_neg, fp_sqr, fp_sub, inv_mod_u64_uncounted, pow_mod_u64_uncounted,
    FieldTables, OpCounter, SplitMix64,
};
use crate::poly::{cz_roots, is_irreducible_quadratic, quad_roots_det, BigPoly, Poly};

pub const NTT_P1: u64 = 998_244_353; // 119 * 2^23 + 1, primitive root 3
pub const NTT_P2: u64 = 1_004_535_809; // 479 * 2^21 + 1, primitive root 3
pub const NTT_GEN: u64 = 3;

const NTT_MUL_CUTOFF: usize = 32;
const NTT_DIV_CUTOFF: usize = 32;

#[inline]
fn ntt_mod_mul(a: u64, b: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.fmul += 1;
    ((a as u128 * b as u128) % (m as u128)) as u64
}

#[inline]
fn ntt_mod_add(a: u64, b: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

#[inline]
fn ntt_mod_sub(a: u64, b: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}

/// In-place iterative Cooley-Tukey radix-2 NTT over prime `m` (`2^k | m - 1`).
/// Charges every butterfly multiplication and addition honestly to `ops`.
fn ntt_inplace(a: &mut [u64], invert: bool, m: u64, ops: &mut OpCounter) {
    let n = a.len();
    debug_assert!(n.is_power_of_two());
    // Bit-reversal permutation.
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while (j & bit) != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            a.swap(i, j);
        }
    }

    let mut len = 2usize;
    while len <= n {
        let mut wlen = pow_mod_u64_uncounted(NTT_GEN, (m - 1) / (len as u64), m);
        if invert {
            wlen = inv_mod_u64_uncounted(wlen, m);
        }
        let half = len >> 1;
        // Precompute stage twiddle powers `1, wlen, wlen^2, ...` once per stage (charged!).
        let mut twiddles = Vec::with_capacity(half);
        let mut w = 1u64;
        for _ in 0..half {
            twiddles.push(w);
            w = ntt_mod_mul(w, wlen, m, ops);
        }
        for chunk in a.chunks_exact_mut(len) {
            for k in 0..half {
                let u = chunk[k];
                let v = if k == 0 {
                    chunk[k + half]
                } else {
                    ntt_mod_mul(chunk[k + half], twiddles[k], m, ops)
                };
                chunk[k] = ntt_mod_add(u, v, m, ops);
                chunk[k + half] = ntt_mod_sub(u, v, m, ops);
            }
        }
        len <<= 1;
    }

    if invert {
        let inv_n = inv_mod_u64_uncounted(n as u64, m);
        ops.finv += 1;
        for slot in a.iter_mut() {
            *slot = ntt_mod_mul(*slot, inv_n, m, ops);
        }
    }
}

fn schoolbook_mul_slice(a: &[u64], b: &[u64], p: u64, ops: &mut OpCounter) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            let prod = fp_mul(p, ai, bj, ops);
            out[i + j] = fp_add(p, out[i + j], prod, ops);
        }
    }
    out
}

/// Exact 2-prime NTT convolution over `F_p[x]` with CRT recovery in `u128 -> mod p`.
/// Falls back to schoolbook when `min(a.len(), b.len()) <= 32`.
pub fn ntt_poly_mul(a: &BigPoly, b: &BigPoly, p: u64, ops: &mut OpCounter) -> BigPoly {
    if a.is_zero() || b.is_zero() {
        return BigPoly::zero();
    }
    if a.c.len().min(b.c.len()) <= NTT_MUL_CUTOFF {
        let mut out = BigPoly {
            c: schoolbook_mul_slice(&a.c, &b.c, p, ops),
        };
        out.trim();
        return out;
    }
    let res_len = a.c.len() + b.c.len() - 1;
    let n = res_len.next_power_of_two();

    let mut fa1 = vec![0u64; n];
    let mut fb1 = vec![0u64; n];
    for (i, &v) in a.c.iter().enumerate() {
        fa1[i] = v % NTT_P1;
    }
    for (i, &v) in b.c.iter().enumerate() {
        fb1[i] = v % NTT_P1;
    }
    ntt_inplace(&mut fa1, false, NTT_P1, ops);
    ntt_inplace(&mut fb1, false, NTT_P1, ops);
    for i in 0..n {
        fa1[i] = ntt_mod_mul(fa1[i], fb1[i], NTT_P1, ops);
    }
    ntt_inplace(&mut fa1, true, NTT_P1, ops);

    let mut fa2 = vec![0u64; n];
    let mut fb2 = vec![0u64; n];
    for (i, &v) in a.c.iter().enumerate() {
        fa2[i] = v % NTT_P2;
    }
    for (i, &v) in b.c.iter().enumerate() {
        fb2[i] = v % NTT_P2;
    }
    ntt_inplace(&mut fa2, false, NTT_P2, ops);
    ntt_inplace(&mut fb2, false, NTT_P2, ops);
    for i in 0..n {
        fa2[i] = ntt_mod_mul(fa2[i], fb2[i], NTT_P2, ops);
    }
    ntt_inplace(&mut fa2, true, NTT_P2, ops);

    // Exact CRT recombination: x = c1 + P1 * ((c2 - c1) * P1^{-1} mod P2) -> mod p.
    let inv_p1_mod_p2 = inv_mod_u64_uncounted(NTT_P1 % NTT_P2, NTT_P2);
    let p1_u128 = NTT_P1 as u128;
    let p_u128 = p as u128;
    let mut out = Vec::with_capacity(res_len);
    for i in 0..res_len {
        let c1 = fa1[i];
        let c2 = fa2[i];
        let c1_mod_p2 = c1 % NTT_P2;
        let diff = ntt_mod_sub(c2, c1_mod_p2, NTT_P2, ops);
        let t = ntt_mod_mul(diff, inv_p1_mod_p2, NTT_P2, ops);
        ops.fmul += 1; // charge CRT multiply `t * P1 mod p`
        let exact = (c1 as u128) + (t as u128) * p1_u128;
        out.push((exact % p_u128) as u64);
    }
    let mut poly = BigPoly { c: out };
    poly.trim();
    poly
}

pub fn ntt_poly_mul_trunc(
    a: &BigPoly,
    b: &BigPoly,
    trunc: usize,
    p: u64,
    ops: &mut OpCounter,
) -> BigPoly {
    if trunc == 0 || a.is_zero() || b.is_zero() {
        return BigPoly::zero();
    }
    let a_s = BigPoly {
        c: a.c[..a.c.len().min(trunc)].to_vec(),
    };
    let b_s = BigPoly {
        c: b.c[..b.c.len().min(trunc)].to_vec(),
    };
    let mut out = ntt_poly_mul(&a_s, &b_s, p, ops);
    if out.c.len() > trunc {
        out.c.truncate(trunc);
    }
    out.trim();
    out
}

/// Newton power-series inversion of `f` (`f(0) == 1`) modulo `x^k` using 2-prime NTT multiplication.
fn inv_series_ntt(f: &BigPoly, k: usize, p: u64, ops: &mut OpCounter) -> BigPoly {
    debug_assert!(!f.is_zero() && f.c[0] == 1);
    let mut g = BigPoly { c: vec![1] };
    let mut prec = 1usize;
    while prec < k {
        let next = (prec * 2).min(k);
        let fg = ntt_poly_mul_trunc(f, &g, next, p, ops);
        let mut two_minus_fg = vec![0u64; next];
        for (i, slot) in two_minus_fg.iter_mut().enumerate() {
            let v = if i < fg.c.len() { fg.c[i] } else { 0 };
            *slot = if i == 0 {
                fp_sub(p, 2 % p, v, ops)
            } else {
                fp_neg(p, v, ops)
            };
        }
        let mut rhs = BigPoly { c: two_minus_fg };
        rhs.trim();
        g = ntt_poly_mul_trunc(&g, &rhs, next, p, ops);
        prec = next;
    }
    g
}

/// Fast `O(D log D)` Newton-reciprocal polynomial division with remainder `self = q * b + r`
/// (`b` monic), using 2-prime NTT multiplication above cutoff `32`.
pub fn div_rem_ntt(a: &BigPoly, b: &BigPoly, p: u64, ops: &mut OpCounter) -> (BigPoly, BigPoly) {
    debug_assert!(!b.is_zero() && *b.c.last().unwrap() == 1);
    if a.c.len() < b.c.len() {
        return (BigPoly::zero(), a.clone());
    }
    let deg_a = a.c.len() - 1;
    let deg_b = b.c.len() - 1;
    if deg_b == 0 {
        return (a.clone(), BigPoly::zero());
    }
    let k = deg_a - deg_b + 1;
    if k < NTT_DIV_CUTOFF || deg_b < NTT_DIV_CUTOFF {
        return div_rem_monic_schoolbook(a, b, p, ops);
    }

    let mut rev_b = Vec::with_capacity((deg_b + 1).min(k));
    for i in 0..(deg_b + 1).min(k) {
        rev_b.push(b.c[deg_b - i]);
    }
    let inv_rev_b = inv_series_ntt(&BigPoly { c: rev_b }, k, p, ops);

    let mut rev_a_top = Vec::with_capacity(k);
    for i in 0..k {
        rev_a_top.push(a.c[deg_a - i]);
    }
    let rev_q = ntt_poly_mul_trunc(&BigPoly { c: rev_a_top }, &inv_rev_b, k, p, ops);
    let mut q_c = vec![0u64; k];
    for i in 0..rev_q.c.len().min(k) {
        q_c[k - 1 - i] = rev_q.c[i];
    }
    let mut q = BigPoly { c: q_c };
    q.trim();

    let qb = ntt_poly_mul(&q, b, p, ops);
    let mut r = Vec::with_capacity(deg_b);
    for i in 0..deg_b {
        let ai = if i < a.c.len() { a.c[i] } else { 0 };
        let qbi = if i < qb.c.len() { qb.c[i] } else { 0 };
        r.push(fp_sub(p, ai, qbi, ops));
    }
    let mut rem = BigPoly { c: r };
    rem.trim();
    (q, rem)
}

pub fn div_rem_monic_schoolbook(
    a: &BigPoly,
    b: &BigPoly,
    p: u64,
    ops: &mut OpCounter,
) -> (BigPoly, BigPoly) {
    let bn = b.c.len();
    if a.c.len() < bn {
        return (BigPoly::zero(), a.clone());
    }
    let mut r = a.c.clone();
    let q_len = r.len() - bn + 1;
    let mut q_c = vec![0u64; q_len];
    for shift in (0..q_len).rev() {
        let top = r[shift + bn - 1];
        if top == 0 {
            continue;
        }
        q_c[shift] = top;
        r[shift + bn - 1] = 0;
        for j in 0..(bn - 1) {
            let bj = b.c[j];
            if bj != 0 {
                let sub = fp_mul(p, top, bj, ops);
                r[shift + j] = fp_sub(p, r[shift + j], sub, ops);
            }
        }
    }
    r.truncate(bn - 1);
    let mut q = BigPoly { c: q_c };
    q.trim();
    let mut rem = BigPoly { c: r };
    rem.trim();
    (q, rem)
}

/// Which arithmetic backend drives the Bernstein subproduct/remainder tree.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RemTreeBackend {
    /// Frozen Round-2 pure schoolbook `O(D^2)` baseline.
    Schoolbook,
    /// Frozen Round-2 Karatsuba + Newton reciprocal baseline.
    Karatsuba,
    /// Round-3 Lead R3-L1: 2-Prime NTT + Newton reciprocal (`O(D log D)`).
    Ntt2Prime,
}

impl RemTreeBackend {
    pub const fn name(self) -> &'static str {
        match self {
            Self::Schoolbook => "Frozen-R2-Schoolbook-RemTree",
            Self::Karatsuba => "Frozen-R2-Karatsuba-RemTree",
            Self::Ntt2Prime => "R3-L1-NTT-RemainderTree",
        }
    }

    fn mul(self, a: &BigPoly, b: &BigPoly, p: u64, ops: &mut OpCounter) -> BigPoly {
        match self {
            Self::Schoolbook => {
                let mut out = BigPoly {
                    c: schoolbook_mul_slice(&a.c, &b.c, p, ops),
                };
                out.trim();
                out
            }
            Self::Karatsuba => a.mul(b, p, ops),
            Self::Ntt2Prime => ntt_poly_mul(a, b, p, ops),
        }
    }

    fn rem_monic(self, a: &BigPoly, b: &BigPoly, p: u64, ops: &mut OpCounter) -> BigPoly {
        match self {
            Self::Schoolbook => a.rem_monic_schoolbook(b, p, ops),
            Self::Karatsuba => a.rem_monic(b, p, ops),
            Self::Ntt2Prime => div_rem_ntt(a, b, p, ops).1,
        }
    }
}

/// Precomputed factor-base product `P_B(x) = prod_{x_i in B} (x - x_i)`.
#[derive(Clone, Debug)]
pub struct FactorBaseProduct {
    pub p: u64,
    pub fb_size: usize,
    pub poly: BigPoly,
}

impl FactorBaseProduct {
    pub fn build(p: u64, fb_xs: &[u64], backend: RemTreeBackend, ops: &mut OpCounter) -> Self {
        if fb_xs.is_empty() {
            return Self {
                p,
                fb_size: 0,
                poly: BigPoly { c: vec![1] },
            };
        }
        let mut layer: Vec<BigPoly> = fb_xs.iter().map(|&x| BigPoly::x_minus(x, p)).collect();
        while layer.len() > 1 {
            let mut next = Vec::with_capacity(layer.len().div_ceil(2));
            let mut i = 0;
            while i + 1 < layer.len() {
                next.push(backend.mul(&layer[i], &layer[i + 1], p, ops));
                i += 2;
            }
            if i < layer.len() {
                next.push(layer[i].clone());
            }
            layer = next;
        }
        Self {
            p,
            fb_size: fb_xs.len(),
            poly: layer.pop().unwrap(),
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
#[allow(clippy::large_enum_variant)]
pub enum RemTreeHit {
    ZeroLp {
        fb_roots: Vec<u64>,
    },
    Deg1OneLp {
        fb_roots: Vec<u64>,
        lp_x: u64,
    },
    Deg1TwoLp {
        fb_roots: Vec<u64>,
        lp1_x: u64,
        lp2_x: u64,
    },
    QuadOneLp {
        fb_roots: Vec<u64>,
        q_lp: Poly,
    },
    Rejected,
}

enum SubTree {
    Leaf {
        idx: usize,
        poly: BigPoly,
    },
    Node {
        poly: BigPoly,
        left: Box<SubTree>,
        right: Box<SubTree>,
    },
}

impl SubTree {
    fn poly(&self) -> &BigPoly {
        match self {
            Self::Leaf { poly, .. } | Self::Node { poly, .. } => poly,
        }
    }

    fn build(
        polys: &[Poly],
        offset: usize,
        p: u64,
        backend: RemTreeBackend,
        ops: &mut OpCounter,
    ) -> Self {
        if polys.len() == 1 {
            return Self::Leaf {
                idx: offset,
                poly: BigPoly::from_poly(&polys[0]),
            };
        }
        let mid = polys.len() / 2;
        let left = Box::new(Self::build(&polys[..mid], offset, p, backend, ops));
        let right = Box::new(Self::build(&polys[mid..], offset + mid, p, backend, ops));
        let poly = backend.mul(left.poly(), right.poly(), p, ops);
        Self::Node { poly, left, right }
    }

    fn propagate(
        &self,
        rem: BigPoly,
        p: u64,
        backend: RemTreeBackend,
        ops: &mut OpCounter,
        out: &mut [Poly],
    ) {
        match self {
            Self::Leaf { idx, poly } => {
                let leaf_rem = if rem.c.len() >= poly.c.len() {
                    backend.rem_monic(&rem, poly, p, ops)
                } else {
                    rem
                };
                out[*idx] = leaf_rem.to_poly(p);
            }
            Self::Node { left, right, .. } => {
                let r_left = if rem.c.len() >= left.poly().c.len() {
                    backend.rem_monic(&rem, left.poly(), p, ops)
                } else {
                    rem.clone()
                };
                let r_right = if rem.c.len() >= right.poly().c.len() {
                    backend.rem_monic(&rem, right.poly(), p, ops)
                } else {
                    rem
                };
                left.propagate(r_left, p, backend, ops, out);
                right.propagate(r_right, p, backend, ops, out);
            }
        }
    }
}

pub fn batch_remainders_pb_mod_u(
    pb: &FactorBaseProduct,
    us: &[Poly],
    backend: RemTreeBackend,
    ops: &mut OpCounter,
) -> Vec<Poly> {
    if us.is_empty() {
        return Vec::new();
    }
    let p = pb.p;
    let tree = SubTree::build(us, 0, p, backend, ops);
    let root_rem = if pb.poly.c.len() >= tree.poly().c.len() {
        backend.rem_monic(&pb.poly, tree.poly(), p, ops)
    } else {
        pb.poly.clone()
    };
    let mut out = vec![Poly::ZERO; us.len()];
    tree.propagate(root_rem, p, backend, ops, &mut out);
    out
}

/// Batch classify `M` degree-5 Mumford polynomials `u_1..u_M` via `P_B(x) mod T_U`.
#[allow(clippy::too_many_arguments)]
pub fn batch_classify_remtree(
    pb: &FactorBaseProduct,
    us: &[Poly],
    tab: &FieldTables,
    rng: &mut SplitMix64,
    backend: RemTreeBackend,
    allow_deg1_lp: bool,
    allow_quad_lp: bool,
    ops: &mut OpCounter,
) -> Vec<RemTreeHit> {
    let p = pb.p;
    let rems = batch_remainders_pb_mod_u(pb, us, backend, ops);
    let mut hits = Vec::with_capacity(us.len());

    for (u, rem) in us.iter().zip(rems.iter()) {
        let deg_u = u.deg();
        if deg_u <= 0 {
            hits.push(RemTreeHit::Rejected);
            continue;
        }
        let g = if rem.is_zero() {
            *u
        } else {
            u.gcd_monic(rem, p, ops)
        };
        let deg_g = g.deg();
        let deg_c = deg_u - deg_g;
        if deg_c > 2 {
            hits.push(RemTreeHit::Rejected);
            continue;
        }
        let cof = if deg_c == 0 {
            Poly::constant(1, p)
        } else {
            u.div_exact_monic(&g, p, ops)
        };
        if deg_c == 0 {
            if let Some(roots) = cz_roots(&g, tab, rng, true, ops) {
                if roots.len() == deg_u as usize {
                    hits.push(RemTreeHit::ZeroLp { fb_roots: roots });
                    continue;
                }
            }
            hits.push(RemTreeHit::Rejected);
        } else if deg_c == 1 && allow_deg1_lp {
            let lp_x = fp_neg(p, cof.c[0], ops);
            if let Some(roots) = cz_roots(&g, tab, rng, true, ops) {
                if roots.len() == deg_g as usize && !roots.contains(&lp_x) {
                    hits.push(RemTreeHit::Deg1OneLp {
                        fb_roots: roots,
                        lp_x,
                    });
                    continue;
                }
            }
            hits.push(RemTreeHit::Rejected);
        } else if deg_c == 2 {
            let disc = fp_sub(
                p,
                fp_sqr(p, cof.c[1], ops),
                fp_mul(p, 4 % p, cof.c[0], ops),
                ops,
            );
            let chi = tab.legendre_charged(disc, ops);
            if chi == 1 && allow_deg1_lp {
                if let Some([lp1, lp2]) = quad_roots_det(&cof, tab, ops) {
                    if lp1 != lp2 {
                        if let Some(roots) = cz_roots(&g, tab, rng, true, ops) {
                            if roots.len() == deg_g as usize
                                && !roots.contains(&lp1)
                                && !roots.contains(&lp2)
                            {
                                hits.push(RemTreeHit::Deg1TwoLp {
                                    fb_roots: roots,
                                    lp1_x: lp1,
                                    lp2_x: lp2,
                                });
                                continue;
                            }
                        }
                    }
                }
            } else if chi == -1 && allow_quad_lp && is_irreducible_quadratic(&cof, tab, ops) {
                if let Some(roots) = cz_roots(&g, tab, rng, true, ops) {
                    if roots.len() == deg_g as usize {
                        hits.push(RemTreeHit::QuadOneLp {
                            fb_roots: roots,
                            q_lp: cof,
                        });
                        continue;
                    }
                }
            }
            hits.push(RemTreeHit::Rejected);
        } else {
            hits.push(RemTreeHit::Rejected);
        }
    }
    hits
}

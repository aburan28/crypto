//! R3-L1: Pure-Rust Multi-Prime NTT + Newton-Reciprocal Fast Subproduct & Remainder Tree (`O(M log^2 M)`).
//! Uses 2 NTT-friendly 30-bit primes (`P1 = 998244353 = 119 * 2^23 + 1`, `P2 = 1004535809 = 479 * 2^21 + 1`,
//! product `P1 * P2 > 1.0027e18`), reconstructing exact convolution coefficients in `u128` before reducing `mod p`.
//! Every single NTT butterfly multiplication, inverse scaling, CRT multiply, and Newton-reciprocal step is
//! charged honestly in `OpCounter` (`1 mul = 1 fmul`).

use crate::field::{fp_add, fp_inv, fp_mul, fp_sub, OpCounter};
use crate::poly::Poly;

pub const NTT_P1: u64 = 998_244_353; // 119 * 2^23 + 1, primitive root 3
pub const NTT_G1: u64 = 3;
pub const NTT_P2: u64 = 1_004_535_809; // 479 * 2^21 + 1, primitive root 3
pub const NTT_G2: u64 = 3;

#[inline]
fn mod_mul_ntt(a: u64, b: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.fmul += 1;
    ((a as u128 * b as u128) % (m as u128)) as u64
}

#[inline]
fn mod_add_ntt(a: u64, b: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

#[inline]
fn mod_sub_ntt(a: u64, b: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}

fn mod_pow_ntt(mut base: u64, mut exp: u64, m: u64, ops: &mut OpCounter) -> u64 {
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul_ntt(acc, base, m, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = mod_mul_ntt(base, base, m, ops);
        }
    }
    acc
}

/// In-place iterative radix-2 Cooley-Tukey NTT (`invert == false`) or inverse NTT (`invert == true`).
/// Charges EVERY butterfly multiply and inverse-`N` scaling honestly in `ops`.
pub fn ntt_transform(a: &mut [u64], invert: bool, m: u64, g: u64, ops: &mut OpCounter) {
    let n = a.len();
    debug_assert!(n.is_power_of_two());
    if n <= 1 {
        return;
    }

    // Bit-reversal permutation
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
        let mut wlen = mod_pow_ntt(g, (m - 1) / (len as u64), m, ops);
        if invert {
            wlen = mod_pow_ntt(wlen, m - 2, m, ops);
        }
        let half = len >> 1;
        // Precompute twiddle factors for this stage once (saves repeated powers across blocks)
        let mut tw = Vec::with_capacity(half);
        let mut w = 1u64;
        for _ in 0..half {
            tw.push(w);
            w = mod_mul_ntt(w, wlen, m, ops);
        }

        let mut i = 0usize;
        while i < n {
            for k in 0..half {
                let u = a[i + k];
                let v = mod_mul_ntt(a[i + k + half], tw[k], m, ops);
                a[i + k] = mod_add_ntt(u, v, m, ops);
                a[i + k + half] = mod_sub_ntt(u, v, m, ops);
            }
            i += len;
        }
        len <<= 1;
    }

    if invert {
        let inv_n = mod_pow_ntt(n as u64, m - 2, m, ops);
        for slot in a.iter_mut() {
            *slot = mod_mul_ntt(*slot, inv_n, m, ops);
        }
    }
}

/// Pure schoolbook polynomial multiplication over `F_p` (used for tiny degrees and as
/// the `Frozen-R2-Schoolbook-RemTree` reference baseline).
pub fn poly_mul_schoolbook(a: &Poly, b: &Poly, ops: &mut OpCounter) -> Poly {
    if a.is_zero() || b.is_zero() {
        return Poly::zero(a.p);
    }
    let p = a.p;
    let mut out = vec![0u64; a.c.len() + b.c.len() - 1];
    for (i, &ai) in a.c.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.c.iter().enumerate() {
            if bj != 0 {
                let prod = fp_mul(ai, bj, p, ops);
                out[i + j] = fp_add(out[i + j], prod, p, ops);
            }
        }
    }
    Poly::from_vec(out, p)
}

/// Exact 2-prime NTT polynomial multiplication over `F_p` (exact whenever `min(|a|,|b|) * (p-1)^2 < P1*P2`).
/// Charges all NTT butterflies, inverse scalings, and CRT lifts honestly in `ops`.
pub fn poly_mul_ntt_force(a: &Poly, b: &Poly, ops: &mut OpCounter) -> Poly {
    if a.is_zero() || b.is_zero() {
        return Poly::zero(a.p);
    }
    let p = a.p;
    let out_len = a.c.len() + b.c.len() - 1;
    let max_coeff_bound =
        (a.c.len().min(b.c.len()) as u128) * ((p - 1) as u128) * ((p - 1) as u128);
    assert!(
        max_coeff_bound < (NTT_P1 as u128) * (NTT_P2 as u128),
        "2-prime NTT bound exceeded"
    );

    let n = out_len.next_power_of_two();
    let mut a1 = vec![0u64; n];
    let mut b1 = vec![0u64; n];
    let mut a2 = vec![0u64; n];
    let mut b2 = vec![0u64; n];
    for (i, &v) in a.c.iter().enumerate() {
        a1[i] = v % NTT_P1;
        a2[i] = v % NTT_P2;
    }
    for (i, &v) in b.c.iter().enumerate() {
        b1[i] = v % NTT_P1;
        b2[i] = v % NTT_P2;
    }

    ntt_transform(&mut a1, false, NTT_P1, NTT_G1, ops);
    ntt_transform(&mut b1, false, NTT_P1, NTT_G1, ops);
    for i in 0..n {
        a1[i] = mod_mul_ntt(a1[i], b1[i], NTT_P1, ops);
    }
    ntt_transform(&mut a1, true, NTT_P1, NTT_G1, ops);

    ntt_transform(&mut a2, false, NTT_P2, NTT_G2, ops);
    ntt_transform(&mut b2, false, NTT_P2, NTT_G2, ops);
    for i in 0..n {
        a2[i] = mod_mul_ntt(a2[i], b2[i], NTT_P2, ops);
    }
    ntt_transform(&mut a2, true, NTT_P2, NTT_G2, ops);

    // CRT combination: inv_p1_mod_p2 = P1^{-1} mod P2 (computed once, charged honestly)
    let inv_p1_mod_p2 = mod_pow_ntt(NTT_P1, NTT_P2 - 2, NTT_P2, ops);
    let p1_mod_p = NTT_P1 % p;
    let mut out = vec![0u64; out_len];
    for i in 0..out_len {
        let r1 = a1[i];
        let r2 = a2[i];
        let diff = mod_sub_ntt(r2, r1 % NTT_P2, NTT_P2, ops);
        let k = mod_mul_ntt(diff, inv_p1_mod_p2, NTT_P2, ops);
        // Exact integer value is r1 + k * P1 < P1 * P2; reduce mod p cleanly
        let kp1_mod_p = fp_mul(k % p, p1_mod_p, p, ops);
        out[i] = fp_add(r1 % p, kp1_mod_p, p, ops);
    }
    Poly::from_vec(out, p)
}

/// Adaptive NTT multiplication: uses schoolbook below threshold (`min_len < 96`) and 2-prime NTT above.
pub fn poly_mul_ntt(a: &Poly, b: &Poly, ops: &mut OpCounter) -> Poly {
    if a.is_zero() || b.is_zero() {
        return Poly::zero(a.p);
    }
    if a.c.len().min(b.c.len()) < 96 {
        poly_mul_schoolbook(a, b, ops)
    } else {
        poly_mul_ntt_force(a, b, ops)
    }
}

fn poly_rev(f: &Poly, n: usize) -> Poly {
    let mut out = vec![0u64; n + 1];
    for (i, slot) in out.iter_mut().enumerate().take(n + 1) {
        *slot = f.coeff(n - i);
    }
    Poly::from_vec(out, f.p)
}

fn poly_trunc(f: &Poly, k: usize) -> Poly {
    if f.c.len() <= k {
        f.clone()
    } else {
        Poly::from_vec(f.c[..k].to_vec(), f.p)
    }
}

/// Newton power-series reciprocal `g = f^{-1} mod x^k` (for `f(0) == 1`) powered by `poly_mul_ntt`.
fn poly_inv_mod_xk_ntt(f: &Poly, k: usize, ops: &mut OpCounter) -> Poly {
    let mut g = Poly::one(f.p);
    let mut cur = 1usize;
    let two = Poly::from_vec(vec![2 % f.p], f.p);
    while cur < k {
        let next = (cur * 2).min(k);
        let f_tr = poly_trunc(f, next);
        let fg = poly_trunc(&poly_mul_ntt(&f_tr, &g, ops), next);
        let factor = two.sub(&fg, ops);
        g = poly_trunc(&poly_mul_ntt(&g, &factor, ops), next);
        cur = next;
    }
    g
}

/// Newton power-series reciprocal division with remainder (`div_rem_ntt`) in `O(D log D)`.
pub fn poly_div_rem_ntt(a: &Poly, b: &Poly, ops: &mut OpCounter) -> (Poly, Poly) {
    assert!(!b.is_zero(), "division by zero polynomial");
    let da = a.deg();
    let db = b.deg();
    if da < db {
        return (Poly::zero(a.p), a.clone());
    }
    if db < 96 || (da - db) < 48 {
        return a.div_rem(b, ops);
    }
    let p = a.p;
    let lc = b.lc();
    let inv_lc = if lc == 1 { 1 } else { fp_inv(lc, p, ops) };
    let bm = if lc == 1 {
        b.clone()
    } else {
        b.scale(inv_lc, ops)
    };
    let n = da as usize;
    let m = db as usize;
    let k = n - m + 1;
    let rev_b = poly_rev(&bm, m);
    let inv_rev_b = poly_inv_mod_xk_ntt(&rev_b, k, ops);
    let rev_a = poly_trunc(&poly_rev(a, n), k);
    let rev_q = poly_trunc(&poly_mul_ntt(&rev_a, &inv_rev_b, ops), k);
    let q_monic = poly_rev(&rev_q, k - 1);
    let r = a.sub(&poly_mul_ntt(&q_monic, &bm, ops), ops);
    let q = if lc == 1 {
        q_monic
    } else {
        q_monic.scale(inv_lc, ops)
    };
    (q, r)
}

pub fn poly_rem_ntt(a: &Poly, b: &Poly, ops: &mut OpCounter) -> Poly {
    poly_div_rem_ntt(a, b, ops).1
}

/// Build `P_FB(x) = prod_{x_i in xs} (x - x_i)` via balanced binary product tree using NTT multiplication.
pub fn build_factor_base_product_ntt(xs: &[u64], p: u64, ops: &mut OpCounter) -> Poly {
    if xs.is_empty() {
        return Poly::one(p);
    }
    let mut layer: Vec<Poly> = xs
        .iter()
        .map(|&x| Poly::from_vec(vec![if x == 0 { 0 } else { p - (x % p) }, 1], p))
        .collect();
    while layer.len() > 1 {
        let mut next = Vec::with_capacity(layer.len().div_ceil(2));
        let mut i = 0;
        while i + 1 < layer.len() {
            next.push(poly_mul_ntt(&layer[i], &layer[i + 1], ops));
            i += 2;
        }
        if i < layer.len() {
            next.push(layer[i].clone());
        }
        layer = next;
    }
    layer.pop().unwrap()
}

/// Build `P_FB(x)` via pure schoolbook product tree (for `Frozen-R2-Schoolbook-RemTree`).
pub fn build_factor_base_product_schoolbook(xs: &[u64], p: u64, ops: &mut OpCounter) -> Poly {
    if xs.is_empty() {
        return Poly::one(p);
    }
    let mut layer: Vec<Poly> = xs
        .iter()
        .map(|&x| Poly::from_vec(vec![if x == 0 { 0 } else { p - (x % p) }, 1], p))
        .collect();
    while layer.len() > 1 {
        let mut next = Vec::with_capacity(layer.len().div_ceil(2));
        let mut i = 0;
        while i + 1 < layer.len() {
            next.push(poly_mul_schoolbook(&layer[i], &layer[i + 1], ops));
            i += 2;
        }
        if i < layer.len() {
            next.push(layer[i].clone());
        }
        layer = next;
    }
    layer.pop().unwrap()
}

/// Pure schoolbook remainder `a mod b` (without Newton reciprocal / NTT).
pub fn poly_rem_schoolbook(a: &Poly, b: &Poly, ops: &mut OpCounter) -> Poly {
    a.div_rem(b, ops).1
}

/// R3-L1 Multi-Prime NTT + Newton-Reciprocal Subproduct & Remainder Tree (`O(M log^2 M)`).
pub struct SubproductTreeNtt {
    pub levels: Vec<Vec<Poly>>,
    pub n_leaves: usize,
}

impl SubproductTreeNtt {
    pub fn build(leaves: &[Poly], ops: &mut OpCounter) -> Self {
        let mut levels = Vec::new();
        levels.push(leaves.to_vec());
        while levels.last().unwrap().len() > 1 {
            let prev = levels.last().unwrap();
            let mut cur = Vec::with_capacity(prev.len().div_ceil(2));
            let mut i = 0;
            while i + 1 < prev.len() {
                cur.push(poly_mul_ntt(&prev[i], &prev[i + 1], ops));
                i += 2;
            }
            if i < prev.len() {
                cur.push(prev[i].clone());
            }
            levels.push(cur);
        }
        Self {
            levels,
            n_leaves: leaves.len(),
        }
    }

    pub fn remainders(&self, f: &Poly, ops: &mut OpCounter) -> Vec<Poly> {
        if self.n_leaves == 0 {
            return Vec::new();
        }
        let top = &self.levels.last().unwrap()[0];
        let mut cur = vec![poly_rem_ntt(f, top, ops)];
        for lvl in (0..(self.levels.len() - 1)).rev() {
            let nodes = &self.levels[lvl];
            let mut next = Vec::with_capacity(nodes.len());
            for (idx, rem_parent) in cur.iter().enumerate() {
                let left = 2 * idx;
                let right = left + 1;
                if left < nodes.len() {
                    next.push(poly_rem_ntt(rem_parent, &nodes[left], ops));
                }
                if right < nodes.len() {
                    next.push(poly_rem_ntt(rem_parent, &nodes[right], ops));
                }
            }
            cur = next;
        }
        cur
    }
}

/// Frozen-R2 Schoolbook Subproduct & Remainder Tree (pure schoolbook multiply + division).
pub struct SubproductTreeSchoolbook {
    pub levels: Vec<Vec<Poly>>,
    pub n_leaves: usize,
}

impl SubproductTreeSchoolbook {
    pub fn build(leaves: &[Poly], ops: &mut OpCounter) -> Self {
        let mut levels = Vec::new();
        levels.push(leaves.to_vec());
        while levels.last().unwrap().len() > 1 {
            let prev = levels.last().unwrap();
            let mut cur = Vec::with_capacity(prev.len().div_ceil(2));
            let mut i = 0;
            while i + 1 < prev.len() {
                cur.push(poly_mul_schoolbook(&prev[i], &prev[i + 1], ops));
                i += 2;
            }
            if i < prev.len() {
                cur.push(prev[i].clone());
            }
            levels.push(cur);
        }
        Self {
            levels,
            n_leaves: leaves.len(),
        }
    }

    pub fn remainders(&self, f: &Poly, ops: &mut OpCounter) -> Vec<Poly> {
        if self.n_leaves == 0 {
            return Vec::new();
        }
        let top = &self.levels.last().unwrap()[0];
        let mut cur = vec![poly_rem_schoolbook(f, top, ops)];
        for lvl in (0..(self.levels.len() - 1)).rev() {
            let nodes = &self.levels[lvl];
            let mut next = Vec::with_capacity(nodes.len());
            for (idx, rem_parent) in cur.iter().enumerate() {
                let left = 2 * idx;
                let right = left + 1;
                if left < nodes.len() {
                    next.push(poly_rem_schoolbook(rem_parent, &nodes[left], ops));
                }
                if right < nodes.len() {
                    next.push(poly_rem_schoolbook(rem_parent, &nodes[right], ops));
                }
            }
            cur = next;
        }
        cur
    }
}

/// Helper verifying exact `a == q * b + r` with `deg(r) < deg(b)` on NTT division.
pub fn verify_div_rem_ntt(a: &Poly, b: &Poly, ops: &mut OpCounter) -> bool {
    let (q, r) = poly_div_rem_ntt(a, b, ops);
    let recon = poly_mul_ntt(&q, b, ops).add(&r, ops);
    recon == *a && r.deg() < b.deg()
}

// Keep `fp_sub` imported cleanly if used in future extensions
#[allow(dead_code)]
fn _keep_fp_sub(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    fp_sub(a, b, p, ops)
}

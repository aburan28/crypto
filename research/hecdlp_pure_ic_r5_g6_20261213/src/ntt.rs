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

// ── R4-L1b: Cold-Charged 2/3-Prime NTT Plan + Cyclic Bernstein-Harvey Newton Reciprocal ──

pub const NTT_P3: u64 = 167_772_161; // 5 * 2^25 + 1, primitive root 3
pub const NTT_G3: u64 = 3;

/// Cold-charged precomputed NTT twiddle table for 2-prime and 3-prime transforms up to `max_n`.
/// Every setup twiddle multiply and every runtime butterfly multiply (`k >= 1`) is charged honestly
/// in `OpCounter` (`1 mul = 1 fmul`).
#[derive(Clone, Debug)]
pub struct NttPlanR4 {
    pub max_log: usize,
    pub fwd_tw1: Vec<Vec<u64>>,
    pub inv_tw1: Vec<Vec<u64>>,
    pub inv_n1: Vec<u64>,
    pub fwd_tw2: Vec<Vec<u64>>,
    pub inv_tw2: Vec<Vec<u64>>,
    pub inv_n2: Vec<u64>,
    pub fwd_tw3: Vec<Vec<u64>>,
    pub inv_tw3: Vec<Vec<u64>>,
    pub inv_n3: Vec<u64>,
    pub inv_p1_mod_p2: u64,
    pub inv_p12_mod_p3: u64,
}

impl NttPlanR4 {
    pub fn build(max_n: usize, use_three_primes: bool, ops: &mut OpCounter) -> Self {
        let cap = max_n.max(2).next_power_of_two();
        let max_log = cap.trailing_zeros() as usize;
        let build_prime =
            |m: u64, g: u64, ops: &mut OpCounter| -> (Vec<Vec<u64>>, Vec<Vec<u64>>, Vec<u64>) {
                let mut fwd = Vec::with_capacity(max_log + 1);
                let mut inv = Vec::with_capacity(max_log + 1);
                let mut inv_n = vec![1u64; max_log + 1];
                fwd.push(Vec::new());
                inv.push(Vec::new());
                for (s, inv_slot) in inv_n.iter_mut().enumerate().take(max_log + 1).skip(1) {
                    let len = 1usize << s;
                    let half = len >> 1;
                    let wlen = mod_pow_ntt(g, (m - 1) / (len as u64), m, ops);
                    let wlen_inv = mod_pow_ntt(wlen, m - 2, m, ops);
                    let mut f_stage = Vec::with_capacity(half);
                    let mut i_stage = Vec::with_capacity(half);
                    let mut wf = 1u64;
                    let mut wi = 1u64;
                    for k in 0..half {
                        f_stage.push(wf);
                        i_stage.push(wi);
                        if k + 1 < half {
                            wf = mod_mul_ntt(wf, wlen, m, ops);
                            wi = mod_mul_ntt(wi, wlen_inv, m, ops);
                        }
                    }
                    fwd.push(f_stage);
                    inv.push(i_stage);
                    *inv_slot = mod_pow_ntt(len as u64, m - 2, m, ops);
                }
                (fwd, inv, inv_n)
            };

        let (fwd_tw1, inv_tw1, inv_n1) = build_prime(NTT_P1, NTT_G1, ops);
        let (fwd_tw2, inv_tw2, inv_n2) = build_prime(NTT_P2, NTT_G2, ops);
        let (fwd_tw3, inv_tw3, inv_n3) = if use_three_primes {
            build_prime(NTT_P3, NTT_G3, ops)
        } else {
            (Vec::new(), Vec::new(), Vec::new())
        };
        let inv_p1_mod_p2 = mod_pow_ntt(NTT_P1 % NTT_P2, NTT_P2 - 2, NTT_P2, ops);
        let p12_mod_p3 = mod_mul_ntt(NTT_P1 % NTT_P3, NTT_P2 % NTT_P3, NTT_P3, ops);
        let inv_p12_mod_p3 = mod_pow_ntt(p12_mod_p3, NTT_P3 - 2, NTT_P3, ops);

        Self {
            max_log,
            fwd_tw1,
            inv_tw1,
            inv_n1,
            fwd_tw2,
            inv_tw2,
            inv_n2,
            fwd_tw3,
            inv_tw3,
            inv_n3,
            inv_p1_mod_p2,
            inv_p12_mod_p3,
        }
    }

    fn transform_cached(
        a: &mut [u64],
        invert: bool,
        m: u64,
        tw_table: &[Vec<u64>],
        inv_n_table: &[u64],
        ops: &mut OpCounter,
    ) {
        let n = a.len();
        debug_assert!(n.is_power_of_two());
        if n <= 1 {
            return;
        }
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
        let log_n = n.trailing_zeros() as usize;
        for (stage, tw) in tw_table.iter().enumerate().take(log_n + 1).skip(1) {
            let len = 1usize << stage;
            let half = len >> 1;
            let mut i = 0usize;
            while i < n {
                // k = 0: tw[0] == 1 -> ZERO multiplications!
                let u0 = a[i];
                let v0 = a[i + half];
                a[i] = mod_add_ntt(u0, v0, m, ops);
                a[i + half] = mod_sub_ntt(u0, v0, m, ops);
                for k in 1..half {
                    let u = a[i + k];
                    let v = mod_mul_ntt(a[i + k + half], tw[k], m, ops);
                    a[i + k] = mod_add_ntt(u, v, m, ops);
                    a[i + k + half] = mod_sub_ntt(u, v, m, ops);
                }
                i += len;
            }
        }
        if invert {
            let inv_n = inv_n_table[log_n];
            for slot in a.iter_mut() {
                *slot = mod_mul_ntt(*slot, inv_n, m, ops);
            }
        }
    }

    fn crt2_reconstruct(&self, r1: u64, r2: u64, p: u64, ops: &mut OpCounter) -> u64 {
        let diff = mod_sub_ntt(r2, r1 % NTT_P2, NTT_P2, ops);
        let k = mod_mul_ntt(diff, self.inv_p1_mod_p2, NTT_P2, ops);
        let exact = (r1 as u128) + (k as u128) * (NTT_P1 as u128);
        ops.fmul += 1;
        (exact % (p as u128)) as u64
    }

    fn crt3_reconstruct(&self, r1: u64, r2: u64, r3: u64, p: u64, ops: &mut OpCounter) -> u64 {
        // Exact 3-prime Garner CRT reconstructing X mod (P1*P2*P3) directly mod p.
        let d12 = mod_sub_ntt(r2, r1 % NTT_P2, NTT_P2, ops);
        let k1 = mod_mul_ntt(d12, self.inv_p1_mod_p2, NTT_P2, ops);
        let x12 = (r1 as u128) + (k1 as u128) * (NTT_P1 as u128);
        ops.fmul += 1;
        let x12_mod_p3 = (x12 % (NTT_P3 as u128)) as u64;
        let d3 = mod_sub_ntt(r3, x12_mod_p3, NTT_P3, ops);
        let k2 = mod_mul_ntt(d3, self.inv_p12_mod_p3, NTT_P3, ops);
        let p12_mod_p = ((NTT_P1 as u128 * NTT_P2 as u128) % (p as u128)) as u64;
        let x12_mod_p = (x12 % (p as u128)) as u64;
        let term = fp_mul(k2 % p, p12_mod_p, p, ops);
        fp_add(x12_mod_p, term, p, ops)
    }

    /// Exact cyclic convolution of length `n` (power of 2) over `F_p`, automatically choosing
    /// 2-prime vs 3-prime Garner CRT based on the exact coefficient bound `min_len * (p-1)^2`.
    fn convolve_cyclic(
        &self,
        a: &[u64],
        b: &[u64],
        n: usize,
        p: u64,
        ops: &mut OpCounter,
    ) -> Vec<u64> {
        debug_assert!(n.is_power_of_two() && (n.trailing_zeros() as usize) <= self.max_log);
        let bound = (a.len().min(b.len()) as u128)
            .saturating_mul((p - 1) as u128)
            .saturating_mul((p - 1) as u128);
        let need_p3 = bound >= (NTT_P1 as u128) * (NTT_P2 as u128);
        assert!(
            !need_p3 || !self.fwd_tw3.is_empty(),
            "3-prime NTT required for p={p}, len={n}; build NttPlanR4 with use_three_primes=true"
        );

        let mut a1 = vec![0u64; n];
        let mut b1 = vec![0u64; n];
        let mut a2 = vec![0u64; n];
        let mut b2 = vec![0u64; n];
        for (i, &v) in a.iter().enumerate() {
            let idx = i & (n - 1);
            a1[idx] = mod_add_ntt(a1[idx], v % NTT_P1, NTT_P1, ops);
            a2[idx] = mod_add_ntt(a2[idx], v % NTT_P2, NTT_P2, ops);
        }
        for (i, &v) in b.iter().enumerate() {
            let idx = i & (n - 1);
            b1[idx] = mod_add_ntt(b1[idx], v % NTT_P1, NTT_P1, ops);
            b2[idx] = mod_add_ntt(b2[idx], v % NTT_P2, NTT_P2, ops);
        }
        Self::transform_cached(&mut a1, false, NTT_P1, &self.fwd_tw1, &self.inv_n1, ops);
        Self::transform_cached(&mut b1, false, NTT_P1, &self.fwd_tw1, &self.inv_n1, ops);
        for i in 0..n {
            a1[i] = mod_mul_ntt(a1[i], b1[i], NTT_P1, ops);
        }
        Self::transform_cached(&mut a1, true, NTT_P1, &self.inv_tw1, &self.inv_n1, ops);

        Self::transform_cached(&mut a2, false, NTT_P2, &self.fwd_tw2, &self.inv_n2, ops);
        Self::transform_cached(&mut b2, false, NTT_P2, &self.fwd_tw2, &self.inv_n2, ops);
        for i in 0..n {
            a2[i] = mod_mul_ntt(a2[i], b2[i], NTT_P2, ops);
        }
        Self::transform_cached(&mut a2, true, NTT_P2, &self.inv_tw2, &self.inv_n2, ops);

        if !need_p3 {
            let mut out = Vec::with_capacity(n);
            for i in 0..n {
                out.push(self.crt2_reconstruct(a1[i], a2[i], p, ops));
            }
            return out;
        }

        let mut a3 = vec![0u64; n];
        let mut b3 = vec![0u64; n];
        for (i, &v) in a.iter().enumerate() {
            let idx = i & (n - 1);
            a3[idx] = mod_add_ntt(a3[idx], v % NTT_P3, NTT_P3, ops);
        }
        for (i, &v) in b.iter().enumerate() {
            let idx = i & (n - 1);
            b3[idx] = mod_add_ntt(b3[idx], v % NTT_P3, NTT_P3, ops);
        }
        Self::transform_cached(&mut a3, false, NTT_P3, &self.fwd_tw3, &self.inv_n3, ops);
        Self::transform_cached(&mut b3, false, NTT_P3, &self.fwd_tw3, &self.inv_n3, ops);
        for i in 0..n {
            a3[i] = mod_mul_ntt(a3[i], b3[i], NTT_P3, ops);
        }
        Self::transform_cached(&mut a3, true, NTT_P3, &self.inv_tw3, &self.inv_n3, ops);

        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            out.push(self.crt3_reconstruct(a1[i], a2[i], a3[i], p, ops));
        }
        out
    }

    /// Hybrid polynomial multiplication using precomputed NTT (`min_len >= 64`), Karatsuba
    /// (`32..64`), or schoolbook (`< 32`).
    pub fn poly_mul(&self, a: &Poly, b: &Poly, ops: &mut OpCounter) -> Poly {
        if a.is_zero() || b.is_zero() {
            return Poly::zero(a.p);
        }
        let min_len = a.c.len().min(b.c.len());
        if min_len < 64 {
            return crate::poly::poly_mul_karatsuba(a, b, ops);
        }
        let out_len = a.c.len() + b.c.len() - 1;
        let n = out_len.next_power_of_two();
        if (n.trailing_zeros() as usize) > self.max_log {
            return crate::poly::poly_mul_karatsuba(a, b, ops);
        }
        let mut full = self.convolve_cyclic(&a.c, &b.c, n, a.p, ops);
        full.truncate(out_len);
        Poly::from_vec(full, a.p)
    }

    /// Cyclic Bernstein-Harvey Newton-reciprocal power-series inversion `f^{-1} mod x^k`
    /// (`f(0) == 1`): uses length-`2m` cyclic wraparound convolution and reuses `NTT(g_m)`
    /// across both products of each doubling step `m -> 2m`!
    pub fn poly_inv_mod_xk(&self, f: &Poly, k: usize, ops: &mut OpCounter) -> Poly {
        let p = f.p;
        if k == 0 {
            return Poly::zero(p);
        }
        assert_eq!(f.coeff(0), 1, "poly_inv_mod_xk requires f(0) == 1");
        let mut g = vec![1u64];
        let mut m = 1usize;
        while m < k {
            let next_m = m * 2;
            let f_len = f.c.len().min(next_m);
            let f_slice = &f.c[..f_len];
            if next_m < 64 || (next_m.trailing_zeros() as usize) > self.max_log {
                // Small precision: exact Karatsuba/schoolbook Newton step
                let fg = crate::poly::poly_mul_karatsuba(
                    &Poly::from_vec(f_slice.to_vec(), p),
                    &Poly::from_vec(g.clone(), p),
                    ops,
                );
                let mut h = vec![0u64; m];
                for (i, slot) in h.iter_mut().enumerate() {
                    *slot = fg.coeff(m + i);
                }
                let gh = crate::poly::poly_mul_karatsuba(
                    &Poly::from_vec(g.clone(), p),
                    &Poly::from_vec(h, p),
                    ops,
                );
                g.resize(next_m, 0);
                for i in 0..m {
                    let v = gh.coeff(i);
                    if v != 0 {
                        g[m + i] = fp_sub(0, v, p, ops);
                    }
                }
            } else {
                // Cyclic Bernstein-Harvey step at transform length `n = 2*m`!
                // Reuse NTT(g) for both `H = [x^m..x^{2m-1}] (f_trunc * g mod x^{2m}-1)`
                // and `g * H mod x^m`!
                let n = next_m;
                let bound = (m as u128)
                    .saturating_mul((p - 1) as u128)
                    .saturating_mul((p - 1) as u128);
                let need_p3 = bound >= (NTT_P1 as u128) * (NTT_P2 as u128);
                if need_p3 {
                    let fg_cyc = self.convolve_cyclic(f_slice, &g, n, p, ops);
                    let h = &fg_cyc[m..n];
                    let gh_cyc = self.convolve_cyclic(&g, h, n, p, ops);
                    g.resize(next_m, 0);
                    for i in 0..m {
                        if gh_cyc[i] != 0 {
                            g[m + i] = fp_sub(0, gh_cyc[i], p, ops);
                        }
                    }
                } else {
                    let mut g1 = vec![0u64; n];
                    let mut g2 = vec![0u64; n];
                    for (i, &v) in g.iter().enumerate() {
                        g1[i] = v % NTT_P1;
                        g2[i] = v % NTT_P2;
                    }
                    Self::transform_cached(
                        &mut g1,
                        false,
                        NTT_P1,
                        &self.fwd_tw1,
                        &self.inv_n1,
                        ops,
                    );
                    Self::transform_cached(
                        &mut g2,
                        false,
                        NTT_P2,
                        &self.fwd_tw2,
                        &self.inv_n2,
                        ops,
                    );

                    let mut f1 = vec![0u64; n];
                    let mut f2 = vec![0u64; n];
                    for (i, &v) in f_slice.iter().enumerate() {
                        f1[i] = v % NTT_P1;
                        f2[i] = v % NTT_P2;
                    }
                    Self::transform_cached(
                        &mut f1,
                        false,
                        NTT_P1,
                        &self.fwd_tw1,
                        &self.inv_n1,
                        ops,
                    );
                    Self::transform_cached(
                        &mut f2,
                        false,
                        NTT_P2,
                        &self.fwd_tw2,
                        &self.inv_n2,
                        ops,
                    );
                    for i in 0..n {
                        f1[i] = mod_mul_ntt(f1[i], g1[i], NTT_P1, ops);
                        f2[i] = mod_mul_ntt(f2[i], g2[i], NTT_P2, ops);
                    }
                    Self::transform_cached(&mut f1, true, NTT_P1, &self.inv_tw1, &self.inv_n1, ops);
                    Self::transform_cached(&mut f2, true, NTT_P2, &self.inv_tw2, &self.inv_n2, ops);

                    // Extract exact H = [x^m..x^{2m-1}] (f_trunc * g) mod p
                    let mut h1 = vec![0u64; n];
                    let mut h2 = vec![0u64; n];
                    for i in 0..m {
                        let hi = self.crt2_reconstruct(f1[m + i], f2[m + i], p, ops);
                        h1[i] = hi % NTT_P1;
                        h2[i] = hi % NTT_P2;
                    }
                    Self::transform_cached(
                        &mut h1,
                        false,
                        NTT_P1,
                        &self.fwd_tw1,
                        &self.inv_n1,
                        ops,
                    );
                    Self::transform_cached(
                        &mut h2,
                        false,
                        NTT_P2,
                        &self.fwd_tw2,
                        &self.inv_n2,
                        ops,
                    );
                    // Reuse g1, g2!
                    for i in 0..n {
                        h1[i] = mod_mul_ntt(h1[i], g1[i], NTT_P1, ops);
                        h2[i] = mod_mul_ntt(h2[i], g2[i], NTT_P2, ops);
                    }
                    Self::transform_cached(&mut h1, true, NTT_P1, &self.inv_tw1, &self.inv_n1, ops);
                    Self::transform_cached(&mut h2, true, NTT_P2, &self.inv_tw2, &self.inv_n2, ops);
                    g.resize(next_m, 0);
                    for i in 0..m {
                        let v = self.crt2_reconstruct(h1[i], h2[i], p, ops);
                        if v != 0 {
                            g[m + i] = fp_sub(0, v, p, ops);
                        }
                    }
                }
            }
            m = next_m;
        }
        g.truncate(k);
        Poly::from_vec(g, p)
    }

    /// Fast cyclic-Newton polynomial division & remainder `(q, r)` with `a = q * b + r`.
    pub fn poly_div_rem(&self, a: &Poly, b: &Poly, ops: &mut OpCounter) -> (Poly, Poly) {
        let p = a.p;
        assert!(!b.is_zero(), "division by zero poly");
        let da = a.deg();
        let db = b.deg();
        if da < db {
            return (Poly::zero(p), a.clone());
        }
        if db < 64 || (da - db) < 48 {
            return a.div_rem(b, ops);
        }
        let inv_lc = if b.lc() == 1 {
            1
        } else {
            fp_inv(b.lc(), p, ops)
        };
        let b_mon = if inv_lc == 1 {
            b.clone()
        } else {
            b.scale(inv_lc, ops)
        };
        let k = (da - db + 1) as usize;
        let rev_a = poly_rev(a, da as usize);
        let rev_a = Poly::from_vec(rev_a.c[..rev_a.c.len().min(k)].to_vec(), p);
        let rev_b = poly_rev(&b_mon, db as usize);
        let rev_b = Poly::from_vec(rev_b.c[..rev_b.c.len().min(k)].to_vec(), p);
        let rev_b_inv = self.poly_inv_mod_xk(&rev_b, k, ops);
        let q_rev_full = self.poly_mul(&rev_a, &rev_b_inv, ops);
        let mut q_c = vec![0u64; k];
        for i in 0..k {
            q_c[k - 1 - i] = q_rev_full.coeff(i);
        }
        let q_mon = Poly::from_vec(q_c, p);
        let qb = self.poly_mul(&q_mon, &b_mon, ops);
        let rem = a.sub(&qb, ops);
        let q = if inv_lc == 1 {
            q_mon
        } else {
            q_mon.scale(inv_lc, ops)
        };
        (q, rem)
    }

    #[inline]
    pub fn poly_rem(&self, a: &Poly, b: &Poly, ops: &mut OpCounter) -> Poly {
        if a.deg() < b.deg() {
            return a.clone();
        }
        self.poly_div_rem(a, b, ops).1
    }

    /// Build `P_FB(x) = prod (x - x_i)` via balanced `NttPlanR4` product tree.
    pub fn build_factor_base_product(&self, xs: &[u64], p: u64, ops: &mut OpCounter) -> Poly {
        if xs.is_empty() {
            return Poly::one(p);
        }
        let mut layer: Vec<Poly> = xs
            .iter()
            .map(|&x| Poly::from_vec(vec![if x == 0 { 0 } else { p - (x % p) }, 1], p))
            .collect();
        while layer.len() > 1 {
            let mut next = Vec::with_capacity(layer.len().div_ceil(2));
            let mut i = 0usize;
            while i + 1 < layer.len() {
                next.push(self.poly_mul(&layer[i], &layer[i + 1], ops));
                i += 2;
            }
            if i < layer.len() {
                next.push(layer[i].clone());
            }
            layer = next;
        }
        layer.pop().unwrap()
    }
}

/// `R4-L1b` Cyclic Bernstein-Harvey NTT Subproduct & Remainder Tree with precomputed `NttPlanR4`.
#[derive(Clone, Debug)]
pub struct SubproductTreeNttR4 {
    pub levels: Vec<Vec<Poly>>,
    pub n_leaves: usize,
}

impl SubproductTreeNttR4 {
    pub fn build(leaves: &[Poly], plan: &NttPlanR4, ops: &mut OpCounter) -> Self {
        if leaves.is_empty() {
            return Self {
                levels: Vec::new(),
                n_leaves: 0,
            };
        }
        let mut levels: Vec<Vec<Poly>> = Vec::new();
        levels.push(leaves.to_vec());
        while levels.last().unwrap().len() > 1 {
            let cur = levels.last().unwrap();
            let mut next = Vec::with_capacity(cur.len().div_ceil(2));
            let mut i = 0usize;
            while i + 1 < cur.len() {
                next.push(plan.poly_mul(&cur[i], &cur[i + 1], ops));
                i += 2;
            }
            if i < cur.len() {
                next.push(cur[i].clone());
            }
            levels.push(next);
        }
        Self {
            levels,
            n_leaves: leaves.len(),
        }
    }

    pub fn remainders(&self, f: &Poly, plan: &NttPlanR4, ops: &mut OpCounter) -> Vec<Poly> {
        if self.n_leaves == 0 {
            return Vec::new();
        }
        let top = &self.levels.last().unwrap()[0];
        let mut cur = vec![plan.poly_rem(f, top, ops)];
        for lvl in (0..(self.levels.len() - 1)).rev() {
            let nodes = &self.levels[lvl];
            let mut next = Vec::with_capacity(nodes.len());
            for (idx, rem_parent) in cur.iter().enumerate() {
                let left = 2 * idx;
                let right = left + 1;
                if left < nodes.len() {
                    next.push(plan.poly_rem(rem_parent, &nodes[left], ops));
                }
                if right < nodes.len() {
                    next.push(plan.poly_rem(rem_parent, &nodes[right], ops));
                }
            }
            cur = next;
        }
        cur
    }
}

// Keep `fp_sub` imported cleanly if used in future extensions
#[allow(dead_code)]
fn _keep_fp_sub(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    fp_sub(a, b, p, ops)
}

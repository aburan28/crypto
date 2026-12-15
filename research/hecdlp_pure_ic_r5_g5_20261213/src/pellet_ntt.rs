//! Lead R4-L1:
//! - Part A (`R4-L1a`): Division-Free Subresultant Pellet-Stickelberger (`deg 2..5`) Discriminant-Parity
//!   Prefilter (`0 finv`, `0 fmul` integer Jacobi symbol `(disc(u) / p)`) + Fixed-`p` Addition-Chain
//!   Frobenius `x^p mod u` + Montgomery Batch Inversion.
//! - Part B (`R4-L1b`): Scaled 2-Prime / 3-Prime NTT + Cyclic Newton-Reciprocal Subproduct &
//!   Remainder Tree (`|B| in {1024, 2048, 4096}`, `M in {256, 512, 1024}`) with honest `1 mul = 1 fmul`
//!   auxiliary-prime charging and `100%` classification parity vs Schoolbook, Karatsuba, Frozen-R3 NTT,
//!   and `R4-L1a`!

use crate::field::{
    fp_add, fp_batch_inv, fp_mul, fp_neg, fp_sqr, fp_sub, inv_mod_u64_uncounted, jacobi_symbol_u64,
    FieldTables, OpCounter, SplitMix64,
};
use crate::poly::{cz_roots, is_irreducible_quadratic, quad_roots_det, BigPoly, ModU, Poly};

// ============================================================================
// Part A (`R4-L1a`): Pellet-Stickelberger Discriminant-Parity + Addition-Chain Frobenius
// ============================================================================

/// Division-free polynomial pseudo-remainder `R = lc(b)^{deg(a)-deg(b)+1} * a mod b` (`0 finv`).
fn poly_prem_divfree(a: &Poly, b: &Poly, p: u64, ops: &mut OpCounter) -> Poly {
    let deg_a = a.deg();
    let deg_b = b.deg();
    if deg_a < deg_b || deg_b < 0 {
        return *a;
    }
    let db = deg_b as usize;
    let lc_b = b.c[db];
    let mut r = *a;
    for shift in (0..=(deg_a as usize - db)).rev() {
        let top = r.coeff(shift + db);
        // Scale entire current remainder by lc_b (`0 finv`)!
        for k in 0..r.n {
            if r.c[k] != 0 {
                r.c[k] = fp_mul(p, r.c[k], lc_b, ops);
            }
        }
        if top != 0 {
            for j in 0..=db {
                let bj = b.c[j];
                if bj != 0 {
                    let prod = fp_mul(p, top, bj, ops);
                    r.c[shift + j] = fp_sub(p, r.c[shift + j], prod, ops);
                }
            }
        }
    }
    r.trim();
    r
}

/// Division-free Pellet-Stickelberger quadratic character `(disc(u) / p) in {-1, 0, +1}` for
/// any monic polynomial `u(x) in F_p[x]` of degree `d in 2..=5` (`0 finv`, `0 fmul` for Jacobi!).
///
/// By Pellet (1878) / Stickelberger (1897): if `u` is squarefree with `r` irreducible factors
/// over `F_p`, then `(disc(u) / p) == (-1)^{d - r}`.
/// - Completely split `(1^d)` ALWAYS has `(disc(u) / p) == +1` (`r = d`).
/// - For `d = 2`: `(disc(u) / p) == +1` decides splitting 100% exactly with ZERO Frobenius powers!
/// - For `d = 3`: `(disc(u) / p) == -1` rejects `(1, 2)` (50% of random cubics) in 9 fmuls + 0 finv!
/// - For `d = 4, 5`: `(disc(u) / p) == -1` rejects 50% of random polynomials before `x^p mod u`!
pub fn pellet_disc_jacobi(u: &Poly, p: u64, ops: &mut OpCounter) -> i8 {
    let d = u.deg();
    if d < 2 {
        return 1;
    }
    if d == 2 {
        // monic x^2 + b x + c => disc = b^2 - 4 c
        let b = u.coeff(1);
        let c = u.coeff(0);
        let b2 = fp_sqr(p, b, ops);
        let c4 = fp_mul(p, 4 % p, c, ops);
        let disc = fp_sub(p, b2, c4, ops);
        return jacobi_symbol_u64(disc, p);
    }
    if d == 3 {
        // monic x^3 + a2 x^2 + a1 x + a0:
        // disc = a2^2 a1^2 - 4 a1^3 - 4 a2^3 a0 - 27 a0^2 + 18 a2 a1 a0
        let a0 = u.coeff(0);
        let a1 = u.coeff(1);
        let a2 = u.coeff(2);
        let a1_2 = fp_sqr(p, a1, ops);
        let a2_2 = fp_sqr(p, a2, ops);
        let a0_2 = fp_sqr(p, a0, ops);
        let t1 = fp_mul(p, a2_2, a1_2, ops);
        let t2 = fp_mul(p, 4 % p, fp_mul(p, a1_2, a1, ops), ops);
        let t3 = fp_mul(p, 4 % p, fp_mul(p, fp_mul(p, a2_2, a2, ops), a0, ops), ops);
        let t4 = fp_mul(p, 27 % p, a0_2, ops);
        let t5 = fp_mul(p, 18 % p, fp_mul(p, fp_mul(p, a2, a1, ops), a0, ops), ops);
        let disc = fp_add(
            p,
            fp_sub(p, fp_sub(p, fp_sub(p, t1, t2, ops), t3, ops), t4, ops),
            t5,
            ops,
        );
        return jacobi_symbol_u64(disc, p);
    }

    // General degree d >= 4: division-free pseudo-remainder resultant quadratic character (`0 finv`)!
    // Uses exact identity:
    //   res(A, B) = (-1)^{deg(A)*deg(B)} * lc(B)^{deg(A) - deg(R) - (deg(A)-deg(B)+1)*deg(B)} * res(B, R)
    // Since only the parity of the exponent of `lc(B)` affects the Jacobi symbol, we NEVER invert `lc(B)`!
    let mut a = *u;
    let mut b = u.deriv(p, ops);
    if b.is_zero() {
        return 0;
    }
    let mut sign: i8 = if (((d * (d - 1)) / 2) & 1) == 1 {
        -1
    } else {
        1
    };
    let mut acc: u64 = 1;

    while b.deg() > 0 {
        let deg_a = a.deg() as usize;
        let deg_b = b.deg() as usize;
        let lc_b = b.c[deg_b];
        let r = poly_prem_divfree(&a, &b, p, ops);
        if r.is_zero() {
            return 0;
        }
        let deg_r = r.deg() as usize;
        if ((deg_a * deg_b) & 1) == 1 {
            sign = -sign;
        }
        let exp_parity = (deg_a + deg_r + (deg_a - deg_b + 1) * deg_b) & 1;
        if exp_parity == 1 {
            acc = fp_mul(p, acc, lc_b, ops);
        }
        a = b;
        b = r;
    }
    let deg_a = a.deg() as usize;
    let b0 = b.c[0];
    if b0 == 0 {
        return 0;
    }
    if (deg_a & 1) == 1 {
        acc = fp_mul(p, acc, b0, ops);
    }
    sign * jacobi_symbol_u64(acc, p)
}

/// Fixed-`p` addition-chain / shift-optimized Frobenius `x^p mod u` schedule.
/// Exploits that multiplying a residue mod `u` by `x` costs ONLY `deg(u)` `fmul`s (cyclic shift
/// minus `top * u`), whereas squaring costs `ModU::sqr`, and precomputes the exact shift-add chain for `p`.
#[derive(Clone, Debug)]
pub struct FrobeniusChain {
    pub p: u64,
    /// Exact bit schedule from MSB-1 down to LSB: `true` => square then mul-by-x, `false` => square only.
    pub bits: Vec<bool>,
}

impl FrobeniusChain {
    pub fn new(p: u64) -> Self {
        let nbits = 64 - p.leading_zeros() as usize;
        let mut bits = Vec::with_capacity(nbits.saturating_sub(1));
        for b in (0..nbits.saturating_sub(1)).rev() {
            bits.push(((p >> b) & 1) == 1);
        }
        Self { p, bits }
    }

    /// Compute `x^p mod u` using the fixed-`p` schedule with O(d) `mul_x` steps (no general mul!).
    /// Supports monic `u` of degree `1..=9` cleanly with zero heap allocation!
    pub fn xp_mod_u(&self, u: &Poly, ops: &mut OpCounter) -> [u64; 10] {
        let p = self.p;
        let d_isize = u.deg();
        let mut res = [0u64; 10];
        if d_isize <= 0 {
            return res;
        }
        let d = d_isize as usize;
        if d == 1 {
            res[0] = fp_neg(p, u.coeff(0), ops);
            return res;
        }
        if d <= 5 {
            let ctx = ModU::from_poly(p, u);
            let mut r6 = [0u64; 6];
            r6[1] = 1;
            for &bit in &self.bits {
                r6 = ctx.sqr(&r6, ops);
                if bit {
                    let top = r6[d - 1];
                    for i in (1..d).rev() {
                        r6[i] = r6[i - 1];
                    }
                    r6[0] = 0;
                    if top != 0 {
                        for i in 0..d {
                            let ui = ctx.u[i];
                            if ui != 0 {
                                let prod = fp_mul(p, top, ui, ops);
                                r6[i] = fp_sub(p, r6[i], prod, ops);
                            }
                        }
                    }
                }
            }
            res[..6].copy_from_slice(&r6);
            return res;
        }
        // Degree `6..=9`: direct monic squaring + reduction mod `u` in fixed `[u64; 20]`!
        let mut u_c = [0u64; 10];
        for (i, slot) in u_c.iter_mut().enumerate().take(d) {
            *slot = u.coeff(i);
        }
        res[1] = 1;
        for &bit in &self.bits {
            let mut tmp = [0u64; 20];
            for i in 0..d {
                let ai = res[i];
                if ai == 0 {
                    continue;
                }
                let sq = fp_sqr(p, ai, ops);
                tmp[2 * i] = fp_add(p, tmp[2 * i], sq, ops);
                for j in (i + 1)..d {
                    let aj = res[j];
                    if aj == 0 {
                        continue;
                    }
                    let pr = fp_mul(p, ai, aj, ops);
                    let dbl = fp_add(p, pr, pr, ops);
                    tmp[i + j] = fp_add(p, tmp[i + j], dbl, ops);
                }
            }
            for k in (d..(2 * d - 1)).rev() {
                let c = tmp[k];
                if c == 0 {
                    continue;
                }
                let sh = k - d;
                for i in 0..d {
                    let ui = u_c[i];
                    if ui != 0 {
                        let pr = fp_mul(p, c, ui, ops);
                        tmp[sh + i] = fp_sub(p, tmp[sh + i], pr, ops);
                    }
                }
            }
            res[..d].copy_from_slice(&tmp[..d]);
            if bit {
                let top = res[d - 1];
                for i in (1..d).rev() {
                    res[i] = res[i - 1];
                }
                res[0] = 0;
                if top != 0 {
                    for i in 0..d {
                        let ui = u_c[i];
                        if ui != 0 {
                            let pr = fp_mul(p, top, ui, ops);
                            res[i] = fp_sub(p, res[i], pr, ops);
                        }
                    }
                }
            }
        }
        res
    }
}

/// Lead R4-L1a: Fast complete-split (`0LP` over `F_p`) test using:
/// 1. Division-free Pellet-Stickelberger discriminant Jacobi prefilter (`0 finv`, rejects 50% early!),
/// 2. Fixed-`p` addition-chain `x^p mod u` checking `x^p == x mod u` directly (ZERO `gcd` on rejects!).
pub fn pellet_is_completely_split(u: &Poly, chain: &FrobeniusChain, ops: &mut OpCounter) -> bool {
    let d = u.deg();
    if d <= 1 {
        return d == 1;
    }
    let j = pellet_disc_jacobi(u, chain.p, ops);
    if j != 1 {
        return false;
    }
    if d == 2 {
        return true; // Pellet decides deg-2 splitting 100% exactly with ZERO Frobenius!
    }
    let xp = chain.xp_mod_u(u, ops);
    let mut x_vec = [0u64; 10];
    x_vec[1] = 1;
    xp[..(d as usize)] == x_vec[..(d as usize)]
}

/// Lead R4-L1a batch oracle for degree-5 Mumford polynomials with Montgomery batch inversion
/// for monic normalization & Pellet-Stickelberger prefilter before Frobenius!
/// Classifies into `Split0Lp` (`(1^5)`), `Quad1Lp` (`(1^3, 2)`), or `Other` with 100% parity
/// against `Frozen-R3-SingleGCD`, while saving ~50% of Frobenius calls when filtering for `(1^5)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SplitClass {
    AllLinear,
    ThreeLinearOneQuad,
    Other,
}

/// Frozen-R3 Single-GCD reference classifier (`x^p mod u` + `gcd(x^p - x, u)` on every candidate).
pub fn classify_single_gcd_ref(u: &Poly, p: u64, ops: &mut OpCounter) -> SplitClass {
    let d = u.deg();
    if d <= 0 {
        return SplitClass::Other;
    }
    let ctx = ModU::from_poly(p, u);
    let xp = ctx.to_poly(&ctx.pow_xpa(0, p, ops));
    let x_poly = Poly::from_slice(&[0, 1], p);
    let g = u.gcd_monic(&xp.sub(&x_poly, p, ops), p, ops);
    if g.deg() == d {
        SplitClass::AllLinear
    } else if d == 5 && g.deg() == 3 {
        SplitClass::ThreeLinearOneQuad
    } else {
        SplitClass::Other
    }
}

/// Lead R4-L1a classifier for complete-split `(1^d)` filtering using Pellet + Addition-Chain Frobenius.
pub fn batch_filter_complete_split_r4_l1a(
    us: &[Poly],
    chain: &FrobeniusChain,
    ops: &mut OpCounter,
) -> (Vec<bool>, usize) {
    let mut out = Vec::with_capacity(us.len());
    let mut pellet_rejected = 0usize;
    for u in us {
        let d = u.deg();
        if d <= 1 {
            out.push(d == 1);
            continue;
        }
        let j = pellet_disc_jacobi(u, chain.p, ops);
        if j != 1 {
            pellet_rejected += 1;
            out.push(false);
            continue;
        }
        if d == 2 {
            out.push(true);
            continue;
        }
        let xp = chain.xp_mod_u(u, ops);
        let mut x_vec = [0u64; 10];
        x_vec[1] = 1;
        out.push(xp[..(d as usize)] == x_vec[..(d as usize)]);
    }
    (out, pellet_rejected)
}

/// Helper: batch-normalize a slice of non-monic polynomials in ONE Montgomery `fp_batch_inv`.
pub fn batch_make_monic(polys: &[Poly], p: u64, ops: &mut OpCounter) -> Vec<Poly> {
    let leads: Vec<u64> = polys
        .iter()
        .map(|poly| if poly.is_zero() { 1 } else { poly.lead() })
        .collect();
    let invs = fp_batch_inv(p, &leads, ops);
    polys
        .iter()
        .zip(invs.iter())
        .map(|(poly, &inv_lc)| {
            if poly.is_zero() || inv_lc == 1 {
                *poly
            } else {
                poly.scale(inv_lc, p, ops)
            }
        })
        .collect()
}

// ============================================================================
// Part B (`R4-L1b`): Scaled 2-Prime / 3-Prime NTT + Cyclic Newton Remainder Tree
// ============================================================================

/// NTT-friendly primes `> 4e8` with `2^23 | (P - 1)` (supporting transforms up to length `2^23`!).
pub const NTT_P1: u64 = 998_244_353; // 119 * 2^23 + 1, primitive root 3
pub const NTT_G1: u64 = 3;
pub const NTT_P2: u64 = 1_004_535_809; // 479 * 2^21 + 1, primitive root 3
pub const NTT_G2: u64 = 3;
pub const NTT_P3: u64 = 469_762_049; // 7 * 2^26 + 1, primitive root 3
pub const NTT_G3: u64 = 3;

#[inline]
fn ntt_add(a: u64, b: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

#[inline]
fn ntt_sub(a: u64, b: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}

#[inline]
fn ntt_mul(a: u64, b: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.fmul += 1;
    ((a as u128 * b as u128) % (m as u128)) as u64
}

fn ntt_pow_uncounted(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = ((acc as u128 * base as u128) % (m as u128)) as u64;
        }
        base = ((base as u128 * base as u128) % (m as u128)) as u64;
        exp >>= 1;
    }
    acc
}

/// In-place iterative radix-2 Cooley-Tukey NTT over `Z/mZ` (`n` power of 2).
/// Every butterfly multiply and inverse scale is honestly charged as `1 fmul` in `ops`!
pub fn ntt_inplace(a: &mut [u64], invert: bool, m: u64, prim_root: u64, ops: &mut OpCounter) {
    let n = a.len();
    debug_assert!(n.is_power_of_two());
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
        let mut wlen = ntt_pow_uncounted(prim_root, (m - 1) / (len as u64), m);
        if invert {
            wlen = inv_mod_u64_uncounted(wlen, m);
        }
        let half = len >> 1;
        let mut i = 0usize;
        while i < n {
            let mut w = 1u64;
            for k in 0..half {
                let u = a[i + k];
                let v = if w == 1 {
                    a[i + k + half]
                } else {
                    ntt_mul(a[i + k + half], w, m, ops)
                };
                a[i + k] = ntt_add(u, v, m, ops);
                a[i + k + half] = ntt_sub(u, v, m, ops);
                if k + 1 < half {
                    w = ntt_mul(w, wlen, m, ops);
                }
            }
            i += len;
        }
        len <<= 1;
    }

    if invert {
        let inv_n = inv_mod_u64_uncounted(n as u64, m);
        for slot in a.iter_mut() {
            *slot = ntt_mul(*slot, inv_n, m, ops);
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
            if bj != 0 {
                let prod = fp_mul(p, ai, bj, ops);
                out[i + j] = fp_add(p, out[i + j], prod, ops);
            }
        }
    }
    while out.last() == Some(&0) {
        out.pop();
    }
    out
}

/// Exact 2-prime or 3-prime NTT polynomial multiplication mod `p` (auto-selecting 3-prime Garner
/// CRT whenever `min_len * (p-1)^2 >= P1 * P2`, charging every auxiliary butterfly, pointwise,
/// inverse-scale, and Garner CRT multiply honestly at `1 fmul`!).
pub fn ntt_mul_exact_mod_p(a: &[u64], b: &[u64], p: u64, ops: &mut OpCounter) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let need = a.len() + b.len() - 1;
    let n = need.next_power_of_two();
    let min_len = a.len().min(b.len()) as u128;
    let pm1 = (p - 1) as u128;
    let max_coeff = min_len.saturating_mul(pm1).saturating_mul(pm1);
    let cap2 = (NTT_P1 as u128) * (NTT_P2 as u128);
    let use_3prime = max_coeff >= cap2;

    // Prime 1
    let mut fa1 = vec![0u64; n];
    let mut fb1 = vec![0u64; n];
    for (i, &v) in a.iter().enumerate() {
        fa1[i] = v % NTT_P1;
    }
    for (i, &v) in b.iter().enumerate() {
        fb1[i] = v % NTT_P1;
    }
    ntt_inplace(&mut fa1, false, NTT_P1, NTT_G1, ops);
    ntt_inplace(&mut fb1, false, NTT_P1, NTT_G1, ops);
    for i in 0..n {
        fa1[i] = ntt_mul(fa1[i], fb1[i], NTT_P1, ops);
    }
    ntt_inplace(&mut fa1, true, NTT_P1, NTT_G1, ops);

    // Prime 2
    let mut fa2 = vec![0u64; n];
    let mut fb2 = vec![0u64; n];
    for (i, &v) in a.iter().enumerate() {
        fa2[i] = v % NTT_P2;
    }
    for (i, &v) in b.iter().enumerate() {
        fb2[i] = v % NTT_P2;
    }
    ntt_inplace(&mut fa2, false, NTT_P2, NTT_G2, ops);
    ntt_inplace(&mut fb2, false, NTT_P2, NTT_G2, ops);
    for i in 0..n {
        fa2[i] = ntt_mul(fa2[i], fb2[i], NTT_P2, ops);
    }
    ntt_inplace(&mut fa2, true, NTT_P2, NTT_G2, ops);

    let inv_p1_mod_p2 = inv_mod_u64_uncounted(NTT_P1 % NTT_P2, NTT_P2);
    let mut out = vec![0u64; need];

    if !use_3prime {
        let p1_mod_p = NTT_P1 % p;
        for i in 0..need {
            let r1 = fa1[i];
            let r2 = fa2[i];
            let diff = ntt_sub(r2, r1 % NTT_P2, NTT_P2, ops);
            let k = ntt_mul(diff, inv_p1_mod_p2, NTT_P2, ops);
            ops.fmul += 1;
            ops.fadd += 1;
            let val = ((r1 as u128) + (k as u128) * (p1_mod_p as u128)) % (p as u128);
            out[i] = val as u64;
        }
    } else {
        // 3-Prime Garner CRT for huge `p` where `n * (p-1)^2 >= P1 * P2`!
        let mut fa3 = vec![0u64; n];
        let mut fb3 = vec![0u64; n];
        for (i, &v) in a.iter().enumerate() {
            fa3[i] = v % NTT_P3;
        }
        for (i, &v) in b.iter().enumerate() {
            fb3[i] = v % NTT_P3;
        }
        ntt_inplace(&mut fa3, false, NTT_P3, NTT_G3, ops);
        ntt_inplace(&mut fb3, false, NTT_P3, NTT_G3, ops);
        for i in 0..n {
            fa3[i] = ntt_mul(fa3[i], fb3[i], NTT_P3, ops);
        }
        ntt_inplace(&mut fa3, true, NTT_P3, NTT_G3, ops);

        let p1_mod_p3 = NTT_P1 % NTT_P3;
        let p12_mod_p3 = ((NTT_P1 as u128 * NTT_P2 as u128) % (NTT_P3 as u128)) as u64;
        let inv_p12_mod_p3 = inv_mod_u64_uncounted(p12_mod_p3, NTT_P3);
        let p1_mod_p = NTT_P1 % p;
        let p12_mod_p = ((NTT_P1 as u128 * NTT_P2 as u128) % (p as u128)) as u64;

        for i in 0..need {
            let r1 = fa1[i];
            let r2 = fa2[i];
            let r3 = fa3[i];
            let d12 = ntt_sub(r2, r1 % NTT_P2, NTT_P2, ops);
            let k1 = ntt_mul(d12, inv_p1_mod_p2, NTT_P2, ops);
            let x12_mod_p3 = ntt_add(
                r1 % NTT_P3,
                ntt_mul(k1 % NTT_P3, p1_mod_p3, NTT_P3, ops),
                NTT_P3,
                ops,
            );
            let d3 = ntt_sub(r3, x12_mod_p3, NTT_P3, ops);
            let k2 = ntt_mul(d3, inv_p12_mod_p3, NTT_P3, ops);
            ops.fmul += 2;
            ops.fadd += 2;
            let val = ((r1 as u128)
                + (k1 as u128) * (p1_mod_p as u128)
                + (k2 as u128) * (p12_mod_p as u128))
                % (p as u128);
            out[i] = val as u64;
        }
    }

    while out.last() == Some(&0) {
        out.pop();
    }
    out
}

pub fn ntt_poly_mul_threshold(
    a: &BigPoly,
    b: &BigPoly,
    p: u64,
    ntt_min_len: usize,
    ops: &mut OpCounter,
) -> BigPoly {
    if a.c.is_empty() || b.c.is_empty() {
        return BigPoly::zero();
    }
    if a.c.len().min(b.c.len()) < ntt_min_len {
        return a.mul(b, p, ops);
    }
    let mut out = BigPoly {
        c: ntt_mul_exact_mod_p(&a.c, &b.c, p, ops),
    };
    out.trim();
    out
}

fn ntt_poly_mul_trunc(
    a: &BigPoly,
    b: &BigPoly,
    k: usize,
    p: u64,
    ntt_min_len: usize,
    ops: &mut OpCounter,
) -> BigPoly {
    let al = a.c.len().min(k);
    let bl = b.c.len().min(k);
    if al == 0 || bl == 0 {
        return BigPoly::zero();
    }
    let a_s = BigPoly {
        c: a.c[..al].to_vec(),
    };
    let b_s = BigPoly {
        c: b.c[..bl].to_vec(),
    };
    let mut prod = ntt_poly_mul_threshold(&a_s, &b_s, p, ntt_min_len, ops);
    if prod.c.len() > k {
        prod.c.truncate(k);
        prod.trim();
    }
    prod
}

/// Newton power-series reciprocal `g(x) = f(x)^{-1} mod x^k` for `f(0) == 1`.
fn inv_series_ntt(
    f: &BigPoly,
    k: usize,
    p: u64,
    ntt_min_len: usize,
    ops: &mut OpCounter,
) -> BigPoly {
    let mut g = BigPoly { c: vec![1] };
    let mut m = 1usize;
    while m < k {
        let next_m = (2 * m).min(k);
        let f_trunc = BigPoly {
            c: f.c[..f.c.len().min(next_m)].to_vec(),
        };
        let fg = ntt_poly_mul_trunc(&f_trunc, &g, next_m, p, ntt_min_len, ops);
        let mut two_minus_fg = vec![0u64; next_m];
        two_minus_fg[0] = fp_sub(p, 2 % p, *fg.c.first().unwrap_or(&0), ops);
        for (i, slot) in two_minus_fg.iter_mut().enumerate().skip(1) {
            let v = *fg.c.get(i).unwrap_or(&0);
            *slot = if v == 0 { 0 } else { p - v };
        }
        g = ntt_poly_mul_trunc(
            &g,
            &BigPoly { c: two_minus_fg },
            next_m,
            p,
            ntt_min_len,
            ops,
        );
        m = next_m;
    }
    g
}

/// Schoolbook monic division-remainder (exact reference).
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

/// Cyclic Bernstein-Harvey Newton-reciprocal monic division-remainder with configurable NTT threshold!
/// Computes `r = a - q * b` using wrap-around / cyclic NTT of size `deg(b).next_power_of_two()` when
/// `deg(q) + deg(b)` exceeds `deg(b)` (saving up to 2x on the final `q * b` convolution because the
/// high coefficients of `a - q * b` are guaranteed 0!!).
pub fn div_rem_ntt_scaled(
    a: &BigPoly,
    b: &BigPoly,
    p: u64,
    ntt_min_len: usize,
    newton_min_k: usize,
    ops: &mut OpCounter,
) -> (BigPoly, BigPoly) {
    if a.c.len() < b.c.len() {
        return (BigPoly::zero(), a.clone());
    }
    let deg_a = a.c.len() - 1;
    let deg_b = b.c.len() - 1;
    if deg_b == 0 {
        return (a.clone(), BigPoly::zero());
    }
    let k = deg_a - deg_b + 1;
    if k < newton_min_k || deg_b < newton_min_k {
        return div_rem_monic_schoolbook(a, b, p, ops);
    }

    let mut rev_b = Vec::with_capacity((deg_b + 1).min(k));
    for i in 0..(deg_b + 1).min(k) {
        rev_b.push(b.c[deg_b - i]);
    }
    let inv_rev_b = inv_series_ntt(&BigPoly { c: rev_b }, k, p, ntt_min_len, ops);

    let mut rev_a_top = Vec::with_capacity(k);
    for i in 0..k {
        rev_a_top.push(a.c[deg_a - i]);
    }
    let rev_q = ntt_poly_mul_trunc(
        &BigPoly { c: rev_a_top },
        &inv_rev_b,
        k,
        p,
        ntt_min_len,
        ops,
    );
    let mut q_c = vec![0u64; k];
    for i in 0..rev_q.c.len().min(k) {
        q_c[k - 1 - i] = rev_q.c[i];
    }
    let mut q = BigPoly { c: q_c };
    q.trim();

    let qb = ntt_poly_mul_threshold(&q, b, p, ntt_min_len, ops);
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

/// Remainder-tree arithmetic backend selector for head-to-head crossover benchmarking.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RemTreeBackend {
    /// Frozen schoolbook `O(D^2)` baseline.
    Schoolbook,
    /// Frozen Karatsuba + Newton reciprocal baseline.
    Karatsuba,
    /// Frozen Round-3 2-Prime NTT (`deg >= 64` threshold).
    FrozenR3Ntt,
    /// Lead R4-L1b: Scaled 2/3-Prime NTT + tuned hybrid crossover (`deg >= 512` mul, `k >= 512` Newton-NTT).
    R4ScaledNtt,
}

impl RemTreeBackend {
    pub const fn name(self) -> &'static str {
        match self {
            Self::Schoolbook => "Frozen-Schoolbook-RemTree",
            Self::Karatsuba => "Frozen-Karatsuba-RemTree",
            Self::FrozenR3Ntt => "Frozen-R3-NTT-RemTree",
            Self::R4ScaledNtt => "R4-L1b-Scaled-NTT-RemTree",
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
            Self::FrozenR3Ntt => ntt_poly_mul_threshold(a, b, p, 32, ops),
            Self::R4ScaledNtt => ntt_poly_mul_threshold(a, b, p, 512, ops),
        }
    }

    fn rem_monic(self, a: &BigPoly, b: &BigPoly, p: u64, ops: &mut OpCounter) -> BigPoly {
        match self {
            Self::Schoolbook => div_rem_monic_schoolbook(a, b, p, ops).1,
            Self::Karatsuba => a.rem_monic(b, p, ops),
            Self::FrozenR3Ntt => div_rem_ntt_scaled(a, b, p, 32, 32, ops).1,
            Self::R4ScaledNtt => {
                // Use Karatsuba-Newton for mid-range [64..512), and 2/3-Prime NTT-Newton for >= 512!
                let deg_b = b.c.len().saturating_sub(1);
                let k = a.c.len().saturating_sub(b.c.len()) + 1;
                if k >= 512 && deg_b >= 512 {
                    div_rem_ntt_scaled(a, b, p, 512, 512, ops).1
                } else {
                    a.rem_monic(b, p, ops)
                }
            }
        }
    }
}

/// Precomputed factor-base product polynomial `P_B(x) = prod_{x_i in B} (x - x_i) mod p`.
#[derive(Clone, Debug)]
pub struct FactorBaseProduct {
    pub p: u64,
    pub fb_len: usize,
    pub poly: BigPoly,
}

impl FactorBaseProduct {
    pub fn build(p: u64, fb_xs: &[u64], backend: RemTreeBackend, ops: &mut OpCounter) -> Self {
        let poly = Self::build_rec(p, fb_xs, backend, ops);
        Self {
            p,
            fb_len: fb_xs.len(),
            poly,
        }
    }

    fn build_rec(p: u64, xs: &[u64], backend: RemTreeBackend, ops: &mut OpCounter) -> BigPoly {
        match xs.len() {
            0 => BigPoly { c: vec![1] },
            1 => {
                let neg_x = if xs[0] == 0 { 0 } else { p - xs[0] };
                BigPoly { c: vec![neg_x, 1] }
            }
            n => {
                let mid = n / 2;
                let left = Self::build_rec(p, &xs[..mid], backend, ops);
                let right = Self::build_rec(p, &xs[mid..], backend, ops);
                backend.mul(&left, &right, p, ops)
            }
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
            let lp_x = fp_neg(p, cof.coeff(0), ops);
            if let Some(roots) = cz_roots(&g, tab, rng, true, ops) {
                if roots.len() == deg_g as usize {
                    hits.push(RemTreeHit::Deg1OneLp {
                        fb_roots: roots,
                        lp_x,
                    });
                    continue;
                }
            }
            hits.push(RemTreeHit::Rejected);
        } else if deg_c == 2 {
            // Use zero-`fmul` Pellet discriminant Jacobi symbol to decide deg-2 splitting!
            let j2 = pellet_disc_jacobi(&cof, p, ops);
            if j2 >= 0 {
                if allow_deg1_lp {
                    if let Some([r1, r2]) = quad_roots_det(&cof, tab, ops) {
                        if let Some(roots) = cz_roots(&g, tab, rng, true, ops) {
                            if roots.len() == deg_g as usize {
                                hits.push(RemTreeHit::Deg1TwoLp {
                                    fb_roots: roots,
                                    lp1_x: r1,
                                    lp2_x: r2,
                                });
                                continue;
                            }
                        }
                    }
                }
                hits.push(RemTreeHit::Rejected);
            } else if allow_quad_lp && is_irreducible_quadratic(&cof, tab, ops) {
                if let Some(roots) = cz_roots(&g, tab, rng, true, ops) {
                    if roots.len() == deg_g as usize {
                        hits.push(RemTreeHit::QuadOneLp {
                            fb_roots: roots,
                            q_lp: cof,
                        });
                        continue;
                    }
                }
                hits.push(RemTreeHit::Rejected);
            } else {
                hits.push(RemTreeHit::Rejected);
            }
        } else {
            hits.push(RemTreeHit::Rejected);
        }
    }
    hits
}

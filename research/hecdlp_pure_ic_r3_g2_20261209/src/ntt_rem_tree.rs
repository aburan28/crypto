//! Lead R3-L1: Multi-Prime NTT + Newton-Reciprocal Fast Subproduct & Remainder Tree
//! (`O(M log^2 M)`), Closing Round 2's `M >= 16` Schoolbook Remainder Crossover.
//!
//! Implements:
//! 1. Zero-dependency pure-Rust 2-prime NTT engine over
//!    `P_1 = 998_244_353 = 119 * 2^23 + 1` (`g = 3`) and
//!    `P_2 = 1_004_535_809 = 479 * 2^21 + 1` (`g = 3`)
//!    with exact Garner CRT reconstruction in `u128 -> mod p`, charging every
//!    butterfly, pointwise mul, and CRT mul 1-for-1 to `OpCount::fmul`.
//! 2. Newton power-series reciprocal division with remainder (`div_rem_ntt`:
//!    `rev(B)^{-1} mod x^{deg A - deg B + 1}` in `O(D log D)`).
//! 3. Head-to-head benchmark and `100%` classification-parity verification of
//!    `R3-L1-NTT-RemainderTree` vs `Frozen-R2-Schoolbook-RemTree` and
//!    `Frozen-R2-Frobenius-CZ` across `M in {16, 64, 256, 512}` and `|B|` up to `1024`.

use crate::curve::{CurveG2, DivisorG2};
use crate::field::{
    batch_inv, fadd, fdbl, finv, fmul, fneg, fpow, fsqr, fsub, FieldTables, OpCount,
};
use crate::linalg::{FactorBase, SignedPlace, ZRelation};

pub type PolyVec = Vec<u64>;

pub const NTT_P1: u64 = 998_244_353; // 119 * 2^23 + 1, primitive root 3
pub const NTT_P2: u64 = 1_004_535_809; // 479 * 2^21 + 1, primitive root 3
const NTT_G: u64 = 3;

#[inline]
fn ntt_mul_fmul_est(a_len: usize, b_len: usize, keep: usize) -> usize {
    let raw = a_len + b_len - 1;
    let n = raw.next_power_of_two();
    let lg = n.trailing_zeros() as usize;
    n * (3 * lg + 1) + 2 * keep
}

#[inline]
pub fn poly_trim(a: &mut PolyVec) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

pub fn poly_add_vec(p: u64, a: &[u64], b: &[u64], ops: &mut OpCount) -> PolyVec {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = fadd(p, av, bv, ops);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_sub_vec(p: u64, a: &[u64], b: &[u64], ops: &mut OpCount) -> PolyVec {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = fsub(p, av, bv, ops);
    }
    poly_trim(&mut out);
    out
}

/// Exact counted schoolbook polynomial multiplication over `F_p`.
pub fn poly_mul_schoolbook(p: u64, a: &[u64], b: &[u64], ops: &mut OpCount) -> PolyVec {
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
                let prod = fmul(p, ai, bj, ops);
                out[i + j] = fadd(p, out[i + j], prod, ops);
            }
        }
    }
    poly_trim(&mut out);
    out
}

/// Frozen Round-2 counted Karatsuba polynomial multiplication over `F_p`.
pub fn poly_mul_karatsuba(p: u64, a: &[u64], b: &[u64], ops: &mut OpCount) -> PolyVec {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let na = a.len();
    let nb = b.len();
    if na.min(nb) <= 12 {
        return poly_mul_schoolbook(p, a, b, ops);
    }

    let mid = na.max(nb) / 2;
    let (a0, a1) = if mid < na {
        (&a[..mid], &a[mid..])
    } else {
        (a, &[][..])
    };
    let (b0, b1) = if mid < nb {
        (&b[..mid], &b[mid..])
    } else {
        (b, &[][..])
    };

    let z0 = poly_mul_karatsuba(p, a0, b0, ops);
    let z2 = poly_mul_karatsuba(p, a1, b1, ops);
    let sa = poly_add_vec(p, a0, a1, ops);
    let sb = poly_add_vec(p, b0, b1, ops);
    let z1_raw = poly_mul_karatsuba(p, &sa, &sb, ops);
    let z1 = poly_sub_vec(p, &poly_sub_vec(p, &z1_raw, &z0, ops), &z2, ops);

    let mut out = vec![0u64; na + nb - 1];
    for (i, &v) in z0.iter().enumerate() {
        out[i] = v;
    }
    for (i, &v) in z1.iter().enumerate() {
        if i + mid < out.len() {
            out[i + mid] = fadd(p, out[i + mid], v, ops);
        }
    }
    for (i, &v) in z2.iter().enumerate() {
        if i + 2 * mid < out.len() {
            out[i + 2 * mid] = fadd(p, out[i + 2 * mid], v, ops);
        }
    }
    poly_trim(&mut out);
    out
}

/// Frozen Round-2 schoolbook monic polynomial remainder `a(x) mod m(x)` (`m.last() == Some(&1)`).
pub fn poly_rem_schoolbook_monic(p: u64, a: &[u64], m: &[u64], ops: &mut OpCount) -> PolyVec {
    debug_assert_eq!(m.last(), Some(&1));
    let dm = m.len() - 1;
    if a.len() <= dm {
        let mut out = a.to_vec();
        poly_trim(&mut out);
        return out;
    }
    let mut r = a.to_vec();
    poly_trim(&mut r);
    while r.len() > dm {
        let top = r.len() - 1;
        let coef = r[top];
        r.pop();
        if coef != 0 {
            let shift = top - dm;
            for (j, &mj) in m[..dm].iter().enumerate() {
                if mj != 0 {
                    let prod = fmul(p, coef, mj, ops);
                    r[shift + j] = fsub(p, r[shift + j], prod, ops);
                }
            }
        }
        poly_trim(&mut r);
    }
    r
}

#[derive(Clone, Debug)]
struct PrimeTwiddles {
    q: u64,
    /// Precomputed stage twiddle tables `stage_tw[level][k] = roots[level]^k mod q` (`k < 2^{level-1}`).
    stage_tw: Vec<Vec<u64>>,
    /// Precomputed inverse stage twiddle tables `stage_inv_tw[level][k] = inv_roots[level]^k mod q`.
    stage_inv_tw: Vec<Vec<u64>>,
    /// `inv_pow2[k] = (2^k)^{-1} mod q`.
    inv_pow2: Vec<u64>,
}

impl PrimeTwiddles {
    fn new_counted(q: u64, max_log2: usize, ops: &mut OpCount) -> Self {
        let mut stage_tw = vec![Vec::new(); max_log2 + 1];
        let mut stage_inv_tw = vec![Vec::new(); max_log2 + 1];
        let mut inv_pow2 = vec![1u64; max_log2 + 1];
        let inv2 = finv(q, 2, ops);
        for k in 1..=max_log2 {
            let order = 1u64 << k;
            debug_assert_eq!((q - 1) % order, 0);
            let w = fpow(q, NTT_G, (q - 1) / order, ops);
            let inv_w = finv(q, w, ops);
            inv_pow2[k] = fmul(q, inv_pow2[k - 1], inv2, ops);

            let half = 1usize << (k - 1);
            let mut tw = vec![1u64; half];
            let mut itw = vec![1u64; half];
            for j in 1..half {
                tw[j] = fmul(q, tw[j - 1], w, ops);
                itw[j] = fmul(q, itw[j - 1], inv_w, ops);
            }
            stage_tw[k] = tw;
            stage_inv_tw[k] = itw;
        }
        Self {
            q,
            stage_tw,
            stage_inv_tw,
            inv_pow2,
        }
    }

    fn ntt_in_place(&self, a: &mut [u64], ops: &mut OpCount) {
        let n = a.len();
        debug_assert!(n.is_power_of_two());
        if n <= 1 {
            return;
        }
        let q = self.q;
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
        let mut level = 1usize;
        while len <= n {
            let half = len >> 1;
            let tw = &self.stage_tw[level];
            let mut start = 0usize;
            while start < n {
                for (k, &wk) in tw.iter().enumerate() {
                    let u = a[start + k];
                    let rhs = a[start + k + half];
                    let v = if k == 0 || rhs == 0 {
                        rhs
                    } else {
                        fmul(q, rhs, wk, ops)
                    };
                    a[start + k] = fadd(q, u, v, ops);
                    a[start + k + half] = fsub(q, u, v, ops);
                }
                start += len;
            }
            len <<= 1;
            level += 1;
        }
    }

    fn intt_in_place(&self, a: &mut [u64], ops: &mut OpCount) {
        let n = a.len();
        debug_assert!(n.is_power_of_two());
        if n <= 1 {
            return;
        }
        let q = self.q;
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
        let mut level = 1usize;
        while len <= n {
            let half = len >> 1;
            let tw = &self.stage_inv_tw[level];
            let mut start = 0usize;
            while start < n {
                for (k, &wk) in tw.iter().enumerate() {
                    let u = a[start + k];
                    let rhs = a[start + k + half];
                    let v = if k == 0 || rhs == 0 {
                        rhs
                    } else {
                        fmul(q, rhs, wk, ops)
                    };
                    a[start + k] = fadd(q, u, v, ops);
                    a[start + k + half] = fsub(q, u, v, ops);
                }
                start += len;
            }
            len <<= 1;
            level += 1;
        }

        let log_n = n.trailing_zeros() as usize;
        let inv_n = self.inv_pow2[log_n];
        for slot in a.iter_mut() {
            if *slot != 0 {
                *slot = fmul(q, *slot, inv_n, ops);
            }
        }
    }
}

/// Precomputed 2-prime NTT + Garner CRT plan (`P_1 = 998244353, P_2 = 1004535809`).
#[derive(Clone, Debug)]
pub struct TwoPrimeNttPlan {
    tw1: PrimeTwiddles,
    tw2: PrimeTwiddles,
    p1_inv_mod_p2: u64,
}

impl TwoPrimeNttPlan {
    pub fn new_cold(max_log2: usize, ops: &mut OpCount) -> Self {
        let tw1 = PrimeTwiddles::new_counted(NTT_P1, max_log2, ops);
        let tw2 = PrimeTwiddles::new_counted(NTT_P2, max_log2, ops);
        let p1_inv_mod_p2 = finv(NTT_P2, NTT_P1 % NTT_P2, ops);
        Self {
            tw1,
            tw2,
            p1_inv_mod_p2,
        }
    }

    #[inline]
    fn crt_reconstruct_mod_p(&self, p: u64, r1: u64, r2: u64, ops: &mut OpCount) -> u64 {
        let r1_mod_p2 = if r1 >= NTT_P2 { r1 - NTT_P2 } else { r1 };
        if r1_mod_p2 == r2 {
            return r1 % p;
        }
        let diff = fsub(NTT_P2, r2, r1_mod_p2, ops);
        let k = fmul(NTT_P2, diff, self.p1_inv_mod_p2, ops);
        ops.fmul += 1;
        ops.fadd += 1;
        let exact = (r1 as u128) + (NTT_P1 as u128) * (k as u128);
        (exact % (p as u128)) as u64
    }

    /// Exact 2-prime NTT polynomial convolution modulo `p` (never falling back above `force_ntt`).
    pub fn poly_mul_ntt_raw(
        &self,
        p: u64,
        a: &[u64],
        b: &[u64],
        out_cap: usize,
        ops: &mut OpCount,
    ) -> PolyVec {
        if a.is_empty() || b.is_empty() || out_cap == 0 {
            return Vec::new();
        }
        let raw_len = a.len() + b.len() - 1;
        let n = raw_len.next_power_of_two();
        let keep = raw_len.min(out_cap);

        let mut a1 = vec![0u64; n];
        let mut b1 = vec![0u64; n];
        let mut a2 = vec![0u64; n];
        let mut b2 = vec![0u64; n];
        a1[..a.len()].copy_from_slice(a);
        b1[..b.len()].copy_from_slice(b);
        a2[..a.len()].copy_from_slice(a);
        b2[..b.len()].copy_from_slice(b);

        self.tw1.ntt_in_place(&mut a1, ops);
        self.tw1.ntt_in_place(&mut b1, ops);
        for i in 0..n {
            a1[i] = fmul(NTT_P1, a1[i], b1[i], ops);
        }
        self.tw1.intt_in_place(&mut a1, ops);

        self.tw2.ntt_in_place(&mut a2, ops);
        self.tw2.ntt_in_place(&mut b2, ops);
        for i in 0..n {
            a2[i] = fmul(NTT_P2, a2[i], b2[i], ops);
        }
        self.tw2.intt_in_place(&mut a2, ops);

        let mut out = Vec::with_capacity(keep);
        for i in 0..keep {
            out.push(self.crt_reconstruct_mod_p(p, a1[i], a2[i], ops));
        }
        poly_trim(&mut out);
        out
    }

    /// Hybrid counted NTT polynomial multiplication (uses 2-prime NTT whenever its butterfly + CRT
    /// `fmul` count beats schoolbook `a.len() * b.len()`).
    pub fn poly_mul_ntt(&self, p: u64, a: &[u64], b: &[u64], ops: &mut OpCount) -> PolyVec {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let raw_len = a.len() + b.len() - 1;
        if ntt_mul_fmul_est(a.len(), b.len(), raw_len) >= a.len() * b.len() {
            return poly_mul_schoolbook(p, a, b, ops);
        }
        self.poly_mul_ntt_raw(p, a, b, raw_len, ops)
    }

    /// Truncated counted NTT multiplication `(a * b) mod x^{out_cap}`.
    pub fn poly_mul_ntt_trunc(
        &self,
        p: u64,
        a: &[u64],
        b: &[u64],
        out_cap: usize,
        ops: &mut OpCount,
    ) -> PolyVec {
        if a.is_empty() || b.is_empty() || out_cap == 0 {
            return Vec::new();
        }
        let a_tr = if a.len() > out_cap { &a[..out_cap] } else { a };
        let b_tr = if b.len() > out_cap { &b[..out_cap] } else { b };
        let keep = (a_tr.len() + b_tr.len() - 1).min(out_cap);
        if ntt_mul_fmul_est(a_tr.len(), b_tr.len(), keep) >= a_tr.len() * b_tr.len() {
            let mut prod = poly_mul_schoolbook(p, a_tr, b_tr, ops);
            if prod.len() > out_cap {
                prod.truncate(out_cap);
                poly_trim(&mut prod);
            }
            return prod;
        }
        self.poly_mul_ntt_raw(p, a_tr, b_tr, out_cap, ops)
    }

    /// Cyclic 2-prime NTT convolution `(a(x) * b(x)) mod (x^{cyc_n} - 1)` mod `p` (`cyc_n` power of 2).
    fn poly_mul_ntt_cyclic(
        &self,
        p: u64,
        a: &[u64],
        b: &[u64],
        cyc_n: usize,
        keep: usize,
        ops: &mut OpCount,
    ) -> PolyVec {
        debug_assert!(cyc_n.is_power_of_two());
        let mut a_fold = vec![0u64; cyc_n];
        for (i, &v) in a.iter().enumerate() {
            if v != 0 {
                let idx = i & (cyc_n - 1);
                a_fold[idx] = fadd(p, a_fold[idx], v, ops);
            }
        }
        let mut b_fold = vec![0u64; cyc_n];
        for (i, &v) in b.iter().enumerate() {
            if v != 0 {
                let idx = i & (cyc_n - 1);
                b_fold[idx] = fadd(p, b_fold[idx], v, ops);
            }
        }
        let mut a1 = a_fold.clone();
        let mut b1 = b_fold.clone();
        let mut a2 = a_fold;
        let mut b2 = b_fold;

        self.tw1.ntt_in_place(&mut a1, ops);
        self.tw1.ntt_in_place(&mut b1, ops);
        for i in 0..cyc_n {
            a1[i] = fmul(NTT_P1, a1[i], b1[i], ops);
        }
        self.tw1.intt_in_place(&mut a1, ops);

        self.tw2.ntt_in_place(&mut a2, ops);
        self.tw2.ntt_in_place(&mut b2, ops);
        for i in 0..cyc_n {
            a2[i] = fmul(NTT_P2, a2[i], b2[i], ops);
        }
        self.tw2.intt_in_place(&mut a2, ops);

        let lim = keep.min(cyc_n);
        let mut out = Vec::with_capacity(lim);
        for i in 0..lim {
            out.push(self.crt_reconstruct_mod_p(p, a1[i], a2[i], ops));
        }
        out
    }

    /// Newton power-series reciprocal `f(x)^{-1} mod x^k` for `f(0) == 1` in `O(k log k)`,
    /// reusing the forward NTT of `G_{cur}` in each doubling step (`4` transforms of size `2s` instead of `6`!).
    pub fn poly_series_inv_ntt(&self, p: u64, f: &[u64], k: usize, ops: &mut OpCount) -> PolyVec {
        if k == 0 {
            return Vec::new();
        }
        debug_assert_eq!(f.first().copied().unwrap_or(0), 1);

        // Exact small base `G_{base_k} = f^{-1} mod x^{base_k}` directly over `F_p`:
        let base_k = k.min(32);
        let mut g = vec![0u64; base_k];
        g[0] = 1;
        for t in 1..base_k {
            let mut acc = 0u64;
            let j_lim = t.min(f.len().saturating_sub(1));
            for j in 1..=j_lim {
                let fj = f[j];
                if fj != 0 && g[t - j] != 0 {
                    let prod = fmul(p, fj, g[t - j], ops);
                    acc = fadd(p, acc, prod, ops);
                }
            }
            g[t] = fneg(p, acc, ops);
        }

        let mut cur = base_k;
        while cur < k {
            let next = (cur * 2).min(k);
            let high_len = next - cur;
            // Harvey cyclic middle-product length `2 * cur`: `deg(f_trunc * g) <= 3*cur - 2`,
            // so wraparound `mod (x^{2*cur} - 1)` only touches `0..cur - 1`, leaving `cur..next` exact!
            let ntt_len = (cur * 2).next_power_of_two();
            let f_len = f.len().min(next);

            // Reuse forward NTT of `g[..cur]` at length `ntt_len` for BOTH `f * g` AND `e * g`!
            let mut g1_hat = vec![0u64; ntt_len];
            let mut g2_hat = vec![0u64; ntt_len];
            g1_hat[..cur].copy_from_slice(&g);
            g2_hat[..cur].copy_from_slice(&g);
            self.tw1.ntt_in_place(&mut g1_hat, ops);
            self.tw2.ntt_in_place(&mut g2_hat, ops);

            let mut f1 = vec![0u64; ntt_len];
            let mut f2 = vec![0u64; ntt_len];
            f1[..f_len].copy_from_slice(&f[..f_len]);
            f2[..f_len].copy_from_slice(&f[..f_len]);
            self.tw1.ntt_in_place(&mut f1, ops);
            self.tw2.ntt_in_place(&mut f2, ops);
            for i in 0..ntt_len {
                f1[i] = fmul(NTT_P1, f1[i], g1_hat[i], ops);
                f2[i] = fmul(NTT_P2, f2[i], g2_hat[i], ops);
            }
            self.tw1.intt_in_place(&mut f1, ops);
            self.tw2.intt_in_place(&mut f2, ops);

            // Extract `e(x) = ((f * g) mod x^{next} - 1) / x^{cur}` of length `high_len`:
            let mut e_poly = vec![0u64; high_len];
            for idx in 0..high_len {
                e_poly[idx] = self.crt_reconstruct_mod_p(p, f1[cur + idx], f2[cur + idx], ops);
            }

            // Compute `corr = (e * g) mod x^{high_len}` reusing `g1_hat, g2_hat` when `high_len > 20`:
            let corr = if high_len <= 20 {
                let mut c = poly_mul_schoolbook(p, &e_poly, &g, ops);
                c.resize(high_len, 0);
                c
            } else {
                let mut e1 = vec![0u64; ntt_len];
                let mut e2 = vec![0u64; ntt_len];
                e1[..high_len].copy_from_slice(&e_poly);
                e2[..high_len].copy_from_slice(&e_poly);
                self.tw1.ntt_in_place(&mut e1, ops);
                self.tw2.ntt_in_place(&mut e2, ops);
                for i in 0..ntt_len {
                    e1[i] = fmul(NTT_P1, e1[i], g1_hat[i], ops);
                    e2[i] = fmul(NTT_P2, e2[i], g2_hat[i], ops);
                }
                self.tw1.intt_in_place(&mut e1, ops);
                self.tw2.intt_in_place(&mut e2, ops);
                (0..high_len)
                    .map(|idx| self.crt_reconstruct_mod_p(p, e1[idx], e2[idx], ops))
                    .collect()
            };

            g.reserve(high_len);
            for &cv in &corr {
                g.push(fneg(p, cv, ops));
            }
            cur = next;
        }
        poly_trim(&mut g);
        g
    }

    /// Fast Newton-Reciprocal polynomial division with remainder `a(x) = q(x)*b(x) + r(x)`
    /// for **monic** `b(x)` (`b.last() == Some(&1)`), returning `(q, r)`.
    pub fn div_rem_ntt_monic(
        &self,
        p: u64,
        a: &[u64],
        b: &[u64],
        ops: &mut OpCount,
    ) -> (PolyVec, PolyVec) {
        debug_assert_eq!(b.last(), Some(&1));
        let mut a_clean = a.to_vec();
        poly_trim(&mut a_clean);
        let db = b.len() - 1;
        if a_clean.len() <= db {
            return (Vec::new(), a_clean);
        }
        let da = a_clean.len() - 1;
        let k = da - db + 1;

        let mut b_rev = vec![0u64; k.min(b.len())];
        for (i, slot) in b_rev.iter_mut().enumerate() {
            *slot = b[db - i];
        }
        let mut a_rev = vec![0u64; k];
        for (i, slot) in a_rev.iter_mut().enumerate() {
            *slot = a_clean[da - i];
        }

        let inv_b_rev = self.poly_series_inv_ntt(p, &b_rev, k, ops);
        let q_rev = self.poly_mul_ntt_trunc(p, &a_rev, &inv_b_rev, k, ops);

        let mut q = vec![0u64; k];
        for i in 0..k {
            q[k - 1 - i] = q_rev.get(i).copied().unwrap_or(0);
        }
        poly_trim(&mut q);

        // Cyclic Bernstein-Harvey remainder: since `deg(a - q*b) < db <= cyc_n`,
        // `r(x) == (a(x) - q(x)*b(x)) mod (x^{cyc_n} - 1)` at HALF the transform length `cyc_n = next_pow2(db)`!
        let cyc_n = db.max(2).next_power_of_two();
        let lg_c = cyc_n.trailing_zeros() as usize;
        let cyc_est = cyc_n * (3 * lg_c + 1) + 2 * db;
        let r = if cyc_est < q.len() * db {
            let qb_cyc = self.poly_mul_ntt_cyclic(p, &q, b, cyc_n, db, ops);
            let mut a_fold = vec![0u64; db];
            for (i, &av) in a_clean.iter().enumerate() {
                let idx = i & (cyc_n - 1);
                if idx < db && av != 0 {
                    a_fold[idx] = fadd(p, a_fold[idx], av, ops);
                }
            }
            poly_sub_vec(p, &a_fold, &qb_cyc, ops)
        } else {
            let qb_low = self.poly_mul_ntt_trunc(p, &q, &b[..db], db, ops);
            let a_low = &a_clean[..db.min(a_clean.len())];
            poly_sub_vec(p, a_low, &qb_low, ops)
        };
        (q, r)
    }

    /// Hybrid monic remainder: uses Newton-reciprocal 2-prime NTT division whenever its estimated
    /// butterfly + CRT cost beats schoolbook `k * db`, and exact schoolbook monic remainder below.
    pub fn poly_rem_hybrid_monic(
        &self,
        p: u64,
        a: &[u64],
        b: &[u64],
        ops: &mut OpCount,
    ) -> PolyVec {
        debug_assert_eq!(b.last(), Some(&1));
        let db = b.len() - 1;
        if a.len() <= db {
            let mut out = a.to_vec();
            poly_trim(&mut out);
            return out;
        }
        let k = a.len() - b.len() + 1;
        let sb_cost = k * db;
        let cyc_n = db.max(2).next_power_of_two();
        let lg_c = cyc_n.trailing_zeros() as usize;
        let rem_cyc_est = (cyc_n * (3 * lg_c + 1) + 2 * db).min(k * db);
        let q_mul_est = ntt_mul_fmul_est(k, k, k).min(k * k);
        let inv_est = if k <= 32 {
            (k * k) / 2
        } else {
            let n_inv = k.next_power_of_two();
            let lg_i = n_inv.trailing_zeros() as usize;
            2 * n_inv * (2 * lg_i + 1) + 512
        };
        if db < 64 || inv_est + q_mul_est + rem_cyc_est >= sb_cost {
            poly_rem_schoolbook_monic(p, a, b, ops)
        } else {
            self.div_rem_ntt_monic(p, a, b, ops).1
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RemainderClassG2 {
    ZeroLp {
        count: u8,
        pts: [(u64, u64); 2],
    },
    Deg1OneLp {
        fb_pt: (u64, u64),
        lp_pt: (u64, u64),
    },
    Deg1TwoLp {
        pts: [(u64, u64); 2],
    },
    QuadOneLp {
        u0: u64,
        u1: u64,
        v0: u64,
        v1: u64,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RemTreeBackend {
    /// Frozen Round-2 baseline: Karatsuba subproduct + schoolbook monic remainder.
    FrozenR2Schoolbook,
    /// Lead R3-L1: 2-Prime NTT subproduct + Newton-Reciprocal `div_rem_ntt` remainder.
    R3L1TwoPrimeNttNewton,
}

#[derive(Clone, Debug)]
pub struct BatchRemainderTreeOracle {
    pub p: u64,
    pub backend: RemTreeBackend,
    pub p_fb: PolyVec,
    pub ntt_plan: Option<TwoPrimeNttPlan>,
}

impl BatchRemainderTreeOracle {
    pub fn new_cold(fb_xs: &[u64], p: u64, backend: RemTreeBackend, ops: &mut OpCount) -> Self {
        let ntt_plan = match backend {
            RemTreeBackend::FrozenR2Schoolbook => None,
            RemTreeBackend::R3L1TwoPrimeNttNewton => {
                let max_deg = (fb_xs.len().max(1024) * 4).next_power_of_two();
                let max_log2 = max_deg.trailing_zeros() as usize;
                Some(TwoPrimeNttPlan::new_cold(max_log2, ops))
            }
        };

        let p_fb = if fb_xs.is_empty() {
            vec![1u64]
        } else {
            let mut level: Vec<PolyVec> = fb_xs
                .iter()
                .map(|&xi| vec![fneg(p, xi, ops), 1u64])
                .collect();
            while level.len() > 1 {
                let mut next = Vec::with_capacity(level.len().div_ceil(2));
                let mut i = 0;
                while i + 1 < level.len() {
                    let prod = match (&backend, &ntt_plan) {
                        (RemTreeBackend::FrozenR2Schoolbook, _) => {
                            poly_mul_schoolbook(p, &level[i], &level[i + 1], ops)
                        }
                        (RemTreeBackend::R3L1TwoPrimeNttNewton, Some(plan)) => {
                            plan.poly_mul_ntt(p, &level[i], &level[i + 1], ops)
                        }
                        _ => unreachable!(),
                    };
                    next.push(prod);
                    i += 2;
                }
                if i < level.len() {
                    next.push(level[i].clone());
                }
                level = next;
            }
            level.pop().unwrap()
        };

        Self {
            p,
            backend,
            p_fb,
            ntt_plan,
        }
    }

    pub fn batch_remainders_deg2(&self, cands: &[DivisorG2], ops: &mut OpCount) -> Vec<[u64; 2]> {
        if cands.is_empty() {
            return Vec::new();
        }
        let p = self.p;
        let max_deg = self.p_fb.len().saturating_sub(1).max(2);

        let mut levels: Vec<Vec<PolyVec>> = Vec::new();
        let leaves: Vec<PolyVec> = cands
            .iter()
            .map(|d| match d.deg {
                0 => vec![1u64],
                1 => vec![d.u[0], 1u64],
                2 => vec![d.u[0], d.u[1], 1u64],
                _ => unreachable!(),
            })
            .collect();
        levels.push(leaves);

        while levels.last().unwrap().len() > 1 {
            let cur = levels.last().unwrap();
            if (cur[0].len() - 1) * 2 > max_deg && cur[0].len() > 4 {
                break;
            }
            let mut next = Vec::with_capacity(cur.len().div_ceil(2));
            let mut i = 0;
            while i + 1 < cur.len() {
                let prod = match (&self.backend, &self.ntt_plan) {
                    (RemTreeBackend::FrozenR2Schoolbook, _) => {
                        poly_mul_schoolbook(p, &cur[i], &cur[i + 1], ops)
                    }
                    (RemTreeBackend::R3L1TwoPrimeNttNewton, Some(plan)) => {
                        plan.poly_mul_ntt(p, &cur[i], &cur[i + 1], ops)
                    }
                    _ => unreachable!(),
                };
                next.push(prod);
                i += 2;
            }
            if i < cur.len() {
                next.push(cur[i].clone());
            }
            levels.push(next);
        }

        let rem_fn = |a: &[u64], m: &[u64], ops: &mut OpCount| -> PolyVec {
            match (&self.backend, &self.ntt_plan) {
                (RemTreeBackend::FrozenR2Schoolbook, _) => poly_rem_schoolbook_monic(p, a, m, ops),
                (RemTreeBackend::R3L1TwoPrimeNttNewton, Some(plan)) => {
                    plan.poly_rem_hybrid_monic(p, a, m, ops)
                }
                _ => unreachable!(),
            }
        };

        let top = levels.last().unwrap();
        let mut rems: Vec<PolyVec> = top
            .iter()
            .map(|mod_poly| rem_fn(&self.p_fb, mod_poly, ops))
            .collect();

        for lvl in (0..(levels.len() - 1)).rev() {
            let child_mods = &levels[lvl];
            let mut child_rems = Vec::with_capacity(child_mods.len());
            for (i, parent_rem) in rems.iter().enumerate() {
                let left_idx = 2 * i;
                let right_idx = left_idx + 1;
                child_rems.push(rem_fn(parent_rem, &child_mods[left_idx], ops));
                if right_idx < child_mods.len() {
                    child_rems.push(rem_fn(parent_rem, &child_mods[right_idx], ops));
                }
            }
            rems = child_rems;
        }

        rems.into_iter()
            .map(|r| {
                [
                    r.first().copied().unwrap_or(0),
                    r.get(1).copied().unwrap_or(0),
                ]
            })
            .collect()
    }

    pub fn classify_batch_with_fb_set(
        &self,
        cands: &[DivisorG2],
        is_fb_x: &[bool],
        tables: &FieldTables,
        ops: &mut OpCount,
    ) -> Vec<Option<RemainderClassG2>> {
        let p = self.p;
        let m = cands.len();
        let rems = self.batch_remainders_deg2(cands, ops);

        let r1s: Vec<u64> = rems.iter().map(|r| r[1]).collect();
        let mut inv_r1s = vec![0u64; m];
        batch_inv(p, &r1s, &mut inv_r1s, ops);

        let mut out = Vec::with_capacity(m);
        for j in 0..m {
            let d = &cands[j];
            if d.is_identity() {
                out.push(None);
                continue;
            }
            if d.deg == 1 {
                let x1 = fneg(p, d.u[0], ops);
                let y1 = d.v[0];
                if rems[j][0] == 0 || is_fb_x[x1 as usize] {
                    out.push(Some(RemainderClassG2::ZeroLp {
                        count: 1,
                        pts: [(x1, y1), (0, 0)],
                    }));
                } else {
                    out.push(None);
                }
                continue;
            }

            let (u0, u1) = (d.u[0], d.u[1]);
            let (v0, v1) = (d.v[0], d.v[1]);
            let [rem0, rem1] = rems[j];

            if rem0 == 0 && rem1 == 0 {
                let disc = fsub(p, fsqr(p, u1, ops), fdbl(p, fdbl(p, u0, ops), ops), ops);
                let sd = tables.sqrt_tab[disc as usize] as u64;
                let neg_u1 = fneg(p, u1, ops);
                let x1 = fmul(p, fadd(p, neg_u1, sd, ops), tables.inv2, ops);
                let x2 = fsub(p, neg_u1, x1, ops);
                let y1 = fadd(p, fmul(p, v1, x1, ops), v0, ops);
                let y2 = fadd(p, fmul(p, v1, x2, ops), v0, ops);
                out.push(Some(RemainderClassG2::ZeroLp {
                    count: 2,
                    pts: [(x1, y1), (x2, y2)],
                }));
                continue;
            }

            if rem1 != 0 {
                let q0 = fmul(p, rem0, inv_r1s[j], ops);
                let alpha1 = fneg(p, q0, ops);
                let u_at_a1 = fadd(p, fmul(p, fadd(p, alpha1, u1, ops), alpha1, ops), u0, ops);
                if u_at_a1 == 0 {
                    let alpha2 = fsub(p, fneg(p, u1, ops), alpha1, ops);
                    let y1 = fadd(p, fmul(p, v1, alpha1, ops), v0, ops);
                    let y2 = fadd(p, fmul(p, v1, alpha2, ops), v0, ops);
                    if alpha1 == alpha2 || is_fb_x[alpha2 as usize] {
                        out.push(Some(RemainderClassG2::ZeroLp {
                            count: 2,
                            pts: [(alpha1, y1), (alpha2, y2)],
                        }));
                    } else {
                        out.push(Some(RemainderClassG2::Deg1OneLp {
                            fb_pt: (alpha1, y1),
                            lp_pt: (alpha2, y2),
                        }));
                    }
                    continue;
                }
            }

            let disc = fsub(p, fsqr(p, u1, ops), fdbl(p, fdbl(p, u0, ops), ops), ops);
            let chi = tables.chi[disc as usize];
            if chi < 0 {
                out.push(Some(RemainderClassG2::QuadOneLp { u0, u1, v0, v1 }));
            } else {
                let sd = tables.sqrt_tab[disc as usize] as u64;
                let neg_u1 = fneg(p, u1, ops);
                let x1 = fmul(p, fadd(p, neg_u1, sd, ops), tables.inv2, ops);
                let x2 = if chi == 0 {
                    x1
                } else {
                    fsub(p, neg_u1, x1, ops)
                };
                let y1 = fadd(p, fmul(p, v1, x1, ops), v0, ops);
                let y2 = fadd(p, fmul(p, v1, x2, ops), v0, ops);
                out.push(Some(RemainderClassG2::Deg1TwoLp {
                    pts: [(x1, y1), (x2, y2)],
                }));
            }
        }
        out
    }

    pub fn classify_batch(
        &self,
        cands: &[DivisorG2],
        fb: &FactorBase,
        tables: &FieldTables,
        ops: &mut OpCount,
    ) -> Vec<Option<RemainderClassG2>> {
        let is_fb_x: Vec<bool> = (0..self.p).map(|x| fb.is_fb_abscissa(x)).collect();
        self.classify_batch_with_fb_set(cands, &is_fb_x, tables, ops)
    }

    #[allow(clippy::too_many_arguments)]
    pub fn class_to_relation(
        cls: &RemainderClassG2,
        fb: &mut FactorBase,
        tables: &FieldTables,
        a_mult: i64,
        b_mult: i64,
        allow_quad_lp: bool,
        max_lp: usize,
        ops: &mut OpCount,
    ) -> Option<ZRelation> {
        match *cls {
            RemainderClassG2::ZeroLp { count, pts } => {
                let mut pl = [SignedPlace::ZeroTorsion; 2];
                for i in 0..(count as usize) {
                    pl[i] = fb.classify_affine_point(pts[i].0, pts[i].1);
                }
                ZRelation::from_signed_places(
                    fb,
                    &pl[..(count as usize)],
                    -b_mult,
                    a_mult,
                    max_lp,
                    ops,
                )
            }
            RemainderClassG2::Deg1OneLp { fb_pt, lp_pt } => {
                let pl = [
                    fb.classify_affine_point(fb_pt.0, fb_pt.1),
                    fb.classify_affine_point(lp_pt.0, lp_pt.1),
                ];
                ZRelation::from_signed_places(fb, &pl, -b_mult, a_mult, max_lp, ops)
            }
            RemainderClassG2::Deg1TwoLp { pts } => {
                let pl = [
                    fb.classify_affine_point(pts[0].0, pts[0].1),
                    fb.classify_affine_point(pts[1].0, pts[1].1),
                ];
                ZRelation::from_signed_places(fb, &pl, -b_mult, a_mult, max_lp, ops)
            }
            RemainderClassG2::QuadOneLp { u0, u1, v0, v1 } => {
                if !allow_quad_lp || max_lp < 1 {
                    return None;
                }
                let q_pl = fb.classify_irreducible_quadratic(u0, u1, v0, v1, tables, ops)?;
                ZRelation::from_signed_places(fb, &[q_pl], -b_mult, a_mult, max_lp, ops)
            }
        }
    }
}

/// Frozen-R2 Frobenius `x^p mod u` + Zero-CZ / quadratic root classification baseline
/// (testing `x^p mod u == x` via binary powering mod `u(x)` before Vieta root extraction).
pub fn classify_frob_zero_cz_one(
    p: u64,
    d: &DivisorG2,
    is_fb_x: &[bool],
    tables: &FieldTables,
    ops: &mut OpCount,
) -> Option<RemainderClassG2> {
    if d.is_identity() {
        return None;
    }
    if d.deg == 1 {
        let x1 = fneg(p, d.u[0], ops);
        return is_fb_x[x1 as usize].then_some(RemainderClassG2::ZeroLp {
            count: 1,
            pts: [(x1, d.v[0]), (0, 0)],
        });
    }
    let (u0, u1) = (d.u[0], d.u[1]);
    let (v0, v1) = (d.v[0], d.v[1]);

    // Frobenius `x^p mod (x^2 + u1*x + u0)`:
    let mut res = [0u64, 1u64];
    let bits = 64 - p.leading_zeros();
    for i in (0..(bits - 1)).rev() {
        let a0_sq = fsqr(p, res[0], ops);
        let a1_sq = fsqr(p, res[1], ops);
        let cross = fdbl(p, fmul(p, res[0], res[1], ops), ops);
        res = [
            fsub(p, a0_sq, fmul(p, a1_sq, u0, ops), ops),
            fsub(p, cross, fmul(p, a1_sq, u1, ops), ops),
        ];
        if ((p >> i) & 1) == 1 {
            let tu1 = fmul(p, res[1], u1, ops);
            let tu0 = fmul(p, res[1], u0, ops);
            res = [fneg(p, tu0, ops), fsub(p, res[0], tu1, ops)];
        }
    }

    let disc = fsub(p, fsqr(p, u1, ops), fdbl(p, fdbl(p, u0, ops), ops), ops);
    if res != [0, 1] && disc != 0 {
        return Some(RemainderClassG2::QuadOneLp { u0, u1, v0, v1 });
    }
    let chi = tables.chi[disc as usize];
    let sd = tables.sqrt_tab[disc as usize] as u64;
    let neg_u1 = fneg(p, u1, ops);
    let x1 = fmul(p, fadd(p, neg_u1, sd, ops), tables.inv2, ops);
    let x2 = if chi == 0 {
        x1
    } else {
        fsub(p, neg_u1, x1, ops)
    };
    let y1 = fadd(p, fmul(p, v1, x1, ops), v0, ops);
    let y2 = fadd(p, fmul(p, v1, x2, ops), v0, ops);
    match (is_fb_x[x1 as usize], is_fb_x[x2 as usize]) {
        (true, true) => Some(RemainderClassG2::ZeroLp {
            count: 2,
            pts: [(x1, y1), (x2, y2)],
        }),
        (true, false) => Some(RemainderClassG2::Deg1OneLp {
            fb_pt: (x1, y1),
            lp_pt: (x2, y2),
        }),
        (false, true) => Some(RemainderClassG2::Deg1OneLp {
            fb_pt: (x2, y2),
            lp_pt: (x1, y1),
        }),
        (false, false) => Some(RemainderClassG2::Deg1TwoLp {
            pts: [(x1, y1), (x2, y2)],
        }),
    }
}

#[derive(Clone, Debug)]
pub struct NttCrossoverRow {
    pub p: u64,
    pub fb_cols: usize,
    pub batch_m: usize,
    pub num_candidates: usize,
    pub schoolbook_steady_fpm_per_cand_x100: u64,
    pub ntt_steady_fpm_per_cand_x100: u64,
    pub schoolbook_cold_fpm_per_cand_x100: u64,
    pub ntt_cold_fpm_per_cand_x100: u64,
    pub frob_cz_fpm_per_cand_x100: u64,
    pub parity_100pct: bool,
    pub zero_lp: usize,
    pub deg1_1lp: usize,
    pub deg1_2lp: usize,
    pub quad_1lp: usize,
}

/// Compare `R3-L1-NTT-RemainderTree` vs `Frozen-R2-Schoolbook-RemTree` vs `Frozen-R2-Frobenius-CZ`
/// across batch sizes `M in {16, 64, 256, 512}` and assert `100%` classification parity!
pub fn benchmark_ntt_vs_schoolbook_crossover(
    curve: &CurveG2,
    d_step: &DivisorG2,
    fb_cols: usize,
    tables: &FieldTables,
    batch_sizes: &[usize],
) -> Vec<NttCrossoverRow> {
    let p = curve.p;
    let total_cands = 512usize;
    let mut gen_ops = OpCount::ZERO;
    let mut cur = *d_step;
    let mut cands = Vec::with_capacity(total_cands);
    for _ in 0..total_cands {
        cur = curve.harley_add(&cur, d_step, &mut gen_ops);
        if cur.is_identity() {
            cur = *d_step;
        }
        cands.push(cur);
    }

    let mut fb_xs = Vec::with_capacity(fb_cols);
    let mut is_fb_x = vec![false; p as usize];
    for x in 0..p {
        if fb_xs.len() >= fb_cols {
            break;
        }
        let y2 = curve.eval_f_uncounted(x);
        if tables.chi[y2 as usize] == 1 {
            fb_xs.push(x);
            is_fb_x[x as usize] = true;
        }
    }

    let mut sb_setup = OpCount::ZERO;
    let sb_oracle = BatchRemainderTreeOracle::new_cold(
        &fb_xs,
        p,
        RemTreeBackend::FrozenR2Schoolbook,
        &mut sb_setup,
    );

    let mut ntt_setup = OpCount::ZERO;
    let ntt_oracle = BatchRemainderTreeOracle::new_cold(
        &fb_xs,
        p,
        RemTreeBackend::R3L1TwoPrimeNttNewton,
        &mut ntt_setup,
    );

    let mut frob_ops = OpCount::ZERO;
    let frob_classes: Vec<Option<RemainderClassG2>> = cands
        .iter()
        .map(|d| classify_frob_zero_cz_one(p, d, &is_fb_x, tables, &mut frob_ops))
        .collect();
    let frob_fpm_x100 = (frob_ops.fpm() * 100) / (total_cands as u64);

    let mut rows = Vec::with_capacity(batch_sizes.len());
    for &m in batch_sizes {
        let mut sb_ops = OpCount::ZERO;
        let mut sb_all = Vec::with_capacity(total_cands);
        for chunk in cands.chunks(m) {
            sb_all.extend(sb_oracle.classify_batch_with_fb_set(
                chunk,
                &is_fb_x,
                tables,
                &mut sb_ops,
            ));
        }

        let mut ntt_ops = OpCount::ZERO;
        let mut ntt_all = Vec::with_capacity(total_cands);
        for chunk in cands.chunks(m) {
            ntt_all.extend(ntt_oracle.classify_batch_with_fb_set(
                chunk,
                &is_fb_x,
                tables,
                &mut ntt_ops,
            ));
        }

        let parity_ok = sb_all == ntt_all
            && ntt_all
                .iter()
                .zip(frob_classes.iter())
                .all(|(a, b)| match (a, b) {
                    (
                        Some(RemainderClassG2::ZeroLp { count: c1, .. }),
                        Some(RemainderClassG2::ZeroLp { count: c2, .. }),
                    ) => c1 == c2,
                    (
                        Some(RemainderClassG2::Deg1OneLp {
                            fb_pt: f1,
                            lp_pt: l1,
                        }),
                        Some(RemainderClassG2::Deg1OneLp {
                            fb_pt: f2,
                            lp_pt: l2,
                        }),
                    ) => f1 == f2 && l1 == l2,
                    (
                        Some(RemainderClassG2::Deg1TwoLp { .. }),
                        Some(RemainderClassG2::Deg1TwoLp { .. }),
                    ) => true,
                    (
                        Some(RemainderClassG2::QuadOneLp { u0: a0, u1: a1, .. }),
                        Some(RemainderClassG2::QuadOneLp { u0: b0, u1: b1, .. }),
                    ) => a0 == b0 && a1 == b1,
                    (None, None) => true,
                    _ => false,
                });
        assert!(
            parity_ok,
            "NTT vs Schoolbook vs Frob parity mismatch at p={p}, M={m}"
        );

        let (mut z0, mut d1_1, mut d1_2, mut q1) = (0usize, 0usize, 0usize, 0usize);
        for cls in ntt_all.into_iter().flatten() {
            match cls {
                RemainderClassG2::ZeroLp { .. } => z0 += 1,
                RemainderClassG2::Deg1OneLp { .. } => d1_1 += 1,
                RemainderClassG2::Deg1TwoLp { .. } => d1_2 += 1,
                RemainderClassG2::QuadOneLp { .. } => q1 += 1,
            }
        }

        rows.push(NttCrossoverRow {
            p,
            fb_cols: fb_xs.len(),
            batch_m: m,
            num_candidates: total_cands,
            schoolbook_steady_fpm_per_cand_x100: (sb_ops.fpm() * 100) / (total_cands as u64),
            ntt_steady_fpm_per_cand_x100: (ntt_ops.fpm() * 100) / (total_cands as u64),
            schoolbook_cold_fpm_per_cand_x100: ((sb_setup + sb_ops).fpm() * 100)
                / (total_cands as u64),
            ntt_cold_fpm_per_cand_x100: ((ntt_setup + ntt_ops).fpm() * 100) / (total_cands as u64),
            frob_cz_fpm_per_cand_x100: frob_fpm_x100,
            parity_100pct: parity_ok,
            zero_lp: z0,
            deg1_1lp: d1_1,
            deg1_2lp: d1_2,
            quad_1lp: q1,
        });
    }
    rows
}

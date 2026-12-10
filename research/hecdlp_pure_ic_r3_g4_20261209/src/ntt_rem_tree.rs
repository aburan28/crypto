//! **Lead R3-L1**: Zero-Dependency Pure-Rust 2-Prime NTT (`P_1 = 998244353`, `P_2 = 1004535809`),
//! Newton Power-Series Reciprocal Division (`div_rem_ntt`: `rev(B)^{-1} mod x^{deg A - deg B + 1}`
//! with half-length cyclic wrap-around remainder in `O(D log D)`), and Fast Subproduct & Remainder
//! Tree Batch Smoothness Oracle (`O(M log^2 M)`), benchmarked strictly against:
//! - `Frozen-R2-Schoolbook-RemTree` (Karatsuba product + quadratic schoolbook `rem_monic_schoolbook`), and
//! - `Frozen-R2-Frobenius/ZeroCZ` (`split_ferrari_and_quad1lp`).
//!
//! ### Honest Operation Accounting
//! Every butterfly multiplication, inverse-NTT `N^{-1}` scaling multiplication, pointwise transform
//! multiplication, Newton-reciprocal multiplication, and `u128` CRT reconstruction multiplication
//! over both auxiliary NTT primes `(P_1, P_2)` increments `ops.fmul += 1` (`1 mul = 1 fmul`), and
//! every auxiliary-prime addition/subtraction increments `ops.fadd += 1`.

use std::collections::HashMap;

use crate::block_wiedemann::block_wiedemann_target_ratio_b4;
use crate::curve::{Curve4, Div4, GENUS};
use crate::field::{inv_mod_u64, FieldTables, Fp, ModR, OpCounter, Rng64};
use crate::gray_sieve::{intern_lp, FactorBase};
use crate::linalg::{build_bounded_2core, Bounded2CoreSystem, LpGraphDsu, LpKey, Relation};
use crate::poly::{
    canonicalize_irreducible_quad_divisor, disc_character, split_ferrari_and_quad1lp,
    split_ferrari_zero_cz, split_monic_quadratic, Poly, PolyVec, SplitOutcome,
};

/// First NTT prime: `998244353 = 119 * 2^{23} + 1`, primitive root `g = 3`.
pub const NTT_P1: u64 = 998_244_353;
/// Second NTT prime: `1004535809 = 479 * 2^{21} + 1`, primitive root `g = 3`.
pub const NTT_P2: u64 = 1_004_535_809;
pub const NTT_PRIM_ROOT: u64 = 3;

/// Degree crossover above which 2-prime NTT + Newton-Reciprocal division replaces Karatsuba/schoolbook.
pub const NTT_POLY_MUL_THRESHOLD: usize = 128;
pub const NTT_DIV_REM_THRESHOLD: usize = 128;

#[inline]
fn add_ntt(a: u64, b: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

#[inline]
fn sub_ntt(a: u64, b: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}

#[inline]
fn mul_ntt(a: u64, b: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.fmul += 1;
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

fn pow_ntt_counted(mut base: u64, mut exp: u64, m: u64, ops: &mut OpCounter) -> u64 {
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_ntt(res, base, m, ops);
        }
        exp >>= 1;
        if exp > 0 {
            res = {
                base = mul_ntt(base, base, m, ops);
                res
            };
        }
    }
    res
}

/// Precomputed 2-prime radix-2 Cooley-Tukey NTT plan up to `max_len = 2^{max_log2}` with
/// precomputed twiddle tables `twiddles_fwd` and `twiddles_inv`.
#[derive(Clone, Debug)]
pub struct TwoPrimeNttEngine {
    pub max_log2: usize,
    pub inv_p1_mod_p2: u64,
    /// `roots_fwd[prime_idx][level]` = primitive `2^{level}`-th root of unity (`1 <= level <= max_log2`).
    pub roots_fwd: [Vec<u64>; 2],
    /// `roots_inv[prime_idx][level]` = inverse primitive `2^{level}`-th root of unity.
    pub roots_inv: [Vec<u64>; 2],
    /// `twiddles_fwd[prime_idx][level][k] = roots_fwd[prime_idx][level]^k mod P_{prime_idx}` (`0 <= k < 2^{level-1}`).
    pub twiddles_fwd: [Vec<Vec<u64>>; 2],
    /// `twiddles_inv[prime_idx][level][k] = roots_inv[prime_idx][level]^k mod P_{prime_idx}` (`0 <= k < 2^{level-1}`).
    pub twiddles_inv: [Vec<Vec<u64>>; 2],
    /// `inv_len[prime_idx][level]` = `(2^{level})^{-1} mod P_{prime_idx}`.
    pub inv_len: [Vec<u64>; 2],
}

impl TwoPrimeNttEngine {
    pub fn build(max_len: usize, setup_ops: &mut OpCounter) -> Self {
        let cap = max_len.next_power_of_two().max(8);
        let max_log2 = cap.trailing_zeros() as usize;
        assert!(max_log2 <= 21, "NTT_P2 supports 2^21 roots of unity");

        let inv_p1_mod_p2 = inv_mod_u64(NTT_P1, NTT_P2).expect("NTT_P1 invertible mod NTT_P2");
        setup_ops.finv += 1;

        let primes = [NTT_P1, NTT_P2];
        let mut roots_fwd = [vec![1u64; max_log2 + 1], vec![1u64; max_log2 + 1]];
        let mut roots_inv = [vec![1u64; max_log2 + 1], vec![1u64; max_log2 + 1]];
        let mut twiddles_fwd = [
            vec![Vec::new(); max_log2 + 1],
            vec![Vec::new(); max_log2 + 1],
        ];
        let mut twiddles_inv = [
            vec![Vec::new(); max_log2 + 1],
            vec![Vec::new(); max_log2 + 1],
        ];
        let mut inv_len = [vec![1u64; max_log2 + 1], vec![1u64; max_log2 + 1]];

        for (pi, &m) in primes.iter().enumerate() {
            for lvl in 1..=max_log2 {
                let n = 1u64 << lvl;
                let half = (n >> 1) as usize;
                let w = pow_ntt_counted(NTT_PRIM_ROOT, (m - 1) / n, m, setup_ops);
                let wi = inv_mod_u64(w, m).expect("root invertible");
                setup_ops.finv += 1;
                let in_n = inv_mod_u64(n, m).expect("2^lvl invertible");
                setup_ops.finv += 1;
                roots_fwd[pi][lvl] = w;
                roots_inv[pi][lvl] = wi;
                inv_len[pi][lvl] = in_n;

                let mut tf = Vec::with_capacity(half);
                let mut ti = Vec::with_capacity(half);
                let mut cur_f = 1u64;
                let mut cur_i = 1u64;
                for k in 0..half {
                    tf.push(cur_f);
                    ti.push(cur_i);
                    if k + 1 < half {
                        cur_f = mul_ntt(cur_f, w, m, setup_ops);
                        cur_i = mul_ntt(cur_i, wi, m, setup_ops);
                    }
                }
                twiddles_fwd[pi][lvl] = tf;
                twiddles_inv[pi][lvl] = ti;
            }
        }

        Self {
            max_log2,
            inv_p1_mod_p2,
            roots_fwd,
            roots_inv,
            twiddles_fwd,
            twiddles_inv,
            inv_len,
        }
    }

    /// In-place radix-2 NTT over `P_{prime_idx}` (`buf.len()` power of two `<= 2^{max_log2}`),
    /// charging every butterfly and scaling multiplication honestly to `ops.fmul`.
    pub fn ntt_in_place(
        &self,
        buf: &mut [u64],
        inverse: bool,
        prime_idx: usize,
        ops: &mut OpCounter,
    ) {
        let n = buf.len();
        debug_assert!(n.is_power_of_two());
        if n <= 1 {
            return;
        }
        let lg = n.trailing_zeros() as usize;
        assert!(lg <= self.max_log2, "transform exceeds NttEngine::max_log2");
        let m = if prime_idx == 0 { NTT_P1 } else { NTT_P2 };

        // Bit-reversal permutation:
        let mut j = 0usize;
        for i in 1..n {
            let mut bit = n >> 1;
            while j & bit != 0 {
                j ^= bit;
                bit >>= 1;
            }
            j ^= bit;
            if i < j {
                buf.swap(i, j);
            }
        }

        // Level 1 (`len = 2, half = 1, twiddle = 1`): pure add/sub, 0 multiplications!
        for start in (0..n).step_by(2) {
            let u = buf[start];
            let v = buf[start + 1];
            buf[start] = add_ntt(u, v, m, ops);
            buf[start + 1] = sub_ntt(u, v, m, ops);
        }

        for lvl in 2..=lg {
            let len = 1usize << lvl;
            let half = len >> 1;
            let tw = if inverse {
                &self.twiddles_inv[prime_idx][lvl]
            } else {
                &self.twiddles_fwd[prime_idx][lvl]
            };
            for start in (0..n).step_by(len) {
                // k = 0 has tw[0] == 1:
                let u0 = buf[start];
                let v0 = buf[start + half];
                buf[start] = add_ntt(u0, v0, m, ops);
                buf[start + half] = sub_ntt(u0, v0, m, ops);
                for k in 1..half {
                    let u = buf[start + k];
                    let v_raw = buf[start + k + half];
                    let v = if v_raw == 0 {
                        0
                    } else {
                        mul_ntt(v_raw, tw[k], m, ops)
                    };
                    buf[start + k] = add_ntt(u, v, m, ops);
                    buf[start + k + half] = sub_ntt(u, v, m, ops);
                }
            }
        }

        if inverse {
            let scale = self.inv_len[prime_idx][lg];
            for x in buf.iter_mut() {
                if *x != 0 {
                    *x = mul_ntt(*x, scale, m, ops);
                }
            }
        }
    }

    /// Reconstruct exact integer convolution coefficient in `[0, P_1 * P_2)` via `u128` Garner CRT
    /// and reduce modulo `p_target`.
    #[inline]
    pub fn crt_reconstruct_mod_p(
        &self,
        r1: u64,
        r2: u64,
        p_target: u64,
        ops: &mut OpCounter,
    ) -> u64 {
        if r1 == 0 && r2 == 0 {
            return 0;
        }
        let r1_mod_p2 = if r1 >= NTT_P2 { r1 - NTT_P2 } else { r1 };
        let diff = sub_ntt(r2, r1_mod_p2, NTT_P2, ops);
        if diff == 0 {
            return r1 % p_target;
        }
        let t = mul_ntt(diff, self.inv_p1_mod_p2, NTT_P2, ops);
        ops.fmul += 1;
        ops.fadd += 1;
        let full = u128::from(r1) + u128::from(t) * u128::from(NTT_P1);
        (full % u128::from(p_target)) as u64
    }

    /// Raw 2-prime NTT linear convolution over `F_p` (unconditional NTT, used directly above
    /// `NTT_POLY_MUL_THRESHOLD` and in unit tests verifying 2-prime NTT + CRT at all lengths).
    pub fn poly_mul_2prime_ntt_raw(
        &self,
        a: &[u64],
        b: &[u64],
        fp: &Fp,
        ops: &mut OpCounter,
    ) -> Vec<u64> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let out_len = a.len() + b.len() - 1;
        let n = out_len.next_power_of_two().max(2);

        let mut a1 = vec![0u64; n];
        let mut b1 = vec![0u64; n];
        let mut a2 = vec![0u64; n];
        let mut b2 = vec![0u64; n];
        for (i, &v) in a.iter().enumerate() {
            a1[i] = v % NTT_P1;
            a2[i] = v % NTT_P2;
        }
        for (i, &v) in b.iter().enumerate() {
            b1[i] = v % NTT_P1;
            b2[i] = v % NTT_P2;
        }

        self.ntt_in_place(&mut a1, false, 0, ops);
        self.ntt_in_place(&mut b1, false, 0, ops);
        for i in 0..n {
            a1[i] = mul_ntt(a1[i], b1[i], NTT_P1, ops);
        }
        self.ntt_in_place(&mut a1, true, 0, ops);

        self.ntt_in_place(&mut a2, false, 1, ops);
        self.ntt_in_place(&mut b2, false, 1, ops);
        for i in 0..n {
            a2[i] = mul_ntt(a2[i], b2[i], NTT_P2, ops);
        }
        self.ntt_in_place(&mut a2, true, 1, ops);

        let mut out = Vec::with_capacity(out_len);
        for i in 0..out_len {
            out.push(self.crt_reconstruct_mod_p(a1[i], a2[i], fp.p, ops));
        }
        while out.last() == Some(&0) {
            out.pop();
        }
        out
    }

    /// Cyclic length-`L` (`L` power of two) 2-prime NTT product `(A * B) mod (x^L - 1)` over `F_p`,
    /// used in half-length cyclic wrap-around remainder recovery `R = A - B*Q mod (x^L - 1)`.
    pub fn cyclic_mul_2prime_ntt(
        &self,
        a_fold: &[u64],
        b_fold: &[u64],
        len_l: usize,
        fp: &Fp,
        ops: &mut OpCounter,
    ) -> Vec<u64> {
        debug_assert!(len_l.is_power_of_two());
        let mut a1 = vec![0u64; len_l];
        let mut b1 = vec![0u64; len_l];
        let mut a2 = vec![0u64; len_l];
        let mut b2 = vec![0u64; len_l];

        for (i, &v) in a_fold.iter().take(len_l).enumerate() {
            a1[i] = v % NTT_P1;
            a2[i] = v % NTT_P2;
        }
        for (i, &v) in b_fold.iter().take(len_l).enumerate() {
            b1[i] = v % NTT_P1;
            b2[i] = v % NTT_P2;
        }

        self.ntt_in_place(&mut a1, false, 0, ops);
        self.ntt_in_place(&mut b1, false, 0, ops);
        for i in 0..len_l {
            a1[i] = mul_ntt(a1[i], b1[i], NTT_P1, ops);
        }
        self.ntt_in_place(&mut a1, true, 0, ops);

        self.ntt_in_place(&mut a2, false, 1, ops);
        self.ntt_in_place(&mut b2, false, 1, ops);
        for i in 0..len_l {
            a2[i] = mul_ntt(a2[i], b2[i], NTT_P2, ops);
        }
        self.ntt_in_place(&mut a2, true, 1, ops);

        let mut out = Vec::with_capacity(len_l);
        for i in 0..len_l {
            out.push(self.crt_reconstruct_mod_p(a1[i], a2[i], fp.p, ops));
        }
        out
    }

    /// Hybrid polynomial multiplication over `F_p`: schoolbook/Karatsuba for sub-threshold degrees
    /// (`min_len <= NTT_POLY_MUL_THRESHOLD`) and 2-prime NTT + `u128` Garner CRT above threshold.
    pub fn poly_mul_ntt(&self, a: &[u64], b: &[u64], fp: &Fp, ops: &mut OpCounter) -> Vec<u64> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        if a.len().min(b.len()) <= NTT_POLY_MUL_THRESHOLD {
            let pv_a = PolyVec { c: a.to_vec() };
            let pv_b = PolyVec { c: b.to_vec() };
            return pv_a.mul_schoolbook_karatsuba(&pv_b, fp, ops).c;
        }
        self.poly_mul_2prime_ntt_raw(a, b, fp, ops)
    }

    /// Newton-Hensel power-series reciprocal `f_rev(x)^{-1} mod x^k` for `f_rev[0] == 1` in `O(k log k)`,
    /// caching `NTT(g_s)` across the two products of each high-degree Newton step (Harvey reuse).
    pub fn inv_series_ntt(
        &self,
        f_rev: &[u64],
        k: usize,
        fp: &Fp,
        ops: &mut OpCounter,
    ) -> Vec<u64> {
        assert!(k >= 1);
        assert_eq!(
            f_rev.first().copied(),
            Some(1),
            "inv_series_ntt requires constant term 1"
        );

        // Exact triangular base seed up to s0 <= 32 (`<= 496` muls, zero transform overhead):
        let s0 = k.min(32);
        let mut g = vec![0u64; s0];
        g[0] = 1;
        let p128 = u128::from(fp.p);
        for i in 1..s0 {
            let j_lim = i.min(f_rev.len() - 1);
            let mut sum = 0u128;
            for j in 1..=j_lim {
                let fj = f_rev[j];
                let gij = g[i - j];
                if fj != 0 && gij != 0 {
                    sum += u128::from(fj) * u128::from(gij);
                    ops.fmul += 1;
                    ops.fadd += 1;
                }
            }
            let rem = (sum % p128) as u64;
            g[i] = fp.neg(rem, ops);
        }

        let mut s = s0;
        while s < k {
            let s_next = (2 * s).min(k);
            let delta = s_next - s;
            let f_pref = &f_rev[..f_rev.len().min(s_next)];
            if delta > NTT_POLY_MUL_THRESHOLD / 2 {
                // Harvey 4-transform Newton step over both NTT primes (reuse forward NTT of `g`!):
                let n_fft = (f_pref.len() + g.len() - 1).next_power_of_two();
                let mut g1 = vec![0u64; n_fft];
                let mut g2 = vec![0u64; n_fft];
                for (i, &v) in g.iter().enumerate() {
                    g1[i] = v % NTT_P1;
                    g2[i] = v % NTT_P2;
                }
                self.ntt_in_place(&mut g1, false, 0, ops);
                self.ntt_in_place(&mut g2, false, 1, ops);

                let mut f1 = vec![0u64; n_fft];
                let mut f2 = vec![0u64; n_fft];
                for (i, &v) in f_pref.iter().enumerate() {
                    f1[i] = v % NTT_P1;
                    f2[i] = v % NTT_P2;
                }
                self.ntt_in_place(&mut f1, false, 0, ops);
                self.ntt_in_place(&mut f2, false, 1, ops);
                for i in 0..n_fft {
                    f1[i] = mul_ntt(f1[i], g1[i], NTT_P1, ops);
                    f2[i] = mul_ntt(f2[i], g2[i], NTT_P2, ops);
                }
                self.ntt_in_place(&mut f1, true, 0, ops);
                self.ntt_in_place(&mut f2, true, 1, ops);

                let mut e1 = vec![0u64; n_fft];
                let mut e2 = vec![0u64; n_fft];
                for idx in 0..delta {
                    let e_val = self.crt_reconstruct_mod_p(f1[s + idx], f2[s + idx], fp.p, ops);
                    e1[idx] = e_val % NTT_P1;
                    e2[idx] = e_val % NTT_P2;
                }
                self.ntt_in_place(&mut e1, false, 0, ops);
                self.ntt_in_place(&mut e2, false, 1, ops);
                for i in 0..n_fft {
                    e1[i] = mul_ntt(e1[i], g1[i], NTT_P1, ops);
                    e2[i] = mul_ntt(e2[i], g2[i], NTT_P2, ops);
                }
                self.ntt_in_place(&mut e1, true, 0, ops);
                self.ntt_in_place(&mut e2, true, 1, ops);

                g.resize(s_next, 0);
                for idx in 0..delta {
                    let c_val = self.crt_reconstruct_mod_p(e1[idx], e2[idx], fp.p, ops);
                    g[s + idx] = fp.neg(c_val, ops);
                }
            } else {
                let prod = self.poly_mul_ntt(f_pref, &g, fp, ops);
                let mut e_slice = vec![0u64; delta];
                for (idx, slot) in e_slice.iter_mut().enumerate() {
                    if let Some(&val) = prod.get(s + idx) {
                        *slot = val;
                    }
                }
                let corr = self.poly_mul_ntt(&e_slice, &g[..delta], fp, ops);
                g.resize(s_next, 0);
                for idx in 0..delta {
                    let c_val = corr.get(idx).copied().unwrap_or(0);
                    g[s + idx] = fp.neg(c_val, ops);
                }
            }
            s = s_next;
        }
        g
    }

    /// Fast `O(D log D)` Newton-Reciprocal polynomial division with remainder `(Q, R)` satisfying
    /// `A(x) == B(x) Q(x) + R(x)` (`deg R < deg B`) for monic `B(x)`.
    pub fn div_rem_ntt(
        &self,
        a: &[u64],
        b: &[u64],
        fp: &Fp,
        ops: &mut OpCounter,
    ) -> (Vec<u64>, Vec<u64>) {
        assert_eq!(
            b.last().copied(),
            Some(1),
            "div_rem_ntt requires monic divisor B"
        );
        let mut a_trim = a;
        while a_trim.last() == Some(&0) {
            a_trim = &a_trim[..a_trim.len() - 1];
        }
        if a_trim.len() < b.len() {
            return (Vec::new(), a_trim.to_vec());
        }
        let m = b.len() - 1;
        if m == 0 {
            return (a_trim.to_vec(), Vec::new());
        }
        let n = a_trim.len() - 1;
        let k = n - m + 1;

        let mut a_rev = Vec::with_capacity(k);
        for i in 0..k {
            a_rev.push(a_trim[n - i]);
        }
        let b_rev_len = k.min(b.len());
        let mut b_rev = Vec::with_capacity(b_rev_len);
        for i in 0..b_rev_len {
            b_rev.push(b[m - i]);
        }

        let inv_b_rev = self.inv_series_ntt(&b_rev, k, fp, ops);
        let q_rev_prod = self.poly_mul_ntt(&a_rev, &inv_b_rev, fp, ops);
        let mut q = vec![0u64; k];
        for i in 0..k {
            q[k - 1 - i] = q_rev_prod.get(i).copied().unwrap_or(0);
        }
        while q.last() == Some(&0) {
            q.pop();
        }

        // Recover R(x) = A(x) - B(x)*Q(x) (where deg R < m) via half-length cyclic wrap-around NTT!
        let mut r = if m > NTT_POLY_MUL_THRESHOLD {
            let len_l = m.next_power_of_two();
            let mut b_fold = vec![0u64; len_l];
            for (i, &bv) in b.iter().enumerate() {
                if bv != 0 {
                    let slot = i & (len_l - 1);
                    b_fold[slot] = if b_fold[slot] == 0 {
                        bv
                    } else {
                        fp.add(b_fold[slot], bv, ops)
                    };
                }
            }
            let mut q_fold = vec![0u64; len_l];
            for (i, &qv) in q.iter().enumerate() {
                if qv != 0 {
                    let slot = i & (len_l - 1);
                    q_fold[slot] = if q_fold[slot] == 0 {
                        qv
                    } else {
                        fp.add(q_fold[slot], qv, ops)
                    };
                }
            }
            let bq_cyclic = self.cyclic_mul_2prime_ntt(&b_fold, &q_fold, len_l, fp, ops);
            let mut a_fold = vec![0u64; m];
            for (i, &av) in a_trim.iter().enumerate() {
                let slot = i & (len_l - 1);
                if slot < m && av != 0 {
                    a_fold[slot] = if a_fold[slot] == 0 {
                        av
                    } else {
                        fp.add(a_fold[slot], av, ops)
                    };
                }
            }
            let mut rem = Vec::with_capacity(m);
            for i in 0..m {
                rem.push(fp.sub(a_fold[i], bq_cyclic[i], ops));
            }
            rem
        } else {
            let bq = self.poly_mul_ntt(&b[..m], &q, fp, ops);
            let mut rem = Vec::with_capacity(m);
            for i in 0..m {
                let av = a_trim.get(i).copied().unwrap_or(0);
                let bqv = bq.get(i).copied().unwrap_or(0);
                rem.push(fp.sub(av, bqv, ops));
            }
            rem
        };

        while r.last() == Some(&0) {
            r.pop();
        }
        (q, r)
    }

    /// Hybrid remainder `A(x) mod B(x)` for monic `B(x)`:
    /// - instant `A - B` subtraction (`0` multiplications!) when `deg A == deg B` and `A` is monic,
    /// - schoolbook below `NTT_DIV_REM_THRESHOLD`,
    /// - `div_rem_ntt` (`O(D log D)`) above threshold.
    pub fn rem_monic_hybrid(
        &self,
        a: &PolyVec,
        b: &PolyVec,
        fp: &Fp,
        ops: &mut OpCounter,
    ) -> PolyVec {
        assert_eq!(b.c.last().copied(), Some(1));
        if a.c.len() < b.c.len() {
            return a.clone();
        }
        let dm = b.deg();
        if a.c.len() == b.c.len() {
            let lead_a = a.c[dm];
            let mut r = Vec::with_capacity(dm);
            if lead_a == 1 {
                for j in 0..dm {
                    r.push(fp.sub(a.c[j], b.c[j], ops));
                }
            } else {
                for j in 0..dm {
                    let sub = if b.c[j] == 0 {
                        0
                    } else {
                        fp.mul(lead_a, b.c[j], ops)
                    };
                    r.push(fp.sub(a.c[j], sub, ops));
                }
            }
            let mut pv = PolyVec { c: r };
            pv.trim();
            return pv;
        }
        let q_len = a.c.len() - b.c.len() + 1;
        if dm <= NTT_DIV_REM_THRESHOLD || q_len <= 12 {
            return a.rem_monic_schoolbook(b, fp, ops);
        }
        let (_, r) = self.div_rem_ntt(&a.c, &b.c, fp, ops);
        PolyVec { c: r }
    }
}

/// Factor-base subproduct tree `T_B` built in `O(|B| log^2 |B|)` via 2-prime NTT (`R3-L1`)
/// or Karatsuba (`Frozen-R2-Schoolbook`).
#[derive(Clone, Debug)]
pub struct SubproductFbTree {
    pub leaf_count: usize,
    pub tree_cap: usize,
    pub nodes: Vec<PolyVec>,
}

impl SubproductFbTree {
    pub fn build_frozen_schoolbook(fb: &FactorBase, fp: &Fp, setup_ops: &mut OpCounter) -> Self {
        let n = fb.len();
        assert!(n >= 2);
        let tree_cap = n.next_power_of_two();
        let mut nodes = vec![PolyVec { c: vec![1] }; 2 * tree_cap];
        for i in 0..n {
            let neg_x = fp.neg(fb.xs[i], setup_ops);
            nodes[tree_cap + i] = PolyVec { c: vec![neg_x, 1] };
        }
        for idx in (1..tree_cap).rev() {
            let left = &nodes[2 * idx];
            let right = &nodes[2 * idx + 1];
            nodes[idx] = if right.deg() == 0 {
                left.clone()
            } else {
                left.mul_schoolbook_karatsuba(right, fp, setup_ops)
            };
        }
        Self {
            leaf_count: n,
            tree_cap,
            nodes,
        }
    }

    pub fn build_ntt(
        fb: &FactorBase,
        ntt: &TwoPrimeNttEngine,
        fp: &Fp,
        setup_ops: &mut OpCounter,
    ) -> Self {
        let n = fb.len();
        assert!(n >= 2);
        let tree_cap = n.next_power_of_two();
        let mut nodes = vec![PolyVec { c: vec![1] }; 2 * tree_cap];
        for i in 0..n {
            let neg_x = fp.neg(fb.xs[i], setup_ops);
            nodes[tree_cap + i] = PolyVec { c: vec![neg_x, 1] };
        }
        for idx in (1..tree_cap).rev() {
            let left = &nodes[2 * idx];
            let right = &nodes[2 * idx + 1];
            nodes[idx] = if right.deg() == 0 {
                left.clone()
            } else {
                PolyVec {
                    c: ntt.poly_mul_ntt(&left.c, &right.c, fp, setup_ops),
                }
            };
        }
        Self {
            leaf_count: n,
            tree_cap,
            nodes,
        }
    }

    #[inline]
    pub fn root_poly(&self) -> &PolyVec {
        &self.nodes[1]
    }

    /// Frozen Round-2 tree-descent root extractor (`O(|B|)` per smooth hit).
    pub fn extract_fb_roots_frozen_tree(
        &self,
        tables: &FieldTables,
        g: &Poly,
        ops: &mut OpCounter,
    ) -> Vec<u64> {
        let mut out = Vec::with_capacity(g.deg());
        self.descend_roots_schoolbook(1, tables, g, &mut out, ops);
        out.sort_unstable();
        out
    }

    fn descend_roots_schoolbook(
        &self,
        node_idx: usize,
        tables: &FieldTables,
        g: &Poly,
        out: &mut Vec<u64>,
        ops: &mut OpCounter,
    ) {
        let fp = &tables.fp;
        match g.deg() {
            0 => {}
            1 => out.push(fp.neg(g.c[0], ops)),
            2 => {
                let [r1, r2] = split_monic_quadratic(tables, g.c[1], g.c[0], ops)
                    .expect("divisor of P_B splits completely over F_p");
                out.push(r1);
                out.push(r2);
            }
            _ => {
                let left_pv = &self.nodes[2 * node_idx];
                let g_pv = PolyVec::from_poly(g);
                let rem_left = left_pv.rem_monic_schoolbook(&g_pv, fp, ops).to_poly_small();
                let g_left = if rem_left.is_zero() {
                    *g
                } else {
                    g.gcd_monic(&rem_left, fp, ops)
                };
                let dl = g_left.deg();
                if dl == 0 {
                    self.descend_roots_schoolbook(2 * node_idx + 1, tables, g, out, ops);
                } else if dl == g.deg() {
                    self.descend_roots_schoolbook(2 * node_idx, tables, g, out, ops);
                } else {
                    let g_right = g.div_exact(&g_left, fp, ops);
                    self.descend_roots_schoolbook(2 * node_idx, tables, &g_left, out, ops);
                    self.descend_roots_schoolbook(2 * node_idx + 1, tables, &g_right, out, ops);
                }
            }
        }
    }

    /// Lead R3-L1 `O(1)`-degree deterministic Zero-CZ root extractor for `g | P_B` (`deg g <= 4`,
    /// completely independent of `|B|`!).
    pub fn extract_fb_roots_o1(tables: &FieldTables, g: &Poly, ops: &mut OpCounter) -> Vec<u64> {
        match split_ferrari_zero_cz(tables, g, ops) {
            SplitOutcome::LinearRoots(roots) => roots,
            _ => unreachable!("divisor g of P_B splits into distinct linear factors over F_p"),
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum RemTreeDecision {
    Rejected,
    SmoothLinear {
        all_roots: Vec<u64>,
        lp_count: usize,
    },
    Quad1Lp {
        fb_roots: [u64; 2],
        quad_u: [u64; 2],
        quad_v_can: [u64; 2],
        quad_sign: i8,
    },
}

#[allow(clippy::too_many_arguments)]
fn classify_from_leaf_remainders(
    tables: &FieldTables,
    fb: &FactorBase,
    fb_tree: &SubproductFbTree,
    batch_uv: &[(Poly, Poly)],
    leaf_rems: &[PolyVec],
    require_squarefree: bool,
    use_o1_root_extract: bool,
    ops: &mut OpCounter,
) -> Vec<RemTreeDecision> {
    let fp = &tables.fp;
    let m = batch_uv.len();
    let mut decisions = Vec::with_capacity(m);

    for j in 0..m {
        let (ref uj, ref vj) = batch_uv[j];
        let du = uj.deg();
        if du == 0 {
            decisions.push(RemTreeDecision::SmoothLinear {
                all_roots: Vec::new(),
                lp_count: 0,
            });
            continue;
        }
        let rj = leaf_rems[j].to_poly_small();
        let gj = if rj.is_zero() {
            *uj
        } else {
            uj.gcd_monic(&rj, fp, ops)
        };
        let dg = gj.deg();

        if dg + 2 < du {
            decisions.push(RemTreeDecision::Rejected);
            continue;
        }
        if require_squarefree && du >= 2 && disc_character(fp, uj, &tables.chi, ops) == 0 {
            decisions.push(RemTreeDecision::Rejected);
            continue;
        }

        let mut roots = if use_o1_root_extract && fb_tree.leaf_count >= 512 {
            SubproductFbTree::extract_fb_roots_o1(tables, &gj, ops)
        } else {
            fb_tree.extract_fb_roots_frozen_tree(tables, &gj, ops)
        };
        let cj = uj.div_exact(&gj, fp, ops);
        match cj.deg() {
            0 => {
                decisions.push(RemTreeDecision::SmoothLinear {
                    all_roots: roots,
                    lp_count: 0,
                });
            }
            1 => {
                let r_rem = fp.neg(cj.c[0], ops);
                let is_fb = fb.x_to_col[r_rem as usize] != u16::MAX;
                if require_squarefree && roots.contains(&r_rem) {
                    decisions.push(RemTreeDecision::Rejected);
                    continue;
                }
                roots.push(r_rem);
                roots.sort_unstable();
                decisions.push(RemTreeDecision::SmoothLinear {
                    all_roots: roots,
                    lp_count: usize::from(!is_fb),
                });
            }
            2 => {
                let b1 = cj.c[1];
                let b0 = cj.c[0];
                let four_b0 = fp.dbl(fp.dbl(b0, ops), ops);
                let disc_c = fp.sub(fp.sqr(b1, ops), four_b0, ops);
                let ch = tables.chi[disc_c as usize];
                if ch == 1 {
                    let s = u64::from(tables.sqrt[disc_c as usize]);
                    let nb1 = fp.neg(b1, ops);
                    let r1 = fp.mul(fp.add(nb1, s, ops), fp.inv2, ops);
                    let r2 = fp.mul(fp.sub(nb1, s, ops), fp.inv2, ops);
                    if require_squarefree
                        && (r1 == r2 || roots.contains(&r1) || roots.contains(&r2))
                    {
                        decisions.push(RemTreeDecision::Rejected);
                        continue;
                    }
                    let lp_cnt = usize::from(fb.x_to_col[r1 as usize] == u16::MAX)
                        + usize::from(fb.x_to_col[r2 as usize] == u16::MAX);
                    roots.push(r1);
                    roots.push(r2);
                    roots.sort_unstable();
                    decisions.push(RemTreeDecision::SmoothLinear {
                        all_roots: roots,
                        lp_count: lp_cnt,
                    });
                } else if ch == -1 && dg == 2 {
                    let Some((quad_v_can, quad_sign)) =
                        canonicalize_irreducible_quad_divisor(tables, b0, b1, vj, ops)
                    else {
                        decisions.push(RemTreeDecision::Rejected);
                        continue;
                    };
                    decisions.push(RemTreeDecision::Quad1Lp {
                        fb_roots: [roots[0], roots[1]],
                        quad_u: [b0, b1],
                        quad_v_can,
                        quad_sign,
                    });
                } else if !require_squarefree && ch == 0 {
                    let r_dbl = fp.mul(fp.neg(b1, ops), fp.inv2, ops);
                    let lp_cnt = if fb.x_to_col[r_dbl as usize] == u16::MAX {
                        2
                    } else {
                        0
                    };
                    roots.push(r_dbl);
                    roots.push(r_dbl);
                    roots.sort_unstable();
                    decisions.push(RemTreeDecision::SmoothLinear {
                        all_roots: roots,
                        lp_count: lp_cnt,
                    });
                } else {
                    decisions.push(RemTreeDecision::Rejected);
                }
            }
            _ => decisions.push(RemTreeDecision::Rejected),
        }
    }
    decisions
}

/// `Frozen-R2-Schoolbook-RemTree` batch smoothness classifier (exact Round-2 Karatsuba + schoolbook division).
pub fn classify_batch_schoolbook_rem_tree(
    tables: &FieldTables,
    fb: &FactorBase,
    fb_tree: &SubproductFbTree,
    batch_uv: &[(Poly, Poly)],
    require_squarefree: bool,
    ops: &mut OpCounter,
) -> Vec<RemTreeDecision> {
    let m = batch_uv.len();
    if m == 0 {
        return Vec::new();
    }
    let fp = &tables.fp;
    let p_b = fb_tree.root_poly();
    let deg_pb = p_b.deg();

    let cap = m.next_power_of_two();
    let mut sub_tree: Vec<Option<PolyVec>> = vec![None; 2 * cap];
    for j in 0..m {
        let (ref uj, _) = batch_uv[j];
        if uj.deg() >= 1 && uj.lead() == 1 {
            sub_tree[cap + j] = Some(PolyVec::from_poly(uj));
        } else {
            sub_tree[cap + j] = Some(PolyVec { c: vec![1] });
        }
    }
    for j in m..cap {
        sub_tree[cap + j] = Some(PolyVec { c: vec![1] });
    }

    for idx in (1..cap).rev() {
        if let (Some(l), Some(r)) = (&sub_tree[2 * idx], &sub_tree[2 * idx + 1]) {
            if r.deg() == 0 {
                sub_tree[idx] = Some(l.clone());
            } else if l.deg() <= deg_pb && r.deg() <= deg_pb && (l.deg() + r.deg()) <= deg_pb + 4 {
                sub_tree[idx] = Some(l.mul_schoolbook_karatsuba(r, fp, ops));
            }
        }
    }

    let mut rems: Vec<Option<PolyVec>> = vec![None; 2 * cap];
    if let Some(root_u) = &sub_tree[1] {
        rems[1] = Some(p_b.rem_monic_schoolbook(root_u, fp, ops));
    }
    for idx in 1..cap {
        let parent_rem = rems[idx].take();
        for child in [2 * idx, 2 * idx + 1] {
            let Some(child_u) = &sub_tree[child] else {
                continue;
            };
            if child_u.deg() == 0 {
                continue;
            }
            if let Some(ref pr) = parent_rem {
                rems[child] = Some(pr.rem_monic_schoolbook(child_u, fp, ops));
            } else if (child >= cap || sub_tree[child].is_some()) && child_u.deg() <= deg_pb + 4 {
                rems[child] = Some(p_b.rem_monic_schoolbook(child_u, fp, ops));
            }
        }
    }

    let leaf_rems: Vec<PolyVec> = (0..m)
        .map(|j| {
            rems[cap + j]
                .take()
                .unwrap_or_else(|| PolyVec { c: vec![0] })
        })
        .collect();
    classify_from_leaf_remainders(
        tables,
        fb,
        fb_tree,
        batch_uv,
        &leaf_rems,
        require_squarefree,
        false,
        ops,
    )
}

/// **Lead R3-L1** `R3-L1-NTT-RemainderTree` batch smoothness classifier (`O(M log^2 M)` via 2-prime
/// NTT + Newton-Reciprocal `div_rem_ntt` + `O(1)`-degree Zero-CZ FB root extraction).
pub fn classify_batch_ntt_rem_tree(
    tables: &FieldTables,
    fb: &FactorBase,
    fb_tree: &SubproductFbTree,
    ntt: &TwoPrimeNttEngine,
    batch_uv: &[(Poly, Poly)],
    require_squarefree: bool,
    ops: &mut OpCounter,
) -> Vec<RemTreeDecision> {
    let m = batch_uv.len();
    if m == 0 {
        return Vec::new();
    }
    let fp = &tables.fp;
    let p_b = fb_tree.root_poly();
    let deg_pb = p_b.deg();

    let cap = m.next_power_of_two();
    let mut sub_tree: Vec<Option<PolyVec>> = vec![None; 2 * cap];
    for j in 0..m {
        let (ref uj, _) = batch_uv[j];
        if uj.deg() >= 1 && uj.lead() == 1 {
            sub_tree[cap + j] = Some(PolyVec::from_poly(uj));
        } else {
            sub_tree[cap + j] = Some(PolyVec { c: vec![1] });
        }
    }
    for j in m..cap {
        sub_tree[cap + j] = Some(PolyVec { c: vec![1] });
    }

    for idx in (1..cap).rev() {
        if let (Some(l), Some(r)) = (&sub_tree[2 * idx], &sub_tree[2 * idx + 1]) {
            if r.deg() == 0 {
                sub_tree[idx] = Some(l.clone());
            } else if l.deg() <= deg_pb && r.deg() <= deg_pb && (l.deg() + r.deg()) <= deg_pb + 4 {
                sub_tree[idx] = Some(PolyVec {
                    c: ntt.poly_mul_ntt(&l.c, &r.c, fp, ops),
                });
            }
        }
    }

    let mut rems: Vec<Option<PolyVec>> = vec![None; 2 * cap];
    if let Some(root_u) = &sub_tree[1] {
        rems[1] = Some(ntt.rem_monic_hybrid(p_b, root_u, fp, ops));
    }
    for idx in 1..cap {
        let parent_rem = rems[idx].take();
        for child in [2 * idx, 2 * idx + 1] {
            let Some(child_u) = &sub_tree[child] else {
                continue;
            };
            if child_u.deg() == 0 {
                continue;
            }
            if let Some(ref pr) = parent_rem {
                rems[child] = Some(ntt.rem_monic_hybrid(pr, child_u, fp, ops));
            } else if (child >= cap || sub_tree[child].is_some()) && child_u.deg() <= deg_pb + 4 {
                rems[child] = Some(ntt.rem_monic_hybrid(p_b, child_u, fp, ops));
            }
        }
    }

    let leaf_rems: Vec<PolyVec> = (0..m)
        .map(|j| {
            rems[cap + j]
                .take()
                .unwrap_or_else(|| PolyVec { c: vec![0] })
        })
        .collect();
    classify_from_leaf_remainders(
        tables,
        fb,
        fb_tree,
        batch_uv,
        &leaf_rems,
        require_squarefree,
        true,
        ops,
    )
}

/// `Frozen-R2-Frobenius/ZeroCZ` per-divisor reference classifier (`split_ferrari_and_quad1lp`).
pub fn classify_reference_ferrari_quad1lp(
    tables: &FieldTables,
    fb: &FactorBase,
    u: &Poly,
    v: &Poly,
    ops: &mut OpCounter,
) -> RemTreeDecision {
    let du = u.deg();
    if du >= 2 && disc_character(&tables.fp, u, &tables.chi, ops) == 0 {
        return RemTreeDecision::Rejected;
    }
    match split_ferrari_and_quad1lp(tables, u, v, ops) {
        SplitOutcome::Rejected { .. } => RemTreeDecision::Rejected,
        SplitOutcome::LinearRoots(roots) => {
            if roots.len() != du {
                return RemTreeDecision::Rejected;
            }
            for w in roots.windows(2) {
                if w[0] == w[1] {
                    return RemTreeDecision::Rejected;
                }
            }
            let lp_cnt = roots
                .iter()
                .filter(|&&x| fb.x_to_col[x as usize] == u16::MAX)
                .count();
            if lp_cnt <= 2 {
                RemTreeDecision::SmoothLinear {
                    all_roots: roots,
                    lp_count: lp_cnt,
                }
            } else {
                RemTreeDecision::Rejected
            }
        }
        SplitOutcome::Quad1Lp {
            linear_roots,
            quad_u,
            quad_v_can,
            quad_sign,
        } => {
            if linear_roots[0] == linear_roots[1] {
                return RemTreeDecision::Rejected;
            }
            if fb.x_to_col[linear_roots[0] as usize] != u16::MAX
                && fb.x_to_col[linear_roots[1] as usize] != u16::MAX
            {
                RemTreeDecision::Quad1Lp {
                    fb_roots: linear_roots,
                    quad_u,
                    quad_v_can,
                    quad_sign,
                }
            } else {
                RemTreeDecision::Rejected
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct NttRemTreeCrossoverRow {
    pub p: u64,
    pub fb_size: usize,
    pub batch_size_m: usize,
    pub candidates: usize,
    pub count_0lp: usize,
    pub count_deg1_1lp: usize,
    pub count_deg1_2lp: usize,
    pub count_quad_1lp: usize,
    pub exact_100pct_parity: bool,
    pub ntt_tree_fpm_per_cand: f64,
    pub frozen_schoolbook_tree_fpm_per_cand: f64,
    pub frozen_ferrari_zerocz_fpm_per_cand: f64,
    pub speedup_vs_schoolbook: f64,
}

/// Sweep `R3-L1-NTT-RemainderTree` vs `Frozen-R2-Schoolbook-RemTree` vs `Frozen-R2-Frobenius/ZeroCZ`
/// across `batch_sizes` (`M in {16, 64, 256, 512}`) at explicit factor-base size `target_fb_size`,
/// asserting `100%` classification parity across `0LP`, `Deg1-1LP`, `Deg1-2LP`, and `Quad-1LP`.
pub fn sweep_ntt_rem_tree_crossover(
    curve: &Curve4,
    target_fb_size: usize,
    seed: u64,
    num_candidates: usize,
    batch_sizes: &[usize],
) -> Vec<NttRemTreeCrossoverRow> {
    let mut setup_ops = OpCounter::default();
    let tables = FieldTables::build(curve.p(), &mut setup_ops);
    let fb = FactorBase::build(curve, &tables, target_fb_size, false, &mut setup_ops);
    let max_poly_deg = (fb.len() * 2 + 16).next_power_of_two().max(1024);
    let ntt = TwoPrimeNttEngine::build(max_poly_deg * 2, &mut setup_ops);
    let fb_tree_ntt = SubproductFbTree::build_ntt(&fb, &ntt, &curve.fp, &mut setup_ops);
    let fb_tree_sb = SubproductFbTree::build_frozen_schoolbook(&fb, &curve.fp, &mut setup_ops);
    assert_eq!(fb_tree_ntt.root_poly(), fb_tree_sb.root_poly());

    let mut rng = Rng64::new(seed ^ 0x5233_4E54_5454_5245);
    let mut cur = curve.random_divisor(&tables.sqrt, &mut rng, &mut setup_ops);
    let step = curve.random_divisor(&tables.sqrt, &mut rng, &mut setup_ops);
    let mut cands = Vec::with_capacity(num_candidates);
    while cands.len() < num_candidates {
        if cur.deg as usize == GENUS {
            cands.push(curve.unpack(&cur));
        }
        cur = curve.add(&cur, &step, &mut setup_ops);
    }

    let mut ref_ops = OpCounter::default();
    let ref_decisions: Vec<RemTreeDecision> = cands
        .iter()
        .map(|(u, v)| classify_reference_ferrari_quad1lp(&tables, &fb, u, v, &mut ref_ops))
        .collect();

    let (mut c0, mut c1, mut c2, mut cq) = (0usize, 0usize, 0usize, 0usize);
    for d in &ref_decisions {
        match d {
            RemTreeDecision::Rejected => {}
            RemTreeDecision::SmoothLinear { lp_count: 0, .. } => c0 += 1,
            RemTreeDecision::SmoothLinear { lp_count: 1, .. } => c1 += 1,
            RemTreeDecision::SmoothLinear { lp_count: 2, .. } => c2 += 1,
            RemTreeDecision::Quad1Lp { .. } => cq += 1,
            RemTreeDecision::SmoothLinear { .. } => {}
        }
    }
    let ref_per_cand = (ref_ops.fpm() as f64) / (cands.len() as f64);

    let mut rows = Vec::with_capacity(batch_sizes.len());
    for &m in batch_sizes {
        let mut ntt_ops = OpCounter::default();
        let mut ntt_dec = Vec::with_capacity(cands.len());
        for chunk in cands.chunks(m) {
            ntt_dec.extend(classify_batch_ntt_rem_tree(
                &tables,
                &fb,
                &fb_tree_ntt,
                &ntt,
                chunk,
                true,
                &mut ntt_ops,
            ));
        }

        let mut sb_ops = OpCounter::default();
        let mut sb_dec = Vec::with_capacity(cands.len());
        for chunk in cands.chunks(m) {
            sb_dec.extend(classify_batch_schoolbook_rem_tree(
                &tables,
                &fb,
                &fb_tree_sb,
                chunk,
                true,
                &mut sb_ops,
            ));
        }

        let parity = (ntt_dec == ref_decisions) && (sb_dec == ref_decisions);
        let ntt_per_cand = (ntt_ops.fpm() as f64) / (cands.len() as f64);
        let sb_per_cand = (sb_ops.fpm() as f64) / (cands.len() as f64);
        rows.push(NttRemTreeCrossoverRow {
            p: curve.p(),
            fb_size: fb.len(),
            batch_size_m: m,
            candidates: cands.len(),
            count_0lp: c0,
            count_deg1_1lp: c1,
            count_deg1_2lp: c2,
            count_quad_1lp: cq,
            exact_100pct_parity: parity,
            ntt_tree_fpm_per_cand: ntt_per_cand,
            frozen_schoolbook_tree_fpm_per_cand: sb_per_cand,
            frozen_ferrari_zerocz_fpm_per_cand: ref_per_cand,
            speedup_vs_schoolbook: sb_per_cand / ntt_per_cand.max(1e-9),
        });
    }
    rows
}

#[derive(Clone, Debug)]
pub struct RemTreeSolveResult {
    pub d_hat: u128,
    pub verified: bool,
    pub use_ntt: bool,
    pub batch_size_m: usize,
    pub fb_size: usize,
    pub fb_over_sqrt_r: f64,
    pub lp_discovered: usize,
    pub candidates_tested: u64,
    pub relations_collected: usize,
    pub rels_0lp: usize,
    pub rels_deg1_lp: usize,
    pub rels_quad_1lp: usize,
    pub core_stats: Bounded2CoreSystem,
    pub setup_ops: OpCounter,
    pub relation_ops: OpCounter,
    pub la_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
}

/// Coordinate-only Pure-IC HECDLP solver comparing `R3-L1-NTT-RemainderTree` (`use_ntt = true`,
/// Block Wiedemann `b = 4`) vs `Frozen-R2-Schoolbook-RemTree` (`use_ntt = false`).
#[allow(clippy::too_many_arguments)]
pub fn solve_rem_tree_ic(
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
    batch_size_m: usize,
    d_cap: usize,
    use_ntt: bool,
) -> Option<RemTreeSolveResult> {
    let mut setup_ops = OpCounter::default();
    let mut relation_ops = OpCounter::default();
    let mut la_ops = OpCounter::default();
    let mut verify_ops = OpCounter::default();

    let tables = FieldTables::build(curve.p(), &mut setup_ops);
    if !curve.is_valid_divisor(d1, &mut setup_ops) || !curve.is_valid_divisor(d2, &mut setup_ops) {
        return None;
    }
    if d1.is_identity() {
        return None;
    }
    if !curve.scalar_mul(d1, r, &mut setup_ops).is_identity()
        || !curve.scalar_mul(d2, r, &mut setup_ops).is_identity()
    {
        return None;
    }

    let nb = FactorBase::gttd_nb_g4(curve.p());
    let fb = FactorBase::build(curve, &tables, nb, false, &mut setup_ops);
    let n_fb = fb.len();
    let fb_ratio = fb.fb_over_sqrt_r(r);

    let ntt_opt = if use_ntt {
        let cap = (n_fb * 4 + 32).next_power_of_two().max(256);
        Some(TwoPrimeNttEngine::build(cap, &mut setup_ops))
    } else {
        None
    };
    let fb_tree = if let Some(ref ntt) = ntt_opt {
        SubproductFbTree::build_ntt(&fb, ntt, &curve.fp, &mut setup_ops)
    } else {
        SubproductFbTree::build_frozen_schoolbook(&fb, &curve.fp, &mut setup_ops)
    };

    if d2.is_identity() || d1 == d2 {
        let dh = u128::from(d1 == d2);
        let empty_core = Bounded2CoreSystem {
            rows: Vec::new(),
            total_cols: n_fb,
            base_cols: n_fb,
            d_cap,
            initial_2core_rows: 0,
            initial_2core_lps: 0,
            final_rows: 0,
            final_active_lps: 0,
            contracted_lps: 0,
            total_nnz: 0,
            max_row_weight: 0,
            active_lp_ids: Vec::new(),
            eliminated_rules: Vec::new(),
        };
        return Some(RemTreeSolveResult {
            d_hat: dh,
            verified: true,
            use_ntt,
            batch_size_m,
            fb_size: n_fb,
            fb_over_sqrt_r: fb_ratio,
            lp_discovered: 0,
            candidates_tested: 0,
            relations_collected: 0,
            rels_0lp: 0,
            rels_deg1_lp: 0,
            rels_quad_1lp: 0,
            core_stats: empty_core,
            setup_ops,
            relation_ops,
            la_ops,
            verify_ops,
            total_ops: setup_ops,
        });
    }

    let mr = ModR::new(r);
    let mut rng = Rng64::new(seed ^ 0x4245_524E_5452_4545);
    let m = batch_size_m.max(4);
    let w_lanes = m.next_power_of_two();
    let mut alphas = vec![0u128; w_lanes];
    let mut betas = vec![0u128; w_lanes];
    let mut lanes = vec![Div4::IDENTITY; w_lanes];
    let mut next_lanes = vec![Div4::IDENTITY; w_lanes];

    let a0 = 1 + rng.gen_range_u128(r - 1);
    let b0 = 1 + rng.gen_range_u128(r - 1);
    let sa0 = 1 + rng.gen_range_u128(r - 1);
    let sb0 = 1 + rng.gen_range_u128(r - 1);
    let start_div = {
        let da = curve.scalar_mul(d1, a0, &mut relation_ops);
        let db = curve.scalar_mul(d2, b0, &mut relation_ops);
        curve.add(&da, &db, &mut relation_ops)
    };
    let unit_step = {
        let sda = curve.scalar_mul(d1, sa0, &mut relation_ops);
        let sdb = curve.scalar_mul(d2, sb0, &mut relation_ops);
        curve.add(&sda, &sdb, &mut relation_ops)
    };
    lanes[0] = start_div;
    alphas[0] = a0;
    betas[0] = b0;
    for lane in 1..w_lanes {
        lanes[lane] = curve.add(&lanes[lane - 1], &unit_step, &mut relation_ops);
        alphas[lane] = mr.add(alphas[lane - 1], sa0, &mut relation_ops);
        betas[lane] = mr.add(betas[lane - 1], sb0, &mut relation_ops);
    }
    let mut big_step = unit_step;
    let mut big_sa = sa0;
    let mut big_sb = sb0;
    let lg = w_lanes.trailing_zeros();
    for _ in 0..lg {
        big_step = curve.double(&big_step, &mut relation_ops);
        big_sa = mr.add(big_sa, big_sa, &mut relation_ops);
        big_sb = mr.add(big_sb, big_sb, &mut relation_ops);
    }
    let steps = vec![big_step; w_lanes];
    let step_alphas = vec![big_sa; w_lanes];
    let step_betas = vec![big_sb; w_lanes];

    let mut lp_map: HashMap<LpKey, usize> = HashMap::new();
    let mut dsu = LpGraphDsu::new();
    let mut rels: Vec<Relation> = Vec::new();
    let mut candidates_tested = 0u64;
    let mut rels_0lp = 0usize;
    let mut rels_deg1_lp = 0usize;
    let mut rels_quad_1lp = 0usize;
    let target_cycles = n_fb + 20;
    let p = curve.p();
    let half = (p - 1) / 2;

    for _round in 0..40_000 {
        if dsu.cycles >= target_cycles {
            break;
        }
        let mut batch_uv = Vec::with_capacity(w_lanes);
        let mut batch_lane_idx = Vec::with_capacity(w_lanes);
        for (lane, dv) in lanes.iter().enumerate() {
            if !dv.is_identity() {
                batch_uv.push(curve.unpack(dv));
                batch_lane_idx.push(lane);
            }
        }
        candidates_tested += batch_uv.len() as u64;
        let decisions = if let Some(ref ntt) = ntt_opt {
            classify_batch_ntt_rem_tree(
                &tables,
                &fb,
                &fb_tree,
                ntt,
                &batch_uv,
                false,
                &mut relation_ops,
            )
        } else {
            classify_batch_schoolbook_rem_tree(
                &tables,
                &fb,
                &fb_tree,
                &batch_uv,
                false,
                &mut relation_ops,
            )
        };

        for (k, dec) in decisions.into_iter().enumerate() {
            let lane = batch_lane_idx[k];
            let (_, ref vj) = batch_uv[k];
            let neg_alpha = mr.neg(alphas[lane], &mut relation_ops);
            let neg_beta = mr.neg(betas[lane], &mut relation_ops);

            match dec {
                RemTreeDecision::Rejected => {}
                RemTreeDecision::SmoothLinear { all_roots, .. } => {
                    let mut fb_map: HashMap<usize, u128> = HashMap::new();
                    let mut lps: Vec<(usize, i8)> = Vec::with_capacity(2);
                    let mut ok = true;
                    for &xr in &all_roots {
                        let yr = vj.eval(xr, &curve.fp, &mut relation_ops);
                        let sgn: i8 = if yr <= half { 1 } else { -1 };
                        let col = fb.x_to_col[xr as usize];
                        if col != u16::MAX {
                            let w = if sgn > 0 { 1 } else { r - 1 };
                            let entry = fb_map.entry(col as usize).or_insert(0);
                            *entry = mr.add(*entry, w, &mut relation_ops);
                        } else {
                            if lps.len() >= 2 {
                                ok = false;
                                break;
                            }
                            let lp_id = intern_lp(&mut lp_map, LpKey::Deg1(xr as u32));
                            lps.push((lp_id, sgn));
                        }
                    }
                    if !ok {
                        continue;
                    }
                    lps.sort_unstable_by_key(|&(id, _)| id);
                    let mut merged_lps: Vec<(usize, i8)> = Vec::with_capacity(lps.len());
                    for (id, s) in lps {
                        if let Some(last) = merged_lps.last_mut() {
                            if last.0 == id {
                                last.1 += s;
                                if last.1 == 0 {
                                    merged_lps.pop();
                                }
                                continue;
                            }
                        }
                        merged_lps.push((id, s));
                    }
                    let mut fb_vec: Vec<(usize, u128)> =
                        fb_map.into_iter().filter(|&(_, v)| v != 0).collect();
                    fb_vec.sort_unstable_by_key(|&(c, _)| c);
                    if merged_lps.is_empty() {
                        rels_0lp += 1;
                    } else {
                        rels_deg1_lp += 1;
                    }
                    dsu.add_relation_lps(&merged_lps);
                    rels.push(Relation {
                        fb: fb_vec,
                        lps: merged_lps,
                        alpha: neg_alpha,
                        beta: neg_beta,
                    });
                }
                RemTreeDecision::Quad1Lp {
                    fb_roots,
                    quad_u,
                    quad_v_can,
                    quad_sign,
                } => {
                    let mut fb_map: HashMap<usize, u128> = HashMap::new();
                    for &xr in &fb_roots {
                        let yr = vj.eval(xr, &curve.fp, &mut relation_ops);
                        let sgn: i8 = if yr <= half { 1 } else { -1 };
                        let col = fb.x_to_col[xr as usize] as usize;
                        let w = if sgn > 0 { 1 } else { r - 1 };
                        let entry = fb_map.entry(col).or_insert(0);
                        *entry = mr.add(*entry, w, &mut relation_ops);
                    }
                    let mut lps = Vec::new();
                    if quad_sign != 0 {
                        let lp_id = intern_lp(
                            &mut lp_map,
                            LpKey::Quad2 {
                                q0: quad_u[0] as u32,
                                q1: quad_u[1] as u32,
                                vc0: quad_v_can[0] as u32,
                                vc1: quad_v_can[1] as u32,
                            },
                        );
                        lps.push((lp_id, quad_sign));
                    }
                    let mut fb_vec: Vec<(usize, u128)> =
                        fb_map.into_iter().filter(|&(_, v)| v != 0).collect();
                    fb_vec.sort_unstable_by_key(|&(c, _)| c);
                    rels_quad_1lp += 1;
                    dsu.add_relation_lps(&lps);
                    rels.push(Relation {
                        fb: fb_vec,
                        lps,
                        alpha: neg_alpha,
                        beta: neg_beta,
                    });
                }
            }
        }

        curve.add_batch_lanes(&lanes, &steps, &mut next_lanes, &mut relation_ops);
        lanes.copy_from_slice(&next_lanes);
        for lane in 0..w_lanes {
            alphas[lane] = mr.add(alphas[lane], step_alphas[lane], &mut relation_ops);
            betas[lane] = mr.add(betas[lane], step_betas[lane], &mut relation_ops);
        }
    }

    let n_lp = lp_map.len();
    let core = build_bounded_2core(&rels, n_fb, n_lp, true, true, d_cap, &mr, &mut la_ops);
    let d_hat = if use_ntt {
        block_wiedemann_target_ratio_b4(
            &core.rows,
            core.total_cols,
            n_fb,
            n_fb + 1,
            &mr,
            &mut rng,
            &mut la_ops,
        )?
        .0
    } else {
        crate::linalg::wiedemann_target_ratio(
            &core.rows,
            core.total_cols,
            n_fb,
            n_fb + 1,
            &mr,
            &mut rng,
            &mut la_ops,
        )?
    };

    let check = curve.scalar_mul(d1, d_hat, &mut verify_ops);
    if check != *d2 {
        return None;
    }

    let total_ops = setup_ops + relation_ops + la_ops + verify_ops;
    Some(RemTreeSolveResult {
        d_hat,
        verified: true,
        use_ntt,
        batch_size_m: m,
        fb_size: n_fb,
        fb_over_sqrt_r: fb_ratio,
        lp_discovered: n_lp,
        candidates_tested,
        relations_collected: rels.len(),
        rels_0lp,
        rels_deg1_lp,
        rels_quad_1lp,
        core_stats: core,
        setup_ops,
        relation_ops,
        la_ops,
        verify_ops,
        total_ops,
    })
}

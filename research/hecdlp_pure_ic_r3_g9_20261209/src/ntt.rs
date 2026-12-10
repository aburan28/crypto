//! Round-3 Lead R3-L1:
//! Multi-Prime NTT + Newton-Reciprocal Fast Subproduct & Remainder Tree (`O(M log^2 M)`),
//! closing Round 2's schoolbook `O(d^2)` crossover penalty at large batch sizes `M >= 16`
//! and larger factor bases `|B| >= 50..500`.
//!
//! Zero-dependency pure Rust using 2-prime NTT (`P1 = 998244353`, `P2 = 1004535809`) with
//! automatic 3-prime Garner CRT fallback (`P3 = 469762049`) when `min_len * (p-1)^2 >= P1 * P2`.
//! Every NTT butterfly multiply, twiddle advance, inverse scaling, CRT combine, and
//! Newton-reciprocal multiply is charged honestly to `OpCounter` (1 mul = 1 `fmul`).

use crate::field::{Fp, OpCounter};
use crate::jacobian::HypCurve9;
use crate::poly::Poly;
use crate::splitting::{
    classify_candidates_from_fb_remainders, split_polynomial_divisor, BatchClass,
    RemainderTreeOracle, SplitDecomposition, SplitMode,
};
use crate::u256::Rng64;

const NTT_P1: u64 = 998_244_353; // 119 * 2^23 + 1, primitive root = 3
const NTT_P2: u64 = 1_004_535_809; // 479 * 2^21 + 1, primitive root = 3
const NTT_P3: u64 = 469_762_049; // 7 * 2^26 + 1, primitive root = 3
const NTT_G: u64 = 3;

const NTT_MUL_CUTOFF: usize = 64;
const NTT_DIV_CUTOFF: usize = 64;

#[inline]
fn ntt_pow_mod(mut base: u64, mut exp: u64, m: u64, ops: &mut OpCounter) -> u64 {
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = ((acc as u128 * base as u128) % m as u128) as u64;
            ops.fmul += 1;
        }
        exp >>= 1;
        if exp > 0 {
            base = ((base as u128 * base as u128) % m as u128) as u64;
            ops.fmul += 1;
        }
    }
    acc
}

#[inline]
fn ntt_inv_mod(a: u64, m: u64, ops: &mut OpCounter) -> u64 {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    ops.finv += 1;
    if t < 0 {
        t += m as i128;
    }
    t as u64
}

/// In-place iterative Cooley-Tukey radix-2 NTT modulo `m`, charging every butterfly & twiddle op!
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
    let mut roots = Vec::with_capacity(n / 2);
    while len <= n {
        let half = len >> 1;
        let mut wlen = ntt_pow_mod(NTT_G, (m - 1) / (len as u64), m, ops);
        if invert {
            wlen = ntt_inv_mod(wlen, m, ops);
        }
        // Build level twiddle table once (`half - 1` muls instead of `(n/2)` muls per level!).
        roots.clear();
        roots.push(1u64);
        let mut cur_w = 1u64;
        for _ in 1..half {
            cur_w = ((cur_w as u128 * wlen as u128) % m as u128) as u64;
            ops.fmul += 1;
            roots.push(cur_w);
        }

        let mut i = 0usize;
        while i < n {
            for k in 0..half {
                let u = a[i + k];
                let w = roots[k];
                let v = if k == 0 {
                    a[i + k + half]
                } else {
                    ops.fmul += 1;
                    ((a[i + k + half] as u128 * w as u128) % m as u128) as u64
                };
                let s = u + v;
                a[i + k] = if s >= m { s - m } else { s };
                a[i + k + half] = if u >= v { u - v } else { u + m - v };
                ops.fadd += 2;
            }
            i += len;
        }
        len <<= 1;
    }

    if invert {
        let inv_n = ntt_inv_mod(n as u64, m, ops);
        for slot in a.iter_mut() {
            *slot = ((*slot as u128 * inv_n as u128) % m as u128) as u64;
            ops.fmul += 1;
        }
    }
}

fn convolve_mod_ntt_prime(a: &[u64], b: &[u64], n: usize, m: u64, ops: &mut OpCounter) -> Vec<u64> {
    let mut fa = vec![0u64; n];
    let mut fb = vec![0u64; n];
    for (dst, &v) in fa.iter_mut().zip(a.iter()) {
        *dst = v % m;
    }
    for (dst, &v) in fb.iter_mut().zip(b.iter()) {
        *dst = v % m;
    }
    ntt_inplace(&mut fa, false, m, ops);
    ntt_inplace(&mut fb, false, m, ops);
    for i in 0..n {
        fa[i] = ((fa[i] as u128 * fb[i] as u128) % m as u128) as u64;
        ops.fmul += 1;
    }
    ntt_inplace(&mut fa, true, m, ops);
    fa
}

/// Fast hybrid polynomial multiplication over `F_p[x]`:
/// schoolbook for `min(len_a, len_b) < NTT_MUL_CUTOFF`, else 1-prime NTT (when `max_conv < P1`),
/// 2-prime CRT NTT (when `max_conv < P1 * P2`), or 3-prime Garner CRT NTT (`P1 * P2 * P3 ~ 4.7e26`)!
pub fn poly_mul_ntt(a: &Poly, b: &Poly, fp: &Fp, ops: &mut OpCounter) -> Poly {
    if a.is_zero() || b.is_zero() {
        return Poly::zero(fp.p);
    }
    if a.c.len().min(b.c.len()) < NTT_MUL_CUTOFF {
        return a.mul(b, fp, ops);
    }
    let out_len = a.c.len() + b.c.len() - 1;
    let n = out_len.next_power_of_two();
    let p = fp.p;

    let min_len = a.c.len().min(b.c.len()) as u128;
    let max_coeff = (p - 1) as u128;
    let max_conv = min_len.saturating_mul(max_coeff).saturating_mul(max_coeff);

    let c1 = convolve_mod_ntt_prime(&a.c, &b.c, n, NTT_P1, ops);
    if max_conv < NTT_P1 as u128 {
        let mut out = Vec::with_capacity(out_len);
        for &v in c1.iter().take(out_len) {
            out.push(v % p);
        }
        return Poly::from_vec(out, p);
    }

    let prod12 = (NTT_P1 as u128) * (NTT_P2 as u128);
    let c2 = convolve_mod_ntt_prime(&a.c, &b.c, n, NTT_P2, ops);
    let inv_p1_mod_p2 = ntt_inv_mod(NTT_P1 % NTT_P2, NTT_P2, ops);
    let mut out = vec![0u64; out_len];

    if max_conv < prod12 {
        let p1_mod_p = NTT_P1 % p;
        for i in 0..out_len {
            let r1 = c1[i];
            let r2 = c2[i];
            let diff = if r2 >= r1 % NTT_P2 {
                r2 - (r1 % NTT_P2)
            } else {
                r2 + NTT_P2 - (r1 % NTT_P2)
            };
            let k = ((diff as u128 * inv_p1_mod_p2 as u128) % NTT_P2 as u128) as u64;
            let val = ((r1 as u128 + (k as u128) * (p1_mod_p as u128)) % p as u128) as u64;
            ops.fmul += 2;
            ops.fadd += 2;
            out[i] = val;
        }
    } else {
        // 3-prime Garner CRT for large `p` (`P1 * P2 * P3 ~ 4.71 * 10^26`).
        let c3 = convolve_mod_ntt_prime(&a.c, &b.c, n, NTT_P3, ops);
        let p12_mod_p3 = ((NTT_P1 as u128 * NTT_P2 as u128) % NTT_P3 as u128) as u64;
        let inv_p12_mod_p3 = ntt_inv_mod(p12_mod_p3, NTT_P3, ops);
        let p1_mod_p = NTT_P1 % p;
        let p12_mod_p = ((NTT_P1 as u128 * NTT_P2 as u128) % p as u128) as u64;
        for i in 0..out_len {
            let r1 = c1[i];
            let r2 = c2[i];
            let r3 = c3[i];
            let diff2 = if r2 >= r1 % NTT_P2 {
                r2 - (r1 % NTT_P2)
            } else {
                r2 + NTT_P2 - (r1 % NTT_P2)
            };
            let k1 = ((diff2 as u128 * inv_p1_mod_p2 as u128) % NTT_P2 as u128) as u64;
            let x12 = (r1 as u128) + (k1 as u128) * (NTT_P1 as u128);
            let x12_mod_p3 = (x12 % NTT_P3 as u128) as u64;
            let diff3 = if r3 >= x12_mod_p3 {
                r3 - x12_mod_p3
            } else {
                r3 + NTT_P3 - x12_mod_p3
            };
            let k2 = ((diff3 as u128 * inv_p12_mod_p3 as u128) % NTT_P3 as u128) as u64;
            let val_12 = ((r1 as u128) + (k1 as u128) * (p1_mod_p as u128)) % (p as u128);
            let val = ((val_12 + (k2 as u128) * (p12_mod_p as u128)) % (p as u128)) as u64;
            ops.fmul += 4;
            ops.fadd += 4;
            out[i] = val;
        }
    }

    Poly::from_vec(out, p)
}

fn poly_truncate(a: &Poly, k: usize) -> Poly {
    if a.c.len() <= k {
        return a.clone();
    }
    Poly::from_vec(a.c[..k].to_vec(), a.p)
}

fn poly_reverse_len(a: &Poly, len: usize) -> Poly {
    let mut out = vec![0u64; len];
    for (i, slot) in out.iter_mut().enumerate() {
        let src_idx = len - 1 - i;
        *slot = a.coeff(src_idx);
    }
    Poly::from_vec(out, a.p)
}

/// Compute `f(x)^{-1} mod x^m` via quadratic-convergence Newton iteration (requires `f(0) != 0`).
pub fn poly_inv_series_ntt(f: &Poly, m: usize, fp: &Fp, ops: &mut OpCounter) -> Poly {
    assert!(m >= 1 && f.coeff(0) != 0);
    let inv0 = if f.coeff(0) == 1 {
        1
    } else {
        fp.inv(f.coeff(0), ops)
    };
    let mut g = Poly::constant(inv0, fp.p);
    let mut cur_k = 1usize;
    while cur_k < m {
        let next_k = (cur_k * 2).min(m);
        let f_trunc = poly_truncate(f, next_k);
        let fg = poly_truncate(&poly_mul_ntt(&f_trunc, &g, fp, ops), next_k);
        // two_minus_fg = 2 - f*g (mod x^{next_k})
        let mut tm = vec![0u64; next_k];
        tm[0] = fp.sub(2 % fp.p, fg.coeff(0), ops);
        for (i, slot) in tm.iter_mut().enumerate().skip(1) {
            let c = fg.coeff(i);
            if c != 0 {
                *slot = fp.neg(c, ops);
            }
        }
        let two_minus = Poly::from_vec(tm, fp.p);
        g = poly_truncate(&poly_mul_ntt(&g, &two_minus, fp, ops), next_k);
        cur_k = next_k;
    }
    g
}

/// Fast Newton power-series reciprocal division with remainder over `F_p[x]`:
/// computes `(q, r)` with `a = b * q + r` and `deg(r) < deg(b)` in `O(D log D)` ops!
pub fn poly_div_rem_ntt(a: &Poly, b: &Poly, fp: &Fp, ops: &mut OpCounter) -> (Poly, Poly) {
    assert!(!b.is_zero(), "poly_div_rem_ntt: division by zero");
    let da = a.deg();
    let db = b.deg();
    if da < db {
        return (Poly::zero(fp.p), a.clone());
    }
    let m = (da - db + 1) as usize;
    if (db as usize) < NTT_DIV_CUTOFF || m < NTT_DIV_CUTOFF {
        return a.div_rem(b, fp, ops);
    }

    let rev_a = poly_reverse_len(a, (da as usize) + 1);
    let rev_b = poly_reverse_len(b, (db as usize) + 1);
    let inv_rev_b = poly_inv_series_ntt(&rev_b, m, fp, ops);
    let rev_a_trunc = poly_truncate(&rev_a, m);
    let rev_q = poly_truncate(&poly_mul_ntt(&rev_a_trunc, &inv_rev_b, fp, ops), m);
    let q = poly_reverse_len(&rev_q, m);
    let bq = poly_mul_ntt(b, &q, fp, ops);
    let r = a.sub(&bq, fp, ops);
    (q, r)
}

/// Balanced divide-and-conquer product `prod_i polys[i]` using hybrid multi-prime NTT.
pub fn product_tree_root_ntt(polys: &[Poly], fp: &Fp, ops: &mut OpCounter) -> Poly {
    if polys.is_empty() {
        return Poly::one(fp.p);
    }
    if polys.len() == 1 {
        return polys[0].clone();
    }
    let mid = polys.len() / 2;
    let left = product_tree_root_ntt(&polys[..mid], fp, ops);
    let right = product_tree_root_ntt(&polys[mid..], fp, ops);
    poly_mul_ntt(&left, &right, fp, ops)
}

/// Build `P_B(x) = prod_{x_i in B} (x - x_i)` using NTT product tree (cold setup charged to `ops`).
pub fn build_factor_base_product_ntt(xs: &[u64], fp: &Fp, ops: &mut OpCounter) -> Poly {
    let leaves: Vec<Poly> = xs
        .iter()
        .map(|&x| Poly::from_vec(vec![fp.neg(x % fp.p, ops), 1], fp.p))
        .collect();
    product_tree_root_ntt(&leaves, fp, ops)
}

/// Fast `O(M log^2 M)` Bernstein Subproduct & Remainder Tree using Multi-Prime NTT + Newton Reciprocal!
pub struct NttSubproductTree {
    levels: Vec<Vec<Poly>>,
}

impl NttSubproductTree {
    pub fn build(candidates: &[Poly], fp: &Fp, ops: &mut OpCounter) -> Self {
        assert!(!candidates.is_empty());
        let mut levels = Vec::new();
        levels.push(candidates.to_vec());
        while levels.last().unwrap().len() > 1 {
            let prev = levels.last().unwrap();
            let mut next = Vec::with_capacity(prev.len().div_ceil(2));
            let mut i = 0usize;
            while i < prev.len() {
                if i + 1 < prev.len() {
                    next.push(poly_mul_ntt(&prev[i], &prev[i + 1], fp, ops));
                } else {
                    next.push(prev[i].clone());
                }
                i += 2;
            }
            levels.push(next);
        }
        Self { levels }
    }

    pub fn remainders(&self, p_fb: &Poly, fp: &Fp, ops: &mut OpCounter) -> Vec<Poly> {
        let top_idx = self.levels.len() - 1;
        let root_rem = poly_div_rem_ntt(p_fb, &self.levels[top_idx][0], fp, ops).1;
        let mut cur = vec![root_rem];
        for lvl in (0..top_idx).rev() {
            let nodes = &self.levels[lvl];
            let mut next = Vec::with_capacity(nodes.len());
            for (parent_idx, parent_rem) in cur.iter().enumerate() {
                let left_i = 2 * parent_idx;
                let right_i = left_i + 1;
                if right_i < nodes.len() {
                    next.push(poly_div_rem_ntt(parent_rem, &nodes[left_i], fp, ops).1);
                    next.push(poly_div_rem_ntt(parent_rem, &nodes[right_i], fp, ops).1);
                } else {
                    next.push(parent_rem.clone());
                }
            }
            cur = next;
        }
        cur
    }
}

/// **R3-L1**: Multi-Prime NTT + Newton-Reciprocal Batch Factor-Base Smoothness Oracle!
pub struct NttRemainderTreeOracle {
    pub p_fb: Poly,
    pub fb_xs: Vec<u64>,
    pub setup_fpm: u64,
}

impl NttRemainderTreeOracle {
    pub fn build(fb: &[(u64, u64)], fp: &Fp, ops: &mut OpCounter) -> Self {
        let before = *ops;
        let fb_xs: Vec<u64> = fb.iter().map(|&(x, _)| x).collect();
        let p_fb = build_factor_base_product_ntt(&fb_xs, fp, ops);
        let setup_fpm = ops.delta_since(&before).fpm();
        Self {
            p_fb,
            fb_xs,
            setup_fpm,
        }
    }

    pub fn batch_split_candidates(
        &self,
        curve: &HypCurve9,
        candidates: &[(Poly, Poly)],
        allow_full_b2: bool,
        rng: &mut Rng64,
        ops: &mut OpCounter,
    ) -> Vec<(BatchClass, Option<SplitDecomposition>)> {
        if candidates.is_empty() {
            return Vec::new();
        }
        let fp = &curve.fp;
        let us: Vec<Poly> = candidates.iter().map(|(u, _)| u.clone()).collect();
        let tree = NttSubproductTree::build(&us, fp, ops);
        let rems = tree.remainders(&self.p_fb, fp, ops);
        classify_candidates_from_fb_remainders(curve, candidates, &rems, allow_full_b2, rng, ops)
    }
}

#[derive(Clone, Debug)]
pub struct NttCrossoverPoint {
    pub p: u64,
    pub fb_size: usize,
    pub batch_m: usize,
    pub total_candidates: usize,
    pub parity_matches: usize,
    pub smooth_hits: usize,
    pub ntt_setup_fpm: u64,
    pub schoolbook_setup_fpm: u64,
    pub ntt_fpm_per_cand: f64,
    pub schoolbook_fpm_per_cand: f64,
    pub frozen_r2_quad2lp_fpm_per_cand: f64,
    pub frozen_r2_b2_fpm_per_cand: f64,
    pub speedup_vs_schoolbook: f64,
    pub speedup_vs_frobenius_b2: f64,
}

/// Direct head-to-head benchmark of `R3-L1-NTT-RemainderTree` vs `Frozen-R2-Schoolbook-RemTree`
/// AND `Frozen-R2-Frobenius-Quad2LP` / `Frozen-R2-EngeGaudry-B2` across `M in {16, 64, 256, 512}`,
/// asserting `100%` per-candidate classification parity!
pub fn benchmark_ntt_vs_schoolbook_crossover(
    curve: &HypCurve9,
    n_candidates: usize,
    batch_sizes: &[usize],
    seed: u64,
) -> Vec<NttCrossoverPoint> {
    let mut rng = Rng64::new(seed ^ 0x4770_0009 ^ curve.fp.p);
    let mut setup_ops = OpCounter::default();
    let fb = curve.factor_base_deg1(&mut setup_ops);

    let mut cands = Vec::with_capacity(n_candidates);
    for _ in 0..n_candidates {
        let d = curve.random_divisor(&mut rng, &mut setup_ops);
        cands.push((d.u, d.v));
    }

    // Frozen Round-2 Frobenius Quad-2LP baseline on identical candidates.
    let mut ops_q2 = OpCounter::default();
    let mut rng_q2 = Rng64::new(seed ^ 0x1111);
    for (u, v) in &cands {
        let _ = split_polynomial_divisor(curve, u, v, SplitMode::Quad2Lp, &mut rng_q2, &mut ops_q2);
    }
    let frob_q2_per_cand = (ops_q2.fpm() as f64) / (n_candidates as f64);

    // Frozen Round-2 Frobenius Enge-Gaudry B=2 baseline on identical candidates.
    let mut ops_b2 = OpCounter::default();
    let mut rng_b2 = Rng64::new(seed ^ 0x2222);
    for (u, v) in &cands {
        let _ = split_polynomial_divisor(
            curve,
            u,
            v,
            SplitMode::EngeGaudryB2,
            &mut rng_b2,
            &mut ops_b2,
        );
    }
    let frob_b2_per_cand = (ops_b2.fpm() as f64) / (n_candidates as f64);

    let mut out = Vec::with_capacity(batch_sizes.len());
    for &batch_m in batch_sizes {
        let mut ops_ntt = OpCounter::default();
        let ntt_oracle = NttRemainderTreeOracle::build(&fb, &curve.fp, &mut ops_ntt);
        let mut rng_ntt = Rng64::new(seed ^ (batch_m as u64));
        let mut ntt_classes = Vec::with_capacity(n_candidates);
        let mut smooth_hits = 0usize;
        for chunk in cands.chunks(batch_m) {
            let res =
                ntt_oracle.batch_split_candidates(curve, chunk, true, &mut rng_ntt, &mut ops_ntt);
            for (cls, dec) in res {
                ntt_classes.push(cls);
                if dec.is_some() {
                    smooth_hits += 1;
                }
            }
        }

        let mut ops_sb = OpCounter::default();
        let sb_oracle = RemainderTreeOracle::build(&fb, &curve.fp, &mut ops_sb);
        let mut rng_sb = Rng64::new(seed ^ (batch_m as u64));
        let mut sb_classes = Vec::with_capacity(n_candidates);
        for chunk in cands.chunks(batch_m) {
            let res =
                sb_oracle.batch_split_candidates(curve, chunk, true, &mut rng_sb, &mut ops_sb);
            for (cls, _) in res {
                sb_classes.push(cls);
            }
        }

        let parity_matches = ntt_classes
            .iter()
            .zip(sb_classes.iter())
            .filter(|(a, b)| a == b)
            .count();
        assert_eq!(
            parity_matches, n_candidates,
            "R3-L1 NTT RemainderTree must achieve 100% classification parity with schoolbook!"
        );

        let ntt_per_cand = (ops_ntt.fpm() as f64) / (n_candidates as f64);
        let sb_per_cand = (ops_sb.fpm() as f64) / (n_candidates as f64);

        out.push(NttCrossoverPoint {
            p: curve.fp.p,
            fb_size: fb.len(),
            batch_m,
            total_candidates: n_candidates,
            parity_matches,
            smooth_hits,
            ntt_setup_fpm: ntt_oracle.setup_fpm,
            schoolbook_setup_fpm: sb_oracle.setup_fpm,
            ntt_fpm_per_cand: ntt_per_cand,
            schoolbook_fpm_per_cand: sb_per_cand,
            frozen_r2_quad2lp_fpm_per_cand: frob_q2_per_cand,
            frozen_r2_b2_fpm_per_cand: frob_b2_per_cand,
            speedup_vs_schoolbook: sb_per_cand / ntt_per_cand.max(1e-9),
            speedup_vs_frobenius_b2: frob_b2_per_cand / ntt_per_cand.max(1e-9),
        });
    }
    out
}

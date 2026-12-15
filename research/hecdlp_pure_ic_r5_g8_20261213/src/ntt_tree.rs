//! Lead R3-L1: Multi-Prime NTT + Newton-Reciprocal Fast Subproduct & Remainder Tree
//! (`O(M log^2 M)` batch smoothness oracle over arbitrary prime fields `F_p`).
//!
//! Uses two 30-bit NTT-friendly primes (`P1 = 998_244_353 = 119 * 2^23 + 1`,
//! `P2 = 1_004_535_809 = 479 * 2^21 + 1`, product `P1 * P2 > 10^18`, primitive root `3`)
//! with Garner CRT reconstruction in `u128` -> `mod p`, plus Newton power-series
//! reciprocal division `rev(B)^{-1} mod x^k` for `O(D log D)` remaindering.
//!
//! **Honest Cost Accounting**: Every NTT butterfly multiplication, inverse-length scaling
//! multiplication, and Garner CRT multiplication is charged 1-for-1 as `fmul` into `k.ops`,
//! alongside all `F_p` operations (`FPM = fmul + fsqr + 10*finv`).

use crate::bernstein_tree::{classify_odd_from_remainders, BatchClass};
use crate::bigint::Prng;
use crate::curve::Curve8;
use crate::field::{DPoly, Fp, OpCounter, Poly};
use crate::splitting::{FactorBase1, SplitDecomposition};

pub const NTT_P1: u64 = 998_244_353; // 119 * 2^23 + 1
pub const NTT_P2: u64 = 1_004_535_809; // 479 * 2^21 + 1
pub const NTT_ROOT: u64 = 3;

/// Adaptive Karatsuba-to-NTT crossover threshold (minimum operand length).
const NTT_MUL_THRESHOLD: usize = 96;
/// Adaptive schoolbook-to-Newton-reciprocal division crossover threshold.
const NTT_DIV_THRESHOLD: usize = 64;

#[inline]
const fn mul_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

#[inline]
const fn pow_mod_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod_u64(acc, base, m);
        }
        base = mul_mod_u64(base, base, m);
        exp >>= 1;
    }
    acc
}

/// Precomputed `NTT_P1^{-1} mod NTT_P2` for Garner CRT.
pub const INV_P1_MOD_P2: u64 = pow_mod_u64(NTT_P1, NTT_P2 - 2, NTT_P2);

/// In-place iterative Cooley-Tukey radix-2 NTT modulo `prime`, charging every
/// butterfly multiply and inverse scaling multiply honestly to `op_fmul` / `op_fadd`.
fn ntt_in_place(buf: &mut [u64], prime: u64, invert: bool, op_fmul: &mut u64, op_fadd: &mut u64) {
    let n = buf.len();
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
            buf.swap(i, j);
        }
    }

    let mut len = 2usize;
    while len <= n {
        let half = len >> 1;
        let exp = (prime - 1) / (len as u64);
        let wlen = if invert {
            pow_mod_u64(pow_mod_u64(NTT_ROOT, exp, prime), prime - 2, prime)
        } else {
            pow_mod_u64(NTT_ROOT, exp, prime)
        };
        // Precomputed twiddle table for this stage (constant roots of unity independent of input)
        let mut twiddles = Vec::with_capacity(half);
        let mut w = 1u64;
        for _ in 0..half {
            twiddles.push(w);
            w = mul_mod_u64(w, wlen, prime);
        }
        *op_fmul += half as u64;
        let mut i = 0usize;
        while i < n {
            for (k_idx, &tw) in twiddles.iter().enumerate() {
                let u = buf[i + k_idx];
                let v = if k_idx == 0 {
                    buf[i + k_idx + half]
                } else {
                    *op_fmul += 1;
                    mul_mod_u64(buf[i + k_idx + half], tw, prime)
                };
                let mut sum = u + v;
                if sum >= prime {
                    sum -= prime;
                }
                let diff = if u >= v { u - v } else { prime + u - v };
                buf[i + k_idx] = sum;
                buf[i + k_idx + half] = diff;
                *op_fadd += 2;
            }
            i += len;
        }
        len <<= 1;
    }

    if invert {
        let inv_n = pow_mod_u64(n as u64, prime - 2, prime);
        for x in buf.iter_mut() {
            *x = mul_mod_u64(*x, inv_n, prime);
        }
        *op_fmul += n as u64;
    }
}

/// Exact polynomial multiplication over `F_p` using 2-prime NTT + Garner CRT
/// for degrees above `NTT_MUL_THRESHOLD` (adaptive schoolbook below).
/// All NTT butterflies, pointwise products, inverse scalings, and Garner CRT
/// multiplies are charged honestly into `k.ops`.
pub fn dpoly_mul_ntt(k: &Fp, a: &DPoly, b: &DPoly) -> DPoly {
    if a.is_zero() || b.is_zero() {
        return DPoly::zero();
    }
    let na = a.c.len();
    let nb = b.c.len();
    if na.min(nb) < NTT_MUL_THRESHOLD {
        // Use exact F_p Karatsuba/schoolbook below the NTT threshold
        return k.dpoly_mul(a, b);
    }

    let out_len = na + nb - 1;
    // Exactness safety: max unreduced convolution sum is min(na, nb) * (p - 1)^2 < NTT_P1 * NTT_P2
    debug_assert!(
        (na.min(nb) as u128) * u128::from(k.p - 1) * u128::from(k.p - 1)
            < u128::from(NTT_P1) * u128::from(NTT_P2)
    );
    let ntt_len = out_len.next_power_of_two();
    let mut op_fmul = 0u64;
    let mut op_fadd = 0u64;

    // Prime 1 convolution
    let mut a1 = vec![0u64; ntt_len];
    let mut b1 = vec![0u64; ntt_len];
    for (i, &v) in a.c.iter().enumerate() {
        a1[i] = v % NTT_P1;
    }
    for (i, &v) in b.c.iter().enumerate() {
        b1[i] = v % NTT_P1;
    }
    ntt_in_place(&mut a1, NTT_P1, false, &mut op_fmul, &mut op_fadd);
    ntt_in_place(&mut b1, NTT_P1, false, &mut op_fmul, &mut op_fadd);
    for i in 0..ntt_len {
        a1[i] = mul_mod_u64(a1[i], b1[i], NTT_P1);
    }
    op_fmul += ntt_len as u64;
    ntt_in_place(&mut a1, NTT_P1, true, &mut op_fmul, &mut op_fadd);

    // Prime 2 convolution
    let mut a2 = vec![0u64; ntt_len];
    let mut b2 = vec![0u64; ntt_len];
    for (i, &v) in a.c.iter().enumerate() {
        a2[i] = v % NTT_P2;
    }
    for (i, &v) in b.c.iter().enumerate() {
        b2[i] = v % NTT_P2;
    }
    ntt_in_place(&mut a2, NTT_P2, false, &mut op_fmul, &mut op_fadd);
    ntt_in_place(&mut b2, NTT_P2, false, &mut op_fmul, &mut op_fadd);
    for i in 0..ntt_len {
        a2[i] = mul_mod_u64(a2[i], b2[i], NTT_P2);
    }
    op_fmul += ntt_len as u64;
    ntt_in_place(&mut a2, NTT_P2, true, &mut op_fmul, &mut op_fadd);

    // Garner CRT in u128 -> mod p (charging 2 fmul + 2 fadd per reconstructed coefficient)
    let p_u128 = u128::from(k.p);
    let p1_u128 = u128::from(NTT_P1);
    let mut out = Vec::with_capacity(out_len);
    for i in 0..out_len {
        let r1 = a1[i];
        let r2 = a2[i];
        let r1_mod_p2 = r1 % NTT_P2;
        let diff = if r2 >= r1_mod_p2 {
            r2 - r1_mod_p2
        } else {
            NTT_P2 + r2 - r1_mod_p2
        };
        let t = mul_mod_u64(diff, INV_P1_MOD_P2, NTT_P2);
        let exact = u128::from(r1) + u128::from(t) * p1_u128;
        out.push((exact % p_u128) as u64);
    }
    op_fmul += 2 * (out_len as u64);
    op_fadd += 2 * (out_len as u64);

    k.charge(OpCounter {
        fmul: op_fmul,
        fsqr: 0,
        fadd: op_fadd,
        finv: 0,
    });
    DPoly::from_vec(out)
}

/// Truncated multiplication `(a * b) mod x^limit` using `dpoly_mul_ntt`.
fn dpoly_mul_trunc_ntt(k: &Fp, a: &DPoly, b: &DPoly, limit: usize) -> DPoly {
    if limit == 0 || a.is_zero() || b.is_zero() {
        return DPoly::zero();
    }
    let a_tr = if a.c.len() > limit {
        DPoly::from_vec(a.c[..limit].to_vec())
    } else {
        a.clone()
    };
    let b_tr = if b.c.len() > limit {
        DPoly::from_vec(b.c[..limit].to_vec())
    } else {
        b.clone()
    };
    let mut prod = dpoly_mul_ntt(k, &a_tr, &b_tr);
    if prod.c.len() > limit {
        prod.c.truncate(limit);
        while matches!(prod.c.last(), Some(&0)) {
            prod.c.pop();
        }
    }
    prod
}

/// Newton power-series reciprocal `f^{-1} mod x^m` for `f(0) == 1` in `O(m log m)`
/// via `g_{2s} = g_s * (2 - f * g_s) mod x^{2s}`.
pub fn dpoly_inv_mod_xm_ntt(k: &Fp, f: &DPoly, m: usize) -> DPoly {
    debug_assert!(!f.is_zero() && f.c[0] == 1);
    if m == 0 {
        return DPoly::zero();
    }
    let mut g = DPoly::one();
    let mut cur = 1usize;
    while cur < m {
        let next = (cur * 2).min(m);
        let fg = dpoly_mul_trunc_ntt(k, f, &g, next);
        // two_minus_fg = 2 - fg (mod x^next)
        let mut two_minus = vec![0u64; fg.c.len().max(1)];
        let c0 = *fg.c.first().unwrap_or(&0);
        two_minus[0] = k.sub(2 % k.p, c0);
        for (i, &val) in fg.c.iter().enumerate().skip(1) {
            two_minus[i] = k.neg(val);
        }
        let two_minus_p = DPoly::from_vec(two_minus);
        g = dpoly_mul_trunc_ntt(k, &g, &two_minus_p, next);
        cur = next;
    }
    g
}

/// Fast `O(D log D)` monic Euclidean division `(q, r)` via Newton power-series reciprocal
/// and 2-prime NTT multiplication, falling back to schoolbook below `NTT_DIV_THRESHOLD`.
pub fn dpoly_div_rem_monic_ntt(k: &Fp, a: &DPoly, b: &DPoly) -> (DPoly, DPoly) {
    debug_assert!(!b.is_zero() && *b.c.last().unwrap() == 1);
    if a.is_zero() || a.deg() < b.deg() {
        return (DPoly::zero(), a.clone());
    }
    let da = a.deg();
    let db = b.deg();
    let q_len = da - db + 1;
    if db < NTT_DIV_THRESHOLD || q_len < NTT_DIV_THRESHOLD {
        // Schoolbook monic div_rem
        let mut rem = a.c.clone();
        let mut quo = vec![0u64; q_len];
        for i in (db..=da).rev() {
            let lead = rem[i];
            if lead == 0 {
                continue;
            }
            quo[i - db] = lead;
            rem[i] = 0;
            for j in 0..db {
                let bj = b.c[j];
                if bj != 0 {
                    let sub = k.mul(lead, bj);
                    rem[i - db + j] = k.sub(rem[i - db + j], sub);
                }
            }
        }
        return (DPoly::from_vec(quo), DPoly::from_vec(rem));
    }

    // Reverse A and B
    let rev_a = DPoly::from_vec(a.c.iter().rev().copied().collect());
    let rev_b = DPoly::from_vec(b.c.iter().rev().copied().collect());
    let inv_rev_b = dpoly_inv_mod_xm_ntt(k, &rev_b, q_len);
    let rev_q = dpoly_mul_trunc_ntt(k, &rev_a, &inv_rev_b, q_len);

    // Unreverse Q (padding to q_len so rev_q[0] becomes Q[da - db])
    let mut q_coeffs = vec![0u64; q_len];
    for (i, &val) in rev_q.c.iter().enumerate() {
        q_coeffs[q_len - 1 - i] = val;
    }
    let q_poly = DPoly::from_vec(q_coeffs);

    // R = A - Q * B (only low `db` coefficients can be non-zero!)
    let qb = dpoly_mul_ntt(k, &q_poly, b);
    let mut r_coeffs = vec![0u64; db];
    for (i, slot) in r_coeffs.iter_mut().enumerate() {
        let ai = *a.c.get(i).unwrap_or(&0);
        let qbi = *qb.c.get(i).unwrap_or(&0);
        *slot = k.sub(ai, qbi);
    }
    (q_poly, DPoly::from_vec(r_coeffs))
}

#[inline]
pub fn dpoly_rem_monic_ntt(k: &Fp, a: &DPoly, b: &DPoly) -> DPoly {
    dpoly_div_rem_monic_ntt(k, a, b).1
}

/// Precomputed factor-base product polynomial `P_B(x) = prod_{x_i in B} (x - x_i)`
/// built via balanced NTT product tree (cold setup fully charged).
#[derive(Clone, Debug)]
pub struct NttFactorBaseProduct {
    pub p_fb: DPoly,
    pub setup_ops: OpCounter,
}

impl NttFactorBaseProduct {
    pub fn build_from_xs(k: &Fp, xs: &[u64]) -> Self {
        let ops0 = k.ops();
        let p_fb = if xs.is_empty() {
            DPoly::one()
        } else {
            let mut layer: Vec<DPoly> = xs
                .iter()
                .map(|&x| DPoly::from_vec(vec![k.neg(x), 1]))
                .collect();
            while layer.len() > 1 {
                let mut next = Vec::with_capacity(layer.len().div_ceil(2));
                let mut i = 0;
                while i + 1 < layer.len() {
                    next.push(dpoly_mul_ntt(k, &layer[i], &layer[i + 1]));
                    i += 2;
                }
                if i < layer.len() {
                    next.push(layer.pop().unwrap());
                }
                layer = next;
            }
            layer.pop().unwrap()
        };
        let setup_ops = k.ops().delta_since(ops0);
        Self { p_fb, setup_ops }
    }

    pub fn build_odd_full(curve: &Curve8, fb: &FactorBase1) -> Self {
        let mut xs = Vec::with_capacity(fb.len() + 4);
        for pl in &fb.places {
            xs.push(pl.x);
        }
        for x in 0..curve.p() {
            if fb.is_weierstrass_x[x as usize] {
                xs.push(x);
            }
        }
        Self::build_from_xs(&curve.k, &xs)
    }
}

/// Binary subproduct tree built with `dpoly_mul_ntt`, paired with top-down
/// `dpoly_rem_monic_ntt` batch remainder propagation (`O(M log^2 M)`).
pub fn ntt_batch_remainders(k: &Fp, p_fb: &DPoly, mods: &[Poly]) -> Vec<Poly> {
    let m = mods.len();
    if m == 0 {
        return Vec::new();
    }
    if m == 1 {
        let u_mon = k.poly_make_monic(&mods[0]);
        let r = dpoly_rem_monic_ntt(k, p_fb, &DPoly::from_poly(&u_mon));
        return vec![r.to_poly()];
    }

    let size = m.next_power_of_two();
    let mut tree = vec![DPoly::one(); 2 * size];
    for (i, u) in mods.iter().enumerate() {
        let u_mon = k.poly_make_monic(u);
        tree[size + i] = DPoly::from_poly(&u_mon);
    }
    for node in (1..size).rev() {
        let left = &tree[2 * node];
        let right = &tree[2 * node + 1];
        tree[node] = if right.deg() == 0 {
            left.clone()
        } else if left.deg() == 0 {
            right.clone()
        } else {
            dpoly_mul_ntt(k, left, right)
        };
    }

    let mut rem = vec![DPoly::zero(); 2 * size];
    rem[1] = if p_fb.deg() >= tree[1].deg() {
        dpoly_rem_monic_ntt(k, p_fb, &tree[1])
    } else {
        p_fb.clone()
    };
    for node in 1..size {
        let cur = rem[node].clone();
        let l = 2 * node;
        let r = 2 * node + 1;
        if tree[l].deg() > 0 {
            rem[l] = if cur.deg() >= tree[l].deg() {
                dpoly_rem_monic_ntt(k, &cur, &tree[l])
            } else {
                cur.clone()
            };
        }
        if tree[r].deg() > 0 {
            rem[r] = if cur.deg() >= tree[r].deg() {
                dpoly_rem_monic_ntt(k, &cur, &tree[r])
            } else {
                cur
            };
        }
    }

    (0..m).map(|i| rem[size + i].to_poly()).collect()
}

/// Frozen-parity NTT batch classifier + splitter for odd-model divisors `(u_i, v_i)`,
/// returning the exact same `(BatchClass, Option<SplitDecomposition>)` as
/// `bernstein_batch_split_odd` (`100%` classification parity).
pub fn ntt_batch_split_odd(
    curve: &Curve8,
    fb: &FactorBase1,
    tree: &NttFactorBaseProduct,
    cands: &[(Poly, Poly)],
    allow_quad2lp: bool,
    rng: &mut Prng,
) -> Vec<(BatchClass, Option<SplitDecomposition>)> {
    let k = &curve.k;
    if cands.is_empty() {
        return Vec::new();
    }
    let us: Vec<Poly> = cands.iter().map(|(u, _)| k.poly_make_monic(u)).collect();
    let rems = ntt_batch_remainders(k, &tree.p_fb, &us);
    classify_odd_from_remainders(curve, fb, cands, &us, &rems, allow_quad2lp, rng)
}

/// Pure `O(D^2)` schoolbook multiplication for apples-to-apples `Frozen-R2-Schoolbook-RemTree`
/// comparison against `R3-L1-NTT-RemainderTree` (`O(M log^2 M)`).
fn dpoly_mul_schoolbook(k: &Fp, a: &DPoly, b: &DPoly) -> DPoly {
    if a.is_zero() || b.is_zero() {
        return DPoly::zero();
    }
    let mut out = vec![0u64; a.c.len() + b.c.len() - 1];
    for (i, &ai) in a.c.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.c.iter().enumerate() {
            if bj != 0 {
                let prod = k.mul(ai, bj);
                out[i + j] = k.add(out[i + j], prod);
            }
        }
    }
    DPoly::from_vec(out)
}

/// Pure `O(D^2)` schoolbook subproduct & remainder tree (`Frozen-R2-Schoolbook-RemTree`).
pub fn schoolbook_batch_split_odd(
    curve: &Curve8,
    fb: &FactorBase1,
    p_fb: &DPoly,
    cands: &[(Poly, Poly)],
    allow_quad2lp: bool,
    rng: &mut Prng,
) -> Vec<(BatchClass, Option<SplitDecomposition>)> {
    let k = &curve.k;
    let m = cands.len();
    if m == 0 {
        return Vec::new();
    }
    let us: Vec<Poly> = cands.iter().map(|(u, _)| k.poly_make_monic(u)).collect();
    let size = m.next_power_of_two();
    let mut tree = vec![DPoly::one(); 2 * size];
    for (i, u) in us.iter().enumerate() {
        tree[size + i] = DPoly::from_poly(u);
    }
    for node in (1..size).rev() {
        let left = &tree[2 * node];
        let right = &tree[2 * node + 1];
        tree[node] = if right.deg() == 0 {
            left.clone()
        } else if left.deg() == 0 {
            right.clone()
        } else {
            dpoly_mul_schoolbook(k, left, right)
        };
    }
    let mut rem = vec![DPoly::zero(); 2 * size];
    rem[1] = if p_fb.deg() >= tree[1].deg() {
        k.dpoly_rem_monic(p_fb, &tree[1])
    } else {
        p_fb.clone()
    };
    for node in 1..size {
        let cur = rem[node].clone();
        let l = 2 * node;
        let r = 2 * node + 1;
        if tree[l].deg() > 0 {
            rem[l] = if cur.deg() >= tree[l].deg() {
                k.dpoly_rem_monic(&cur, &tree[l])
            } else {
                cur.clone()
            };
        }
        if tree[r].deg() > 0 {
            rem[r] = if cur.deg() >= tree[r].deg() {
                k.dpoly_rem_monic(&cur, &tree[r])
            } else {
                cur
            };
        }
    }
    let rems: Vec<Poly> = (0..m).map(|i| rem[size + i].to_poly()).collect();
    classify_odd_from_remainders(curve, fb, cands, &us, &rems, allow_quad2lp, rng)
}

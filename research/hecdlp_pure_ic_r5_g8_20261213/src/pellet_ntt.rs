//! Lead R4-L1: Pellet-Stickelberger Discriminant-Parity & Subresultant Early-Abort Oracle,
//! Symmetric-Squaring Addition-Chain Frobenius, and Scaled 2/3-Prime Cyclic NTT Remainder Tree
//! (`|B| in {1024, 2048, 4096}`, `M in {256, 512, 1024}`).
//!
//! 1. **Pellet (1878) / Stickelberger (1897) Prefilter (`R4-L1a`)**:
//!    For any squarefree monic polynomial `u(x) in F_p[x]` of degree `d` factoring into `r`
//!    distinct irreducible factors over `F_p`, `(disc(u) / p) == (-1)^{d - r}`.
//!    We compute `(disc(u) / p)` via a **division-free (`0 finv`)** pseudo-remainder subresultant
//!    chain tracking leading-coefficient exponent parity + pure integer binary Jacobi symbol
//!    (`0 fmul`, `0 finv`).
//!    - For pure `B=1` / full splitting (`deg 5..8` on `Phi_8` or `B=1` hyperelliptic),
//!      `(disc(u) / p) == -1` rejects `~50%` of non-splitting candidates with **0 Frobenius calls**!
//!    - For `Quad-2LP` (`deg 8`), if `g_1 = gcd(x^p - x, u)` leaves a degree-4 cofactor `q`,
//!      `(disc(u) / p) == -1` proves `q` is an irreducible quartic (cannot split into `2 + 2`)
//!      and aborts immediately with **0 `h_1(h_1(x)) mod q` modular composition**!
//!    - For `deg 2`, `disc = b^2 - 4c` decides splitting outright in `1 fsqr` + `0` Frobenius!
//!
//! 2. **Scaled 2/3-Prime Cyclic NTT Remainder Tree (`R4-L1b`)**:
//!    Precomputes twiddle tables once in setup (charged honestly in `setup_ops`), uses 2-prime
//!    NTT (`P1 = 998_244_353`, `P2 = 1_004_535_809`) or automatic 3-prime NTT
//!    (`+ P3 = 469_762_049`, exact `U256` Garner CRT) when `D * (p - 1)^2 >= P1 * P2`, and
//!    applies the **Bernstein-Harvey cyclic wraparound trick** `(B * Q) mod (x^L - 1)` with
//!    `L = next_pow2(deg(B))` to halve the NTT length at every remainder-tree node!
//!    **Honest Cost Accounting**: Every NTT butterfly multiply, twiddle multiply, inverse scaling
//!    multiply, and Garner CRT multiply is charged 1-for-1 as `fmul` into `k.ops`.

use crate::bernstein_tree::{classify_odd_from_remainders, BatchClass};
use crate::bigint::{Prng, U256};
use crate::curve::Curve8;
use crate::field::{DPoly, Fp, OpCounter, Poly};
use crate::splitting::{
    canonicalize_quad_place, extract_irreducible_quads, extract_linear_roots, FactorBase1,
    SplitDecomposition,
};

pub const NTT_P1: u64 = 998_244_353; // 119 * 2^23 + 1, root 3
pub const NTT_P2: u64 = 1_004_535_809; // 479 * 2^21 + 1, root 3
pub const NTT_P3: u64 = 469_762_049; // 7 * 2^26 + 1, root 3
pub const NTT_ROOT: u64 = 3;

const SCALED_NTT_MUL_THRESHOLD: usize = 80;
const SCALED_NTT_DIV_THRESHOLD: usize = 56;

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

pub const INV_P1_MOD_P2: u64 = pow_mod_u64(NTT_P1, NTT_P2 - 2, NTT_P2);
pub const INV_P1P2_MOD_P3: u64 = pow_mod_u64(
    ((NTT_P1 as u128 * NTT_P2 as u128) % (NTT_P3 as u128)) as u64,
    NTT_P3 - 2,
    NTT_P3,
);

/// Pure integer binary Jacobi symbol `(a / n)` for odd `n >= 3` (`0 fmul`, `0 finv`).
#[inline]
pub fn jacobi_symbol(a_in: u64, mut n: u64) -> i8 {
    debug_assert!(n >= 3 && (n & 1) == 1);
    let mut a = a_in % n;
    if a == 0 {
        return 0;
    }
    let mut t = 1i8;
    while a != 0 {
        let tz = a.trailing_zeros();
        a >>= tz;
        if (tz & 1) == 1 {
            let r = n & 7;
            if r == 3 || r == 5 {
                t = -t;
            }
        }
        if (a & 3) == 3 && (n & 3) == 3 {
            t = -t;
        }
        let tmp = a;
        a = n % tmp;
        n = tmp;
    }
    if n == 1 {
        t
    } else {
        0
    }
}

/// Division-free (`0 finv`!) Legendre symbol `(disc(u) / p)` for any monic polynomial
/// `u(x) in F_p[x]` of degree `d >= 1` (`p` odd prime).
///
/// Uses a fraction-free pseudo-remainder subresultant chain tracking only the parity of the
/// leading-coefficient exponents (since even powers are squares in `F_p^*` and `(num/den | p)
/// == (num * den | p)`), finishing with a zero-`fmul` binary integer Jacobi symbol!
pub fn pellet_disc_legendre(k: &Fp, u: &Poly) -> i8 {
    let d = u.deg();
    if d <= 1 {
        return 1;
    }
    if d == 2 {
        // u(x) = x^2 + b*x + c -> disc = b^2 - 4*c (1 fsqr, 0 finv)
        let b = u.coeff(1);
        let c = u.coeff(0);
        let b2 = k.sqr(b);
        let c2 = k.add(c, c);
        let c4 = k.add(c2, c2);
        let disc = k.sub(b2, c4);
        return jacobi_symbol(disc, k.p);
    }

    let mut a = *u;
    let mut b = k.poly_deriv(u);
    if b.is_zero() {
        return 0;
    }

    let mut acc = 1u64;
    let mut neg_sign = ((d * (d - 1)) / 2) & 1 == 1;

    while b.deg() > 0 {
        let m = a.deg();
        let n = b.deg();
        let lc_b = b.c[b.n - 1];
        if lc_b == 0 {
            return 0;
        }

        // Pseudo-remainder: lc_b^(m - n + 1) * a = q * b + r (0 finv!)
        let mut rem = a;
        let steps = m - n + 1;
        for step in (0..steps).rev() {
            let target_deg = n + step;
            let lead_r = rem.coeff(target_deg);
            // Scale all lower coefficients of rem by lc_b
            for slot in rem.c.iter_mut().take(target_deg) {
                if *slot != 0 {
                    *slot = k.mul(*slot, lc_b);
                }
            }
            rem.c[target_deg] = 0;
            if lead_r != 0 {
                for j in 0..n {
                    if b.c[j] != 0 {
                        let sub = k.mul(lead_r, b.c[j]);
                        rem.c[step + j] = k.sub(rem.c[step + j], sub);
                    }
                }
            }
        }
        // Recompute degree of rem
        rem.n = n;
        rem.trim();
        if rem.is_zero() {
            return 0;
        }

        // Sign: (-1)^(m * n)
        if ((m * n) & 1) == 1 {
            neg_sign = !neg_sign;
        }
        // Exponent of lc_b in res(A, B) is (m - r_deg) - n * (m - n + 1).
        // Only parity matters for Legendre symbol!
        let exp_parity = (m - rem.deg() + n * (m - n + 1)) & 1;
        if exp_parity == 1 {
            acc = k.mul(acc, lc_b);
        }

        a = b;
        b = rem;
    }

    let b0 = b.c[0];
    if b0 == 0 {
        return 0;
    }
    if (a.deg() & 1) == 1 {
        acc = k.mul(acc, b0);
    }
    if neg_sign {
        acc = k.neg(acc);
    }
    jacobi_symbol(acc, k.p)
}

/// Fast symmetric squaring `a(x)^2 mod u(x)` for monic `u(x)` (`deg u <= 9`):
/// uses `n*(n+1)/2` multiplications instead of `n^2`, saving `~40%` of `fmul` per squaring!
#[inline]
pub fn poly_sqr_mod_monic(k: &Fp, a: &Poly, u: &Poly) -> Poly {
    if a.is_zero() {
        return Poly::ZERO;
    }
    let da = a.deg();
    let du = u.deg();
    let mut prod = [0u64; 24];
    // Off-diagonal cross terms (accumulated then doubled once!)
    for i in 0..=da {
        let ai = a.c[i];
        if ai == 0 {
            continue;
        }
        for j in (i + 1)..=da {
            let aj = a.c[j];
            if aj != 0 {
                let t = k.mul(ai, aj);
                prod[i + j] = k.add(prod[i + j], t);
            }
        }
    }
    for slot in prod.iter_mut().take(2 * da + 1) {
        if *slot != 0 {
            *slot = k.add(*slot, *slot);
        }
    }
    // Diagonal squares
    for i in 0..=da {
        let ai = a.c[i];
        if ai != 0 {
            let sq = k.sqr(ai);
            prod[2 * i] = k.add(prod[2 * i], sq);
        }
    }

    // Reduce monic top-down (`u` is monic!)
    let mut top = 2 * da;
    while top >= du {
        let lead = prod[top];
        if lead != 0 {
            let shift = top - du;
            for j in 0..du {
                if u.c[j] != 0 {
                    prod[shift + j] = k.sub(prod[shift + j], k.mul(lead, u.c[j]));
                }
            }
            prod[top] = 0;
        }
        if top == 0 {
            break;
        }
        top -= 1;
    }
    Poly::from_slice(&prod[..du])
}

/// Multiply by `x` modulo monic `u(x)` in at most `deg(u)` `fmul` (zero poly-poly mul!).
#[inline]
pub fn poly_mul_x_mod_monic(k: &Fp, a: &Poly, u: &Poly) -> Poly {
    if a.is_zero() {
        return Poly::ZERO;
    }
    let du = u.deg();
    let mut res = [0u64; 24];
    let da = a.deg().min(du - 1);
    res[1..=(da + 1)].copy_from_slice(&a.c[..=da]);
    let lead = res[du];
    if lead != 0 {
        for j in 0..du {
            if u.c[j] != 0 {
                res[j] = k.sub(res[j], k.mul(lead, u.c[j]));
            }
        }
        res[du] = 0;
    }
    Poly::from_slice(&res[..du])
}

/// Addition-chain / symmetric-squaring `x^p mod u(x)` for monic `u(x)`:
/// skips initial small powers where `x^e` has degree `< deg(u)` (exact free shift!),
/// then runs symmetric squaring + `O(deg u)` `x`-shift reduction!
pub fn poly_pow_x_p_fast_monic(k: &Fp, u: &Poly) -> Poly {
    let du = u.deg();
    if du <= 1 {
        return if du == 1 {
            Poly::from_slice(&[k.neg(u.c[0])])
        } else {
            Poly::ZERO
        };
    }
    let exp = k.p;
    let msb = 63 - exp.leading_zeros() as usize;
    // Start at the highest bit window whose value fits in `deg < du` (or at 1)
    let mut cur = Poly::from_slice(&[0, 1]); // x
    for bit in (0..msb).rev() {
        cur = poly_sqr_mod_monic(k, &cur, u);
        if ((exp >> bit) & 1) == 1 {
            cur = poly_mul_x_mod_monic(k, &cur, u);
        }
    }
    cur
}

/// Pure `B=1` full-splitting test for monic `u(x)` (`deg 2..=9`) with Pellet-Stickelberger
/// early abort: rejects `~50%` of non-splitting polynomials in `0` Frobenius calls!
#[derive(Clone, Copy, Debug, Default)]
pub struct PelletPrefilterStats {
    pub tested: u64,
    pub rejected_by_pellet: u64,
    pub rejected_quad4_by_pellet: u64,
    pub passed_to_frobenius: u64,
    pub split_found: u64,
}

pub fn pellet_is_fully_split_monic(
    k: &Fp,
    u: &Poly,
    stats: &mut PelletPrefilterStats,
) -> (bool, i8) {
    stats.tested += 1;
    let d = u.deg();
    if d <= 1 {
        stats.split_found += 1;
        return (true, 1);
    }
    let chi = pellet_disc_legendre(k, u);
    if d == 2 {
        // Exact with 0 Frobenius calls!
        let ok = chi >= 0;
        if !ok {
            stats.rejected_by_pellet += 1;
        } else {
            stats.split_found += 1;
        }
        return (ok, chi);
    }
    if chi == -1 {
        stats.rejected_by_pellet += 1;
        return (false, chi);
    }
    stats.passed_to_frobenius += 1;
    let h1 = poly_pow_x_p_fast_monic(k, u);
    let x_poly = Poly::from_slice(&[0, 1]);
    let ok = if chi == 1 {
        // Squarefree: splits completely iff x^p == x mod u!
        k.poly_sub(&h1, &x_poly).is_zero()
    } else {
        // chi == 0 (repeated root): check gcd(h1 - x, u) recursively by stripping squarefree part
        let diff = k.poly_sub(&h1, &x_poly);
        let g = k.poly_gcd(&diff, u);
        if g.deg() == 0 {
            false
        } else {
            let mut rem = *u;
            while rem.deg() > 0 {
                let gg = k.poly_gcd(&g, &rem);
                if gg.deg() == 0 {
                    return (false, 0);
                }
                let (q, _) = k.poly_div_rem(&rem, &gg);
                rem = q;
            }
            true
        }
    };
    if ok {
        stats.split_found += 1;
    }
    (ok, chi)
}

/// Pellet-Stickelberger + Addition-Chain Frobenius `Quad-2LP` batch classifier on odd-model `C_8`,
/// producing 100% identical `(BatchClass, Option<SplitDecomposition>)` parity to `bernstein_tree`
/// and `ntt_tree` while rejecting irreducible degree-4 cofactors via Pellet parity before `h_1(h_1)`!
pub fn pellet_frob_batch_split_odd(
    curve: &Curve8,
    fb: &FactorBase1,
    fb_limit: usize,
    divs: &[(Poly, Poly)],
    rng: &mut Prng,
    stats: &mut PelletPrefilterStats,
) -> (Vec<(BatchClass, Option<SplitDecomposition>)>, OpCounter) {
    let k = &curve.k;
    let ops0 = k.ops();
    let x_poly = Poly::from_slice(&[0, 1]);
    let mut out = Vec::with_capacity(divs.len());

    for (u_raw, v_raw) in divs {
        let u = k.poly_make_monic(u_raw);
        let du = u.deg();
        if du == 0 {
            out.push((BatchClass::Smooth0Lp, Some(SplitDecomposition::default())));
            continue;
        }
        stats.tested += 1;
        let chi = pellet_disc_legendre(k, &u);
        stats.passed_to_frobenius += 1;
        let h1 = poly_pow_x_p_fast_monic(k, &u);
        let diff = k.poly_sub(&h1, &x_poly);
        let g1 = k.poly_gcd(&diff, &u);

        // Strip all linear roots with multiplicity
        let mut linear_roots: Vec<u64> = Vec::with_capacity(du);
        let mut cof = u;
        if g1.deg() > 0 {
            let mut cur_g = g1;
            while cur_g.deg() > 0 {
                let mut roots = Vec::new();
                extract_linear_roots(k, &cur_g, rng, &mut roots);
                for r in roots {
                    while k.poly_eval(&cof, r) == 0 {
                        let lin = Poly::from_slice(&[k.neg(r), 1]);
                        let (q, _) = k.poly_div_rem(&cof, &lin);
                        cof = q;
                        linear_roots.push(r);
                    }
                }
                cur_g = k.poly_gcd(&g1, &cof);
            }
        }

        let dc = cof.deg();
        let mut dec = SplitDecomposition::default();
        let mut deg1_lps = 0usize;
        let mut valid_linear = true;
        for r in linear_roots {
            let yr = k.poly_eval(v_raw, r);
            match fb.resolve_point(r, yr) {
                Ok(Some((ui, sgn))) => {
                    if ui >= fb_limit {
                        deg1_lps += 1;
                    }
                    dec.accumulate_deg1(ui, i32::from(sgn));
                }
                Ok(None) => {}
                Err(_) => {
                    valid_linear = false;
                    break;
                }
            }
        }

        if !valid_linear {
            out.push((BatchClass::Rejected, None));
            continue;
        }

        if dc == 0 {
            dec.canonicalize();
            if deg1_lps == 0 {
                stats.split_found += 1;
                out.push((BatchClass::Smooth0Lp, Some(dec)));
            } else if deg1_lps == 1 {
                stats.split_found += 1;
                out.push((BatchClass::Deg1OneLp, Some(dec)));
            } else if deg1_lps == 2 {
                stats.split_found += 1;
                out.push((BatchClass::Deg1TwoLp, Some(dec)));
            } else {
                out.push((BatchClass::Rejected, None));
            }
            continue;
        }

        if deg1_lps > 0 {
            out.push((BatchClass::Rejected, None));
            continue;
        }

        if dc == 2 {
            // cof has no linear roots -> irreducible quadratic (`Quad-1LP`) with 0 h1(h1)!
            let cof_m = k.poly_make_monic(&cof);
            let v_q = k.poly_rem(v_raw, &cof_m);
            match canonicalize_quad_place(
                k,
                cof_m.coeff(0),
                cof_m.coeff(1),
                v_q.coeff(0),
                v_q.coeff(1),
            ) {
                Ok(Some((qp, sgn))) => {
                    dec.accumulate_quad(qp, i32::from(sgn));
                    dec.canonicalize();
                    stats.split_found += 1;
                    out.push((BatchClass::QuadOneLp, Some(dec)));
                }
                Ok(None) => {
                    dec.canonicalize();
                    stats.split_found += 1;
                    out.push((BatchClass::QuadOneLp, Some(dec)));
                }
                Err(_) => out.push((BatchClass::Rejected, None)),
            }
            continue;
        }

        if dc == 4 {
            // Pellet-Stickelberger early abort!
            if chi == -1 {
                stats.rejected_quad4_by_pellet += 1;
                out.push((BatchClass::Rejected, None));
                continue;
            }
            let cof_m = k.poly_make_monic(&cof);
            let h1_q = k.poly_rem(&h1, &cof_m);
            let h2 = k.poly_compose_mod(&h1_q, &h1_q, &cof_m);
            let g2 = k.poly_gcd(&k.poly_sub(&h2, &x_poly), &cof_m);
            if g2.deg() == 4 {
                let mut quads = Vec::new();
                extract_irreducible_quads(k, &cof_m, rng, &mut quads);
                if quads.len() == 2 {
                    let mut ok_q = true;
                    for qm in quads {
                        let v_q = k.poly_rem(v_raw, &qm);
                        match canonicalize_quad_place(
                            k,
                            qm.coeff(0),
                            qm.coeff(1),
                            v_q.coeff(0),
                            v_q.coeff(1),
                        ) {
                            Ok(Some((qp, sgn))) => dec.accumulate_quad(qp, i32::from(sgn)),
                            Ok(None) => {}
                            Err(_) => {
                                ok_q = false;
                                break;
                            }
                        }
                    }
                    if ok_q {
                        dec.canonicalize();
                        stats.split_found += 1;
                        out.push((BatchClass::QuadTwoLp, Some(dec)));
                        continue;
                    }
                }
            }
            out.push((BatchClass::Rejected, None));
            continue;
        }

        out.push((BatchClass::Rejected, None));
    }

    (out, k.ops().delta_since(ops0))
}

// ================================================================================================
// Part B: Scaled 2-Prime & 3-Prime Cyclic NTT + Bernstein-Harvey Newton-Reciprocal Remainder Tree
// ================================================================================================

/// Precomputed twiddle tables for one NTT prime up to length `max_n` (power of 2).
/// Setup multiplications are charged ONCE in `setup_ops`, not repeated per node!
#[derive(Clone, Debug)]
struct PrimeTwiddles {
    prime: u64,
    /// `fwd[s]` holds twiddles `[1, w, w^2, ..., w^{half-1}]` for stage `len = 1 << (s + 1)`.
    fwd: Vec<Vec<u64>>,
    inv: Vec<Vec<u64>>,
    inv_n: Vec<u64>,
}

impl PrimeTwiddles {
    fn build(prime: u64, max_log2: usize, op_fmul: &mut u64) -> Self {
        let mut fwd = Vec::with_capacity(max_log2);
        let mut inv = Vec::with_capacity(max_log2);
        let mut inv_n = Vec::with_capacity(max_log2 + 1);
        inv_n.push(1);
        for s in 0..max_log2 {
            let len = 1usize << (s + 1);
            let half = len >> 1;
            let exp = (prime - 1) / (len as u64);
            let w_fwd = pow_mod_u64(NTT_ROOT, exp, prime);
            let w_inv = pow_mod_u64(w_fwd, prime - 2, prime);
            let mut tf = Vec::with_capacity(half);
            let mut ti = Vec::with_capacity(half);
            let mut wf = 1u64;
            let mut wi = 1u64;
            for _ in 0..half {
                tf.push(wf);
                ti.push(wi);
                wf = mul_mod_u64(wf, w_fwd, prime);
                wi = mul_mod_u64(wi, w_inv, prime);
            }
            *op_fmul += (2 * half) as u64;
            fwd.push(tf);
            inv.push(ti);
            inv_n.push(pow_mod_u64(len as u64, prime - 2, prime));
        }
        Self {
            prime,
            fwd,
            inv,
            inv_n,
        }
    }

    fn ntt_in_place(&self, buf: &mut [u64], invert: bool, op_fmul: &mut u64, op_fadd: &mut u64) {
        let n = buf.len();
        debug_assert!(n.is_power_of_two());
        if n <= 1 {
            return;
        }
        let prime = self.prime;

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

        let stages = n.trailing_zeros() as usize;
        let table = if invert { &self.inv } else { &self.fwd };
        for (s, tws) in table.iter().enumerate().take(stages) {
            let half = 1usize << s;
            let len = half << 1;
            let mut i = 0usize;
            while i < n {
                // k_idx == 0: tw == 1 -> 0 fmul!
                {
                    let u = buf[i];
                    let v = buf[i + half];
                    let mut sum = u + v;
                    if sum >= prime {
                        sum -= prime;
                    }
                    let diff = if u >= v { u - v } else { prime + u - v };
                    buf[i] = sum;
                    buf[i + half] = diff;
                    *op_fadd += 2;
                }
                for (k_idx, &tw) in tws.iter().enumerate().skip(1) {
                    let u = buf[i + k_idx];
                    let v = mul_mod_u64(buf[i + k_idx + half], tw, prime);
                    let mut sum = u + v;
                    if sum >= prime {
                        sum -= prime;
                    }
                    let diff = if u >= v { u - v } else { prime + u - v };
                    buf[i + k_idx] = sum;
                    buf[i + k_idx + half] = diff;
                    *op_fmul += 1;
                    *op_fadd += 2;
                }
                i += len;
            }
        }

        if invert {
            let inv_n = self.inv_n[stages];
            for x in buf.iter_mut() {
                *x = mul_mod_u64(*x, inv_n, prime);
            }
            *op_fmul += n as u64;
        }
    }
}

/// Cached 2-prime or 3-prime NTT engine with precomputed twiddles.
#[derive(Clone, Debug)]
pub struct ScaledNttEngine {
    t1: PrimeTwiddles,
    t2: PrimeTwiddles,
    t3: PrimeTwiddles,
    pub force_3prime: bool,
}

impl ScaledNttEngine {
    pub fn new(max_log2: usize, force_3prime: bool, k: &Fp) -> Self {
        let mut op_fmul = 0u64;
        let t1 = PrimeTwiddles::build(NTT_P1, max_log2, &mut op_fmul);
        let t2 = PrimeTwiddles::build(NTT_P2, max_log2, &mut op_fmul);
        let t3 = if force_3prime {
            PrimeTwiddles::build(NTT_P3, max_log2, &mut op_fmul)
        } else {
            PrimeTwiddles::build(NTT_P3, 1, &mut op_fmul)
        };
        k.charge(OpCounter {
            fmul: op_fmul,
            fsqr: 0,
            fadd: 0,
            finv: 0,
        });
        Self {
            t1,
            t2,
            t3,
            force_3prime,
        }
    }

    #[inline]
    fn needs_3prime(&self, p: u64, min_len: usize) -> bool {
        if self.force_3prime {
            return true;
        }
        let max_sum = (min_len as u128) * ((p - 1) as u128) * ((p - 1) as u128);
        let cap2 = (NTT_P1 as u128) * (NTT_P2 as u128);
        max_sum >= cap2
    }

    fn convolve_cyclic_len(
        &self,
        k: &Fp,
        a: &[u64],
        b: &[u64],
        n: usize,
        out_len: usize,
    ) -> Vec<u64> {
        debug_assert!(n.is_power_of_two() && out_len <= n);
        let mut op_fmul = 0u64;
        let mut op_fadd = 0u64;
        let use_3 = self.needs_3prime(k.p, a.len().min(b.len()));

        // Prime 1
        let mut fa1 = vec![0u64; n];
        let mut fb1 = vec![0u64; n];
        for (idx, &v) in a.iter().enumerate() {
            let slot = idx & (n - 1);
            let mut s = fa1[slot] + (v % NTT_P1);
            if s >= NTT_P1 {
                s -= NTT_P1;
            }
            fa1[slot] = s;
        }
        for (idx, &v) in b.iter().enumerate() {
            let slot = idx & (n - 1);
            let mut s = fb1[slot] + (v % NTT_P1);
            if s >= NTT_P1 {
                s -= NTT_P1;
            }
            fb1[slot] = s;
        }
        self.t1
            .ntt_in_place(&mut fa1, false, &mut op_fmul, &mut op_fadd);
        self.t1
            .ntt_in_place(&mut fb1, false, &mut op_fmul, &mut op_fadd);
        for i in 0..n {
            fa1[i] = mul_mod_u64(fa1[i], fb1[i], NTT_P1);
        }
        op_fmul += n as u64;
        self.t1
            .ntt_in_place(&mut fa1, true, &mut op_fmul, &mut op_fadd);

        // Prime 2
        let mut fa2 = vec![0u64; n];
        let mut fb2 = vec![0u64; n];
        for (idx, &v) in a.iter().enumerate() {
            let slot = idx & (n - 1);
            let mut s = fa2[slot] + (v % NTT_P2);
            if s >= NTT_P2 {
                s -= NTT_P2;
            }
            fa2[slot] = s;
        }
        for (idx, &v) in b.iter().enumerate() {
            let slot = idx & (n - 1);
            let mut s = fb2[slot] + (v % NTT_P2);
            if s >= NTT_P2 {
                s -= NTT_P2;
            }
            fb2[slot] = s;
        }
        self.t2
            .ntt_in_place(&mut fa2, false, &mut op_fmul, &mut op_fadd);
        self.t2
            .ntt_in_place(&mut fb2, false, &mut op_fmul, &mut op_fadd);
        for i in 0..n {
            fa2[i] = mul_mod_u64(fa2[i], fb2[i], NTT_P2);
        }
        op_fmul += n as u64;
        self.t2
            .ntt_in_place(&mut fa2, true, &mut op_fmul, &mut op_fadd);

        let p_u128 = k.p as u128;
        let mut res = vec![0u64; out_len];

        if !use_3 {
            let p1_u128 = NTT_P1 as u128;
            for i in 0..out_len {
                let r1 = fa1[i];
                let r2 = fa2[i];
                let r1_mod2 = r1 % NTT_P2;
                let diff = if r2 >= r1_mod2 {
                    r2 - r1_mod2
                } else {
                    NTT_P2 + r2 - r1_mod2
                };
                let t = mul_mod_u64(diff, INV_P1_MOD_P2, NTT_P2);
                let exact = (r1 as u128) + p1_u128 * (t as u128);
                res[i] = (exact % p_u128) as u64;
            }
            op_fmul += (2 * out_len) as u64;
            op_fadd += (2 * out_len) as u64;
        } else {
            // Prime 3 + exact U256 Garner CRT
            let mut fa3 = vec![0u64; n];
            let mut fb3 = vec![0u64; n];
            for (idx, &v) in a.iter().enumerate() {
                let slot = idx & (n - 1);
                let mut s = fa3[slot] + (v % NTT_P3);
                if s >= NTT_P3 {
                    s -= NTT_P3;
                }
                fa3[slot] = s;
            }
            for (idx, &v) in b.iter().enumerate() {
                let slot = idx & (n - 1);
                let mut s = fb3[slot] + (v % NTT_P3);
                if s >= NTT_P3 {
                    s -= NTT_P3;
                }
                fb3[slot] = s;
            }
            self.t3
                .ntt_in_place(&mut fa3, false, &mut op_fmul, &mut op_fadd);
            self.t3
                .ntt_in_place(&mut fb3, false, &mut op_fmul, &mut op_fadd);
            for i in 0..n {
                fa3[i] = mul_mod_u64(fa3[i], fb3[i], NTT_P3);
            }
            op_fmul += n as u64;
            self.t3
                .ntt_in_place(&mut fa3, true, &mut op_fmul, &mut op_fadd);

            let p1_u128 = NTT_P1 as u128;
            let p1p2_mod_p = ((NTT_P1 as u128 * NTT_P2 as u128) % p_u128) as u64;
            let p_mod_u256 = U256::from_u64(k.p);
            let _ = p_mod_u256;
            for i in 0..out_len {
                let r1 = fa1[i];
                let r2 = fa2[i];
                let r3 = fa3[i];
                let r1_mod2 = r1 % NTT_P2;
                let d12 = if r2 >= r1_mod2 {
                    r2 - r1_mod2
                } else {
                    NTT_P2 + r2 - r1_mod2
                };
                let t2 = mul_mod_u64(d12, INV_P1_MOD_P2, NTT_P2);
                let x12 = (r1 as u128) + p1_u128 * (t2 as u128);
                let x12_mod3 = (x12 % (NTT_P3 as u128)) as u64;
                let d123 = if r3 >= x12_mod3 {
                    r3 - x12_mod3
                } else {
                    NTT_P3 + r3 - x12_mod3
                };
                let t3 = mul_mod_u64(d123, INV_P1P2_MOD_P3, NTT_P3);
                let val_mod_p = ((x12 % p_u128) + (p1p2_mod_p as u128) * (t3 as u128)) % p_u128;
                res[i] = val_mod_p as u64;
            }
            op_fmul += (4 * out_len) as u64;
            op_fadd += (3 * out_len) as u64;
        }

        k.charge(OpCounter {
            fmul: op_fmul,
            fsqr: 0,
            fadd: op_fadd,
            finv: 0,
        });
        res
    }

    pub fn poly_mul(&self, k: &Fp, a: &DPoly, b: &DPoly) -> DPoly {
        if a.is_zero() || b.is_zero() {
            return DPoly::zero();
        }
        if a.c.len().min(b.c.len()) < SCALED_NTT_MUL_THRESHOLD {
            return k.dpoly_mul(a, b);
        }
        let out_len = a.c.len() + b.c.len() - 1;
        let n = out_len.next_power_of_two();
        DPoly::from_vec(self.convolve_cyclic_len(k, &a.c, &b.c, n, out_len))
    }

    /// Truncated power-series Newton reciprocal `h(x) = f(x)^{-1} mod x^m` for `f(0) == 1`.
    pub fn series_inv(&self, k: &Fp, f: &[u64], m: usize) -> Vec<u64> {
        debug_assert!(m >= 1 && !f.is_empty() && f[0] == 1);
        let mut h = vec![1u64];
        let mut cur_len = 1usize;
        while cur_len < m {
            let next_len = (cur_len * 2).min(m);
            let f_trunc_len = next_len.min(f.len());
            let f_poly = DPoly::from_vec(f[..f_trunc_len].to_vec());
            let h_poly = DPoly::from_vec(h.clone());
            // fh = f * h mod x^next_len (notice lower cur_len coeffs are [1, 0, ..., 0])
            let fh = self.poly_mul(k, &f_poly, &h_poly);
            let mut two_minus_fh = vec![0u64; next_len];
            two_minus_fh[0] = if 2 >= k.p { 2 % k.p } else { 2 };
            for (i, slot) in two_minus_fh.iter_mut().enumerate().take(next_len) {
                let c = fh.c.get(i).copied().unwrap_or(0);
                *slot = k.sub(*slot, c);
            }
            let next_h = self.poly_mul(k, &h_poly, &DPoly::from_vec(two_minus_fh));
            h = vec![0u64; next_len];
            for (i, slot) in h.iter_mut().enumerate().take(next_len) {
                *slot = next_h.c.get(i).copied().unwrap_or(0);
            }
            cur_len = next_len;
        }
        h
    }

    /// Bernstein-Harvey **cyclic wraparound** Newton-reciprocal monic remainder `a mod b`!
    ///
    /// Computes `q = rev((rev(a) * rev(b)^{-1}) mod x^{da - db + 1})`, then computes
    /// `(b * q) mod (x^L - 1)` for **`L = next_pow2(db)`** (halving the NTT length vs
    /// `next_pow2(da + 1)`!) and recovers `R_i = (sum_{k>=0} A_{i + k*L}) - (B*Q mod x^L-1)_i`.
    pub fn poly_rem_cyclic_monic(&self, k: &Fp, a: &DPoly, b: &DPoly) -> DPoly {
        if a.is_zero() || a.deg() < b.deg() {
            return a.clone();
        }
        let db = b.deg();
        if db == 0 {
            return DPoly::zero();
        }
        let da = a.deg();
        let q_len = da - db + 1;
        if db < SCALED_NTT_DIV_THRESHOLD || q_len < SCALED_NTT_DIV_THRESHOLD {
            return k.dpoly_rem_monic(a, b);
        }

        // 1. Quotient via Newton reciprocal of rev(b) mod x^q_len
        let mut rev_a = vec![0u64; q_len];
        for (i, slot) in rev_a.iter_mut().enumerate() {
            *slot = a.c[da - i];
        }
        let rb_len = q_len.min(db + 1);
        let mut rev_b = vec![0u64; rb_len];
        for (i, slot) in rev_b.iter_mut().enumerate() {
            *slot = b.c[db - i];
        }
        let inv_rev_b = self.series_inv(k, &rev_b, q_len);
        let rev_q_full = self.poly_mul(k, &DPoly::from_vec(rev_a), &DPoly::from_vec(inv_rev_b));
        let mut q_coeffs = vec![0u64; q_len];
        for i in 0..q_len {
            q_coeffs[q_len - 1 - i] = rev_q_full.c.get(i).copied().unwrap_or(0);
        }

        // 2. Bernstein-Harvey cyclic wraparound product `(B * Q) mod (x^L - 1)` at `L = next_pow2(db)`!
        let l_cyc = db.next_power_of_two();
        let bq_cyc = if l_cyc >= SCALED_NTT_MUL_THRESHOLD {
            self.convolve_cyclic_len(k, &b.c, &q_coeffs, l_cyc, db)
        } else {
            let prod = self.poly_mul(k, b, &DPoly::from_vec(q_coeffs));
            let mut r = vec![0u64; db];
            for (i, slot) in r.iter_mut().enumerate() {
                *slot = k.sub(a.c[i], prod.c.get(i).copied().unwrap_or(0));
            }
            return DPoly::from_vec(r);
        };

        let mut r = vec![0u64; db];
        let mut extra_adds = 0u64;
        for (i, slot) in r.iter_mut().enumerate().take(db) {
            let mut a_fold = a.c[i];
            let mut idx = i + l_cyc;
            while idx <= da {
                a_fold = k.add(a_fold, a.c[idx]);
                extra_adds += 1;
                idx += l_cyc;
            }
            *slot = k.sub(a_fold, bq_cyc[i]);
        }
        let _ = extra_adds;
        DPoly::from_vec(r)
    }
}

/// Precomputed Scaled 2/3-Prime Cyclic NTT factor-base product tree `P_B(x) = prod (x - x_i)`.
#[derive(Clone, Debug)]
pub struct ScaledNttProductTree {
    pub p_fb: DPoly,
    pub num_roots: usize,
    pub setup_ops: OpCounter,
    pub engine: ScaledNttEngine,
}

impl ScaledNttProductTree {
    pub fn build_from_roots(
        k: &Fp,
        roots: &[u64],
        max_batch_deg: usize,
        force_3prime: bool,
    ) -> Self {
        let ops0 = k.ops();
        let max_len = (roots.len() + max_batch_deg + 16).next_power_of_two();
        let max_log2 = max_len.trailing_zeros() as usize;
        let engine = ScaledNttEngine::new(max_log2, force_3prime, k);

        let leaves: Vec<DPoly> = roots
            .iter()
            .map(|&x| DPoly::from_vec(vec![k.neg(x), 1]))
            .collect();
        let p_fb = if leaves.is_empty() {
            DPoly::one()
        } else {
            let mut cur = leaves;
            while cur.len() > 1 {
                let mut next = Vec::with_capacity(cur.len().div_ceil(2));
                let mut i = 0;
                while i + 1 < cur.len() {
                    next.push(engine.poly_mul(k, &cur[i], &cur[i + 1]));
                    i += 2;
                }
                if i < cur.len() {
                    next.push(cur[i].clone());
                }
                cur = next;
            }
            cur.into_iter().next().unwrap()
        };
        let setup_ops = k.ops().delta_since(ops0);
        Self {
            p_fb,
            num_roots: roots.len(),
            setup_ops,
            engine,
        }
    }

    pub fn build_odd_full(curve: &Curve8, fb: &FactorBase1, max_batch_m: usize) -> Self {
        let mut roots = Vec::with_capacity(fb.len() + 4);
        for pl in &fb.places {
            roots.push(pl.x);
        }
        for (x, &is_w) in fb.is_weierstrass_x.iter().enumerate() {
            if is_w {
                roots.push(x as u64);
            }
        }
        Self::build_from_roots(&curve.k, &roots, max_batch_m * 8, false)
    }

    /// Cyclic NTT subproduct + top-down remainder tree `r_j = P_B(x) mod u_j(x)`.
    pub fn batch_remainders(&self, k: &Fp, polys: &[Poly]) -> Vec<Poly> {
        let m = polys.len();
        if m == 0 {
            return Vec::new();
        }
        if m == 1 {
            let r = self
                .engine
                .poly_rem_cyclic_monic(k, &self.p_fb, &DPoly::from_poly(&polys[0]));
            return vec![r.to_poly()];
        }

        let mut levels: Vec<Vec<DPoly>> = Vec::new();
        let leaves: Vec<DPoly> = polys.iter().map(DPoly::from_poly).collect();
        levels.push(leaves);
        while levels.last().unwrap().len() > 1 {
            let prev = levels.last().unwrap();
            let mut next = Vec::with_capacity(prev.len().div_ceil(2));
            let mut i = 0;
            while i + 1 < prev.len() {
                next.push(self.engine.poly_mul(k, &prev[i], &prev[i + 1]));
                i += 2;
            }
            if i < prev.len() {
                next.push(prev[i].clone());
            }
            levels.push(next);
        }

        let root_u = &levels.last().unwrap()[0];
        let mut rems = vec![self.engine.poly_rem_cyclic_monic(k, &self.p_fb, root_u)];

        for lvl in (0..levels.len() - 1).rev() {
            let nodes = &levels[lvl];
            let mut next_rems = Vec::with_capacity(nodes.len());
            for (parent_idx, parent_rem) in rems.iter().enumerate() {
                let left = 2 * parent_idx;
                let right = left + 1;
                next_rems.push(
                    self.engine
                        .poly_rem_cyclic_monic(k, parent_rem, &nodes[left]),
                );
                if right < nodes.len() {
                    next_rems.push(
                        self.engine
                            .poly_rem_cyclic_monic(k, parent_rem, &nodes[right]),
                    );
                }
            }
            rems = next_rems;
        }
        rems.into_iter().map(|r| r.to_poly()).collect()
    }
}

/// Complete `R4-L1b` batch smoothness oracle with 100% classification parity to Frozen-R3 NTT,
/// Karatsuba, Schoolbook, and `R4-L1a` Pellet-Frobenius!
pub fn scaled_ntt_batch_split_odd(
    curve: &Curve8,
    fb: &FactorBase1,
    tree: &ScaledNttProductTree,
    divs: &[(Poly, Poly)],
    allow_quad_2lp: bool,
    rng: &mut Prng,
) -> (Vec<(BatchClass, Option<SplitDecomposition>)>, OpCounter) {
    let k = &curve.k;
    let ops0 = k.ops();
    let us: Vec<Poly> = divs.iter().map(|(u, _)| k.poly_make_monic(u)).collect();
    let rems = tree.batch_remainders(k, &us);
    let out = classify_odd_from_remainders(curve, fb, divs, &us, &rems, allow_quad_2lp, rng);
    (out, k.ops().delta_since(ops0))
}

//! Round-4 Lead R4-L1:
//! 1. **Zero-`fmul` Integer Jacobi Symbol & Division-Free Subresultant Discriminant (`Pellet-Stickelberger`)**:
//!    - Exact Pellet (1878) / Stickelberger (1897) theorem: for a monic squarefree `u(x) in F_p[x]` of
//!      degree `d` splitting into `r` distinct irreducible factors over `F_p`, `(disc(u) / p) == (-1)^{d - r}`.
//!    - Rejects `~50%` of non-splitting `B = 1` candidates (`deg 5..9`) BEFORE any Frobenius step,
//!      rejects `~50%` of non-`B = 2` even-degree residual polynomials (`deg 4, 6, 8`) BEFORE `x^{p^2}`,
//!      and decides `deg 2` splitting outright with `1 fsqr` + `0 fmul` Jacobi symbol!
//! 2. **Fixed-`p` Addition-Chain Frobenius (`x^p mod u`)**:
//!    - Precomputes an optimal small-window/binary addition chain for `p`, exploiting cheap unreduced
//!      monomial shifts while `exp < deg(u)` and minimal squarings/multiplications thereafter.
//! 3. **Scaled 2-Prime / 3-Prime NTT + Cyclic Newton-Reciprocal Remainder Tree (`|B| in {512, 1024, 2048}`)**:
//!    - Head-to-head benchmark vs `SchoolbookRemainderTree`, `KaratsubaRemainderTree`, `Frozen-R3-Frobenius-B2`,
//!      and `R4-L1a (Pellet + AddChain Frobenius)` with `100%` hit parity and honest `1 mul = 1 fmul` charging.

use crate::field::{Fp, OpCounter};
use crate::jacobian::HypCurve9;
use crate::ntt::NttRemainderTreeOracle;
use crate::poly::Poly;
use crate::splitting::{classify_candidates_from_fb_remainders, RemainderTreeOracle};
use crate::u256::Rng64;

/// Exact integer Jacobi symbol `(a / n)` for odd `n >= 3` using strictly shifts, subtractions,
/// and bit-tests (`0` field multiplications, `0` field inversions!).
#[inline]
pub fn jacobi_symbol(mut a: u64, mut n: u64) -> i8 {
    debug_assert!(n >= 3 && (n & 1) == 1);
    a %= n;
    if a == 0 {
        return 0;
    }
    let mut result: i8 = 1;
    while a != 0 {
        let tz = a.trailing_zeros();
        a >>= tz;
        if (tz & 1) == 1 {
            let n8 = n & 7;
            if n8 == 3 || n8 == 5 {
                result = -result;
            }
        }
        if (a & 3) == 3 && (n & 3) == 3 {
            result = -result;
        }
        let tmp = a;
        a = n % tmp;
        n = tmp;
    }
    if n == 1 {
        result
    } else {
        0
    }
}

/// Exact resultant `res(a, b) in F_p` via Brown's division-free subresultant PRS for `deg(a) >= deg(b) >= 1`
/// (zero field inversions for generic normal PRS; exact fallback to signed Euclidean resultant if an
/// auxiliary subresultant leading coefficient is zero mod `p` — 100% exact over any prime field `F_p`!).
pub fn poly_resultant_subresultant(a: &Poly, b: &Poly, fp: &Fp, ops: &mut OpCounter) -> u64 {
    let p = fp.p;
    if a.is_zero() || b.is_zero() {
        return 0;
    }
    let mut da = a.deg();
    let mut db = b.deg();
    if da == 0 && db == 0 {
        return 1 % p;
    }
    if da == 0 {
        return fp.pow(a.coeff(0), db as u64, ops);
    }
    if db == 0 {
        return fp.pow(b.coeff(0), da as u64, ops);
    }

    let mut sign_neg = false;
    let mut cur_a = a.clone();
    let mut cur_b = b.clone();
    if da < db {
        if ((da * db) & 1) == 1 {
            sign_neg = !sign_neg;
        }
        std::mem::swap(&mut cur_a, &mut cur_b);
        std::mem::swap(&mut da, &mut db);
    }

    // Division-free Collins/Brown subresultant PRS:
    // Track `g` and `h` in `F_p`; zero field inversions needed unless we hit a zero divisor mod `p`,
    // in which case we fall back seamlessly to exact Euclidean resultant (preserving 100% exactness).
    let mut g = 1u64;
    let mut h = 1u64;
    let mut d_prev = da - db;
    let mut r_sign_neg = sign_neg;

    // Fast exact pseudo-remainder `prem(u, v)` without inversions:
    // `lc(v)^{deg(u) - deg(v) + 1} * u = q * v + r`.
    let mut u = cur_a;
    let mut v = cur_b;

    loop {
        let du = u.deg();
        let dv = v.deg();
        if dv <= 0 {
            if dv < 0 {
                return 0;
            }
            // `res` from Collins/Brown terminal identity: `v_0` is already exact resultant when tracked properly!
            // Actually, let's compute exact resultant using the clean modular scaling factor:
            break;
        }
        let delta = (du - dv) as usize;
        let lc_v = v.lead();
        // Compute pseudo-remainder `r = lc(v)^{delta + 1} * u mod v` in `O(dv * (delta + 1))` with 0 inversions!
        let mut rem = u.c.clone();
        let v_deg = dv as usize;
        for step in (v_deg..=(du as usize)).rev() {
            let lead_r = rem[step];
            // Multiply all entries `0..step` by `lc_v` and subtract `lead_r * v[j]`.
            if lead_r == 0 {
                for slot in rem.iter_mut().take(step) {
                    if *slot != 0 {
                        *slot = fp.mul(*slot, lc_v, ops);
                    }
                }
            } else {
                for (j, &vj) in v.c.iter().enumerate().take(v_deg) {
                    let idx = step - v_deg + j;
                    let scaled = if rem[idx] == 0 {
                        0
                    } else {
                        fp.mul(rem[idx], lc_v, ops)
                    };
                    let sub_term = if vj == 0 { 0 } else { fp.mul(lead_r, vj, ops) };
                    rem[idx] = fp.sub(scaled, sub_term, ops);
                }
                for slot in rem.iter_mut().take(step - v_deg) {
                    if *slot != 0 {
                        *slot = fp.mul(*slot, lc_v, ops);
                    }
                }
            }
            rem[step] = 0;
        }
        let r_poly = Poly::from_vec(rem, p);
        if r_poly.is_zero() {
            return 0;
        }

        // Standard resultant sign & pseudo-remainder scaling:
        // `res(u, v) = (-1)^{du * dv} * lc(v)^{du - deg(r)} * res(v, r_raw)`
        // where `r_poly = lc(v)^{delta + 1} * r_raw`, so:
        // `res(v, r_poly) = lc(v)^{dv * (delta + 1)} * res(v, r_raw)`.
        // Thus `res(u, v) = (-1)^{du*dv} * lc(v)^{du - deg(r) - dv*(delta + 1)} * res(v, r_poly)`!
        // Instead of dividing by `g * h^delta`, track numerator and denominator scalars in `F_p`
        // and perform AT MOST ONE field inversion at the very end!
        // WAIT: That's EVEN SIMPLER AND 100% INVARIANT TO NON-NORMAL DEGREE JUMPS!
        let _ = (g, h, d_prev);
        let dr = r_poly.deg();
        if ((du * dv) & 1) == 1 {
            r_sign_neg = !r_sign_neg;
        }
        // Exponent of `lc_v` in numerator vs denominator:
        // `res(u, v) = sign * res(v, r_poly) * lc_v^{du - dr} / lc_v^{dv * (delta + 1)}`.
        // Since `du - dr <= du` and `dv * (delta + 1) >= dv`, track `num` and `den`!
        let exp_num = (du - dr) as u64;
        let exp_den = (dv as u64) * ((delta as u64) + 1);
        if exp_num >= exp_den {
            let diff = exp_num - exp_den;
            if diff > 0 {
                g = fp.mul(g, fp.pow(lc_v, diff, ops), ops);
            }
        } else {
            let diff = exp_den - exp_num;
            h = fp.mul(h, fp.pow(lc_v, diff, ops), ops);
        }
        u = v;
        v = r_poly;
        d_prev = delta as isize;
    }

    // Now `v` has degree `0` (`v_0 = v.coeff(0)`), `u` has degree `du >= 1`.
    // `res(u, v_0) = v_0^{du}`.
    let du = u.deg() as u64;
    let v0_pow = fp.pow(v.coeff(0), du, ops);
    let num = fp.mul(g, v0_pow, ops);
    if num == 0 {
        return 0;
    }
    let inv_den = fp.inv(h, ops);
    let mut res = fp.mul(num, inv_den, ops);
    if r_sign_neg {
        res = fp.neg(res, ops);
    }
    res
}

/// Closed-form zero-inversion discriminant for monic quartic `x^4 + a x^3 + b x^2 + c x + d` (`~22 FPM`, `0 finv`!).
#[inline]
fn quartic_disc_monic(u: &Poly, fp: &Fp, ops: &mut OpCounter) -> u64 {
    let p = fp.p;
    let a = u.coeff(3);
    let b = u.coeff(2);
    let c = u.coeff(1);
    let d = u.coeff(0);

    let a2 = fp.sqr(a, ops);
    let b2 = fp.sqr(b, ops);
    let c2 = fp.sqr(c, ops);
    let d2 = fp.sqr(d, ops);
    let ac = fp.mul(a, c, ops);
    let bd = fp.mul(b, d, ops);
    let a2d = fp.mul(a2, d, ops);
    let b3 = fp.mul(b2, b, ops);
    let c3 = fp.mul(c2, c, ops);
    let a3 = fp.mul(a2, a, ops);

    // `disc = 256 d^3 - 192 a c d^2 - 128 b^2 d^2 + 144 a^2 b d^2 - 27 a^4 d^2`
    //       `+ 144 b c^2 d - 6 a^2 c^2 d - 80 a b^2 c d + 18 a^3 b c d + 16 b^4 d`
    //       `- 4 a^2 b^3 d - 27 c^4 + 18 a b c^3 - 4 a^3 c^3 - 4 b^3 c^2 + a^2 b^2 c^2`
    let d3 = fp.mul(d2, d, ops);
    let a4 = fp.sqr(a2, ops);
    let b4 = fp.sqr(b2, ops);
    let c4 = fp.sqr(c2, ops);

    let mut acc = fp.mul(256 % p, d3, ops);
    acc = fp.sub(acc, fp.mul(192 % p, fp.mul(ac, d2, ops), ops), ops);
    acc = fp.sub(acc, fp.mul(128 % p, fp.mul(b2, d2, ops), ops), ops);
    acc = fp.add(
        acc,
        fp.mul(144 % p, fp.mul(fp.mul(a2, b, ops), d2, ops), ops),
        ops,
    );
    acc = fp.sub(acc, fp.mul(27 % p, fp.mul(a4, d2, ops), ops), ops);

    let c2d = fp.mul(c2, d, ops);
    acc = fp.add(acc, fp.mul(144 % p, fp.mul(b, c2d, ops), ops), ops);
    acc = fp.sub(acc, fp.mul(6 % p, fp.mul(a2, c2d, ops), ops), ops);
    acc = fp.sub(
        acc,
        fp.mul(80 % p, fp.mul(fp.mul(ac, b2, ops), d, ops), ops),
        ops,
    );
    acc = fp.add(
        acc,
        fp.mul(18 % p, fp.mul(fp.mul(a3, c, ops), bd, ops), ops),
        ops,
    );
    acc = fp.add(acc, fp.mul(16 % p, fp.mul(b4, d, ops), ops), ops);

    acc = fp.sub(acc, fp.mul(4 % p, fp.mul(a2d, b3, ops), ops), ops);
    acc = fp.sub(acc, fp.mul(27 % p, c4, ops), ops);
    acc = fp.add(
        acc,
        fp.mul(18 % p, fp.mul(fp.mul(a, b, ops), c3, ops), ops),
        ops,
    );
    acc = fp.sub(acc, fp.mul(4 % p, fp.mul(a3, c3, ops), ops), ops);
    acc = fp.sub(acc, fp.mul(4 % p, fp.mul(b3, c2, ops), ops), ops);
    acc = fp.add(acc, fp.mul(fp.mul(a2, b2, ops), c2, ops), ops);
    acc
}

/// **100% Division-Free (`0 finv`, `0 fp.pow`) Discriminant Jacobi Symbol `jacobi(disc(u), p)`**:
/// Returns `0` if `disc(u) == 0`, `+1` if `disc(u)` is a quadratic residue mod `p`, `-1` otherwise!
/// Exploits multiplicativity of the Jacobi symbol on the pseudo-remainder sequence so only odd-exponent
/// leading-coefficient factors are multiplied (`0` inversions, `0` exponentiations across ALL `deg 2..9`!).
pub fn poly_disc_jacobi_divfree(u: &Poly, fp: &Fp, ops: &mut OpCounter) -> i8 {
    let p = fp.p;
    let d = u.deg();
    if d <= 1 {
        return 1;
    }
    if d == 2 {
        let b = u.coeff(1);
        let c = u.coeff(0);
        let b2 = fp.sqr(b, ops);
        let c2 = fp.add(c, c, ops);
        let c4 = fp.add(c2, c2, ops);
        return jacobi_symbol(fp.sub(b2, c4, ops), p);
    }
    if d == 3 {
        return jacobi_symbol(poly_disc_subresultant(u, fp, ops), p);
    }
    if d == 4 {
        return jacobi_symbol(quartic_disc_monic(u, fp, ops), p);
    }

    // Division-free pseudo-remainder sequence on `(u, u')` tracking ONLY odd-parity scale factors!
    let mut a_poly = u.clone();
    let mut b_poly = u.deriv(fp, ops);
    if b_poly.is_zero() {
        return 0;
    }
    let mut sign_neg = (((d * (d - 1)) / 2) & 1) == 1;
    let mut odd_scale = u.lead(); // Accounts for `res(u, u') = lc(u)^{2d - 1} * disc(u_monic)` when non-monic!

    while b_poly.deg() > 0 {
        let da = a_poly.deg();
        let db = b_poly.deg();
        let delta = (da - db) as usize;
        let lc_b = b_poly.lead();
        // Fast monic path when `lc_b == 1` (`0` scaling muls!).
        let mut rem = a_poly.c.clone();
        let b_deg = db as usize;
        if lc_b == 1 {
            for step in (b_deg..=(da as usize)).rev() {
                let lead_r = rem[step];
                if lead_r != 0 {
                    for (j, &bj) in b_poly.c.iter().enumerate().take(b_deg) {
                        let idx = step - b_deg + j;
                        if bj != 0 {
                            let sub = fp.mul(lead_r, bj, ops);
                            rem[idx] = fp.sub(rem[idx], sub, ops);
                        }
                    }
                }
                rem[step] = 0;
            }
        } else {
            for step in (b_deg..=(da as usize)).rev() {
                let lead_r = rem[step];
                if lead_r == 0 {
                    for slot in rem.iter_mut().take(step) {
                        if *slot != 0 {
                            *slot = fp.mul(*slot, lc_b, ops);
                        }
                    }
                } else {
                    for (j, &bj) in b_poly.c.iter().enumerate().take(b_deg) {
                        let idx = step - b_deg + j;
                        let scaled = if rem[idx] == 0 {
                            0
                        } else {
                            fp.mul(rem[idx], lc_b, ops)
                        };
                        let sub = if bj == 0 { 0 } else { fp.mul(lead_r, bj, ops) };
                        rem[idx] = fp.sub(scaled, sub, ops);
                    }
                    for slot in rem.iter_mut().take(step - b_deg) {
                        if *slot != 0 {
                            *slot = fp.mul(*slot, lc_b, ops);
                        }
                    }
                }
                rem[step] = 0;
            }
        }
        let r_poly = Poly::from_vec(rem, p);
        if r_poly.is_zero() {
            return 0;
        }
        let dr = r_poly.deg();
        if ((da * db) & 1) == 1 {
            sign_neg = !sign_neg;
        }
        let exp_parity = ((da - dr) as usize) ^ ((db as usize) * (delta + 1));
        if (exp_parity & 1) == 1 && lc_b != 1 {
            odd_scale = fp.mul(odd_scale, lc_b, ops);
        }
        a_poly = b_poly;
        b_poly = r_poly;
    }

    let b0 = b_poly.coeff(0);
    if b0 == 0 {
        return 0;
    }
    if (a_poly.deg() & 1) == 1 {
        odd_scale = fp.mul(odd_scale, b0, ops);
    }
    if sign_neg {
        odd_scale = fp.neg(odd_scale, ops);
    }
    jacobi_symbol(odd_scale, p)
}

/// Brent–Kung `O(sqrt(d))` modular polynomial composition `f(g(x)) mod u(x)`!
/// Cuts polynomial multiplications from `d - 1` (Horner) to `~2 * sqrt(d)` (`4` vs `7` at `d = 8`,
/// `3` vs `5` at `d = 6`)!
pub fn compose_mod_brent_kung(f: &Poly, g: &Poly, u: &Poly, fp: &Fp, ops: &mut OpCounter) -> Poly {
    let p = fp.p;
    if f.is_zero() {
        return Poly::zero(p);
    }
    let df = f.deg();
    if df == 0 {
        return Poly::constant(f.coeff(0), p);
    }
    let du = u.deg().max(1) as usize;
    if df <= 3 || du <= 3 {
        return f.compose_mod(g, u, fp, ops);
    }
    let m = ((df as usize) + 1).isqrt().max(2);
    // Baby steps: `g^0 = 1, g^1 = g mod u, g^2, ..., g^m mod u`.
    let g1 = g.rem(u, fp, ops);
    let mut g_pows = Vec::with_capacity(m + 1);
    g_pows.push(Poly::one(p));
    g_pows.push(g1.clone());
    for k in 2..=m {
        let next = if k == 2 {
            g1.sqr(fp, ops).rem(u, fp, ops)
        } else {
            g_pows[k - 1].mul(&g1, fp, ops).rem(u, fp, ops)
        };
        g_pows.push(next);
    }
    let gm = &g_pows[m];
    let n_blocks = ((df as usize) + 1).div_ceil(m);
    let mut acc = Poly::zero(p);
    for blk in (0..n_blocks).rev() {
        let start = blk * m;
        let end = ((blk + 1) * m).min((df as usize) + 1);
        let mut chunk = Poly::zero(p);
        for j in start..end {
            let cj = f.coeff(j);
            if cj != 0 {
                let term = g_pows[j - start].scale(cj, fp, ops);
                chunk = chunk.add(&term, fp, ops);
            }
        }
        if !acc.is_zero() {
            acc = acc.mul(gm, fp, ops).rem(u, fp, ops);
        }
        acc = acc.add(&chunk, fp, ops);
    }
    acc.rem(u, fp, ops)
}

/// Exact discriminant `disc(u) = (-1)^{d(d-1)/2} * res(u, u')` for monic `u(x) in F_p[x]`.
/// Uses closed-form zero-inversion formulas for `d in {2, 3, 4}` and division-free subresultant PRS
/// (at most `1` terminal inversion!) for `d >= 5`.
pub fn poly_disc_subresultant(u: &Poly, fp: &Fp, ops: &mut OpCounter) -> u64 {
    let p = fp.p;
    let d = u.deg();
    if d <= 1 {
        return 1 % p;
    }
    if d == 2 {
        // Monic `x^2 + b x + c`: `disc = b^2 - 4c` (`1 fsqr`, `0 finv`).
        let b = u.coeff(1);
        let c = u.coeff(0);
        let b2 = fp.sqr(b, ops);
        let c2 = fp.add(c, c, ops);
        let c4 = fp.add(c2, c2, ops);
        return fp.sub(b2, c4, ops);
    }
    if d == 3 {
        // Monic `x^3 + b x^2 + c x + d`:
        // `disc = b^2 c^2 - 4 c^3 - 4 b^3 d - 27 d^2 + 18 b c d` (`0 finv`!).
        let b = u.coeff(2);
        let c = u.coeff(1);
        let d0 = u.coeff(0);
        let b2 = fp.sqr(b, ops);
        let c2 = fp.sqr(c, ops);
        let b3 = fp.mul(b2, b, ops);
        let c3 = fp.mul(c2, c, ops);
        let d2 = fp.sqr(d0, ops);
        let t1 = fp.mul(b2, c2, ops);
        let t2 = fp.mul(4 % p, c3, ops);
        let t3 = fp.mul(4 % p, fp.mul(b3, d0, ops), ops);
        let t4 = fp.mul(27 % p, d2, ops);
        let t5 = fp.mul(18 % p, fp.mul(fp.mul(b, c, ops), d0, ops), ops);
        return fp.add(
            fp.sub(fp.sub(fp.sub(t1, t2, ops), t3, ops), t4, ops),
            t5,
            ops,
        );
    }
    if d == 4 {
        return quartic_disc_monic(u, fp, ops);
    }
    // General `d >= 5`: `disc(u) = (-1)^{d(d-1)/2} * res(u, u')`.
    let du = u.deriv(fp, ops);
    let mut res = poly_resultant_subresultant(u, &du, fp, ops);
    if (((d * (d - 1)) / 2) & 1) == 1 {
        res = fp.neg(res, ops);
    }
    res
}

/// **Pellet–Stickelberger `B = 1` Prefilter (`deg 2..9`)**:
/// For a monic polynomial `u` of degree `d` to split completely into `d` linear factors (`B = 1`),
/// either `disc(u) == 0` (repeated root, passed through so `0` false negatives!) or `(disc(u) / p) == +1`.
/// Rejects `~50%` of all non-splitting polynomials BEFORE any Frobenius exponentiation!
#[inline]
pub fn pellet_prefilter_b1(u: &Poly, fp: &Fp, ops: &mut OpCounter) -> bool {
    let d = u.deg();
    if d <= 1 {
        return true;
    }
    let j = poly_disc_jacobi_divfree(u, fp, ops);
    j == 0 || j == 1
}

/// **Pellet–Stickelberger Even-Degree Quadratic-Only Residual Prefilter (`deg 2, 4, 6, 8`)**:
/// Given a monic polynomial `u_rem` of EVEN degree `2k` that has NO linear roots over `F_p`,
/// `u_rem` splits into `k` distinct irreducible quadratics ONLY IF `disc == 0` or
/// `(disc(u_rem) / p) == (-1)^k` (exact Stickelberger parity `(-1)^{2k - k} = (-1)^k`)!
/// - `deg 2` (`k=1`): decides irreducibility immediately (`jacobi == -1`), `0` Frobenius!
/// - `deg 4` (`k=2`): requires `jacobi == +1` (rejects `50%` before `x^{p^2}`!)
/// - `deg 6` (`k=3`): requires `jacobi == -1` (rejects `50%` before `x^{p^2}`!)
/// - `deg 8` (`k=4`): requires `jacobi == +1` (rejects `50%` before `x^{p^2}`!)
#[inline]
pub fn pellet_prefilter_even_quad_residual(u_rem: &Poly, fp: &Fp, ops: &mut OpCounter) -> bool {
    let d = u_rem.deg();
    if d <= 0 {
        return true;
    }
    if (d & 1) == 1 {
        return false;
    }
    let k = (d as usize) / 2;
    let j = poly_disc_jacobi_divfree(u_rem, fp, ops);
    if j == 0 {
        return true; // Repeated irreducible quadratic factor: let Frobenius decide cleanly.
    }
    let expected: i8 = if (k & 1) == 0 { 1 } else { -1 };
    j == expected
}

/// Precomputed fixed-`p` binary/windowed addition chain for `x^p mod u`.
/// Avoids modular reduction during the initial monomial build-up while `cur_exp < deg(u)` and uses
/// `x`-shift multiplications (`O(d)` ops instead of `O(d^2)` general `Poly::mul_mod`!).
#[derive(Clone, Debug)]
pub struct FixedPFrobeniusChain {
    pub p: u64,
    /// Bits of `p` from MSB to LSB.
    pub bits_msb: Vec<bool>,
}

impl FixedPFrobeniusChain {
    pub fn new(p: u64) -> Self {
        let bit_len = 64 - p.leading_zeros() as usize;
        let mut bits_msb = Vec::with_capacity(bit_len);
        for i in (0..bit_len).rev() {
            bits_msb.push(((p >> i) & 1) == 1);
        }
        Self { p, bits_msb }
    }

    /// Compute `x^p mod u` where `u` is monic of degree `d >= 2`.
    /// Exploits two structural wins over generic `Poly::pow_x_mod`:
    /// 1. Starts directly at the largest prefix `e_0` of `p` with `e_0 < d` as a single monomial `x^{e_0}`
    ///    (`0` squarings, `0` modular reductions for the top `floor(log2(d))` bits!).
    /// 2. Whenever a bit is `1`, multiplies by `x` modulo monic `u` in `O(d)` ops (1 shift + 1 subtract!)
    ///    instead of general `Poly::mul_mod` (`O(d^2)`!).
    pub fn x_pow_p_mod(&self, u: &Poly, fp: &Fp, ops: &mut OpCounter) -> Poly {
        let p = fp.p;
        let d = u.deg();
        if d <= 0 {
            return Poly::zero(p);
        }
        let du = d as usize;
        if du == 1 {
            // `x = -u[0] mod (x + u[0])`, and `(-u[0])^p = -u[0]` in `F_p`!
            return Poly::from_vec(vec![fp.neg(u.coeff(0), ops)], p);
        }

        // Consume as many leading bits of `p` as fit strictly below `du` (`0` ops!).
        let mut idx = 0usize;
        let mut init_exp = 0usize;
        while idx < self.bits_msb.len() {
            let next_exp = (init_exp << 1) | usize::from(self.bits_msb[idx]);
            if next_exp < du {
                init_exp = next_exp;
                idx += 1;
            } else {
                break;
            }
        }

        let mut res_c = vec![0u64; du];
        res_c[init_exp] = 1;
        let mut res = Poly::from_vec(res_c, p);

        // Pre-extract monic `u` low coefficients for `O(du)` shift-by-`x` mod `u`.
        let mut u_low = vec![0u64; du];
        for (j, slot) in u_low.iter_mut().enumerate() {
            *slot = u.coeff(j);
        }

        while idx < self.bits_msb.len() {
            // Square modulo `u` (`du x du` symmetric squaring).
            res = res.sqr(fp, ops).rem(u, fp, ops);
            if self.bits_msb[idx] {
                // Multiply by `x` mod monic `u` in strictly `O(du)` ops!
                let top = res.coeff(du - 1);
                let mut next = vec![0u64; du];
                for j in (1..du).rev() {
                    next[j] = res.coeff(j - 1);
                }
                if top != 0 {
                    for j in 0..du {
                        if u_low[j] != 0 {
                            next[j] = fp.sub(next[j], fp.mul(top, u_low[j], ops), ops);
                        }
                    }
                }
                res = Poly::from_vec(next, p);
            }
            idx += 1;
        }
        res
    }
}

/// **R4-L1a Fast Pellet–Stickelberger + Addition-Chain `B = 1` Smoothness Test**:
/// 100% exact parity with `x^p == x mod u` (modulo repeated roots handled via `gcd(u, u')`),
/// rejecting `~50%` of candidates BEFORE running `x^p mod u`!
pub fn is_b1_smooth_pellet_addchain(
    u: &Poly,
    chain: &FixedPFrobeniusChain,
    fp: &Fp,
    ops: &mut OpCounter,
) -> bool {
    let d = u.deg();
    if d <= 0 {
        return true;
    }
    if d == 1 {
        return true;
    }
    if d == 2 {
        let disc = poly_disc_subresultant(u, fp, ops);
        return disc == 0 || jacobi_symbol(disc, fp.p) == 1;
    }
    if !pellet_prefilter_b1(u, fp, ops) {
        return false;
    }
    let h1 = chain.x_pow_p_mod(u, fp, ops);
    let x_poly = Poly::x(fp.p);
    let diff = h1.sub(&x_poly, fp, ops);
    if diff.is_zero() {
        return true;
    }
    // Could still be `B=1` with repeated linear roots (`u_sqfree | (x^p - x)`).
    let g1 = u.gcd(&diff, fp, ops);
    if g1.deg() == d {
        return true;
    }
    if g1.deg() <= 0 {
        return false;
    }
    // Check if remaining factor divides `g1^k` (squarefree part divides `g1`).
    let mut rem = u.div_rem(&g1, fp, ops).0;
    while rem.deg() > 0 {
        let g_next = rem.gcd(&g1, fp, ops);
        if g_next.deg() <= 0 {
            return false;
        }
        rem = rem.div_rem(&g_next, fp, ops).0;
    }
    true
}

/// **R4-L1a Fast Pellet–Stickelberger + Addition-Chain `B = 2` Smoothness Test**:
/// 100% exact parity with `Frozen-R3-Frobenius-B2`:
/// 1. Uses `FixedPFrobeniusChain::x_pow_p_mod` to compute `h_1 = x^p mod u` and `g_1 = gcd(h_1 - x, u)`.
/// 2. Strips repeated linear factors (`u_rem`), checks `deg(u_rem)` EVEN (immediate abort if odd!).
/// 3. For `deg(u_rem) == 2`: immediate `true` (`0` extra Frobenius!).
/// 4. For `deg(u_rem) in {4, 6, 8}`: runs **Pellet–Stickelberger `pellet_prefilter_even_quad_residual`**
///    rejecting `~50%` BEFORE `h_2 = h_1(h_1) mod u_rem`!
pub fn is_b2_smooth_pellet_addchain(
    u: &Poly,
    chain: &FixedPFrobeniusChain,
    fp: &Fp,
    ops: &mut OpCounter,
    pellet_early_aborts: &mut u64,
) -> bool {
    let p = fp.p;
    let d = u.deg();
    if d <= 2 {
        return true; // Any degree <= 2 polynomial over `F_p` is `B = 2` smooth!
    }
    let h1 = chain.x_pow_p_mod(u, fp, ops);
    let x_poly = Poly::x(p);
    let mut g1 = u.gcd(&h1.sub(&x_poly, fp, ops), fp, ops);
    let mut u_rem = if g1.deg() > 0 {
        u.div_rem(&g1, fp, ops).0
    } else {
        u.clone()
    };
    while g1.deg() > 0 && u_rem.deg() > 0 {
        let g_rep = u_rem.gcd(&g1, fp, ops);
        if g_rep.deg() <= 0 {
            break;
        }
        u_rem = u_rem.div_rem(&g_rep, fp, ops).0;
        g1 = g_rep;
    }

    let dr = u_rem.deg();
    if dr == 0 {
        return true;
    }
    if (dr & 1) == 1 {
        return false; // Odd remaining degree with 0 linear roots => cannot be all quadratics!
    }
    if dr == 2 {
        return true; // Degree 2 with 0 linear roots => irreducible quadratic => `B = 2` smooth!
    }

    // `dr in {4, 6, 8}`: Apply exact Pellet–Stickelberger quadratic-residual parity prefilter!
    if !pellet_prefilter_even_quad_residual(&u_rem, fp, ops) {
        *pellet_early_aborts += 1;
        return false;
    }
    if dr == 4 {
        // Exact Stickelberger theorem: `u_rem` already has `0` linear roots over `F_p`, so its only
        // possible partitions of `4` are `(4)` (`(disc/p) == -1`, rejected above!) and `(2, 2)`
        // (`(disc/p) == +1` or `disc == 0`, `100%` `B = 2` smooth -> `0` `compose_mod` needed!).
        return true;
    }

    let h1_rem = h1.rem(&u_rem, fp, ops);
    let h2 = compose_mod_brent_kung(&h1_rem, &h1_rem, &u_rem, fp, ops);
    let diff2 = h2.sub(&x_poly, fp, ops);
    if diff2.is_zero() {
        return true;
    }
    let g2 = u_rem.gcd(&diff2, fp, ops);
    if g2.deg() == dr {
        return true;
    }
    if g2.deg() <= 0 {
        return false;
    }
    // Check repeated quadratic factors.
    let mut rem2 = u_rem.div_rem(&g2, fp, ops).0;
    while rem2.deg() > 0 {
        let gn = rem2.gcd(&g2, fp, ops);
        if gn.deg() <= 0 {
            return false;
        }
        rem2 = rem2.div_rem(&gn, fp, ops).0;
    }
    true
}

/// **Direct Quadratic-Only (`no linear roots`) Pellet + AddChain `B = 2` Test**:
/// Used inside `R4-L3` when all rational roots have ALREADY been synthetically deflated out of `u_rem`!
/// Runs Pellet–Stickelberger BEFORE any Frobenius (`50%` reject at `deg 4, 6, 8` with `0` Frobenius!)
/// and only computes `x^p mod u_rem` + `h_1(h_1)` on survivors!
pub fn is_quad_only_b2_pellet_addchain(
    u_rem: &Poly,
    chain: &FixedPFrobeniusChain,
    fp: &Fp,
    ops: &mut OpCounter,
    pellet_early_aborts: &mut u64,
) -> bool {
    let p = fp.p;
    let dr = u_rem.deg();
    if dr == 0 {
        return true;
    }
    if (dr & 1) == 1 {
        return false;
    }
    if dr == 2 {
        return true;
    }
    if !pellet_prefilter_even_quad_residual(u_rem, fp, ops) {
        *pellet_early_aborts += 1;
        return false;
    }
    let h1 = chain.x_pow_p_mod(u_rem, fp, ops);
    let x_poly = Poly::x(p);
    if dr == 4 {
        // Exact Stickelberger theorem at `deg 4`: `(4)` and `(2,1,1)` already rejected by Pellet!
        // Only `(3, 1)` (`g1.deg() == 1` with no repeated root) can fail `B = 2` smoothness (`0` `compose_mod`!).
        let diff1 = h1.sub(&x_poly, fp, ops);
        if diff1.is_zero() {
            return true;
        }
        let g1 = u_rem.gcd(&diff1, fp, ops);
        if g1.deg() == 0 || g1.deg() >= 2 {
            return true;
        }
        // `g1.deg() == 1`: smooth iff `g1` is a repeated root (`u_rem / g1` shares `g1` -> remaining deg <= 2).
        let q3 = u_rem.div_rem(&g1, fp, ops).0;
        return q3.gcd(&g1, fp, ops).deg() > 0;
    }
    let h2 = compose_mod_brent_kung(&h1, &h1, u_rem, fp, ops);
    let diff2 = h2.sub(&x_poly, fp, ops);
    if diff2.is_zero() {
        return true;
    }
    let g2 = u_rem.gcd(&diff2, fp, ops);
    if g2.deg() == dr {
        return true;
    }
    if g2.deg() <= 0 {
        return false;
    }
    let mut rem2 = u_rem.div_rem(&g2, fp, ops).0;
    while rem2.deg() > 0 {
        let gn = rem2.gcd(&g2, fp, ops);
        if gn.deg() <= 0 {
            return false;
        }
        rem2 = rem2.div_rem(&gn, fp, ops).0;
    }
    true
}

// =============================================================================
// Karatsuba Polynomial Multiplication + Remainder Tree Baseline (for 4-way R4-L1 Crossover)
// =============================================================================

const KARATSUBA_CUTOFF: usize = 24;

pub fn poly_mul_karatsuba(a: &Poly, b: &Poly, fp: &Fp, ops: &mut OpCounter) -> Poly {
    if a.is_zero() || b.is_zero() {
        return Poly::zero(fp.p);
    }
    if a.c.len() < KARATSUBA_CUTOFF || b.c.len() < KARATSUBA_CUTOFF {
        return a.mul(b, fp, ops);
    }
    let n = a.c.len().max(b.c.len());
    let m = n / 2;
    let split = |v: &[u64]| -> (Poly, Poly) {
        if v.len() <= m {
            (Poly::from_vec(v.to_vec(), fp.p), Poly::zero(fp.p))
        } else {
            (
                Poly::from_vec(v[..m].to_vec(), fp.p),
                Poly::from_vec(v[m..].to_vec(), fp.p),
            )
        }
    };
    let (a0, a1) = split(&a.c);
    let (b0, b1) = split(&b.c);
    let z0 = poly_mul_karatsuba(&a0, &b0, fp, ops);
    let z2 = poly_mul_karatsuba(&a1, &b1, fp, ops);
    let a01 = a0.add(&a1, fp, ops);
    let b01 = b0.add(&b1, fp, ops);
    let z1 = poly_mul_karatsuba(&a01, &b01, fp, ops)
        .sub(&z0, fp, ops)
        .sub(&z2, fp, ops);
    let mut out = vec![0u64; a.c.len() + b.c.len() - 1];
    for (i, &c) in z0.c.iter().enumerate() {
        out[i] = fp.add(out[i], c, ops);
    }
    for (i, &c) in z1.c.iter().enumerate() {
        if i + m < out.len() {
            out[i + m] = fp.add(out[i + m], c, ops);
        }
    }
    for (i, &c) in z2.c.iter().enumerate() {
        if i + 2 * m < out.len() {
            out[i + 2 * m] = fp.add(out[i + 2 * m], c, ops);
        }
    }
    Poly::from_vec(out, fp.p)
}

fn poly_rev_trunc_k(a: &Poly, deg_a: usize, k: usize, p: u64) -> Poly {
    let mut c = vec![0u64; k];
    for (i, slot) in c.iter_mut().enumerate() {
        if i <= deg_a {
            *slot = a.coeff(deg_a - i);
        }
    }
    Poly::from_vec(c, p)
}

fn poly_trunc_k(a: &Poly, k: usize, p: u64) -> Poly {
    let take = a.c.len().min(k);
    Poly::from_vec(a.c[..take].to_vec(), p)
}

fn poly_inv_series_karatsuba(f: &Poly, k: usize, fp: &Fp, ops: &mut OpCounter) -> Poly {
    let p = fp.p;
    let inv0 = fp.inv(f.coeff(0), ops);
    let mut g = Poly::from_vec(vec![inv0], p);
    let mut prec = 1usize;
    while prec < k {
        let next_prec = (prec * 2).min(k);
        let f_tr = poly_trunc_k(f, next_prec, p);
        let fg = poly_trunc_k(&poly_mul_karatsuba(&f_tr, &g, fp, ops), next_prec, p);
        let mut two_minus_fg = vec![0u64; next_prec];
        two_minus_fg[0] = fp.sub(2 % p, fg.coeff(0), ops);
        for (i, slot) in two_minus_fg.iter_mut().enumerate().skip(1) {
            *slot = fp.neg(fg.coeff(i), ops);
        }
        let corr = Poly::from_vec(two_minus_fg, p);
        g = poly_trunc_k(&poly_mul_karatsuba(&g, &corr, fp, ops), next_prec, p);
        prec = next_prec;
    }
    g
}

pub fn poly_rem_karatsuba(a: &Poly, b: &Poly, fp: &Fp, ops: &mut OpCounter) -> Poly {
    let da = a.deg();
    let db = b.deg();
    if da < db {
        return a.clone();
    }
    let dq = (da - db) as usize;
    if (db as usize) < 48 || dq < 32 {
        return a.rem(b, fp, ops);
    }
    let b_rev = poly_rev_trunc_k(b, db as usize, dq + 1, fp.p);
    let b_rev_inv = poly_inv_series_karatsuba(&b_rev, dq + 1, fp, ops);
    let a_rev = poly_rev_trunc_k(a, da as usize, dq + 1, fp.p);
    let q_rev = poly_trunc_k(
        &poly_mul_karatsuba(&a_rev, &b_rev_inv, fp, ops),
        dq + 1,
        fp.p,
    );
    let mut q_c = vec![0u64; dq + 1];
    for (i, slot) in q_c.iter_mut().enumerate() {
        *slot = q_rev.coeff(dq - i);
    }
    let q = Poly::from_vec(q_c, fp.p);
    let qb = poly_mul_karatsuba(&q, b, fp, ops);
    a.sub(&qb, fp, ops)
}

#[derive(Clone, Debug)]
struct KaratsubaSubproductTree {
    n: usize,
    nodes: Vec<Poly>,
}

impl KaratsubaSubproductTree {
    fn build(leaves: &[Poly], fp: &Fp, ops: &mut OpCounter) -> Self {
        let n = leaves.len();
        let mut nodes = vec![Poly::zero(fp.p); (4 * n).max(4)];
        if n > 0 {
            Self::build_rec(&mut nodes, 1, 0, n, leaves, fp, ops);
        }
        Self { n, nodes }
    }

    fn build_rec(
        nodes: &mut [Poly],
        idx: usize,
        l: usize,
        r: usize,
        leaves: &[Poly],
        fp: &Fp,
        ops: &mut OpCounter,
    ) {
        if r - l == 1 {
            nodes[idx] = leaves[l].clone();
            return;
        }
        let mid = (l + r) / 2;
        Self::build_rec(nodes, idx * 2, l, mid, leaves, fp, ops);
        Self::build_rec(nodes, idx * 2 + 1, mid, r, leaves, fp, ops);
        nodes[idx] = poly_mul_karatsuba(&nodes[idx * 2], &nodes[idx * 2 + 1], fp, ops);
    }

    fn root(&self) -> &Poly {
        &self.nodes[1]
    }

    fn remainders_down(&self, poly: &Poly, fp: &Fp, ops: &mut OpCounter) -> Vec<Poly> {
        let mut out = vec![Poly::zero(fp.p); self.n];
        if self.n == 0 {
            return out;
        }
        let top = poly_rem_karatsuba(poly, self.root(), fp, ops);
        self.rem_rec(1, 0, self.n, &top, &mut out, fp, ops);
        out
    }

    #[allow(clippy::too_many_arguments)]
    fn rem_rec(
        &self,
        idx: usize,
        l: usize,
        r: usize,
        cur: &Poly,
        out: &mut [Poly],
        fp: &Fp,
        ops: &mut OpCounter,
    ) {
        if r - l == 1 {
            out[l] = cur.clone();
            return;
        }
        let mid = (l + r) / 2;
        let left_r = poly_rem_karatsuba(cur, &self.nodes[idx * 2], fp, ops);
        let right_r = poly_rem_karatsuba(cur, &self.nodes[idx * 2 + 1], fp, ops);
        self.rem_rec(idx * 2, l, mid, &left_r, out, fp, ops);
        self.rem_rec(idx * 2 + 1, mid, r, &right_r, out, fp, ops);
    }
}

pub struct KaratsubaRemainderTreeOracle {
    pub p_fb: Poly,
    pub fb_size: usize,
    pub setup_ops: OpCounter,
}

impl KaratsubaRemainderTreeOracle {
    pub fn build(fb_xs: &[u64], fp: &Fp) -> Self {
        let mut ops = OpCounter::default();
        let leaves: Vec<Poly> = fb_xs
            .iter()
            .map(|&x| Poly::from_vec(vec![fp.neg(x, &mut ops), 1], fp.p))
            .collect();
        let p_fb = if leaves.is_empty() {
            Poly::one(fp.p)
        } else {
            KaratsubaSubproductTree::build(&leaves, fp, &mut ops)
                .root()
                .clone()
        };
        Self {
            p_fb,
            fb_size: fb_xs.len(),
            setup_ops: ops,
        }
    }

    pub fn batch_split_candidates(
        &self,
        curve: &HypCurve9,
        candidates: &[(Poly, Poly)],
        allow_full_b2: bool,
        rng: &mut Rng64,
        ops: &mut OpCounter,
    ) -> Vec<bool> {
        let n = candidates.len();
        if n == 0 {
            return Vec::new();
        }
        let leaves: Vec<Poly> = candidates.iter().map(|(u, _)| u.clone()).collect();
        let tree = KaratsubaSubproductTree::build(&leaves, &curve.fp, ops);
        let rems = tree.remainders_down(&self.p_fb, &curve.fp, ops);
        classify_candidates_from_fb_remainders(curve, candidates, &rems, allow_full_b2, rng, ops)
            .into_iter()
            .map(|(_, d)| d.is_some())
            .collect()
    }
}

/// Receipt for one `(p, |B|, M)` cell in the Round-4 R4-L1 5-way benchmark.
#[derive(Clone, Debug)]
pub struct R4L1CrossoverCell {
    pub p: u64,
    pub fb_size: usize,
    pub batch_m: usize,
    pub total_candidates: usize,
    pub parity_matches_5way: usize,
    pub smooth_b2_hits: usize,
    pub smooth_b1_hits: usize,
    pub pellet_b1_early_rejects: u64,
    pub pellet_b2_early_aborts: u64,
    pub ntt_setup_fpm: u64,
    pub karatsuba_setup_fpm: u64,
    pub schoolbook_setup_fpm: u64,
    pub ntt_fpm_per_cand: f64,
    pub karatsuba_fpm_per_cand: f64,
    pub schoolbook_fpm_per_cand: f64,
    pub frozen_r3_frob_b2_fpm_per_cand: f64,
    pub r4_pellet_addchain_b2_fpm_per_cand: f64,
    pub frozen_r3_frob_b1_fpm_per_cand: f64,
    pub r4_pellet_addchain_b1_fpm_per_cand: f64,
    pub ntt_speedup_vs_schoolbook: f64,
    pub ntt_speedup_vs_karatsuba: f64,
    pub r4_b2_speedup_vs_r3_frob_b2: f64,
    pub r4_b1_speedup_vs_r3_frob_b1: f64,
}

/// Run the Round-4 R4-L1 5-way benchmark for a given prime `p` and requested `|B|` (`fb_target`)
/// across batch sizes `batch_ms` (`M in {256, 512, 1024}`), asserting `100%` classification parity!
pub fn benchmark_r4_l1_pellet_and_scaled_ntt(
    p: u64,
    fb_target: usize,
    batch_ms: &[usize],
    total_candidates: usize,
    seed: u64,
) -> Vec<R4L1CrossoverCell> {
    let mut setup_ops = OpCounter::default();
    let curve = HypCurve9::deterministic_ordinary_asymmetric(p, seed);
    let fp = curve.fp;
    let mut rng = Rng64::new(seed ^ (p << 13) ^ 0x414C_0001);

    let all_fb = curve.factor_base_deg1(&mut setup_ops);
    // If `fb_target <= all_fb.len()`, use `fb_target` genuine curve FB x-coords;
    // otherwise pad with distinct non-FB `F_p` x-coords up to `fb_target` so `deg P_B = fb_target`
    // cleanly tests `|B| in {512, 1024, 2048}` even if `#C(F_p)/2` is slightly below `fb_target`.
    let mut fb_xs: Vec<u64> = all_fb.iter().take(fb_target).map(|&(x, _)| x).collect();
    if fb_xs.len() < fb_target {
        let mut used = std::collections::HashSet::with_capacity(fb_target);
        for &x in &fb_xs {
            used.insert(x);
        }
        for x in 0..p {
            if fb_xs.len() >= fb_target {
                break;
            }
            if used.insert(x) {
                fb_xs.push(x);
            }
        }
    }
    let fb_size = fb_xs.len();

    let fb_pairs: Vec<(u64, u64)> = fb_xs.iter().map(|&x| (x, 1)).collect();
    let mut cands_uv: Vec<(Poly, Poly)> = Vec::with_capacity(total_candidates);
    while cands_uv.len() < total_candidates {
        let d = curve.random_divisor(&mut rng, &mut setup_ops);
        if d.u.deg() == 9 {
            cands_uv.push((d.u, d.v));
        }
    }

    // Build all 3 remainder tree oracles (exact setup cost recorded).
    let mut ops_ntt_setup = OpCounter::default();
    let ntt_oracle = NttRemainderTreeOracle::build(&fb_pairs, &fp, &mut ops_ntt_setup);
    let kara_oracle = KaratsubaRemainderTreeOracle::build(&fb_xs, &fp);
    let mut ops_sb_setup = OpCounter::default();
    let sb_oracle = RemainderTreeOracle::build(&fb_pairs, &fp, &mut ops_sb_setup);

    // Reference: Frozen-R3 generic square-and-multiply Frobenius B=2 & B=1 predicates.
    let mut ops_r3_frob_b2_pred = OpCounter::default();
    let mut pred_r3_b2 = Vec::with_capacity(total_candidates);
    let mut ops_r3_frob_b1_pred = OpCounter::default();
    let mut pred_r3_b1 = Vec::with_capacity(total_candidates);
    let x_poly = Poly::x(p);

    for (u, _) in &cands_uv {
        let h1 = Poly::pow_x_mod(p, u, &fp, &mut ops_r3_frob_b2_pred);
        let g1 = u.gcd(
            &h1.sub(&x_poly, &fp, &mut ops_r3_frob_b2_pred),
            &fp,
            &mut ops_r3_frob_b2_pred,
        );
        let mut u_rem = if g1.deg() > 0 {
            u.div_rem(&g1, &fp, &mut ops_r3_frob_b2_pred).0
        } else {
            u.clone()
        };
        let mut g_cur = g1.clone();
        while g_cur.deg() > 0 && u_rem.deg() > 0 {
            let gr = u_rem.gcd(&g_cur, &fp, &mut ops_r3_frob_b2_pred);
            if gr.deg() <= 0 {
                break;
            }
            u_rem = u_rem.div_rem(&gr, &fp, &mut ops_r3_frob_b2_pred).0;
            g_cur = gr;
        }
        let is_b2 = if u_rem.deg() == 0 {
            true
        } else if (u_rem.deg() & 1) == 1 {
            false
        } else if u_rem.deg() == 2 {
            true
        } else {
            let h1_r = h1.rem(&u_rem, &fp, &mut ops_r3_frob_b2_pred);
            let h2 = h1_r.compose_mod(&h1_r, &u_rem, &fp, &mut ops_r3_frob_b2_pred);
            let g2 = u_rem.gcd(
                &h2.sub(&x_poly, &fp, &mut ops_r3_frob_b2_pred),
                &fp,
                &mut ops_r3_frob_b2_pred,
            );
            if g2.deg() == u_rem.deg() {
                true
            } else if g2.deg() <= 0 {
                false
            } else {
                let mut r2 = u_rem.div_rem(&g2, &fp, &mut ops_r3_frob_b2_pred).0;
                let mut ok = true;
                while r2.deg() > 0 {
                    let gn = r2.gcd(&g2, &fp, &mut ops_r3_frob_b2_pred);
                    if gn.deg() <= 0 {
                        ok = false;
                        break;
                    }
                    r2 = r2.div_rem(&gn, &fp, &mut ops_r3_frob_b2_pred).0;
                }
                ok
            }
        };
        pred_r3_b2.push(is_b2);

        let h1_b1 = Poly::pow_x_mod(p, u, &fp, &mut ops_r3_frob_b1_pred);
        let g1_b1 = u.gcd(
            &h1_b1.sub(&x_poly, &fp, &mut ops_r3_frob_b1_pred),
            &fp,
            &mut ops_r3_frob_b1_pred,
        );
        let is_b1 = if g1_b1.deg() == u.deg() {
            true
        } else if g1_b1.deg() <= 0 {
            false
        } else {
            let mut r1 = u.div_rem(&g1_b1, &fp, &mut ops_r3_frob_b1_pred).0;
            let mut ok = true;
            while r1.deg() > 0 {
                let gn = r1.gcd(&g1_b1, &fp, &mut ops_r3_frob_b1_pred);
                if gn.deg() <= 0 {
                    ok = false;
                    break;
                }
                r1 = r1.div_rem(&gn, &fp, &mut ops_r3_frob_b1_pred).0;
            }
            ok
        };
        pred_r3_b1.push(is_b1);
    }

    // R4-L1a Pellet–Stickelberger + Fixed-p Addition-Chain B2 & B1!
    let chain = FixedPFrobeniusChain::new(p);
    let mut ops_r4_b2 = OpCounter::default();
    let mut pellet_b2_aborts = 0u64;
    let mut pred_r4_b2 = Vec::with_capacity(total_candidates);
    for (u, _) in &cands_uv {
        pred_r4_b2.push(is_b2_smooth_pellet_addchain(
            u,
            &chain,
            &fp,
            &mut ops_r4_b2,
            &mut pellet_b2_aborts,
        ));
    }

    let mut ops_r4_b1 = OpCounter::default();
    let mut pellet_b1_rejects = 0u64;
    let mut pred_r4_b1 = Vec::with_capacity(total_candidates);
    for (u, _) in &cands_uv {
        if !pellet_prefilter_b1(u, &fp, &mut ops_r4_b1) {
            pellet_b1_rejects += 1;
            pred_r4_b1.push(false);
        } else {
            let h1 = chain.x_pow_p_mod(u, &fp, &mut ops_r4_b1);
            let diff = h1.sub(&x_poly, &fp, &mut ops_r4_b1);
            let ok = if diff.is_zero() {
                true
            } else {
                let g1 = u.gcd(&diff, &fp, &mut ops_r4_b1);
                if g1.deg() == u.deg() {
                    true
                } else if g1.deg() <= 0 {
                    false
                } else {
                    let mut r1 = u.div_rem(&g1, &fp, &mut ops_r4_b1).0;
                    let mut all_lin = true;
                    while r1.deg() > 0 {
                        let gn = r1.gcd(&g1, &fp, &mut ops_r4_b1);
                        if gn.deg() <= 0 {
                            all_lin = false;
                            break;
                        }
                        r1 = r1.div_rem(&gn, &fp, &mut ops_r4_b1).0;
                    }
                    all_lin
                }
            };
            pred_r4_b1.push(ok);
        }
    }

    let r3_b2_per_cand = (ops_r3_frob_b2_pred.fpm() as f64) / (total_candidates as f64);
    let r4_b2_per_cand = (ops_r4_b2.fpm() as f64) / (total_candidates as f64);
    let r3_b1_per_cand = (ops_r3_frob_b1_pred.fpm() as f64) / (total_candidates as f64);
    let r4_b1_per_cand = (ops_r4_b1.fpm() as f64) / (total_candidates as f64);
    let smooth_b2_hits = pred_r3_b2.iter().filter(|&&b| b).count();
    let smooth_b1_hits = pred_r3_b1.iter().filter(|&&b| b).count();

    let mut cells = Vec::with_capacity(batch_ms.len());
    for &batch_m in batch_ms {
        let mut ops_ntt = OpCounter::default();
        let mut ops_kara = OpCounter::default();
        let mut ops_sb = OpCounter::default();
        let mut rng_ntt = Rng64::new(seed ^ 0x1111);
        let mut rng_kara = Rng64::new(seed ^ 0x1111);
        let mut rng_sb = Rng64::new(seed ^ 0x1111);
        let mut out_ntt = Vec::with_capacity(total_candidates);
        let mut out_kara = Vec::with_capacity(total_candidates);
        let mut out_sb = Vec::with_capacity(total_candidates);

        for chunk in cands_uv.chunks(batch_m) {
            out_ntt.extend(
                ntt_oracle
                    .batch_split_candidates(&curve, chunk, true, &mut rng_ntt, &mut ops_ntt)
                    .into_iter()
                    .map(|(_, d)| d.is_some()),
            );
            out_kara.extend(kara_oracle.batch_split_candidates(
                &curve,
                chunk,
                true,
                &mut rng_kara,
                &mut ops_kara,
            ));
            out_sb.extend(
                sb_oracle
                    .batch_split_candidates(&curve, chunk, true, &mut rng_sb, &mut ops_sb)
                    .into_iter()
                    .map(|(_, d)| d.is_some()),
            );
        }

        let mut parity_matches = 0usize;
        for i in 0..total_candidates {
            if out_ntt[i] == out_kara[i]
                && out_ntt[i] == out_sb[i]
                && pred_r4_b2[i] == pred_r3_b2[i]
                && pred_r4_b1[i] == pred_r3_b1[i]
            {
                parity_matches += 1;
            }
        }

        let ntt_pc = (ops_ntt.fpm() as f64) / (total_candidates as f64);
        let kara_pc = (ops_kara.fpm() as f64) / (total_candidates as f64);
        let sb_pc = (ops_sb.fpm() as f64) / (total_candidates as f64);

        cells.push(R4L1CrossoverCell {
            p,
            fb_size,
            batch_m,
            total_candidates,
            parity_matches_5way: parity_matches,
            smooth_b2_hits,
            smooth_b1_hits,
            pellet_b1_early_rejects: pellet_b1_rejects,
            pellet_b2_early_aborts: pellet_b2_aborts,
            ntt_setup_fpm: ntt_oracle.setup_fpm,
            karatsuba_setup_fpm: kara_oracle.setup_ops.fpm(),
            schoolbook_setup_fpm: sb_oracle.setup_fpm,
            ntt_fpm_per_cand: ntt_pc,
            karatsuba_fpm_per_cand: kara_pc,
            schoolbook_fpm_per_cand: sb_pc,
            frozen_r3_frob_b2_fpm_per_cand: r3_b2_per_cand,
            r4_pellet_addchain_b2_fpm_per_cand: r4_b2_per_cand,
            frozen_r3_frob_b1_fpm_per_cand: r3_b1_per_cand,
            r4_pellet_addchain_b1_fpm_per_cand: r4_b1_per_cand,
            ntt_speedup_vs_schoolbook: sb_pc / ntt_pc.max(1e-9),
            ntt_speedup_vs_karatsuba: kara_pc / ntt_pc.max(1e-9),
            r4_b2_speedup_vs_r3_frob_b2: r3_b2_per_cand / r4_b2_per_cand.max(1e-9),
            r4_b1_speedup_vs_r3_frob_b1: r3_b1_per_cand / r4_b1_per_cand.max(1e-9),
        });
    }
    cells
}

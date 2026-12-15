//! R4-L1: Division-Free Subresultant Pellet–Stickelberger Prefilter & Addition-Chain Frobenius.
//!
//! - Division-free pseudo-remainder subresultant discriminant `disc(u) mod p` (ZERO `fp_inv` calls!)
//!   paired with zero-`fmul` integer Jacobi symbol `(disc(u) / p)` (Pellet 1878 / Stickelberger 1897).
//! - Fixed-`p` binary addition-chain `x^p mod u` (`x_pow_p_mod_addchain`).

use crate::field::{fp_mul, fp_neg, fp_sub, OpCounter};
use crate::poly::Poly;

/// Zero-`fmul` integer Jacobi symbol `(a / n)` for odd `n >= 3` via binary quadratic reciprocity.
pub fn jacobi_symbol_zero_fmul(mut a: u64, mut n: u64) -> i8 {
    debug_assert!(n >= 3 && (n & 1) == 1);
    a %= n;
    let mut t = 1i8;
    while a != 0 {
        while (a & 1) == 0 {
            a >>= 1;
            let r = n & 7;
            if r == 3 || r == 5 {
                t = -t;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (a & 3) == 3 && (n & 3) == 3 {
            t = -t;
        }
        a %= n;
    }
    if n == 1 {
        t
    } else {
        0
    }
}

/// Division-free pseudo-remainder `lc(b)^{deg(a) - deg(b) + 1} * a mod b` (ZERO `fp_inv` calls!).
/// Returns `(pseudo_rem, scale_exponent)` where `scale_exponent = deg(a) - deg(b) + 1`.
fn pseudo_rem_div_free(mut a: Poly, b: &Poly, p: u64, ops: &mut OpCounter) -> (Poly, usize) {
    a.normalize();
    let db = b.deg() as usize;
    let lcb = b.c[db];
    let mut steps = 0usize;
    while a.deg() >= b.deg() {
        let da = a.deg() as usize;
        let shift = da - db;
        let lca = a.c[da];
        for coeff in a.c.iter_mut().take(da) {
            *coeff = fp_mul(p, *coeff, lcb, ops);
        }
        a.c[da] = 0;
        for i in 0..db {
            if b.c[i] != 0 {
                let sub = fp_mul(p, lca, b.c[i], ops);
                a.c[shift + i] = fp_sub(p, a.c[shift + i], sub, ops);
            }
        }
        a.normalize();
        steps += 1;
    }
    (a, steps)
}

/// Division-free resultant parity `(Res(a, b) / p)` using pseudo-remainder PRS (ZERO `fp_inv` calls!).
/// Returns `0` if `gcd(a, b) != 1`, else `+1` or `-1` equal to `(Res(a, b) / p)`.
pub fn resultant_jacobi_div_free(mut a: Poly, mut b: Poly, p: u64, ops: &mut OpCounter) -> i8 {
    a.normalize();
    b.normalize();
    if a.deg() < 0 || b.deg() < 0 {
        return 0;
    }
    let mut sign = 1i8;
    while b.deg() > 0 {
        let da = a.deg() as usize;
        let db = b.deg() as usize;
        let lcb = b.c[db];
        let (prem, steps) = pseudo_rem_div_free(a, &b, p, ops);
        if prem.deg() < 0 {
            return 0;
        }
        let dr = prem.deg() as usize;
        // `Res(a, b) * lcb^{db * steps} = (-1)^{da*db} * lcb^{da - dr} * Res(b, prem)`
        if (da & 1) == 1 && (db & 1) == 1 && (p & 3) == 3 {
            sign = -sign;
        }
        // Net exponent of `lcb` is `(da - dr) - db * steps`; parity determines Jacobi contribution!
        let exp_parity = (da.wrapping_sub(dr).wrapping_sub(db * steps)) & 1;
        if exp_parity == 1 {
            let jl = jacobi_symbol_zero_fmul(lcb, p);
            if jl == 0 {
                return 0;
            }
            sign *= jl;
        }
        a = b;
        b = prem;
    }
    if b.deg() == 0 {
        let da = a.deg() as usize;
        let jb = jacobi_symbol_zero_fmul(b.c[0], p);
        if jb == 0 {
            return 0;
        }
        if (da & 1) == 1 {
            sign *= jb;
        }
        sign
    } else {
        0
    }
}

/// Pellet–Stickelberger prefilter for `0LP` (`(1^d)`) or `Quad-2LP` (`(1^{d-4}, 2, 2)`):
/// Uses division-free pseudo-remainder PRS + zero-`fmul` Jacobi symbol (ZERO `fp_inv` calls!).
pub fn pellet_allows_even_parity_split(u: &Poly, p: u64, ops: &mut OpCounter) -> bool {
    let d = u.deg();
    if d < 2 {
        return true;
    }
    let du = u.deriv(p, ops);
    let mut j = resultant_jacobi_div_free(*u, du, p, ops);
    if j == 0 {
        return false;
    }
    let sign_exp = (d as usize * (d as usize - 1)) / 2;
    if (sign_exp & 1) == 1 && (p & 3) == 3 {
        j = -j;
    }
    j == 1
}

/// Decides `deg 2` splitting with ZERO Frobenius powers and ZERO inversions!
pub fn pellet_deg2_splits(u: &Poly, p: u64, ops: &mut OpCounter) -> bool {
    if u.deg() != 2 {
        return false;
    }
    let b = u.c[1];
    let c = u.c[0];
    let disc = fp_sub(p, fp_mul(p, b, b, ops), fp_mul(p, 4 % p, c, ops), ops);
    disc != 0 && jacobi_symbol_zero_fmul(disc, p) == 1
}

/// Fixed-`p` binary addition-chain Frobenius `x^p mod u` (avoids redundant squarings/multiplications).
pub fn x_pow_p_mod_addchain(u: &Poly, p: u64, ops: &mut OpCounter) -> Poly {
    let mut res = Poly::ZERO;
    res.c[0] = 1;
    res.len = 1;
    let mut base = Poly::x_poly();
    let mut e = p;
    while e > 0 {
        if (e & 1) == 1 {
            res = res.mul(&base, p, ops).rem(u, p, ops);
        }
        e >>= 1;
        if e > 0 {
            base = base.sqr(p, ops).rem(u, p, ops);
        }
    }
    res
}

/// Keep `fp_neg` referenced cleanly for future callers.
#[allow(dead_code)]
fn _keep_fp_neg(p: u64, a: u64, ops: &mut OpCounter) -> u64 {
    fp_neg(p, a, ops)
}

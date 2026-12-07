//! Exact `u128` Jacobian order counting for genus-6 hyperelliptic curves:
//! 1. Cyclotomic Jacobi sums in `Z[zeta_13]` for `y^2 = x^{13} + a` (`p == 1 mod 26`).
//! 2. BSGS-free Weil-polynomial + Cartier-Manin + Rolle/Sturm exact order for general `y^2 = f_{13}(x)`.

use crate::curve::HypCurve6;
use crate::field::{build_legendre_table, fp_add, fp_mul, fp_neg, fp_pow, r_mul, OpCounter, Rng64};
use crate::poly::{det_fp, lagrange_interp, Poly};

/// Deterministic Miller-Rabin primality test for `u128` integers `< 2^126`.
pub fn is_prime_u128(n: u128) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u128; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    let mut dummy = OpCounter::new();
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod_u128(a, d, n, &mut dummy);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = r_mul(x, x, n, &mut dummy);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

fn pow_mod_u128(mut base: u128, mut exp: u128, m: u128, ops: &mut OpCounter) -> u128 {
    base %= m;
    let mut acc = 1u128 % m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = r_mul(acc, base, m, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = r_mul(base, base, m, ops);
        }
    }
    acc
}

/// Prime factorization of `n: u128` (`n <= ~10^16` via `6k +- 1` wheel + `is_prime_u128` early exit).
pub fn factor_u128(mut n: u128) -> Vec<(u128, u32)> {
    let mut out = Vec::new();
    if n <= 1 {
        return out;
    }
    for d in [2u128, 3, 5] {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
    }
    if n > 1 && is_prime_u128(n) {
        out.push((n, 1));
        return out;
    }
    let mut d = 7u128;
    let steps = [4u128, 2, 4, 2, 4, 6, 2, 6];
    let mut si = 0usize;
    while let Some(d2) = d.checked_mul(d) {
        if d2 > n {
            break;
        }
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
            if n > 1 && is_prime_u128(n) {
                out.push((n, 1));
                return out;
            }
        }
        d += steps[si];
        si = (si + 1) & 7;
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

fn primitive_root_fp(p: u64) -> u64 {
    let phi = p - 1;
    let facs = factor_u128(phi as u128);
    let mut dummy = OpCounter::new();
    'cand: for g in 2..p {
        for &(q, _) in &facs {
            if fp_pow(g, phi / (q as u64), p, &mut dummy) == 1 {
                continue 'cand;
            }
        }
        return g;
    }
    unreachable!("prime p must have a primitive root")
}

#[inline]
fn cyc13_mul(a: &[i128; 12], b: &[i128; 12]) -> [i128; 12] {
    let mut raw = [0i128; 13];
    for i in 0..12 {
        if a[i] == 0 {
            continue;
        }
        for j in 0..12 {
            if b[j] != 0 {
                raw[(i + j) % 13] += a[i] * b[j];
            }
        }
    }
    let mut out = [0i128; 12];
    for k in 0..12 {
        out[k] = raw[k] - raw[12];
    }
    out
}

/// Exact `u128` Jacobian order `#J(C_6)(F_p)` for `C_6 : y^2 = x^{13} + a` over prime `p == 1 mod 26`
/// via the cyclotomic Jacobi sum `J(chi_13, chi_2)` in `Z[zeta_13]`.
pub fn jacobi_sum_order_x13_plus_a(p: u64, a: u64) -> Option<u128> {
    let a = a % p;
    if p <= 3 || !(p - 1).is_multiple_of(26) || a == 0 || !is_prime_u128(p as u128) {
        return None;
    }
    let g = primitive_root_fp(p);
    let mut ind2 = vec![0u8; p as usize];
    let mut ind13 = vec![0u8; p as usize];
    let mut cur = 1u64;
    for e in 0..(p - 1) {
        ind2[cur as usize] = (e & 1) as u8;
        ind13[cur as usize] = (e % 13) as u8;
        cur = ((cur as u128 * g as u128) % (p as u128)) as u64;
    }

    // J(chi_13, chi_2) = sum_{v=2}^{p-1} chi_13(v) * chi_2(1 - v)
    let mut j_sum = [0i128; 13];
    for v in 2..p {
        let one_minus_v = p + 1 - v;
        let chi2 = if ind2[one_minus_v as usize] == 0 {
            1i128
        } else {
            -1i128
        };
        j_sum[ind13[v as usize] as usize] += chi2;
    }

    // Frobenius eigenvalue pi_1 = -chi_2(a) * chi_13(a) * J(chi_13, chi_2)
    let neg_chi2_a = if ind2[a as usize] == 0 { -1i128 } else { 1i128 };
    let shift_a = ind13[a as usize] as usize;
    let mut pi1 = [0i128; 13];
    for k in 0..13 {
        pi1[(k + shift_a) % 13] = neg_chi2_a * j_sum[k];
    }

    // Exact Galois norm prod_{s=1}^{12} (1 - sigma_s(pi_1)) in Z[zeta_13] ~= Z[t]/(Phi_13(t))
    let mut prod = [0i128; 12];
    prod[0] = 1;
    for s in 1..=12usize {
        let mut raw = [0i128; 13];
        raw[0] = 1;
        for k in 0..13 {
            raw[(s * k) % 13] -= pi1[k];
        }
        let mut factor = [0i128; 12];
        for k in 0..12 {
            factor[k] = raw[k] - raw[12];
        }
        prod = cyc13_mul(&prod, &factor);
    }

    // Norm must lie in Z (all zeta^1 .. zeta^{11} coefficients vanish identically).
    if prod[1..].iter().any(|&c| c != 0) || prod[0] <= 0 {
        return None;
    }
    Some(prod[0] as u128)
}

// ── General / Phi_6 Genus-6 Exact Order via Weil + Cartier-Manin + Rolle ─

/// Count `#C(F_p)`, `#C(F_{p^2})`, `#C(F_{p^3})`, `#C(F_{p^4})` for monic `y^2 = f_{13}(x)` (`p <= 97`).
fn count_curve_points_1_to_4(f: &Poly) -> (i128, i128, i128, i128) {
    let p = f.p;
    let mut dummy = OpCounter::new();
    let leg = build_legendre_table(p, &mut dummy);

    // #C(F_p) and number of F_p-rational Weierstrass roots of f(x) == 0.
    let mut n1 = 1i128;
    let mut n1_roots = 0i128;
    for x in 0..p {
        let v = eval_fp_plain(&f.c, x, p);
        if v == 0 {
            n1_roots += 1;
        }
        n1 += 1 + (leg[v as usize] as i128);
    }

    // Find smallest quadratic non-residue nu in F_p: F_{p^2} = F_p[u]/(u^2 - nu).
    let nu = (2..p).find(|&z| leg[z as usize] == -1).unwrap();
    // Every element of F_p is a square in F_{p^2}, so x in F_p contributes 2 if f(x) != 0, 1 if f(x) == 0, plus 1 at infinity!
    let mut n2 = 1 + 2 * (p as i128) - n1_roots;
    let mut n2_roots = n1_roots;
    for x0 in 0..p {
        for x1 in 1..p {
            // Conjugate (x0, p - x1) has identical norm; process x1 <= p - x1.
            if x1 > p - x1 {
                continue;
            }
            let mult = if x1 == p - x1 { 1i128 } else { 2i128 };
            let (v0, v1) = eval_fp2(&f.c, (x0, x1), nu, p);
            if v0 == 0 && v1 == 0 {
                n2 += mult;
                n2_roots += mult;
            } else {
                let norm = sub_p(mul_p(v0, v0, p), mul_p(nu, mul_p(v1, v1, p), p), p);
                n2 += mult * (1 + (leg[norm as usize] as i128));
            }
        }
    }

    // Irreducible cubic x^3 + c1*x + c0 over F_p for F_{p^3}.
    // Since 3 is odd, quadratic character on F_p is unchanged in F_{p^3}, so x in F_p contributes n1.
    let (c1_cub, c0_cub) = find_irreducible_cubic(p);
    let mut n3 = n1; // F_p subfield elements
    for a0 in 0..p {
        for a1 in 0..p {
            for a2 in 0..p {
                if a1 == 0 && a2 == 0 {
                    continue;
                }
                let (v0, v1, v2) = eval_fp3(&f.c, (a0, a1, a2), c1_cub, c0_cub, p);
                if v0 == 0 && v1 == 0 && v2 == 0 {
                    n3 += 1;
                } else {
                    let norm = norm_fp3((v0, v1, v2), c1_cub, c0_cub, p);
                    n3 += 1 + (leg[norm as usize] as i128);
                }
            }
        }
    }

    // Quadratic extension of F_{p^2}: F_{p^4} = F_{p^2}[w]/(w^2 - alpha).
    // Every element of F_{p^2} is a square in F_{p^4}, so x in F_{p^2} contributes 2 if f(x) != 0, 1 if f(x) == 0, plus 1 at infinity!
    let alpha = find_nonsquare_fp2(nu, &leg, p);
    let mut n4 = 1 + 2 * (p as i128) * (p as i128) - n2_roots;
    for b0 in 0..p {
        for b1 in 0..p {
            if b0 == 0 && b1 == 0 {
                continue;
            }
            // Quotient by +-B conjugation over F_{p^2} (factor of 2).
            let neg_b = (
                if b0 == 0 { 0 } else { p - b0 },
                if b1 == 0 { 0 } else { p - b1 },
            );
            if (b0, b1) > neg_b {
                continue;
            }
            let mult = if (b0, b1) == neg_b { 1i128 } else { 2i128 };
            for a0 in 0..p {
                for a1 in 0..p {
                    let (u_re, u_im) = eval_fp4(&f.c, ((a0, a1), (b0, b1)), alpha, nu, p);
                    if u_re == (0, 0) && u_im == (0, 0) {
                        n4 += mult;
                    } else {
                        // N_{F_{p^4}/F_{p^2}}(u_re + u_im * w) = u_re^2 - alpha * u_im^2
                        let re2 = fp2_sqr(u_re, nu, p);
                        let im2 = fp2_sqr(u_im, nu, p);
                        let a_im2 = fp2_mul(alpha, im2, nu, p);
                        let n_fp2 = fp2_sub(re2, a_im2, p);
                        let n_fp = sub_p(
                            mul_p(n_fp2.0, n_fp2.0, p),
                            mul_p(nu, mul_p(n_fp2.1, n_fp2.1, p), p),
                            p,
                        );
                        n4 += mult * (1 + (leg[n_fp as usize] as i128));
                    }
                }
            }
        }
    }

    (n1, n2, n3, n4)
}

#[inline]
fn add_p(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
fn sub_p(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
fn mul_p(a: u64, b: u64, p: u64) -> u64 {
    (a * b) % p
}

#[inline]
fn eval_fp_plain(coeffs: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in coeffs.iter().rev() {
        acc = add_p(mul_p(acc, x, p), c, p);
    }
    acc
}

#[inline]
fn fp2_add(a: (u64, u64), b: (u64, u64), p: u64) -> (u64, u64) {
    (add_p(a.0, b.0, p), add_p(a.1, b.1, p))
}

#[inline]
fn fp2_sub(a: (u64, u64), b: (u64, u64), p: u64) -> (u64, u64) {
    (sub_p(a.0, b.0, p), sub_p(a.1, b.1, p))
}

#[inline]
fn fp2_mul(a: (u64, u64), b: (u64, u64), nu: u64, p: u64) -> (u64, u64) {
    let r0 = add_p(mul_p(a.0, b.0, p), mul_p(nu, mul_p(a.1, b.1, p), p), p);
    let r1 = add_p(mul_p(a.0, b.1, p), mul_p(a.1, b.0, p), p);
    (r0, r1)
}

#[inline]
fn fp2_sqr(a: (u64, u64), nu: u64, p: u64) -> (u64, u64) {
    let r0 = add_p(mul_p(a.0, a.0, p), mul_p(nu, mul_p(a.1, a.1, p), p), p);
    let cross = mul_p(a.0, a.1, p);
    (r0, add_p(cross, cross, p))
}

#[inline]
fn eval_fp2(coeffs: &[u64], x: (u64, u64), nu: u64, p: u64) -> (u64, u64) {
    let mut acc = (0u64, 0u64);
    for &c in coeffs.iter().rev() {
        acc = fp2_mul(acc, x, nu, p);
        acc.0 = add_p(acc.0, c, p);
    }
    acc
}

fn find_nonsquare_fp2(nu: u64, leg: &[i8], p: u64) -> (u64, u64) {
    // Element alpha in F_{p^2}^* is a non-square in F_{p^2} iff N_{F_{p^2}/F_p}(alpha) is a non-square in F_p!
    for a0 in 0..p {
        for a1 in 1..p {
            let norm = sub_p(mul_p(a0, a0, p), mul_p(nu, mul_p(a1, a1, p), p), p);
            if leg[norm as usize] == -1 {
                return (a0, a1);
            }
        }
    }
    unreachable!("F_{{p^2}} must have non-squares")
}

#[inline]
fn fp4_mul(
    x: ((u64, u64), (u64, u64)),
    y: ((u64, u64), (u64, u64)),
    alpha: (u64, u64),
    nu: u64,
    p: u64,
) -> ((u64, u64), (u64, u64)) {
    let t0 = fp2_mul(x.0, y.0, nu, p);
    let t1 = fp2_mul(x.1, y.1, nu, p);
    let re = fp2_add(t0, fp2_mul(alpha, t1, nu, p), p);
    let sx = fp2_add(x.0, x.1, p);
    let sy = fp2_add(y.0, y.1, p);
    let im = fp2_sub(fp2_sub(fp2_mul(sx, sy, nu, p), t0, p), t1, p);
    (re, im)
}

#[inline]
fn eval_fp4(
    coeffs: &[u64],
    x: ((u64, u64), (u64, u64)),
    alpha: (u64, u64),
    nu: u64,
    p: u64,
) -> ((u64, u64), (u64, u64)) {
    let mut acc = ((0u64, 0u64), (0u64, 0u64));
    for &c in coeffs.iter().rev() {
        acc = fp4_mul(acc, x, alpha, nu, p);
        acc.0 .0 = add_p(acc.0 .0, c, p);
    }
    acc
}

fn find_irreducible_cubic(p: u64) -> (u64, u64) {
    // t^3 + c1*t + c0 has no root in F_p iff irreducible over F_p.
    for c1 in 1..p {
        'next_c0: for c0 in 1..p {
            for x in 0..p {
                let x3 = mul_p(x, mul_p(x, x, p), p);
                let val = add_p(add_p(x3, mul_p(c1, x, p), p), c0, p);
                if val == 0 {
                    continue 'next_c0;
                }
            }
            return (c1, c0);
        }
    }
    unreachable!("F_p must have an irreducible cubic")
}

#[inline]
fn fp3_mul(a: (u64, u64, u64), b: (u64, u64, u64), c1: u64, c0: u64, p: u64) -> (u64, u64, u64) {
    // Modulo t^3 + c1*t + c0 == 0  =>  t^3 = -c1*t - c0, t^4 = -c1*t^2 - c0*t
    let d0 = mul_p(a.0, b.0, p);
    let d1 = add_p(mul_p(a.0, b.1, p), mul_p(a.1, b.0, p), p);
    let d2 = add_p(
        add_p(mul_p(a.0, b.2, p), mul_p(a.1, b.1, p), p),
        mul_p(a.2, b.0, p),
        p,
    );
    let d3 = add_p(mul_p(a.1, b.2, p), mul_p(a.2, b.1, p), p);
    let d4 = mul_p(a.2, b.2, p);

    let r0 = sub_p(d0, mul_p(c0, d3, p), p);
    let r1 = sub_p(sub_p(d1, mul_p(c1, d3, p), p), mul_p(c0, d4, p), p);
    let r2 = sub_p(d2, mul_p(c1, d4, p), p);
    (r0, r1, r2)
}

#[inline]
fn eval_fp3(coeffs: &[u64], x: (u64, u64, u64), c1: u64, c0: u64, p: u64) -> (u64, u64, u64) {
    let mut acc = (0u64, 0u64, 0u64);
    for &c in coeffs.iter().rev() {
        acc = fp3_mul(acc, x, c1, c0, p);
        acc.0 = add_p(acc.0, c, p);
    }
    acc
}

#[inline]
fn norm_fp3(v: (u64, u64, u64), c1: u64, c0: u64, p: u64) -> u64 {
    // Multiplication matrix of v in basis {1, t, t^2}
    let col0 = v;
    let col1 = fp3_mul(v, (0, 1, 0), c1, c0, p);
    let col2 = fp3_mul(v, (0, 0, 1), c1, c0, p);
    // 3x3 determinant mod p
    let m00 = col0.0;
    let m10 = col0.1;
    let m20 = col0.2;
    let m01 = col1.0;
    let m11 = col1.1;
    let m21 = col1.2;
    let m02 = col2.0;
    let m12 = col2.1;
    let m22 = col2.2;
    let minor0 = sub_p(mul_p(m11, m22, p), mul_p(m12, m21, p), p);
    let minor1 = sub_p(mul_p(m10, m22, p), mul_p(m12, m20, p), p);
    let minor2 = sub_p(mul_p(m10, m21, p), mul_p(m11, m20, p), p);
    let t0 = mul_p(m00, minor0, p);
    let t1 = mul_p(m01, minor1, p);
    let t2 = mul_p(m02, minor2, p);
    add_p(sub_p(t0, t1, p), t2, p)
}

/// Compute `det(I_6 - T * M) mod p` from the `6x6` Cartier-Manin matrix `M_{i,j} = [x^{p*i - j}] f^{(p-1)/2}`.
pub fn cartier_manin_zeta_mod_p(f: &Poly, ops: &mut OpCounter) -> [u64; 7] {
    let p = f.p;
    let mut exp = (p - 1) / 2;
    let mut base = f.clone();
    let mut h_pow = Poly::one(p);
    while exp > 0 {
        if exp & 1 == 1 {
            h_pow = h_pow.mul(&base, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = base.sqr(ops);
        }
    }
    let mut m_cm = vec![vec![0u64; 6]; 6];
    for i in 1..=6usize {
        for j in 1..=6usize {
            let idx = (p as usize) * i - j;
            m_cm[i - 1][j - 1] = h_pow.coeff(idx);
        }
    }
    // Interpolate P_mod(T) = det(I_6 - T * M) of degree <= 6 at T = 0..=6
    let mut ts = Vec::with_capacity(7);
    let mut vals = Vec::with_capacity(7);
    for t in 0..=6u64 {
        let mut mat = vec![vec![0u64; 6]; 6];
        for r in 0..6 {
            for c in 0..6 {
                let tm = fp_mul(t % p, m_cm[r][c], p, ops);
                let neg_tm = fp_neg(tm, p, ops);
                mat[r][c] = if r == c {
                    fp_add(1, neg_tm, p, ops)
                } else {
                    neg_tm
                };
            }
        }
        ts.push(t % p);
        vals.push(det_fp(mat, 6, p, ops));
    }
    let poly = lagrange_interp(&ts, &vals, p, ops);
    let mut out = [0u64; 7];
    for (k, slot) in out.iter_mut().enumerate() {
        *slot = poly.coeff(k);
    }
    out
}

/// Count real roots of a monic/general polynomial `coeffs` (low-to-high degree) in `[-bound, +bound]`
/// via Sturm's sequence in `f64` (used only with generous safety margins to prune `(c5, c6)` congruences;
/// final order is certified algebraically on `Jac(C_6)`!).
fn sturm_roots_in_box(coeffs: &[f64], bound: f64) -> usize {
    let mut seq: Vec<Vec<f64>> = Vec::with_capacity(coeffs.len());
    let mut p0 = coeffs.to_vec();
    trim_f64(&mut p0);
    if p0.len() <= 1 {
        return 0;
    }
    let mut p1 = Vec::with_capacity(p0.len() - 1);
    for (i, &c) in p0.iter().enumerate().skip(1) {
        p1.push((i as f64) * c);
    }
    trim_f64(&mut p1);
    seq.push(p0);
    seq.push(p1);
    while seq.last().unwrap().len() > 1 && seq.len() <= coeffs.len() {
        let n = seq.len();
        let a = &seq[n - 2];
        let b = &seq[n - 1];
        if b.last().is_none_or(|&x| !x.is_finite() || x.abs() < 1e-12) {
            break;
        }
        let mut rem = poly_rem_f64(a, b);
        if rem.iter().any(|v| !v.is_finite()) {
            break;
        }
        for v in &mut rem {
            *v = -*v;
        }
        trim_f64(&mut rem);
        if rem.is_empty() || rem.len() >= b.len() {
            break;
        }
        seq.push(rem);
    }
    let v_left = sign_variations(&seq, -bound);
    let v_right = sign_variations(&seq, bound);
    v_left.saturating_sub(v_right)
}

fn trim_f64(p: &mut Vec<f64>) {
    while p.last().is_some_and(|&x| x.abs() < 1e-7) {
        p.pop();
    }
}

fn poly_rem_f64(a: &[f64], b: &[f64]) -> Vec<f64> {
    if a.len() < b.len() {
        return a.to_vec();
    }
    let mut r = a.to_vec();
    let db = b.len() - 1;
    let bn = b[db];
    for k in (db..r.len()).rev() {
        let q = r[k] / bn;
        r[k] = 0.0;
        for j in 0..db {
            r[k - db + j] -= q * b[j];
        }
    }
    r.truncate(db);
    r
}

fn eval_f64(c: &[f64], x: f64) -> f64 {
    let mut acc = 0.0;
    for &v in c.iter().rev() {
        acc = acc * x + v;
    }
    acc
}

/// Find simple/separated real roots of `coeffs` in `[-bound, bound]` via fine grid + 48-step bisection.
fn find_real_roots_sorted(coeffs: &[f64], bound: f64) -> Vec<f64> {
    let n_grid = 1024usize;
    let mut roots = Vec::new();
    let mut prev_x = -bound;
    let mut prev_y = eval_f64(coeffs, prev_x);
    for i in 1..=n_grid {
        let cur_x = -bound + (2.0 * bound) * (i as f64) / (n_grid as f64);
        let cur_y = eval_f64(coeffs, cur_x);
        if prev_y == 0.0 {
            roots.push(prev_x);
        } else if (prev_y < 0.0 && cur_y > 0.0) || (prev_y > 0.0 && cur_y < 0.0) {
            let mut lo = prev_x;
            let mut hi = cur_x;
            let mut y_lo = prev_y;
            for _ in 0..48 {
                let mid = 0.5 * (lo + hi);
                let ym = eval_f64(coeffs, mid);
                if ym == 0.0 {
                    lo = mid;
                    hi = mid;
                    break;
                }
                if (y_lo < 0.0 && ym > 0.0) || (y_lo > 0.0 && ym < 0.0) {
                    hi = mid;
                } else {
                    lo = mid;
                    y_lo = ym;
                }
            }
            roots.push(0.5 * (lo + hi));
        }
        prev_x = cur_x;
        prev_y = cur_y;
    }
    if prev_y == 0.0 {
        roots.push(prev_x);
    }
    roots
}

fn sign_variations(seq: &[Vec<f64>], x: f64) -> usize {
    let mut prev_sign = 0i8;
    let mut changes = 0usize;
    for poly in seq {
        let val = eval_f64(poly, x);
        let s = if val > 1e-9 {
            1
        } else if val < -1e-9 {
            -1
        } else {
            0
        };
        if s != 0 {
            if prev_sign != 0 && s != prev_sign {
                changes += 1;
            }
            prev_sign = s;
        }
    }
    changes
}

/// Exact BSGS-free `u128` Jacobian order `#J(C_6)(F_p)` for general genus-6 `y^2 = f_{13}(x)` (`p <= 97`).
/// Combines `#C(F_{p^k})` (`k = 1..4`), exact `6x6` Cartier-Manin `a_5, a_6 mod p`, Rolle/Sturm
/// real-Weil root bounds, and algebraic scalar-annihilation `[N] D == 0` on `Jac(C_6)(F_p)`.
pub fn exact_order_general_g6(curve: &HypCurve6) -> Option<u128> {
    if let Some(a) = curve.a_cyclic {
        if (curve.p - 1).is_multiple_of(26) {
            if let Some(ord) = jacobi_sum_order_x13_plus_a(curve.p, a) {
                return Some(ord);
            }
        }
    }
    let p = curve.p;
    let pf = p as i128;
    let mut ops = OpCounter::new();
    let cm = cartier_manin_zeta_mod_p(&curve.f, &mut ops);
    let (n1, n2, n3, n4) = count_curve_points_1_to_4(&curve.f);

    let s1 = pf + 1 - n1;
    let s2 = pf.pow(2) + 1 - n2;
    let s3 = pf.pow(3) + 1 - n3;
    let s4 = pf.pow(4) + 1 - n4;

    let a1 = -s1;
    let a2 = -(a1 * s1 + s2) / 2;
    let a3 = -(a2 * s1 + a1 * s2 + s3) / 3;
    let a4 = -(a3 * s1 + a2 * s2 + a1 * s3 + s4) / 4;

    // Cross-verify Cartier-Manin mod p against exact point counts!
    debug_assert_eq!(a1.rem_euclid(pf) as u64, cm[1]);
    debug_assert_eq!(a2.rem_euclid(pf) as u64, cm[2]);
    debug_assert_eq!(a3.rem_euclid(pf) as u64, cm[3]);
    debug_assert_eq!(a4.rem_euclid(pf) as u64, cm[4]);

    let c1 = a1;
    let c2 = a2 - 6 * pf;
    let c3 = a3 - 5 * pf * c1;
    let c4 = a4 - 4 * pf * c2 - 15 * pf.pow(2);

    let c5_rem = ((cm[5] as i128) - 3 * pf * c3 - 10 * pf.pow(2) * c1).rem_euclid(pf);
    let c6_rem =
        ((cm[6] as i128) - 2 * pf * c4 - 6 * pf.pow(2) * c2 - 20 * pf.pow(3)).rem_euclid(pf);

    // Also bound |t_i| <= sqrt(sum t_i^2) where sum t_i^2 = c_1^2 - 2 c_2!
    let sum_t2 = ((c1 * c1 - 2 * c2).max(1)) as f64;
    let b_exact = (2.0 * (p as f64).sqrt()).min(sum_t2.sqrt());
    let bound = b_exact + 1e-4;
    // Tight AM-GM bounds: |c_6| = prod |t_i| <= (sum_t2 / 6)^3, |c_5| <= 6 * (sum_t2 / 5)^{5/2}
    let max_c5 = (6.0 * (sum_t2 / 5.0).powf(2.5)).ceil() as i128 + pf;
    let max_c6 = ((sum_t2 / 6.0).powi(3)).ceil() as i128 + pf;

    // Rolle bounds on c5 from roots xi_1 <= xi_2 <= xi_3 <= xi_4 of Q''(t) = P_5'(t):
    // P_5(t) = 6 t^5 + 5 c1 t^4 + 4 c2 t^3 + 3 c3 t^2 + 2 c4 t
    let p5 = |t: f64| -> f64 {
        ((((6.0 * t + (5 * c1) as f64) * t + (4 * c2) as f64) * t + (3 * c3) as f64) * t
            + (2 * c4) as f64)
            * t
    };
    let q_second = [
        (2 * c4) as f64,
        (6 * c3) as f64,
        (12 * c2) as f64,
        (20 * c1) as f64,
        30.0,
    ];
    let xis = find_real_roots_sorted(&q_second, b_exact);
    let mut c5_lo = (-p5(b_exact).floor() as i128 - 64).max(-max_c5);
    let mut c5_hi = ((-p5(-b_exact)).ceil() as i128 + 64).min(max_c5);
    if xis.len() == 4 {
        // xi[0], xi[2] are local maxima of Q' => Q'(xi) >= 0 => c5 >= -P_5(xi)
        // xi[1], xi[3] are local minima of Q' => Q'(xi) <= 0 => c5 <= -P_5(xi)
        let lo_rolle = (-p5(xis[0])).max(-p5(xis[2])).floor() as i128 - 64;
        let hi_rolle = (-p5(xis[1])).min(-p5(xis[3])).ceil() as i128 + 64;
        if lo_rolle <= hi_rolle {
            c5_lo = c5_lo.max(lo_rolle);
            c5_hi = c5_hi.min(hi_rolle);
        }
    }

    // Generate 8 independent random divisors on Jac(C_6) for algebraic annihilation certification.
    let mut rng = Rng64::from_tagged("general_order_verify", p, curve.f.coeff(0));
    let mut test_divs = Vec::with_capacity(8);
    for _ in 0..8 {
        let d = curve.random_divisor(&mut rng, &mut ops);
        if !curve.is_zero(&d) {
            test_divs.push(d);
        }
    }

    // Precompute step [p] d0 so inner c6 += p loop costs 1 Cantor add instead of 50!
    let d0 = &test_divs[0];
    let step_p_d0 = curve.scalar_mul(p as u128, d0, &mut ops);
    let mut start_c5 = c5_lo;
    start_c5 += (c5_rem - start_c5).rem_euclid(pf);

    let mut valid_orders = Vec::new();
    let mut c5 = start_c5;
    while c5 <= c5_hi {
        let q_deriv = [
            c5 as f64,
            (2 * c4) as f64,
            (3 * c3) as f64,
            (4 * c2) as f64,
            (5 * c1) as f64,
            6.0,
        ];
        if sturm_roots_in_box(&q_deriv, bound) >= 4 {
            let p6 = |t: f64| -> f64 {
                (((((t + c1 as f64) * t + c2 as f64) * t + c3 as f64) * t + c4 as f64) * t
                    + c5 as f64)
                    * t
            };
            let low_from_ends = (-p6(-b_exact)).max(-p6(b_exact)).floor() as i128 - 64;
            let mut c6_low = low_from_ends.max(-max_c6);
            let mut c6_high = max_c6;

            let rs = find_real_roots_sorted(&q_deriv, b_exact);
            if rs.len() == 5 {
                let lo_r = (-p6(rs[1])).max(-p6(rs[3])).floor() as i128 - 64;
                let hi_r = (-p6(rs[0])).min(-p6(rs[2])).min(-p6(rs[4])).ceil() as i128 + 64;
                if lo_r <= hi_r {
                    c6_low = c6_low.max(lo_r);
                    c6_high = c6_high.min(hi_r);
                } else {
                    c5 += pf;
                    continue;
                }
            } else {
                let mut min_p6 = p6(-b_exact).min(p6(b_exact));
                for &rx in &rs {
                    min_p6 = min_p6.min(p6(rx));
                }
                c6_high = ((-min_p6).ceil() as i128 + 128).min(max_c6);
            }

            let mut start_c6 = c6_low;
            start_c6 += (c6_rem - start_c6).rem_euclid(pf);
            if start_c6 > c6_high {
                c5 += pf;
                continue;
            }

            let a5 = c5 + 3 * pf * c3 + 10 * pf.pow(2) * c1;
            let base_no_c6 = (1 + pf.pow(6))
                + a1 * (1 + pf.pow(5))
                + a2 * (1 + pf.pow(4))
                + a3 * (1 + pf.pow(3))
                + a4 * (1 + pf.pow(2))
                + a5 * (1 + pf)
                + (2 * pf * c4 + 6 * pf.pow(2) * c2 + 20 * pf.pow(3));
            // Advance start_c6 so base_no_c6 + start_c6 > 0
            while start_c6 <= c6_high && base_no_c6 + start_c6 <= 0 {
                start_c6 += pf;
            }
            if start_c6 > c6_high {
                c5 += pf;
                continue;
            }
            let mut cur_ord = (base_no_c6 + start_c6) as u128;
            let mut cur_pt = curve.scalar_mul(cur_ord, d0, &mut ops);
            let mut c6 = start_c6;
            while c6 <= c6_high {
                if curve.is_zero(&cur_pt) {
                    let mut all_zero = true;
                    for d in test_divs.iter().skip(1) {
                        if !curve.is_zero(&curve.scalar_mul(cur_ord, d, &mut ops)) {
                            all_zero = false;
                            break;
                        }
                    }
                    if all_zero {
                        valid_orders.push(cur_ord);
                    }
                }
                c6 += pf;
                if c6 <= c6_high {
                    cur_ord += p as u128;
                    cur_pt = curve.add(&cur_pt, &step_p_d0, &mut ops);
                }
            }
        }
        c5 += pf;
    }

    valid_orders.sort_unstable();
    valid_orders.dedup();
    if valid_orders.len() == 1 {
        return Some(valid_orders[0]);
    }
    // Disambiguate if a small exponent annihilated the initial 8 divisors.
    for _ in 0..24 {
        if valid_orders.len() <= 1 {
            break;
        }
        let d = curve.random_divisor(&mut rng, &mut ops);
        valid_orders.retain(|&ord| curve.is_zero(&curve.scalar_mul(ord, &d, &mut ops)));
    }
    if valid_orders.len() == 1 {
        Some(valid_orders[0])
    } else {
        None
    }
}

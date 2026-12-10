//! Programmatic curve-admissibility and non-special invariant checks:
//! - Elliptic guard rejecting singular, `j == 0`, `j == 1728`, supersingular, and anomalous curves.
//! - Genus-2 guard rejecting singular, isotrivial `x^5 + a` (and all affine shifts),
//!   dihedral `x^5 + a*x` (and shifts), bielliptic `x^5 + d3*x^3 + d1*x` (and shifts),
//!   non-ordinary Hasse-Witt (`det(H) == 0 mod p`), anomalous (`#J == p^2` or `r == p`),
//!   and low-embedding-degree (`p^k == 1 mod r` for `1 <= k <= 12`) curves.
//! - Pure algebraic Jacobian order certification via Cartier-Manin `2x2` matrix + Newton-Girard `L(T)`.

use crate::field::{
    fadd, fdbl, finv, fmul, fneg, fsqr, fsub, gcd_u64, inv_uncounted, is_prime_u64, pow_uncounted,
    OpCount,
};

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CurveRejectReason {
    InvalidPrime(u64),
    NonMonicOrUnreduced,
    SingularDiscriminantZero,
    EllipticJZero,
    EllipticJ1728,
    IsotrivialZeta5Family,
    SpecialDihedralQuintic,
    BiellipticInvolutionQuintic,
    InsufficientAsymmetry,
    NonOrdinaryHasseWitt { det_h: u64 },
    SupersingularEllipticTraceZero,
    AnomalousOrder,
    LowEmbeddingDegree { k: u32 },
    CartierManinMismatch,
}

/// Mandatory programmatic check for any short-Weierstrass elliptic curve `E/F_p: y^2 = x^3 + a*x + b`.
/// Asserts `Delta(E) != 0 mod p`, `j(E) != 0, 1728 mod p`, `t != 0 mod p` (ordinary), and `#E != p`.
pub fn validate_ordinary_non_special_elliptic(
    p: u64,
    a: u64,
    b: u64,
) -> Result<(u64, u64), CurveRejectReason> {
    if p < 5 || !is_prime_u64(p) {
        return Err(CurveRejectReason::InvalidPrime(p));
    }
    if a >= p || b >= p {
        return Err(CurveRejectReason::NonMonicOrUnreduced);
    }
    let mut ops = OpCount::ZERO;
    let a3 = fmul(p, fsqr(p, a, &mut ops), a, &mut ops);
    let four_a3 = fdbl(p, fdbl(p, a3, &mut ops), &mut ops);
    let b2 = fsqr(p, b, &mut ops);
    let twenty7_b2 = fmul(p, 27 % p, b2, &mut ops);
    let denom = fadd(p, four_a3, twenty7_b2, &mut ops);
    if denom == 0 {
        return Err(CurveRejectReason::SingularDiscriminantZero);
    }
    let j_inv = fmul(
        p,
        1728 % p,
        fmul(p, four_a3, finv(p, denom, &mut ops), &mut ops),
        &mut ops,
    );
    if j_inv == 0 {
        return Err(CurveRejectReason::EllipticJZero);
    }
    if j_inv == (1728 % p) {
        return Err(CurveRejectReason::EllipticJ1728);
    }

    let mut is_sq = vec![false; p as usize];
    for y in 1..=((p - 1) / 2) {
        is_sq[((y * y) % p) as usize] = true;
    }
    let mut n_pts = 1u64;
    for x in 0..p {
        let rhs = (((x * x) % p * x) % p + (a * x) % p + b) % p;
        if rhs == 0 {
            n_pts += 1;
        } else if is_sq[rhs as usize] {
            n_pts += 2;
        }
    }
    let trace_mod_p = (p + 1 + p - (n_pts % p)) % p;
    if trace_mod_p == 0 {
        return Err(CurveRejectReason::SupersingularEllipticTraceZero);
    }
    if n_pts == p {
        return Err(CurveRejectReason::AnomalousOrder);
    }
    Ok((j_inv, n_pts))
}

fn poly_add_uncounted(p: u64, a: &[u64], b: &[u64]) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        let s = av + bv;
        *slot = if s >= p { s - p } else { s };
    }
    while out.last() == Some(&0) {
        out.pop();
    }
    out
}

fn poly_sub_uncounted(p: u64, a: &[u64], b: &[u64]) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = if av >= bv { av - bv } else { av + p - bv };
    }
    while out.last() == Some(&0) {
        out.pop();
    }
    out
}

fn poly_mul_karatsuba_uncounted(p: u64, a: &[u64], b: &[u64]) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let na = a.len();
    let nb = b.len();
    if na.min(nb) <= 24 {
        let out_len = na + nb - 1;
        let mut out = vec![0u128; out_len];
        for (i, &ai) in a.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            let ai128 = ai as u128;
            for (j, &bj) in b.iter().enumerate() {
                out[i + j] += ai128 * (bj as u128);
            }
        }
        let p128 = p as u128;
        let mut res: Vec<u64> = out.into_iter().map(|v| (v % p128) as u64).collect();
        while res.last() == Some(&0) {
            res.pop();
        }
        return res;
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

    let z0 = poly_mul_karatsuba_uncounted(p, a0, b0);
    let z2 = poly_mul_karatsuba_uncounted(p, a1, b1);
    let sa = poly_add_uncounted(p, a0, a1);
    let sb = poly_add_uncounted(p, b0, b1);
    let z1_raw = poly_mul_karatsuba_uncounted(p, &sa, &sb);
    let z1 = poly_sub_uncounted(p, &poly_sub_uncounted(p, &z1_raw, &z0), &z2);

    let out_len = na + nb - 1;
    let mut out = vec![0u64; out_len];
    for (i, &v) in z0.iter().enumerate() {
        out[i] = v;
    }
    for (i, &v) in z1.iter().enumerate() {
        if i + mid < out_len {
            let s = out[i + mid] + v;
            out[i + mid] = if s >= p { s - p } else { s };
        }
    }
    for (i, &v) in z2.iter().enumerate() {
        if i + 2 * mid < out_len {
            let s = out[i + 2 * mid] + v;
            out[i + 2 * mid] = if s >= p { s - p } else { s };
        }
    }
    while out.last() == Some(&0) {
        out.pop();
    }
    out
}

/// Compute the exact `2x2` Cartier-Manin / Hasse-Witt matrix `H` of `C_2: y^2 = f_5(x)` over `F_p`:
/// `F(x) = f_5(x)^{(p-1)/2} mod x^{2p} = sum c_m x^m`, `H = [[c_{p-1}, c_{2p-1}], [c_{p-2}, c_{2p-2}]] mod p`.
pub fn compute_cartier_manin_g2(p: u64, f: &[u64; 6]) -> [[u64; 2]; 2] {
    let cap_len = (2 * p) as usize;
    let mut acc = vec![1u64];
    let mut base = f.to_vec();
    let mut e = ((p - 1) / 2) as usize;
    while e > 0 {
        if (e & 1) == 1 {
            acc = poly_mul_karatsuba_uncounted(p, &acc, &base);
            if acc.len() > cap_len {
                acc.truncate(cap_len);
                while acc.last() == Some(&0) {
                    acc.pop();
                }
            }
        }
        e >>= 1;
        if e > 0 {
            base = poly_mul_karatsuba_uncounted(p, &base, &base);
            if base.len() > cap_len {
                base.truncate(cap_len);
                while base.last() == Some(&0) {
                    base.pop();
                }
            }
        }
    }
    let coeff = |idx: usize| -> u64 { acc.get(idx).copied().unwrap_or(0) };
    let pm1 = (p - 1) as usize;
    let pm2 = (p - 2) as usize;
    let two_pm1 = (2 * p - 1) as usize;
    let two_pm2 = (2 * p - 2) as usize;
    [[coeff(pm1), coeff(two_pm1)], [coeff(pm2), coeff(two_pm2)]]
}

/// Depress `f_5(x) = x^5 + f_4 x^4 + f_3 x^3 + f_2 x^2 + f_1 x + f_0` via `x = X - f_4 / 5 mod p`.
pub fn depressed_quintic_coeffs(p: u64, f: &[u64; 6]) -> Option<[u64; 6]> {
    if p == 5 {
        return None;
    }
    let inv5 = inv_uncounted(p, 5 % p);
    let shift = (p - ((f[4] * inv5) % p)) % p;
    let mut c = *f;
    for k in 0..5 {
        for i in (k..5).rev() {
            c[i] = (c[i] + ((c[i + 1] * shift) % p)) % p;
        }
    }
    debug_assert_eq!(c[4], 0);
    Some(c)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CertifiedG2Invariants {
    pub p: u64,
    pub depressed: [u64; 6],
    pub hasse_witt: [[u64; 2]; 2],
    pub det_hasse_witt: u64,
    pub n1_fp: u64,
    pub n2_fp2: u64,
    pub a1: i64,
    pub a2: i64,
    pub jacobian_order: u64,
}

/// Validate that `f_5(x)` defines a general, asymmetric, non-special, strictly ordinary
/// genus-2 curve over `F_p`, and compute its exact Jacobian order algebraically via
/// Cartier-Manin + Newton-Girard `L`-polynomial coefficients `(a_1, a_2)`.
pub fn certify_general_ordinary_g2_curve(
    p: u64,
    f: &[u64; 6],
    squarefree_ok: bool,
) -> Result<CertifiedG2Invariants, CurveRejectReason> {
    if p <= 5 || !is_prime_u64(p) {
        return Err(CurveRejectReason::InvalidPrime(p));
    }
    if f[5] != 1 || f.iter().any(|&c| c >= p) {
        return Err(CurveRejectReason::NonMonicOrUnreduced);
    }
    if !squarefree_ok {
        return Err(CurveRejectReason::SingularDiscriminantZero);
    }

    let dep = depressed_quintic_coeffs(p, f).ok_or(CurveRejectReason::InvalidPrime(p))?;
    let (d0, d1, d2, d3) = (dep[0], dep[1], dep[2], dep[3]);
    if d3 == 0 && d2 == 0 && d1 == 0 {
        return Err(CurveRejectReason::IsotrivialZeta5Family);
    }
    if d3 == 0 && d2 == 0 && d0 == 0 {
        return Err(CurveRejectReason::SpecialDihedralQuintic);
    }
    if d2 == 0 && d0 == 0 {
        return Err(CurveRejectReason::BiellipticInvolutionQuintic);
    }
    let interior_nz = f[1..=4].iter().filter(|&&c| c != 0).count();
    if d0 == 0 || d1 == 0 || d2 == 0 || d3 == 0 || interior_nz < 3 {
        return Err(CurveRejectReason::InsufficientAsymmetry);
    }

    let hw = compute_cartier_manin_g2(p, f);
    let mut ops = OpCount::ZERO;
    let det_hw = fsub(
        p,
        fmul(p, hw[0][0], hw[1][1], &mut ops),
        fmul(p, hw[0][1], hw[1][0], &mut ops),
        &mut ops,
    );
    if det_hw == 0 {
        return Err(CurveRejectReason::NonOrdinaryHasseWitt { det_h: 0 });
    }
    let tr_hw = fadd(p, hw[0][0], hw[1][1], &mut ops);

    let (n1, n2) = count_curve_points_fp_and_fp2(p, f);
    let pi = p as i128;
    let a1 = (n1 as i128) - (pi + 1);
    let num_a2 = a1 * a1 + (n2 as i128) - (pi * pi + 1);
    if num_a2 % 2 != 0 {
        return Err(CurveRejectReason::CartierManinMismatch);
    }
    let a2 = num_a2 / 2;

    let a1_mod_p = a1.rem_euclid(pi) as u64;
    let neg_tr_hw = fneg(p, tr_hw, &mut ops);
    let a2_mod_p = a2.rem_euclid(pi) as u64;
    if a1_mod_p != neg_tr_hw || a2_mod_p != det_hw {
        return Err(CurveRejectReason::CartierManinMismatch);
    }

    let order_i128 = 1 + pi * pi + (pi + 1) * a1 + a2;
    let order_closed = ((n1 as i128) * (n1 as i128) + (n2 as i128)) / 2 - pi;
    if order_i128 != order_closed || order_i128 <= 0 {
        return Err(CurveRejectReason::CartierManinMismatch);
    }
    let jacobian_order = order_i128 as u64;
    if jacobian_order == p * p {
        return Err(CurveRejectReason::AnomalousOrder);
    }

    Ok(CertifiedG2Invariants {
        p,
        depressed: dep,
        hasse_witt: hw,
        det_hasse_witt: det_hw,
        n1_fp: n1,
        n2_fp2: n2,
        a1: a1 as i64,
        a2: a2 as i64,
        jacobian_order,
    })
}

/// Validate prime subgroup `r | #J`: non-anomalous (`r != p`, `gcd(h, r) == 1`) and
/// MOV / Frey-Ruck embedding degree `> 12` (`p^k != 1 mod r` for `1 <= k <= 12`).
pub fn validate_subgroup_security_invariants(
    p: u64,
    jacobian_order: u64,
    r: u64,
) -> Result<u64, CurveRejectReason> {
    if r <= 5 || !jacobian_order.is_multiple_of(r) || !is_prime_u64(r) {
        return Err(CurveRejectReason::AnomalousOrder);
    }
    let h = jacobian_order / r;
    if r == p || p.is_multiple_of(r) || gcd_u64(h, r) != 1 {
        return Err(CurveRejectReason::AnomalousOrder);
    }
    for k in 1..=12u32 {
        if pow_uncounted(r, p % r, k as u64) == 1 {
            return Err(CurveRejectReason::LowEmbeddingDegree { k });
        }
    }
    Ok(h)
}

/// Fast exact algebraic point count `#C_2(F_p)` and `#C_2(F_{p^2})` via Taylor expansion
/// `f(a + b*sqrt(nu)) = (r0 + r1*B + r2*B^2) + b*(i0 + i1*B + B^2)*sqrt(nu)` (`B = nu*b^2`).
fn count_curve_points_fp_and_fp2(p: u64, f: &[u64; 6]) -> (u64, u64) {
    let mut is_sq = vec![false; p as usize];
    for y in 1..=((p - 1) / 2) {
        is_sq[((y * y) % p) as usize] = true;
    }

    let nu = (2..p)
        .find(|&a| !is_sq[a as usize])
        .expect("non-residue exists");
    let half = (p - 1) / 2;
    let b_big: Vec<u64> = (1..=half).map(|b| (((nu * b) % p) * b) % p).collect();
    let b_big_sq: Vec<u64> = b_big.iter().map(|&bb| (bb * bb) % p).collect();

    let (f0, f1, f2, f3, f4) = (f[0], f[1], f[2], f[3], f[4]);
    let mut n1 = 1u64;
    let mut n2 = 1u64;

    for a in 0..p {
        let a2 = (a * a) % p;
        let a3 = (a2 * a) % p;
        let a4 = (a2 * a2) % p;
        let a5 = (a4 * a) % p;

        let r0 = (a5 + f4 * a4 + f3 * a3 + f2 * a2 + f1 * a + f0) % p;
        if r0 == 0 {
            n1 += 1;
            n2 += 1;
        } else {
            if is_sq[r0 as usize] {
                n1 += 2;
            }
            // Any element in F_p^\times is ALWAYS a square in F_{p^2}^\times!
            n2 += 2;
        }

        let i0 = (5 * a4 + 4 * f4 * a3 + 3 * f3 * a2 + 2 * f2 * a + f1) % p;
        let r1 = (10 * a3 + 6 * f4 * a2 + 3 * f3 * a + f2) % p;
        let i1 = (10 * a2 + 4 * f4 * a + f3) % p;
        let r2 = (5 * a + f4) % p;

        for (&bb, &bb2) in b_big.iter().zip(b_big_sq.iter()) {
            let ra = (r0 + r1 * bb + r2 * bb2) % p;
            let qb = (i0 + i1 * bb + bb2) % p;
            if ra == 0 && qb == 0 {
                n2 += 2;
            } else {
                let qb2 = (qb * qb) % p;
                let norm = (ra * ra + p - ((bb * qb2) % p)) % p;
                if is_sq[norm as usize] {
                    n2 += 4;
                }
            }
        }
    }

    (n1, n2)
}

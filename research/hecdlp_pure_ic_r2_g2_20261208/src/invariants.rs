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

    // Exact point count #E(F_p) to reject supersingular (t == 0 mod p) and anomalous (#E == p).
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

/// Compute the exact `2x2` Cartier-Manin / Hasse-Witt matrix `H` of `C_2: y^2 = f_5(x)` over `F_p`:
/// `F(x) = f_5(x)^{(p-1)/2} = sum c_m x^m`, `H = [[c_{p-1}, c_{2p-1}], [c_{p-2}, c_{2p-2}]] mod p`.
pub fn compute_cartier_manin_g2(p: u64, f: &[u64; 6]) -> [[u64; 2]; 2] {
    let exp = ((p - 1) / 2) as usize;
    // Polynomial binary exponentiation of degree-5 f(x) to power (p - 1)/2:
    let mut acc = vec![1u64];
    let mut base = f.to_vec();
    let mut e = exp;
    while e > 0 {
        if (e & 1) == 1 {
            acc = poly_mul_uncounted(p, &acc, &base);
        }
        e >>= 1;
        if e > 0 {
            base = poly_mul_uncounted(p, &base, &base);
        }
    }
    let coeff = |idx: usize| -> u64 { acc.get(idx).copied().unwrap_or(0) };
    let pm1 = (p - 1) as usize;
    let pm2 = (p - 2) as usize;
    let two_pm1 = (2 * p - 1) as usize;
    let two_pm2 = (2 * p - 2) as usize;
    [[coeff(pm1), coeff(two_pm1)], [coeff(pm2), coeff(two_pm2)]]
}

fn poly_mul_uncounted(p: u64, a: &[u64], b: &[u64]) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u128; a.len() + b.len() - 1];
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
    out.into_iter().map(|v| (v % p128) as u64).collect()
}

/// Depress `f_5(x) = x^5 + f_4 x^4 + f_3 x^3 + f_2 x^2 + f_1 x + f_0` via `x = X - f_4 / 5 mod p`
/// (`p != 5`) to inspect shift-invariant symmetry classes (`[d0, d1, d2, d3, 0, 1]`).
pub fn depressed_quintic_coeffs(p: u64, f: &[u64; 6]) -> Option<[u64; 6]> {
    if p == 5 {
        return None;
    }
    let inv5 = inv_uncounted(p, 5 % p);
    let shift = (p - ((f[4] * inv5) % p)) % p; // x = X + shift
                                               // Taylor shift f(X + shift) by repeated synthetic Hornet steps:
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

    // 1. Shift-invariant depressed quintic symmetry exclusions:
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
    // Require all four depressed coefficients non-zero AND >= 3 non-zero interior coefficients in f:
    let interior_nz = f[1..=4].iter().filter(|&&c| c != 0).count();
    if d0 == 0 || d1 == 0 || d2 == 0 || d3 == 0 || interior_nz < 3 {
        return Err(CurveRejectReason::InsufficientAsymmetry);
    }

    // 2. Cartier-Manin / Hasse-Witt rank == 2 (strictly ordinary, det(H) != 0 mod p):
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

    // 3. Pure algebraic Newton-Girard L-polynomial order from N_1 = #C(F_p) and N_2 = #C(F_{p^2}):
    let (n1, n2) = count_curve_points_fp_and_fp2(p, f);
    let pi = p as i128;
    let a1 = (n1 as i128) - (pi + 1);
    let num_a2 = a1 * a1 + (n2 as i128) - (pi * pi + 1);
    if num_a2 % 2 != 0 {
        return Err(CurveRejectReason::CartierManinMismatch);
    }
    let a2 = num_a2 / 2;

    // Cross-check Cartier-Manin congruence L(T) == det(I - T*H) (mod p):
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

fn count_curve_points_fp_and_fp2(p: u64, f: &[u64; 6]) -> (u64, u64) {
    let mut is_sq = vec![false; p as usize];
    for y in 1..=((p - 1) / 2) {
        is_sq[((y * y) % p) as usize] = true;
    }
    let mut n1 = 1u64;
    for x in 0..p {
        let mut acc = 1u64;
        for i in (0..5).rev() {
            acc = (acc * x + f[i]) % p;
        }
        if acc == 0 {
            n1 += 1;
        } else if is_sq[acc as usize] {
            n1 += 2;
        }
    }

    let nu = (2..p)
        .find(|&a| !is_sq[a as usize])
        .expect("non-residue exists");
    let half = (p - 1) / 2;
    let nu_b: Vec<u64> = (0..=half).map(|b| (nu * b) % p).collect();
    let mut n2 = 1u64;
    for a in 0..p {
        for b in 0..=half {
            let mut ra = 1u64;
            let mut rb = 0u64;
            let nb_val = nu_b[b as usize];
            for i in (0..5).rev() {
                let na = (ra * a + rb * nb_val + f[i]) % p;
                let nb = (ra * b + rb * a) % p;
                ra = na;
                rb = nb;
            }
            let weight = if b == 0 { 1 } else { 2 };
            if ra == 0 && rb == 0 {
                n2 += weight;
            } else {
                let norm = (ra * ra + p - (nu * ((rb * rb) % p)) % p) % p;
                if is_sq[norm as usize] {
                    n2 += 2 * weight;
                }
            }
        }
    }
    (n1, n2)
}

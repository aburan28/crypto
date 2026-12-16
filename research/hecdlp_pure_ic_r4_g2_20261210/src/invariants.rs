//! Programmatic curve-admissibility and non-special invariant checks:
//! - Elliptic guard rejecting singular, `j == 0`, `j == 1728`, supersingular, and anomalous curves.
//! - Genus-2 guard rejecting singular, isotrivial `x^5 + a` (and all affine shifts),
//!   dihedral `x^5 + a*x` (and shifts), bielliptic `x^5 + d3*x^3 + d1*x` (and shifts),
//!   non-ordinary Hasse-Witt (`det(H) == 0 mod p`), anomalous (`#J == p^2` or `r == p`),
//!   and low-embedding-degree (`p^k == 1 mod r` for `1 <= k <= 12`) curves.
//! - Exact algebraic Jacobian order certification via 2-prime NTT Cartier-Manin `2x2` matrix +
//!   Newton-Girard `L(T)` (`#C_2(F_{p^2})` for `p <= 2081`, Weil-interval + multi-divisor
//!   annihilation + Lagrange subgroup order certificate up to `p = 16411`).

use crate::field::{
    fadd, fdbl, finv, fmul, fneg, fsqr, fsub, inv_uncounted, is_prime_u64, pow_uncounted, OpCount,
};

const CM_NTT_P1: u64 = 998_244_353;
const CM_NTT_P2: u64 = 1_004_535_809;
const CM_NTT_G: u64 = 3;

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

#[inline]
const fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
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

fn ntt_uncounted_in_place(q: u64, a: &mut [u64], invert: bool) {
    let n = a.len();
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
    while len <= n {
        let mut w_len = pow_uncounted(q, CM_NTT_G, (q - 1) / (len as u64));
        if invert {
            w_len = inv_uncounted(q, w_len);
        }
        let half = len >> 1;
        let mut start = 0usize;
        while start < n {
            let mut w = 1u64;
            for k in 0..half {
                let u = a[start + k];
                let v = ((a[start + k + half] as u128 * w as u128) % (q as u128)) as u64;
                let s = u + v;
                a[start + k] = if s >= q { s - q } else { s };
                a[start + k + half] = if u >= v { u - v } else { u + q - v };
                w = ((w as u128 * w_len as u128) % (q as u128)) as u64;
            }
            start += len;
        }
        len <<= 1;
    }
    if invert {
        let inv_n = inv_uncounted(q, n as u64);
        for slot in a.iter_mut() {
            *slot = ((*slot as u128 * inv_n as u128) % (q as u128)) as u64;
        }
    }
}

fn poly_mul_fast_uncounted(p: u64, a: &[u64], b: &[u64], cap_len: usize) -> Vec<u64> {
    if a.is_empty() || b.is_empty() || cap_len == 0 {
        return Vec::new();
    }
    let raw_len = a.len() + b.len() - 1;
    let keep = raw_len.min(cap_len);
    if a.len().min(b.len()) <= 48 {
        let mut out = vec![0u128; keep];
        for (i, &ai) in a.iter().enumerate() {
            if ai == 0 || i >= keep {
                continue;
            }
            let ai128 = ai as u128;
            let j_lim = b.len().min(keep - i);
            for &bj in &b[..j_lim] {
                // hand-written index below
                let _ = bj;
            }
            for (j, &bj) in b[..j_lim].iter().enumerate() {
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

    let n = raw_len.next_power_of_two();
    let mut a1 = vec![0u64; n];
    let mut b1 = vec![0u64; n];
    let mut a2 = vec![0u64; n];
    let mut b2 = vec![0u64; n];
    a1[..a.len()].copy_from_slice(a);
    b1[..b.len()].copy_from_slice(b);
    a2[..a.len()].copy_from_slice(a);
    b2[..b.len()].copy_from_slice(b);

    ntt_uncounted_in_place(CM_NTT_P1, &mut a1, false);
    ntt_uncounted_in_place(CM_NTT_P1, &mut b1, false);
    for i in 0..n {
        a1[i] = ((a1[i] as u128 * b1[i] as u128) % (CM_NTT_P1 as u128)) as u64;
    }
    ntt_uncounted_in_place(CM_NTT_P1, &mut a1, true);

    ntt_uncounted_in_place(CM_NTT_P2, &mut a2, false);
    ntt_uncounted_in_place(CM_NTT_P2, &mut b2, false);
    for i in 0..n {
        a2[i] = ((a2[i] as u128 * b2[i] as u128) % (CM_NTT_P2 as u128)) as u64;
    }
    ntt_uncounted_in_place(CM_NTT_P2, &mut a2, true);

    let p1_inv_p2 = inv_uncounted(CM_NTT_P2, CM_NTT_P1 % CM_NTT_P2) as u128;
    let p128 = p as u128;
    let mut out = Vec::with_capacity(keep);
    for i in 0..keep {
        let r1 = a1[i];
        let r2 = a2[i];
        let r1_m2 = if r1 >= CM_NTT_P2 { r1 - CM_NTT_P2 } else { r1 };
        let diff = if r2 >= r1_m2 {
            r2 - r1_m2
        } else {
            r2 + CM_NTT_P2 - r1_m2
        };
        let k = ((diff as u128 * p1_inv_p2) % (CM_NTT_P2 as u128)) as u64;
        let exact = (r1 as u128) + (CM_NTT_P1 as u128) * (k as u128);
        out.push((exact % p128) as u64);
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
            acc = poly_mul_fast_uncounted(p, &acc, &base, cap_len);
        }
        e >>= 1;
        if e > 0 {
            base = poly_mul_fast_uncounted(p, &base, &base, cap_len);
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
            c[i] = ((c[i] as u128 + (c[i + 1] as u128 * shift as u128)) % (p as u128)) as u64;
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

/// Enumerate all Weil-admissible `(a_2, n_2, #J)` tuples matching `a_2 == det_hw (mod p)`
/// for a given `a_1 = #C_2(F_p) - (p + 1)`:
/// Real-root Weil Riemann-Hypothesis condition on `u^2 + a_1 u + (a_2 - 2p) = 0`:
/// `D_u = a_1^2 - 4*(a_2 - 2p) >= 0` and `|a_1| + sqrt(D_u) <= 4*sqrt(p)`.
pub fn weil_admissible_a2_candidates(p: u64, a1: i64, det_hw: u64) -> Vec<(i64, u64, u64)> {
    let pi = p as i128;
    let a1i = a1 as i128;
    let lo = -2 * pi;
    let hi = 2 * pi + (a1i * a1i) / 4;
    let det_i = det_hw as i128;

    let rem_lo = lo.rem_euclid(pi);
    let mut cand = lo + (det_i - rem_lo).rem_euclid(pi);
    let four_sqrt_p = 4.0 * (p as f64).sqrt();
    let abs_a1 = (a1.unsigned_abs()) as f64;
    let mut out = Vec::with_capacity(6);

    while cand <= hi {
        let du = a1i * a1i - 4 * (cand - 2 * pi);
        if du >= 0 {
            let s_du = (du as f64).sqrt();
            if abs_a1 + s_du <= four_sqrt_p + 1e-7 {
                let ord = 1 + pi * pi + (pi + 1) * a1i + cand;
                let n2 = 2 * cand + pi * pi + 1 - a1i * a1i;
                if ord > 0 && n2 > 0 {
                    out.push((cand as i64, n2 as u64, ord as u64));
                }
            }
        }
        cand += pi;
    }
    out
}

/// Validate curve non-speciality and return either the exact `CertifiedG2Invariants` (via `#C_2(F_{p^2})`
/// for `p <= 2081`) OR the short list (`<= 5`) of Weil+Cartier-Manin candidate invariants for `p > 2081`
/// to be disambiguated by Jacobian divisor annihilation in `CurveG2::new_general_ordinary`.
pub fn certify_general_ordinary_g2_candidates(
    p: u64,
    f: &[u64; 6],
    squarefree_ok: bool,
) -> Result<Vec<CertifiedG2Invariants>, CurveRejectReason> {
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
    let neg_tr_hw = fneg(p, tr_hw, &mut ops);

    if p <= 2081 {
        let (n1, n2) = count_curve_points_fp_and_fp2(p, f);
        let pi = p as i128;
        let a1 = (n1 as i128) - (pi + 1);
        let num_a2 = a1 * a1 + (n2 as i128) - (pi * pi + 1);
        if num_a2 % 2 != 0 {
            return Err(CurveRejectReason::CartierManinMismatch);
        }
        let a2 = num_a2 / 2;
        if (a1.rem_euclid(pi) as u64) != neg_tr_hw || (a2.rem_euclid(pi) as u64) != det_hw {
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
        return Ok(vec![CertifiedG2Invariants {
            p,
            depressed: dep,
            hasse_witt: hw,
            det_hasse_witt: det_hw,
            n1_fp: n1,
            n2_fp2: n2,
            a1: a1 as i64,
            a2: a2 as i64,
            jacobian_order,
        }]);
    }

    let n1 = count_curve_points_fp_only(p, f);
    let pi = p as i128;
    let a1_i128 = (n1 as i128) - (pi + 1);
    if (a1_i128.rem_euclid(pi) as u64) != neg_tr_hw {
        return Err(CurveRejectReason::CartierManinMismatch);
    }
    let a1 = a1_i128 as i64;
    let cands = weil_admissible_a2_candidates(p, a1, det_hw);
    let mut out = Vec::with_capacity(cands.len());
    for (a2, n2, ord) in cands {
        if ord != p * p {
            out.push(CertifiedG2Invariants {
                p,
                depressed: dep,
                hasse_witt: hw,
                det_hasse_witt: det_hw,
                n1_fp: n1,
                n2_fp2: n2,
                a1,
                a2,
                jacobian_order: ord,
            });
        }
    }
    if out.is_empty() {
        return Err(CurveRejectReason::CartierManinMismatch);
    }
    Ok(out)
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

fn count_curve_points_fp_only(p: u64, f: &[u64; 6]) -> u64 {
    let mut is_sq = vec![false; p as usize];
    for y in 1..=((p - 1) / 2) {
        is_sq[((y as u128 * y as u128) % (p as u128)) as usize] = true;
    }
    let mut n1 = 1u64;
    let p128 = p as u128;
    for x in 0..p {
        let mut acc = 1u128;
        for i in (0..5).rev() {
            acc = (acc * (x as u128) + (f[i] as u128)) % p128;
        }
        let r0 = acc as u64;
        if r0 == 0 {
            n1 += 1;
        } else if is_sq[r0 as usize] {
            n1 += 2;
        }
    }
    n1
}

/// Exact algebraic point count `#C_2(F_p)` and `#C_2(F_{p^2})` via Taylor expansion for `p <= 2081`.
pub fn count_curve_points_fp_and_fp2(p: u64, f: &[u64; 6]) -> (u64, u64) {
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

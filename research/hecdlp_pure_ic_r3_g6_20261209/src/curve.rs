//! Genus-6 general ordinary hyperelliptic curves (`C_6 : y^2 = f_{13}(x)`), Cantor Jacobian
//! arithmetic, mandatory non-special ordinary curve guards (rejecting `j = 0, 1728`, isotrivial
//! `x^{13} + a`, `x^{13} + a x`, singular, non-ordinary, and anomalous instances), and the
//! R2-L1 Balanced Split Even-Model (`Y^2 = F_{14}(X)`) Padé / Half-GCD degree-6 norm transform.

use crate::field::{
    fp_add, fp_inv, fp_mul, fp_neg, fp_pow, fp_sqr, fp_sqrt, fp_sub, OpCounter, Rng64,
};
use crate::poly::{det_fp, lagrange_interp, Poly};

pub const GENUS: usize = 6;

/// Reduced Mumford divisor `(u, v)` on `Jac(C_6)` (`u` monic, `deg(u) <= 6`, `deg(v) < deg(u)`).
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Div6 {
    pub u: Poly,
    pub v: Poly,
}

impl Div6 {
    pub fn zero(p: u64) -> Self {
        Self {
            u: Poly::one(p),
            v: Poly::zero(p),
        }
    }

    pub fn from_point(x: u64, y: u64, p: u64, ops: &mut OpCounter) -> Self {
        Self {
            u: Poly::from_vec(vec![fp_neg(x % p, p, ops), 1], p),
            v: Poly::from_vec(vec![y % p], p),
        }
    }
}

/// Structured rejection reason for non-ordinary / special / degenerate curves.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CurveRejectReason {
    InvalidPrime,
    WrongDegreeOrNonMonic,
    SingularDiscriminant,
    IsotrivialOrExtraAutomorphism,
    NonOrdinaryCartierManin,
    AnomalousOrder,
    LowEmbeddingDegree,
    SpecialEllipticJZero,
    SpecialEllipticJ1728,
}

/// Programmatic check for any elliptic Weierstrass / depressed-cubic cover parameter `x^3 + a x + b`:
/// rejects `Delta = -16(4a^3 + 27b^2) == 0`, `j == 0` (`a == 0`), and `j == 1728` (`b == 0`).
pub fn assert_nonspecial_elliptic(p: u64, a: u64, b: u64) -> Result<(), CurveRejectReason> {
    if p <= 3 {
        return Err(CurveRejectReason::InvalidPrime);
    }
    let a = a % p;
    let b = b % p;
    if a == 0 {
        return Err(CurveRejectReason::SpecialEllipticJZero);
    }
    if b == 0 {
        return Err(CurveRejectReason::SpecialEllipticJ1728);
    }
    let mut ops = OpCounter::new();
    let a3 = fp_pow(a, 3, p, &mut ops);
    let b2 = fp_sqr(b, p, &mut ops);
    let disc_inner = fp_add(
        fp_mul(4 % p, a3, p, &mut ops),
        fp_mul(27 % p, b2, p, &mut ops),
        p,
        &mut ops,
    );
    if disc_inner == 0 {
        return Err(CurveRejectReason::SingularDiscriminant);
    }
    Ok(())
}

/// Compute the `6 x 6` Cartier-Manin matrix `M_{i,j} = [x^{p i - j}] f^{(p-1)/2} mod p`.
pub fn cartier_manin_matrix_g6(f: &Poly, ops: &mut OpCounter) -> Vec<Vec<u64>> {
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
    m_cm
}

/// Check that depressed `f(x - c_{12}/13)` is strictly general asymmetric (non-isotrivial,
/// ruling out `x^{13} + a`, `x^{13} + a x`, `x -> -x` odd-only involutions, and sparse CM forms).
pub fn check_general_asymmetric_f13(f: &Poly) -> Result<(), CurveRejectReason> {
    let p = f.p;
    if p <= 13 {
        return Err(CurveRejectReason::InvalidPrime);
    }
    if f.deg() != 13 || f.lc() != 1 {
        return Err(CurveRejectReason::WrongDegreeOrNonMonic);
    }
    let mut ops = OpCounter::new();
    if f.gcd(&f.deriv(&mut ops), &mut ops).deg() > 0 {
        return Err(CurveRejectReason::SingularDiscriminant);
    }
    // Depress x^{12} coefficient: shift = -c_{12} / 13 mod p
    let c12 = f.coeff(12);
    let shift = fp_neg(
        fp_mul(c12, fp_inv(13 % p, p, &mut ops), p, &mut ops),
        p,
        &mut ops,
    );
    let f_dep = f.compose(&Poly::from_vec(vec![shift, 1], p), &mut ops);
    debug_assert_eq!(f_dep.coeff(12), 0);

    let mut nz_even_interior = 0usize;
    let mut nz_odd_interior = 0usize;
    for k in 2..=11usize {
        if f_dep.coeff(k) != 0 {
            if k % 2 == 0 {
                nz_even_interior += 1;
            } else {
                nz_odd_interior += 1;
            }
        }
    }
    // Require at least 4 nonzero interior coefficients spanning BOTH even and odd degrees
    // (rules out x^13+a, x^13+ax, x^13+ax^7+bx, and odd-only x -> -x involutions).
    if nz_even_interior + nz_odd_interior < 4 || nz_even_interior == 0 || nz_odd_interior == 0 {
        return Err(CurveRejectReason::IsotrivialOrExtraAutomorphism);
    }
    Ok(())
}

/// Full programmatic guard enforcing strictly general ordinary non-special genus-6 curves.
pub fn assert_ordinary_general_g6(
    curve: &HypCurve6,
    ord_opt: Option<u128>,
    r_opt: Option<u128>,
) -> Result<(), CurveRejectReason> {
    check_general_asymmetric_f13(&curve.f)?;
    let mut ops = OpCounter::new();
    let cm = cartier_manin_matrix_g6(&curve.f, &mut ops);
    let det_cm = det_fp(cm, 6, curve.p, &mut ops);
    if det_cm == 0 {
        return Err(CurveRejectReason::NonOrdinaryCartierManin);
    }
    if let Some(ord) = ord_opt {
        let p_u128 = curve.p as u128;
        let p6 = p_u128
            .saturating_mul(p_u128)
            .saturating_mul(p_u128)
            .saturating_mul(p_u128)
            .saturating_mul(p_u128)
            .saturating_mul(p_u128);
        if ord == p6 {
            return Err(CurveRejectReason::AnomalousOrder);
        }
    }
    if let Some(r) = r_opt {
        if r == curve.p as u128 {
            return Err(CurveRejectReason::AnomalousOrder);
        }
        // High embedding degree: p^k != 1 (mod r) for all 1 <= k <= 12
        let mut pk = 1u128;
        let p_mod = (curve.p as u128) % r;
        for _ in 1..=12 {
            pk = crate::field::mod_u128_mul_raw(pk, p_mod, r);
            if pk == 1 {
                return Err(CurveRejectReason::LowEmbeddingDegree);
            }
        }
    }
    Ok(())
}

/// Genus-6 monic imaginary hyperelliptic curve `C_6 : y^2 = f_{13}(x)` over `F_p`.
#[derive(Clone, Debug)]
pub struct HypCurve6 {
    pub p: u64,
    pub f: Poly,
}

impl HypCurve6 {
    /// Construct a validated general ordinary asymmetric genus-6 curve.
    pub fn new_general_ordinary(f: Poly) -> Result<Self, CurveRejectReason> {
        let curve = Self { p: f.p, f };
        assert_ordinary_general_g6(&curve, None, None)?;
        Ok(curve)
    }

    /// Raw constructor (for unit-testing rejection of degenerate/isotrivial inputs).
    pub fn new_unchecked(f: Poly) -> Self {
        Self { p: f.p, f }
    }

    pub fn zero(&self) -> Div6 {
        Div6::zero(self.p)
    }

    pub fn is_zero(&self, d: &Div6) -> bool {
        d.u.deg() == 0 && d.v.is_zero()
    }

    pub fn is_valid_divisor(&self, d: &Div6, ops: &mut OpCounter) -> bool {
        if d.u.p != self.p || d.v.p != self.p {
            return false;
        }
        if d.u.is_zero() || d.u.lc() != 1 || d.u.deg() > GENUS as isize {
            return false;
        }
        if !d.v.is_zero() && d.v.deg() >= d.u.deg() {
            return false;
        }
        let rem = self.f.sub(&d.v.sqr(ops), ops).rem(&d.u, ops);
        rem.is_zero()
    }

    pub fn neg(&self, d: &Div6, ops: &mut OpCounter) -> Div6 {
        Div6 {
            u: d.u.clone(),
            v: d.v.neg(ops),
        }
    }

    pub fn add(&self, a: &Div6, b: &Div6, ops: &mut OpCounter) -> Div6 {
        ops.group_ops += 1;
        if self.is_zero(a) {
            return b.clone();
        }
        if self.is_zero(b) {
            return a.clone();
        }
        let (d1, e1, _e2) = a.u.xgcd(&b.u, ops);
        let (mut u, mut v) = if d1.deg() == 0 {
            let u_prod = a.u.mul(&b.u, ops);
            let diff_v = b.v.sub(&a.v, ops);
            let s = e1.mul(&diff_v, ops).rem(&b.u, ops);
            let v_comp = a.v.add(&a.u.mul(&s, ops), ops).rem(&u_prod, ops);
            (u_prod, v_comp)
        } else {
            let v_sum = a.v.add(&b.v, ops);
            let (d, c1, c2) = d1.xgcd(&v_sum, ops);
            let (u1_div, _) = a.u.div_rem(&d, ops);
            let (u2_div, _) = b.u.div_rem(&d, ops);
            let u_comp = u1_div.mul(&u2_div, ops);
            let term1 = c1
                .mul(&e1, ops)
                .mul(&a.u, ops)
                .mul(&b.v.sub(&a.v, ops), ops);
            let (f_minus_v1sq, _) = self.f.sub(&a.v.sqr(ops), ops).div_rem(&a.u, ops);
            let term2 = c2.mul(&f_minus_v1sq, ops).mul(&a.u, ops);
            let (num_div, _) = term1.add(&term2, ops).div_rem(&d, ops);
            let v_comp = a.v.add(&num_div, ops).rem(&u_comp, ops);
            (u_comp, v_comp)
        };

        while u.deg() > GENUS as isize {
            let (u_next, _) = self.f.sub(&v.sqr(ops), ops).div_rem(&u, ops);
            u = u_next.monic(ops);
            v = v.neg(ops).rem(&u, ops);
        }
        u = u.monic(ops);
        v = v.rem(&u, ops);
        Div6 { u, v }
    }

    pub fn double(&self, a: &Div6, ops: &mut OpCounter) -> Div6 {
        self.add(a, a, ops)
    }

    pub fn scalar_mul(&self, mut k: u128, a: &Div6, ops: &mut OpCounter) -> Div6 {
        let mut acc = self.zero();
        let mut cur = a.clone();
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(&acc, &cur, ops);
            }
            k >>= 1;
            if k > 0 {
                cur = self.double(&cur, ops);
            }
        }
        acc
    }

    /// Sample a well-mixed generic divisor by summing 10 affine curve points.
    pub fn random_divisor(&self, rng: &mut Rng64, ops: &mut OpCounter) -> Div6 {
        let mut acc = self.zero();
        let mut added = 0usize;
        while added < GENUS + 4 {
            let x = rng.range_u64(self.p);
            let fx = self.f.eval(x, ops);
            if let Some(y0) = fp_sqrt(fx, self.p, ops) {
                let y = if rng.next_u64() & 1 == 0 {
                    y0
                } else {
                    fp_neg(y0, self.p, ops)
                };
                let pt = Div6::from_point(x, y, self.p, ops);
                acc = self.add(&acc, &pt, ops);
                added += 1;
            }
        }
        acc
    }

    /// Enumerate all canonical degree-1 non-Weierstrass factor-base pairs `(x, y_can)`
    /// (`0 < y_can <= p/2`) plus all Weierstrass roots (`y == 0`).
    pub fn enumerate_points(&self, ops: &mut OpCounter) -> (Vec<(u64, u64)>, Vec<u64>) {
        let mut fb = Vec::with_capacity((self.p as usize) / 2 + 8);
        let mut weier = Vec::new();
        for x in 0..self.p {
            let fx = self.f.eval(x, ops);
            if fx == 0 {
                weier.push(x);
            } else if let Some(y) = fp_sqrt(fx, self.p, ops) {
                fb.push((x, y));
            }
        }
        (fb, weier)
    }
}

// ── R2-L1: Balanced Split Even-Model (Y^2 = F_{14}(X)) & Degree-6 Padé ──

/// Split even-degree birational model `Y^2 = F_{14}(X)` with rational `infty_+, infty_-`
/// obtained from `y^2 = f_{13}(x)` via a rational non-Weierstrass point `P_0 = (x_0, y_0)`:
/// `X = 1 / (x - x_0)`, `Y = y * X^7 / y_0`.
#[derive(Clone, Debug)]
pub struct SplitEvenModel6 {
    pub p: u64,
    pub x0: u64,
    pub y0: u64,
    pub inv_y0: u64,
    pub f14: Poly,
    /// Truncated Laurent series `Y_infty(X) = X^7 + c_6 X^6 + ... + c_0` with
    /// `deg(F_{14} - Y_infty^2) <= 6`.
    pub y_inf: Poly,
    /// Residual `H(X) = F_{14}(X) - Y_infty(X)^2` (`deg H <= 6`).
    pub h_rem: Poly,
}

/// One Padé / Half-GCD degree-<=6 residual norm candidate from a reduced divisor `(U, V)`.
#[derive(Clone, Debug)]
pub struct PadeCandidate6 {
    pub k_deg_b: usize,
    pub b_poly: Poly,
    pub a_poly: Poly,
    /// Residual polynomial `R(X) = (B^2 F_{14} - A^2) / U(X)` of degree `<= 6`.
    pub r_poly: Poly,
}

impl SplitEvenModel6 {
    /// Construct the split even-degree model from `curve` and the first non-Weierstrass point `(x0, y0)`.
    pub fn from_curve(curve: &HypCurve6, ops: &mut OpCounter) -> Option<Self> {
        let p = curve.p;
        let mut chosen = None;
        for x in 0..p {
            let fx = curve.f.eval(x, ops);
            if fx != 0 {
                if let Some(y) = fp_sqrt(fx, p, ops) {
                    if y != 0 {
                        chosen = Some((x, y));
                        break;
                    }
                }
            }
        }
        let (x0, y0) = chosen?;
        let inv_y0 = fp_inv(y0, p, ops);
        let inv_y0_sq = fp_sqr(inv_y0, p, ops);

        // f_shift(z) = f_{13}(x0 + z) = sum_{k=0}^{13} c_k z^k
        let f_shift = curve.f.compose(&Poly::from_vec(vec![x0, 1], p), ops);
        debug_assert_eq!(f_shift.coeff(0), fp_sqr(y0, p, ops));
        let mut f14_c = vec![0u64; 15];
        for k in 0..=13usize {
            let ck = f_shift.coeff(k);
            f14_c[14 - k] = fp_mul(ck, inv_y0_sq, p, ops);
        }
        let f14 = Poly::from_vec(f14_c, p);
        debug_assert_eq!(f14.deg(), 14);
        debug_assert_eq!(f14.lc(), 1);

        // Compute Y_infty(X) = X^7 + c_6 X^6 + ... + c_0 such that deg(F_{14} - Y_infty^2) <= 6
        let inv2 = p.div_ceil(2);
        let mut yc = vec![0u64; 8];
        yc[7] = 1;
        for idx in (0..7usize).rev() {
            // Coefficient of X^{7 + idx} in Y_infty^2 is 2*yc[7]*yc[idx] + sum_{j=idx+1..7} yc[j]*yc[7+idx-j]
            let target_deg = 7 + idx;
            let mut cross = 0u64;
            for j in (idx + 1)..7 {
                let other = target_deg - j;
                if other < 7 {
                    let prod = fp_mul(yc[j], yc[other], p, ops);
                    cross = fp_add(cross, prod, p, ops);
                }
            }
            let diff = fp_sub(f14.coeff(target_deg), cross, p, ops);
            yc[idx] = fp_mul(diff, inv2, p, ops);
        }
        let y_inf = Poly::from_vec(yc, p);
        let h_rem = f14.sub(&y_inf.sqr(ops), ops);
        debug_assert!(h_rem.deg() <= 6);

        Some(Self {
            p,
            x0,
            y0,
            inv_y0,
            f14,
            y_inf,
            h_rem,
        })
    }

    /// Map an affine point `(x, y)` on `C_6` (`x != x0`) to `(X, Y)` on `Y^2 = F_{14}(X)`.
    pub fn map_point_to_even(&self, x: u64, y: u64, ops: &mut OpCounter) -> Option<(u64, u64)> {
        if x == self.x0 {
            return None;
        }
        let p = self.p;
        let dx = fp_sub(x, self.x0, p, ops);
        let cap_x = fp_inv(dx, p, ops);
        let x2 = fp_sqr(cap_x, p, ops);
        let x4 = fp_sqr(x2, p, ops);
        let x7 = fp_mul(fp_mul(x4, x2, p, ops), cap_x, p, ops);
        let cap_y = fp_mul(fp_mul(y, self.inv_y0, p, ops), x7, p, ops);
        Some((cap_x, cap_y))
    }

    /// Map an affine point `(X, Y)` on `Y^2 = F_{14}(X)` (`X != 0`) back to `(x, y)` on `C_6`.
    /// Note `(X, Y) = (0, 0)` maps to `infty_{C_6}` (`None`).
    pub fn map_point_to_odd(
        &self,
        cap_x: u64,
        cap_y: u64,
        ops: &mut OpCounter,
    ) -> Option<(u64, u64)> {
        if cap_x == 0 {
            return None;
        }
        let p = self.p;
        let inv_x = fp_inv(cap_x, p, ops);
        let x = fp_add(self.x0, inv_x, p, ops);
        let ix2 = fp_sqr(inv_x, p, ops);
        let ix4 = fp_sqr(ix2, p, ops);
        let ix7 = fp_mul(fp_mul(ix4, ix2, p, ops), inv_x, p, ops);
        let y = fp_mul(fp_mul(self.y0, cap_y, p, ops), ix7, p, ops);
        Some((x, y))
    }

    /// Push a reduced degree-6 Mumford divisor `(u, v)` on `C_6` (with `u(x0) != 0`)
    /// onto `(U(X), V(X))` on `Y^2 = F_{14}(X)` (`V^2 == F_{14} mod U`).
    pub fn push_divisor_to_even(&self, d: &Div6, ops: &mut OpCounter) -> Option<(Poly, Poly)> {
        let p = self.p;
        if d.u.deg() != 6 {
            return None;
        }
        let u_shift = d.u.compose(&Poly::from_vec(vec![self.x0, 1], p), ops);
        let a0 = u_shift.coeff(0);
        if a0 == 0 {
            return None;
        }
        let inv_a0 = fp_inv(a0, p, ops);
        let mut cap_u_c = vec![0u64; 7];
        for j in 0..=6usize {
            cap_u_c[6 - j] = fp_mul(u_shift.coeff(j), inv_a0, p, ops);
        }
        let cap_u = Poly::from_vec(cap_u_c, p);
        debug_assert_eq!(cap_u.deg(), 6);
        debug_assert_eq!(cap_u.lc(), 1);

        // Compute X^{-1} mod U(X): since U(0) != 0, X * (-(U - U(0))/X / U(0)) == 1 (mod U)
        let u0 = cap_u.coeff(0);
        if u0 == 0 {
            return None;
        }
        let inv_u0 = fp_inv(u0, p, ops);
        let neg_inv_u0 = fp_neg(inv_u0, p, ops);
        let mut x_inv_c = vec![0u64; 6];
        for (j, slot) in x_inv_c.iter_mut().enumerate() {
            *slot = fp_mul(cap_u.coeff(j + 1), neg_inv_u0, p, ops);
        }
        let x_inv_mod_u = Poly::from_vec(x_inv_c, p);

        // Evaluate v_shift(X^{-1}) mod U(X), then multiply by y0^{-1} * X^7 mod U(X)
        let v_shift = d.v.compose(&Poly::from_vec(vec![self.x0, 1], p), ops);
        let mut v_eval = Poly::zero(p);
        for &coeff in v_shift.c.iter().rev() {
            v_eval = v_eval.mul(&x_inv_mod_u, ops).rem(&cap_u, ops);
            if coeff != 0 {
                v_eval = v_eval.add(&Poly::from_vec(vec![coeff], p), ops);
            }
        }
        let x7_mod_u = crate::poly::poly_pow_x_mod(7, &cap_u, ops);
        let cap_v = v_eval
            .mul(&x7_mod_u, ops)
            .rem(&cap_u, ops)
            .scale(self.inv_y0, ops);
        Some((cap_u, cap_v))
    }

    /// Extract all Half-GCD / Padé approximant candidates `(B_k, r_k)` (`k <= 3`, `deg r_k <= 5 - k`)
    /// from `(U, V)` on `Y^2 = F_{14}(X)`. Each candidate produces a residual norm `R(X)` of
    /// degree `<= 6` (one full degree below odd-model degree-7 pencils!).
    pub fn pade_degree6_norms(
        &self,
        cap_u: &Poly,
        cap_v: &Poly,
        ops: &mut OpCounter,
    ) -> Vec<PadeCandidate6> {
        let p = self.p;
        let w = cap_v.sub(&self.y_inf, ops).rem(cap_u, ops);
        let mut out = Vec::with_capacity(4);

        let mut r0 = cap_u.clone();
        let mut r1 = w;
        let mut t0 = Poly::zero(p);
        let mut t1 = Poly::one(p);

        while !r1.is_zero() {
            let db = t1.deg();
            let dr = r1.deg();
            if (0..=3).contains(&db) && dr <= 5 - db {
                // Verify gcd(B, U) == 1 so no trivial cancellation occurs
                if db == 0 || t1.gcd(cap_u, ops).deg() == 0 {
                    let a_poly = t1.mul(&self.y_inf, ops).add(&r1, ops);
                    let num = t1.sqr(ops).mul(&self.f14, ops).sub(&a_poly.sqr(ops), ops);
                    let (r_poly, rem) = num.div_rem(cap_u, ops);
                    if rem.is_zero() && r_poly.deg() >= 1 && r_poly.deg() <= 6 {
                        out.push(PadeCandidate6 {
                            k_deg_b: db as usize,
                            b_poly: t1.clone(),
                            a_poly,
                            r_poly: r_poly.monic(ops),
                        });
                    }
                }
            }
            if db >= 3 || r1.deg() <= 1 {
                break;
            }
            let (q, r2) = r0.div_rem(&r1, ops);
            let t2 = t0.sub(&q.mul(&t1, ops), ops);
            r0 = r1;
            r1 = r2;
            t0 = t1;
            t1 = t2;
        }
        out
    }

    /// Interpolate the degree-<=3 polynomial `r0(X)` matching `Y_infty(X_j) + r0(X_j) == Y_j`
    /// at 4 distinct even-model points `(X_j, Y_j)`, returning `(U_4, r_0)`.
    pub fn build_u4_pencil_base(
        &self,
        pts4: &[(u64, u64); 4],
        ops: &mut OpCounter,
    ) -> (Poly, Poly) {
        let p = self.p;
        let xs = [pts4[0].0, pts4[1].0, pts4[2].0, pts4[3].0];
        let mut u4 = Poly::one(p);
        let mut ys_diff = [0u64; 4];
        for i in 0..4 {
            u4 = u4.mul(&Poly::from_vec(vec![fp_neg(xs[i], p, ops), 1], p), ops);
            let yi_inf = self.y_inf.eval(xs[i], ops);
            ys_diff[i] = fp_sub(pts4[i].1, yi_inf, p, ops);
        }
        let r0 = lagrange_interp(&xs, &ys_diff, p, ops);
        (u4, r0)
    }

    /// Interpolate the degree-<=2 polynomial `r3(X)` matching `Y_infty(X_j) + r3(X_j) == Y_j`
    /// at 3 distinct even-model points `(X_j, Y_j)` for the R2-L3 Rank-1 Gray-code sliding-window sieve.
    pub fn build_u3_sliding_base(
        &self,
        pts3: &[(u64, u64); 3],
        ops: &mut OpCounter,
    ) -> (Poly, Poly) {
        let p = self.p;
        let xs = [pts3[0].0, pts3[1].0, pts3[2].0];
        let mut u3 = Poly::one(p);
        let mut ys_diff = [0u64; 3];
        for i in 0..3 {
            u3 = u3.mul(&Poly::from_vec(vec![fp_neg(xs[i], p, ops), 1], p), ops);
            let yi_inf = self.y_inf.eval(xs[i], ops);
            ys_diff[i] = fp_sub(pts3[i].1, yi_inf, p, ops);
        }
        let r3 = lagrange_interp(&xs, &ys_diff, p, ops);
        (u3, r3)
    }
}

/// Deterministic check helper used in curve selection: verify `r` has high embedding degree.
pub fn has_high_embedding_degree(p: u64, r: u128) -> bool {
    if r <= 1 || r == p as u128 {
        return false;
    }
    let p_mod = (p as u128) % r;
    let mut cur = 1u128;
    for _ in 1..=12 {
        cur = crate::field::mod_u128_mul_raw(cur, p_mod, r);
        if cur == 1 {
            return false;
        }
    }
    true
}

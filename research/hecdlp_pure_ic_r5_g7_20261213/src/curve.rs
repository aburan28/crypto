//! Strictly ordinary, non-special, general asymmetric genus-7 hyperelliptic curves
//! (`y^2 = f_{15}(x)` with `Aut(C_7) = {+-1}` and Cartier-Manin rank `7`), Cantor arithmetic,
//! and R2-L1 Split Even-Model (`Y^2 = F_{16}(X)`) Pade / Half-GCD degree-7 residual norms.

use crate::field::{
    fp_add, fp_inv, fp_mul, fp_pow, fp_sqr, fp_sub, is_prime_u128, pow_mod_u128, OpCounter, Rng64,
    U256,
};
use crate::poly::{Poly, VecPoly};

pub const GENUS: usize = 7;

/// Programmatic rejection reasons for excluded special/degenerate curves.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CurveRejectReason {
    SingularDiscriminantZero,
    IsotrivialOrSpecialAutomorphism,
    NonOrdinaryCartierManin,
    AnomalousOrder,
    LowEmbeddingDegree,
    SpecialEllipticJInvariant,
    InvalidDegreeOrNotMonic,
}

/// Mandatory elliptic-curve guard (`Delta != 0`, `j != 0`, `j != 1728`) for any short-Weierstrass
/// cubic `y^2 = x^3 + a x + b` over `F_p` (`p > 3`).
pub fn assert_ordinary_nonspecial_elliptic(
    p: u64,
    a: u64,
    b: u64,
) -> Result<(), CurveRejectReason> {
    let ar = a % p;
    let br = b % p;
    let mut ops = OpCounter::new();
    let a3 = fp_mul(p, fp_sqr(p, ar, &mut ops), ar, &mut ops);
    let b2 = fp_sqr(p, br, &mut ops);
    let disc = fp_add(
        p,
        fp_mul(p, 4 % p, a3, &mut ops),
        fp_mul(p, 27 % p, b2, &mut ops),
        &mut ops,
    );
    if disc == 0 {
        return Err(CurveRejectReason::SingularDiscriminantZero);
    }
    if ar == 0 || br == 0 {
        // a == 0 => j == 0; b == 0 => j == 1728!
        return Err(CurveRejectReason::SpecialEllipticJInvariant);
    }
    Ok(())
}

/// Strictly ordinary, non-special, general asymmetric genus-7 curve `C_7 : y^2 = f_{15}(x)`.
#[derive(Clone, Debug)]
pub struct Curve7 {
    pub p: u64,
    pub f: Poly,
    pub cartier_manin_rank: usize,
}

impl Curve7 {
    /// Validates and constructs a general asymmetric ordinary genus-7 curve `y^2 = f_{15}(x)`.
    /// Programmatically rejects:
    /// - non-monic or wrong-degree polynomials,
    /// - singular curves (`gcd(f, f') != 1`),
    /// - isotrivial / cyclic curves (`y^2 = x^{15} + a`, `y^2 = x^{15} + a x`, or `< 3` non-zero interior coeffs),
    /// - non-ordinary curves (Cartier-Manin / Hasse-Witt matrix rank `< 7`).
    pub fn try_new_ordinary_general(p: u64, coeffs: &[u64; 16]) -> Result<Self, CurveRejectReason> {
        if p < 5 || !is_prime_u128(p as u128) || coeffs[15] % p != 1 {
            return Err(CurveRejectReason::InvalidDegreeOrNotMonic);
        }
        let f = Poly::from_slice(coeffs, p);
        if f.deg() != 15 || !f.is_monic() {
            return Err(CurveRejectReason::InvalidDegreeOrNotMonic);
        }
        // Reject isotrivial / sparse special-automorphism families (`x^15 + a`, `x^15 + ax`, etc.).
        let nonzero_interior = (1..15).filter(|&i| f.c[i] != 0).count();
        if nonzero_interior < 3 || f.c[0] == 0 {
            return Err(CurveRejectReason::IsotrivialOrSpecialAutomorphism);
        }
        let mut dummy = OpCounter::new();
        if !f.is_squarefree(p, &mut dummy) {
            return Err(CurveRejectReason::SingularDiscriminantZero);
        }
        let cm_rank = cartier_manin_rank_g7(p, &f);
        if cm_rank != GENUS {
            return Err(CurveRejectReason::NonOrdinaryCartierManin);
        }
        Ok(Self {
            p,
            f,
            cartier_manin_rank: cm_rank,
        })
    }

    /// Validates subgroup order `r` and full order `jac_order` against anomalous & low-embedding-degree rules.
    pub fn validate_order_non_degenerate(
        &self,
        jac_order: Option<u128>,
        r: u128,
    ) -> Result<(), CurveRejectReason> {
        if r == self.p as u128 {
            return Err(CurveRejectReason::AnomalousOrder);
        }
        if let Some(n) = jac_order {
            if n == (self.p as u128).pow(GENUS as u32) {
                return Err(CurveRejectReason::AnomalousOrder);
            }
        }
        // High embedding degree guard: `p^k != 1 (mod r)` for `1 <= k <= 12`.
        for k in 1..=12u128 {
            if pow_mod_u128(self.p as u128, k, r) == 1 {
                return Err(CurveRejectReason::LowEmbeddingDegree);
            }
        }
        Ok(())
    }

    /// Deterministically selects a certified ordinary, general asymmetric genus-7 curve over `F_p`
    /// with a rich degree-1 factor base (`|FB_1| >= (p - 1)/2`).
    pub fn select_canonical_general(p: u64) -> Self {
        let mut rng = Rng64::new(0x2026_1208_0007 ^ p);
        for _ in 0..4096 {
            let mut coeffs = [0u64; 16];
            coeffs[15] = 1;
            for c in coeffs.iter_mut().take(15) {
                *c = 1 + rng.gen_range_u64(p - 1);
            }
            if let Ok(curve) = Self::try_new_ordinary_general(p, &coeffs) {
                let mut dummy = OpCounter::new();
                let mut fb_cnt = 0usize;
                for x in 0..p {
                    let fx = curve.f.eval(x, p, &mut dummy);
                    if fx != 0 && fp_pow(p, fx, (p - 1) / 2, &mut dummy) == 1 {
                        fb_cnt += 1;
                    }
                }
                if fb_cnt >= ((p - 1) / 2) as usize {
                    return curve;
                }
            }
        }
        panic!("failed to select canonical ordinary general genus-7 curve for p={p}");
    }
}

/// Computes the exact rank of the `7 x 7` Cartier-Manin / Hasse-Witt matrix
/// `(M_HW)_{i, j} = coeff(f(x)^{(p-1)/2}, x^{p*i - j}) mod p` (`1 <= i, j <= 7`).
pub fn cartier_manin_rank_g7(p: u64, f: &Poly) -> usize {
    let mut ops = OpCounter::new();
    let max_deg = (7 * p) as usize;
    let base = VecPoly::from_poly(f);
    let mut acc = VecPoly { c: vec![1] };
    let mut cur = base;
    let mut exp = (p - 1) / 2;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = acc.mul(&cur, p, &mut ops);
            if acc.c.len() > max_deg + 1 {
                acc.c.truncate(max_deg + 1);
            }
        }
        exp >>= 1;
        if exp > 0 {
            cur = cur.mul(&cur, p, &mut ops);
            if cur.c.len() > max_deg + 1 {
                cur.c.truncate(max_deg + 1);
            }
        }
    }
    let mut mat = [[0u64; GENUS]; GENUS];
    for (i_idx, row) in mat.iter_mut().enumerate() {
        let i = (i_idx + 1) as u64;
        for (j_idx, cell) in row.iter_mut().enumerate() {
            let j = (j_idx + 1) as u64;
            let idx = (p * i - j) as usize;
            *cell = acc.c.get(idx).copied().unwrap_or(0);
        }
    }
    // Gaussian rank over F_p.
    let mut rank = 0usize;
    for col in 0..GENUS {
        let mut piv = None;
        for (r_idx, row) in mat.iter().enumerate().skip(rank) {
            if row[col] != 0 {
                piv = Some(r_idx);
                break;
            }
        }
        let Some(p_row) = piv else {
            continue;
        };
        mat.swap(rank, p_row);
        let inv_p = fp_inv(p, mat[rank][col], &mut ops);
        for cell in mat[rank].iter_mut().skip(col) {
            *cell = fp_mul(p, *cell, inv_p, &mut ops);
        }
        for r_idx in (rank + 1)..GENUS {
            let factor = mat[r_idx][col];
            if factor != 0 {
                for c in col..GENUS {
                    let sub = fp_mul(p, factor, mat[rank][c], &mut ops);
                    mat[r_idx][c] = fp_sub(p, mat[r_idx][c], sub, &mut ops);
                }
            }
        }
        rank += 1;
    }
    rank
}

/// Reduced Mumford divisor `D = [u(x), v(x)]` on `Jac(C_7)(F_p)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Divisor7 {
    pub u: Poly,
    pub v: Poly,
}

impl Divisor7 {
    #[inline]
    pub fn identity(p: u64) -> Self {
        Self {
            u: Poly::constant(1, p),
            v: Poly::ZERO,
        }
    }

    #[inline]
    pub const fn is_identity(&self) -> bool {
        self.u.len == 1 && self.v.len == 0
    }

    pub fn from_affine_point(x: u64, y: u64, p: u64, ops: &mut OpCounter) -> Self {
        let mut u = Poly::ZERO;
        u.c[0] = if x.is_multiple_of(p) { 0 } else { p - (x % p) };
        if u.c[0] != 0 {
            ops.fadd += 1;
        }
        u.c[1] = 1;
        u.len = 2;
        Self {
            u,
            v: Poly::constant(y % p, p),
        }
    }

    pub fn is_valid(&self, curve: &Curve7, ops: &mut OpCounter) -> bool {
        if !self.u.is_monic() {
            return false;
        }
        let du = self.u.deg();
        if du < 0 || du > GENUS as isize || self.v.deg() >= du {
            return false;
        }
        let v2 = self.v.sqr(curve.p, ops);
        curve
            .f
            .sub(&v2, curve.p, ops)
            .rem(&self.u, curve.p, ops)
            .is_zero()
    }

    #[inline]
    pub fn neg(&self, p: u64, ops: &mut OpCounter) -> Self {
        Self {
            u: self.u,
            v: self.v.neg(p, ops),
        }
    }

    pub fn add(&self, rhs: &Self, curve: &Curve7, ops: &mut OpCounter) -> Self {
        if self.is_identity() {
            return *rhs;
        }
        if rhs.is_identity() {
            return *self;
        }
        if self == rhs {
            return self.double(curve, ops);
        }
        ops.cantor_adds += 1;
        let p = curve.p;
        let (d1, e1, e2) = self.u.xgcd(&rhs.u, p, ops);
        let (mut u, mut v) = if d1.len == 1 {
            let u_prod = self.u.mul(&rhs.u, p, ops);
            let h = rhs
                .v
                .sub(&self.v, p, ops)
                .mul(&e1, p, ops)
                .rem(&rhs.u, p, ops);
            (u_prod, self.v.add(&self.u.mul(&h, p, ops), p, ops))
        } else {
            let (d, c1, c2) = d1.xgcd(&self.v.add(&rhs.v, p, ops), p, ops);
            let s1 = c1.mul(&e1, p, ops);
            let s2 = c1.mul(&e2, p, ops);
            let u1_d = self.u.div_exact(&d, p, ops);
            let u2_d = rhs.u.div_exact(&d, p, ops);
            let u_comp = u1_d.mul(&u2_d, p, ops);
            let t1 = s1.mul(&u1_d, p, ops).mul(&rhs.v, p, ops);
            let t2 = s2.mul(&u2_d, p, ops).mul(&self.v, p, ops);
            let mut v_num = t1.add(&t2, p, ops);
            if !c2.is_zero() {
                let t3 = c2.mul(
                    &self
                        .v
                        .mul(&rhs.v, p, ops)
                        .add(&curve.f, p, ops)
                        .div_exact(&d, p, ops),
                    p,
                    ops,
                );
                v_num = v_num.add(&t3, p, ops);
            }
            (u_comp, v_num.rem(&u_comp, p, ops))
        };
        while u.deg() > GENUS as isize {
            let num = curve.f.sub(&v.sqr(p, ops), p, ops);
            let u_next = num.div_exact(&u, p, ops).make_monic(p, ops);
            let v_next = v.neg(p, ops).rem(&u_next, p, ops);
            u = u_next;
            v = v_next;
        }
        Self { u, v }
    }

    pub fn double(&self, curve: &Curve7, ops: &mut OpCounter) -> Self {
        if self.is_identity() {
            return *self;
        }
        ops.cantor_dbls += 1;
        let p = curve.p;
        let two_v = self.v.add(&self.v, p, ops);
        let (d, s1, s3) = self.u.xgcd(&two_v, p, ops);
        let (mut u, mut v) = if d.len == 1 {
            let u_sq = self.u.sqr(p, ops);
            let q = curve
                .f
                .sub(&self.v.sqr(p, ops), p, ops)
                .div_exact(&self.u, p, ops);
            let h = q.mul(&s3, p, ops).rem(&self.u, p, ops);
            (u_sq, self.v.add(&self.u.mul(&h, p, ops), p, ops))
        } else {
            let u_d = self.u.div_exact(&d, p, ops);
            let u_comp = u_d.sqr(p, ops);
            let t1 = s1.mul(&u_d, p, ops).mul(&self.v, p, ops);
            let t3 = s3.mul(
                &self
                    .v
                    .sqr(p, ops)
                    .add(&curve.f, p, ops)
                    .div_exact(&d, p, ops),
                p,
                ops,
            );
            (u_comp, t1.add(&t3, p, ops).rem(&u_comp, p, ops))
        };
        while u.deg() > GENUS as isize {
            let num = curve.f.sub(&v.sqr(p, ops), p, ops);
            let u_next = num.div_exact(&u, p, ops).make_monic(p, ops);
            let v_next = v.neg(p, ops).rem(&u_next, p, ops);
            u = u_next;
            v = v_next;
        }
        Self { u, v }
    }

    pub fn scalar_mul_u128(&self, mut scalar: u128, curve: &Curve7, ops: &mut OpCounter) -> Self {
        if scalar == 0 || self.is_identity() {
            return Self::identity(curve.p);
        }
        let mut acc = Self::identity(curve.p);
        let mut base = *self;
        while scalar > 0 {
            if scalar & 1 == 1 {
                acc = acc.add(&base, curve, ops);
            }
            scalar >>= 1;
            if scalar > 0 {
                base = base.double(curve, ops);
            }
        }
        acc
    }

    pub fn scalar_mul_u256(&self, scalar: &U256, curve: &Curve7, ops: &mut OpCounter) -> Self {
        let bits = scalar.bit_len();
        if bits == 0 || self.is_identity() {
            return Self::identity(curve.p);
        }
        let mut acc = Self::identity(curve.p);
        for bit in (0..bits).rev() {
            if !acc.is_identity() {
                acc = acc.double(curve, ops);
            }
            if scalar.bit(bit) {
                acc = acc.add(self, curve, ops);
            }
        }
        acc
    }
}

pub fn sample_random_divisor(curve: &Curve7, rng: &mut Rng64, ops: &mut OpCounter) -> Divisor7 {
    let p = curve.p;
    let mut acc = Divisor7::identity(p);
    let mut added = 0usize;
    let mut tries = 0usize;
    while added < GENUS && tries < 256 {
        tries += 1;
        let x = rng.gen_range_u64(p);
        let fx = curve.f.eval(x, p, ops);
        if fx != 0 && fp_pow(p, fx, (p - 1) / 2, ops) == 1 {
            let mut y = tonelli_shanks(p, fx, ops);
            if (rng.next_u64() & 1) == 1 {
                y = p - y;
            }
            acc = acc.add(&Divisor7::from_affine_point(x, y, p, ops), curve, ops);
            added += 1;
        }
    }
    acc
}

/// Samples a genuinely mixed random divisor in `Jac(C_7)(F_p)` by summing `2 * GENUS + 2 = 16`
/// random affine points via Cantor reduction (avoiding the `(1^7)` bias of 7-point sums).
pub fn sample_mixed_random_divisor(
    curve: &Curve7,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Divisor7 {
    let p = curve.p;
    let mut acc = Divisor7::identity(p);
    let mut added = 0usize;
    let mut tries = 0usize;
    while added < 2 * GENUS + 2 && tries < 512 {
        tries += 1;
        let x = rng.gen_range_u64(p);
        let fx = curve.f.eval(x, p, ops);
        if fx != 0 && fp_pow(p, fx, (p - 1) / 2, ops) == 1 {
            let mut y = tonelli_shanks(p, fx, ops);
            if (rng.next_u64() & 1) == 1 {
                y = p - y;
            }
            acc = acc.add(&Divisor7::from_affine_point(x, y, p, ops), curve, ops);
            added += 1;
        }
    }
    acc
}

pub fn tonelli_shanks(p: u64, n: u64, ops: &mut OpCounter) -> u64 {
    let nr = n % p;
    if nr == 0 {
        return 0;
    }
    if p % 4 == 3 {
        return fp_pow(p, nr, (p + 1) / 4, ops);
    }
    let mut q = p - 1;
    let s = q.trailing_zeros();
    q >>= s;
    let mut z = 2u64;
    while fp_pow(p, z, (p - 1) / 2, ops) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(p, z, q, ops);
    let mut t = fp_pow(p, nr, q, ops);
    let mut r = fp_pow(p, nr, q.div_ceil(2), ops);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = fp_mul(p, t, t, ops);
        while tmp != 1 {
            tmp = fp_mul(p, tmp, tmp, ops);
            i += 1;
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = fp_mul(p, b, b, ops);
        }
        m = i;
        c = fp_mul(p, b, b, ops);
        t = fp_mul(p, t, c, ops);
        r = fp_mul(p, r, b, ops);
    }
    r
}

// ── R2-L1: Balanced Split Even-Model `Y^2 = F_{16}(X)` + Pade Residual ───

/// Split even-degree model `Y^2 = F_{16}(X)` birationally equivalent to `y^2 = f_{15}(x)`
/// via `x = x_0 + 1/X`, `Y = y / (y_0 * X^8)` with two rational points at infinity `inf_+, inf_-`.
#[derive(Clone, Debug)]
pub struct SplitEvenModel7 {
    pub p: u64,
    pub x0: u64,
    pub y0: u64,
    pub inv_y0: u64,
    /// Monic degree-16 polynomial `F_{16}(X)`.
    pub f16: Poly,
    /// Truncated Puiseux series `Y_inf(X) = X^8 + c_7 X^7 + ... + c_0` with `deg(F_{16} - Y_inf^2) <= 7`.
    pub y_inf: Poly,
}

impl SplitEvenModel7 {
    /// Transforms odd-model `curve` into a monic split even-degree model `Y^2 = F_{16}(X)`
    /// using a rational point `(x0, y0)` with `y0 != 0`, charging all ops to `setup_ops`.
    pub fn from_odd_curve(curve: &Curve7, x0: u64, y0: u64, setup_ops: &mut OpCounter) -> Self {
        let p = curve.p;
        assert!(
            !y0.is_multiple_of(p),
            "split even-model basepoint must have y0 != 0"
        );
        let inv_y0 = fp_inv(p, y0, setup_ops);
        let inv_y0_sq = fp_sqr(p, inv_y0, setup_ops);

        // Compute `g(t) = f_{15}(x0 + t)` by Taylor / Horner shift, then reverse coefficients:
        // `X^{16} f_{15}(x0 + 1/X) = sum_{k=0}^{15} g_k X^{16 - k}` (note `g_0 = f(x0) = y0^2`,
        // so dividing by `y0^2` makes the `X^{16}` coefficient identically `1`!).
        let mut shifted = Poly::ZERO;
        let mut x_plus_x0 = Poly::ZERO;
        x_plus_x0.c[0] = x0 % p;
        x_plus_x0.c[1] = 1;
        x_plus_x0.len = 2;
        let mut pow_cur = Poly::constant(1, p);
        for k in 0..=15 {
            let ck = curve.f.coeff(k);
            if ck != 0 {
                shifted = shifted.add(&pow_cur.scale(ck, p, setup_ops), p, setup_ops);
            }
            if k < 15 {
                pow_cur = pow_cur.mul(&x_plus_x0, p, setup_ops);
            }
        }
        let mut f16 = Poly::ZERO;
        for k in 0..=15 {
            let gk = shifted.coeff(k);
            if gk != 0 {
                f16.c[16 - k] = fp_mul(p, gk, inv_y0_sq, setup_ops);
            }
        }
        f16.len = 17;
        f16.normalize();
        debug_assert_eq!(f16.deg(), 16);
        debug_assert!(f16.is_monic());

        // Compute exact `Y_inf(X) = X^8 + c_7 X^7 + ... + c_0` so `deg(F_{16} - Y_inf^2) <= 7`.
        let inv2 = fp_inv(p, 2, setup_ops);
        let mut y_inf = Poly::ZERO;
        y_inf.c[8] = 1;
        y_inf.len = 9;
        for m in (0..=7).rev() {
            // Coefficient of `X^{8 + m}` in `Y_inf^2` is `2 * c_m + sum_{i=m+1}^7 c_i * c_{8 + m - i}`.
            let mut cross = 0u64;
            for i in (m + 1)..=7 {
                let j = 8 + m - i;
                if j <= 7 {
                    cross = fp_add(
                        p,
                        cross,
                        fp_mul(p, y_inf.c[i], y_inf.c[j], setup_ops),
                        setup_ops,
                    );
                }
            }
            let diff = fp_sub(p, f16.coeff(8 + m), cross, setup_ops);
            y_inf.c[m] = fp_mul(p, diff, inv2, setup_ops);
        }
        y_inf.normalize();
        debug_assert!(f16.sub(&y_inf.sqr(p, setup_ops), p, setup_ops).deg() <= 7);

        Self {
            p,
            x0,
            y0,
            inv_y0,
            f16,
            y_inf,
        }
    }

    /// Maps an affine odd-model point `(x, y)` (`x != x0`) to even-model `(X, Y)`.
    pub fn odd_to_even_point(&self, x: u64, y: u64, ops: &mut OpCounter) -> Option<(u64, u64)> {
        let p = self.p;
        let dx = fp_sub(p, x % p, self.x0, ops);
        if dx == 0 {
            return None;
        }
        let big_x = fp_inv(p, dx, ops);
        let x2 = fp_sqr(p, big_x, ops);
        let x4 = fp_sqr(p, x2, ops);
        let x8 = fp_sqr(p, x4, ops);
        let big_y = fp_mul(p, fp_mul(p, y % p, self.inv_y0, ops), x8, ops);
        Some((big_x, big_y))
    }

    /// Maps an even-model affine point `(X, Y)` (`X != 0`) back to odd-model `(x, y)`.
    pub fn even_to_odd_point(
        &self,
        big_x: u64,
        big_y: u64,
        ops: &mut OpCounter,
    ) -> Option<(u64, u64)> {
        let p = self.p;
        if big_x.is_multiple_of(p) {
            return None;
        }
        let inv_x = fp_inv(p, big_x, ops);
        let x = fp_add(p, self.x0, inv_x, ops);
        let x2 = fp_sqr(p, inv_x, ops);
        let x4 = fp_sqr(p, x2, ops);
        let x8 = fp_sqr(p, x4, ops);
        let y = fp_mul(p, fp_mul(p, big_y % p, self.y0, ops), x8, ops);
        Some((x, y))
    }

    /// R2-L1 Core: Half-GCD / Pade degree-7 residual norm from an even-model degree-7 divisor `(u_even, v_even)`.
    ///
    /// Computes `r(X) == B(X) * (v_even(X) - Y_inf(X)) (mod u_even(X))` with `deg(B) = k <= 3`,
    /// `deg(r) <= 6 - k`, forms `V_pade = B * Y_inf + r`, and returns `(b_poly, v_pade, r_pade)`
    /// where `r_pade = (B^2 * F_{16} - V_pade^2) / u_even` has **exact degree `<= 7`** (`deg <= g`)!
    pub fn pade_residual_deg7(
        &self,
        u_even: &Poly,
        v_even: &Poly,
        ops: &mut OpCounter,
    ) -> (Poly, Poly, Poly) {
        let p = self.p;
        let w = v_even.sub(&self.y_inf, p, ops).rem(u_even, p, ops);
        let (b_poly, r_poly) = Poly::pade_reconstruct(u_even, &w, 3, p, ops);
        let v_pade = b_poly.mul(&self.y_inf, p, ops).add(&r_poly, p, ops);
        let b2_f16 = b_poly.sqr(p, ops).mul(&self.f16, p, ops);
        let num = b2_f16.sub(&v_pade.sqr(p, ops), p, ops);
        let r_pade = num.div_exact(u_even, p, ops);
        debug_assert!(r_pade.deg() <= GENUS as isize);
        (b_poly, v_pade, r_pade)
    }
}

//! Exact Genus-8 Jacobian order `#J(C_8)(F_p)` and Weil `L`-polynomial engines:
//! 1. `kedlaya_l_polynomial`: p-adic Monsky-Washnitzer cohomology (Kedlaya 2001)
//!    computing exact `L(T) = det(I - T*F)` (`deg = 16`), Newton point counts
//!    `N_1..N_8` (`L(T) = exp(-sum_{r>=1} (N_r - p^r - 1) T^r / r)`), and `#J = L(1)`
//!    for general monic squarefree `y^2 = f_{17}(x)` over `F_p`.
//! 2. `jacobi_sum_order_x17`: exact cyclotomic Jacobi-sum norm in `Z[zeta_{17}]`
//!    for `y^2 = x^{17} + a` over `p = 1 (mod 34)` scaling up to >110-bit Jacobians.

use crate::bigint::{factor_u256, Prng, U256};
use crate::curve::{find_primitive_root_mod_p, Curve8, Div8, GENUS};
use crate::field::pow_mod_u64_uncounted;

/// Certified Jacobian order record for `Jac(C_8)(F_p)`.
#[derive(Clone, Debug)]
pub struct CertifiedOrder {
    pub p: u64,
    pub order: U256,
    /// Largest prime subgroup order `r | #J` with `r^2 \nmid #J`.
    pub prime_subgroup_r: U256,
    /// Cofactor `h = #J / r`.
    pub cofactor_h: U256,
    /// Optional full Weil `L`-polynomial coefficients `a_0..=a_{16}` (`a_0 = 1`).
    pub l_poly: Option<[i128; 2 * GENUS + 1]>,
    /// Optional curve point counts `N_1..=N_8` derived from `L(T)`.
    pub curve_counts_n1_to_n8: Option<[u128; GENUS]>,
}

// ---------------------------------------------------------------------------
// Direct curve point counting `#C_8(F_p)` and `#C_8(F_{p^2})` for cross-checks
// ---------------------------------------------------------------------------

pub fn count_curve_fp(curve: &Curve8) -> u64 {
    let p = curve.p();
    let mut is_sq = vec![0i8; p as usize];
    for y in 1..p {
        let s = ((u128::from(y) * u128::from(y)) % u128::from(p)) as usize;
        is_sq[s] = 1;
    }
    let mut count = 1u64; // point at infinity
    for x in 0..p {
        // Uncounted Horner evaluation for setup verification
        let mut val = 0u64;
        for i in (0..curve.f.n).rev() {
            val = ((u128::from(val) * u128::from(x) + u128::from(curve.f.c[i])) % u128::from(p))
                as u64;
        }
        if val == 0 {
            count += 1;
        } else if is_sq[val as usize] == 1 {
            count += 2;
        }
    }
    count
}

pub fn count_curve_fp2(curve: &Curve8) -> u64 {
    let p = curve.p();
    let mut is_sq = vec![false; p as usize];
    is_sq[0] = true;
    for y in 1..p {
        let s = ((u128::from(y) * u128::from(y)) % u128::from(p)) as usize;
        is_sq[s] = true;
    }
    let nu = (2..p)
        .find(|&z| !is_sq[z as usize])
        .expect("quadratic non-residue exists");
    let mut count = 1u64; // infinity
    for a in 0..p {
        for b in 0..=((p - 1) / 2) {
            // Evaluate f(a + b*sqrt(nu)) in F_p[sqrt(nu)]
            let mut ra = 0u64;
            let mut rb = 0u64;
            let nb = ((u128::from(nu) * u128::from(b)) % u128::from(p)) as u64;
            for i in (0..curve.f.n).rev() {
                let na = ((u128::from(ra) * u128::from(a)
                    + u128::from(rb) * u128::from(nb)
                    + u128::from(curve.f.c[i]))
                    % u128::from(p)) as u64;
                let n_b = ((u128::from(ra) * u128::from(b) + u128::from(rb) * u128::from(a))
                    % u128::from(p)) as u64;
                ra = na;
                rb = n_b;
            }
            let mult = if b == 0 { 1u64 } else { 2u64 };
            if ra == 0 && rb == 0 {
                count += mult;
            } else {
                // Element in F_{p^2}^* is a square in F_{p^2}^* iff its norm to F_p^* is a square in F_p^*!
                let ra2 = (u128::from(ra) * u128::from(ra)) % u128::from(p);
                let rb2 = (u128::from(rb) * u128::from(rb)) % u128::from(p);
                let nu_rb2 = (u128::from(nu) * rb2) % u128::from(p);
                let norm = ((ra2 + u128::from(p) - nu_rb2) % u128::from(p)) as usize;
                if is_sq[norm] {
                    count += 2 * mult;
                }
            }
        }
    }
    count
}

// ---------------------------------------------------------------------------
// Engine B: Exact Cyclotomic Jacobi-Sum Order for C_8: y^2 = x^{17} + a
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct ZCyclo17([i128; 16]); // basis 1, zeta, ..., zeta^{15}; zeta^{16} = -(1 + ... + zeta^{15})

impl ZCyclo17 {
    const ZERO: Self = Self([0; 16]);

    fn one() -> Self {
        let mut c = [0i128; 16];
        c[0] = 1;
        Self(c)
    }

    fn add_zeta_pow(&mut self, exp: usize, coeff: i128) {
        let e = exp % 17;
        if e < 16 {
            self.0[e] += coeff;
        } else {
            for slot in &mut self.0 {
                *slot -= coeff;
            }
        }
    }

    fn conjugate(&self, sigma: usize) -> Self {
        let mut out = Self::ZERO;
        for (i, &c) in self.0.iter().enumerate() {
            if c != 0 {
                out.add_zeta_pow((i * sigma) % 17, c);
            }
        }
        out
    }

    fn mul(&self, rhs: &Self) -> Self {
        let mut raw = [0i128; 31];
        for i in 0..16 {
            let ai = self.0[i];
            if ai == 0 {
                continue;
            }
            for j in 0..16 {
                raw[i + j] += ai * rhs.0[j];
            }
        }
        let mut out = Self::ZERO;
        for (deg, &val) in raw.iter().enumerate() {
            if val != 0 {
                out.add_zeta_pow(deg, val);
            }
        }
        out
    }
}

fn compute_pi1_x17(p: u64, a: u64) -> ZCyclo17 {
    assert_eq!(p % 34, 1);
    let g = find_primitive_root_mod_p(p);
    let omega = pow_mod_u64_uncounted(g, (p - 1) / 17, p);
    let mut omega_pows = [1u64; 17];
    for i in 1..17 {
        omega_pows[i] =
            ((u128::from(omega_pows[i - 1]) * u128::from(omega)) % u128::from(p)) as u64;
    }
    let dlog17 = |x: u64| -> usize {
        let w = pow_mod_u64_uncounted(x, (p - 1) / 17, p);
        omega_pows
            .iter()
            .position(|&v| v == w)
            .expect("w^17 == 1 mod p")
    };
    let mut chi2 = vec![0i128; p as usize];
    for x in 1..p {
        let e = pow_mod_u64_uncounted(x, (p - 1) / 2, p);
        chi2[x as usize] = if e == 1 { 1 } else { -1 };
    }
    let chi2_a = chi2[(a % p) as usize];
    let ind_a = dlog17(a % p);

    // pi_1 = -chi_2(a) * sum_{u=2}^{p-1} zeta_{17}^{ind(a) + ind(u)} * chi_2(1 - u)
    let mut pi1 = ZCyclo17::ZERO;
    for u in 2..p {
        let ind_u = dlog17(u);
        let one_minus_u = p + 1 - u;
        let c = -chi2_a * chi2[one_minus_u as usize];
        pi1.add_zeta_pow((ind_a + ind_u) % 17, c);
    }
    pi1
}

/// Exact `#J(C_8)(F_p) = Norm_{Q(zeta_17)/Q}(1 - pi_1)` for `y^2 = x^{17} + a` (`p = 1 mod 34`).
pub fn jacobi_sum_order_x17(p: u64, a: u64) -> U256 {
    let pi1 = compute_pi1_x17(p, a);
    let mut one_minus_pi = ZCyclo17::one();
    for i in 0..16 {
        one_minus_pi.0[i] -= pi1.0[i];
    }
    // Multiply conjugate pairs (sigma_j * sigma_{17-j}) for j = 1..=8
    let mut pairs = Vec::with_capacity(8);
    for j in 1..=8 {
        let cj = one_minus_pi.conjugate(j);
        let c_bar = one_minus_pi.conjugate(17 - j);
        pairs.push(cj.mul(&c_bar));
    }
    while pairs.len() > 1 {
        let mut next = Vec::with_capacity(pairs.len() / 2);
        for chunk in pairs.chunks(2) {
            next.push(chunk[0].mul(&chunk[1]));
        }
        pairs = next;
    }
    let norm = pairs[0];
    for &c in norm.0.iter().skip(1) {
        assert_eq!(c, 0, "Galois norm must lie in Z");
    }
    assert!(norm.0[0] > 0, "Jacobian order must be positive");
    U256::from_u128(norm.0[0] as u128)
}

/// Exact degree-16 `L`-polynomial `prod_{j=1}^{16} (1 - sigma_j(pi_1)*T)` for `p <= 1021`.
pub fn jacobi_sum_l_poly_x17(p: u64, a: u64) -> [i128; 2 * GENUS + 1] {
    let pi1 = compute_pi1_x17(p, a);
    // Polynomial in T with ZCyclo17 coefficients, degree <= 16
    let mut poly = vec![ZCyclo17::ZERO; 17];
    poly[0] = ZCyclo17::one();
    for (cur_deg, j) in (1..=16).enumerate() {
        let alpha_j = pi1.conjugate(j);
        for d in (0..=cur_deg).rev() {
            let prod = poly[d].mul(&alpha_j);
            for k in 0..16 {
                poly[d + 1].0[k] -= prod.0[k];
            }
        }
    }
    let mut out = [0i128; 17];
    for d in 0..=16 {
        for &val in poly[d].0.iter().skip(1) {
            assert_eq!(val, 0, "L(T) coefficient {d} must lie in Z");
        }
        out[d] = poly[d].0[0];
    }
    out
}

// ---------------------------------------------------------------------------
// Engine A: Kedlaya p-adic Monsky-Washnitzer L-Polynomial for General C_8
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct QpCtx {
    p: u64,
    m: i32,
    p_pows: Vec<U256>, // p^0 ..= p^m
}

impl QpCtx {
    fn new(p: u64, m: i32) -> Self {
        let mut p_pows = Vec::with_capacity((m + 1) as usize);
        let mut cur = U256::ONE;
        p_pows.push(cur);
        for _ in 0..m {
            cur = cur.mul_u64(p);
            p_pows.push(cur);
        }
        Self { p, m, p_pows }
    }

    #[inline]
    fn modulus(&self) -> U256 {
        self.p_pows[self.m as usize]
    }
}

/// `u * p^e + O(p^{e + m})` with `u == 0` or `u % p != 0`, `0 <= u < p^m`.
#[derive(Clone, Copy, Debug)]
struct Qp {
    u: U256,
    e: i32,
}

impl Qp {
    const ZERO: Self = Self {
        u: U256::ZERO,
        e: 0,
    };

    #[inline]
    fn is_zero(&self) -> bool {
        self.u.is_zero()
    }

    fn from_raw(mut u: U256, mut e: i32, ctx: &QpCtx) -> Self {
        let mod_pm = ctx.modulus();
        if u >= mod_pm {
            u = u.div_rem(mod_pm).1;
        }
        if u.is_zero() {
            return Self::ZERO;
        }
        while !u.is_zero() {
            let (q, r) = u.div_rem_u64(ctx.p);
            if r == 0 {
                u = q;
                e += 1;
            } else {
                break;
            }
        }
        if u.is_zero() {
            Self::ZERO
        } else {
            Self { u, e }
        }
    }

    fn from_i128(v: i128, ctx: &QpCtx) -> Self {
        if v == 0 {
            return Self::ZERO;
        }
        let abs_v = v.unsigned_abs();
        let mut e = 0i32;
        let mut rem_v = abs_v;
        let p128 = u128::from(ctx.p);
        while rem_v.is_multiple_of(p128) {
            rem_v /= p128;
            e += 1;
        }
        let mod_pm = ctx.modulus();
        let u_abs = U256::from_u128(rem_v).div_rem(mod_pm).1;
        let u = if v >= 0 { u_abs } else { u_abs.neg_mod(mod_pm) };
        Self { u, e }
    }

    #[inline]
    fn from_i64(v: i64, ctx: &QpCtx) -> Self {
        Self::from_i128(i128::from(v), ctx)
    }

    fn neg(self, ctx: &QpCtx) -> Self {
        if self.is_zero() {
            Self::ZERO
        } else {
            Self {
                u: self.u.neg_mod(ctx.modulus()),
                e: self.e,
            }
        }
    }

    fn add(self, rhs: Self, ctx: &QpCtx) -> Self {
        if self.is_zero() {
            return rhs;
        }
        if rhs.is_zero() {
            return self;
        }
        let (a, b) = if self.e <= rhs.e {
            (self, rhs)
        } else {
            (rhs, self)
        };
        let diff = b.e - a.e;
        if diff >= ctx.m {
            return a;
        }
        let mod_pm = ctx.modulus();
        let b_shifted = b.u.mul_mod(ctx.p_pows[diff as usize], mod_pm);
        let s = a.u.add_mod(b_shifted, mod_pm);
        Self::from_raw(s, a.e, ctx)
    }

    #[inline]
    fn sub(self, rhs: Self, ctx: &QpCtx) -> Self {
        self.add(rhs.neg(ctx), ctx)
    }

    #[inline]
    fn mul(self, rhs: Self, ctx: &QpCtx) -> Self {
        if self.is_zero() || rhs.is_zero() {
            Self::ZERO
        } else {
            Self {
                u: self.u.mul_mod(rhs.u, ctx.modulus()),
                e: self.e + rhs.e,
            }
        }
    }

    #[inline]
    fn inv(self, ctx: &QpCtx) -> Self {
        assert!(!self.is_zero(), "Qp::inv(0)");
        let inv_u = self
            .u
            .inv_mod(ctx.modulus())
            .expect("Qp unit must be invertible mod p^m");
        Self {
            u: inv_u,
            e: -self.e,
        }
    }

    /// Extract signed integer value using `k_digits` of p-adic precision (`k_digits <= m`).
    fn to_signed_i128(self, k_digits: usize, ctx: &QpCtx) -> i128 {
        if self.is_zero() {
            return 0;
        }
        assert!(
            self.e >= 0,
            "expected p-adic integer in L(T), got negative valuation e={}",
            self.e
        );
        let e = self.e as usize;
        if e >= k_digits {
            return 0;
        }
        let mod_pk = ctx.p_pows[k_digits];
        let rem_u = self.u.div_rem(ctx.p_pows[k_digits - e]).1;
        let val = rem_u.mul_mod(ctx.p_pows[e], mod_pk);
        let half = mod_pk.shr1();
        if val <= half {
            val.as_u128_checked().expect("fits u128") as i128
        } else {
            let neg_mag = mod_pk.sub(val).as_u128_checked().expect("fits u128") as i128;
            -neg_mag
        }
    }
}

#[derive(Clone, Debug)]
struct PolyQp {
    c: Vec<Qp>,
}

impl PolyQp {
    fn zero() -> Self {
        Self { c: Vec::new() }
    }

    fn trim(&mut self, min_val_cutoff: i32) {
        while let Some(last) = self.c.last() {
            if last.is_zero() || last.e >= min_val_cutoff {
                self.c.pop();
            } else {
                break;
            }
        }
    }

    #[inline]
    fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    #[inline]
    fn deg(&self) -> usize {
        self.c.len().saturating_sub(1)
    }

    fn add(&self, rhs: &Self, ctx: &QpCtx) -> Self {
        let len = self.c.len().max(rhs.c.len());
        let mut c = Vec::with_capacity(len);
        for i in 0..len {
            let a = self.c.get(i).copied().unwrap_or(Qp::ZERO);
            let b = rhs.c.get(i).copied().unwrap_or(Qp::ZERO);
            c.push(a.add(b, ctx));
        }
        let mut out = Self { c };
        out.trim(ctx.m);
        out
    }

    fn sub(&self, rhs: &Self, ctx: &QpCtx) -> Self {
        let len = self.c.len().max(rhs.c.len());
        let mut c = Vec::with_capacity(len);
        for i in 0..len {
            let a = self.c.get(i).copied().unwrap_or(Qp::ZERO);
            let b = rhs.c.get(i).copied().unwrap_or(Qp::ZERO);
            c.push(a.sub(b, ctx));
        }
        let mut out = Self { c };
        out.trim(ctx.m);
        out
    }

    fn scale(&self, s: Qp, ctx: &QpCtx) -> Self {
        if self.is_zero() || s.is_zero() {
            return Self::zero();
        }
        let mut out = Self {
            c: self.c.iter().map(|&v| v.mul(s, ctx)).collect(),
        };
        out.trim(ctx.m);
        out
    }

    fn mul(&self, rhs: &Self, ctx: &QpCtx) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let mut c = vec![Qp::ZERO; self.c.len() + rhs.c.len() - 1];
        for (i, &ai) in self.c.iter().enumerate() {
            if ai.is_zero() {
                continue;
            }
            for (j, &bj) in rhs.c.iter().enumerate() {
                if !bj.is_zero() {
                    c[i + j] = c[i + j].add(ai.mul(bj, ctx), ctx);
                }
            }
        }
        let mut out = Self { c };
        out.trim(ctx.m);
        out
    }

    fn deriv(&self, ctx: &QpCtx) -> Self {
        if self.c.len() <= 1 {
            return Self::zero();
        }
        let mut c = Vec::with_capacity(self.c.len() - 1);
        for (i, &ci) in self.c.iter().enumerate().skip(1) {
            c.push(ci.mul(Qp::from_i64(i as i64, ctx), ctx));
        }
        let mut out = Self { c };
        out.trim(ctx.m);
        out
    }

    /// Exact division with remainder by `b` (`b` non-zero, typically monic `Q(x)`).
    fn divrem(&self, b: &Self, ctx: &QpCtx) -> (Self, Self) {
        assert!(!b.is_zero());
        if self.c.len() < b.c.len() {
            return (Self::zero(), self.clone());
        }
        let mut r = self.clone();
        let b_deg = b.deg();
        let inv_lead = b.c[b_deg].inv(ctx);
        let mut q = vec![Qp::ZERO; self.c.len() - b.c.len() + 1];
        while !r.is_zero() && r.c.len() >= b.c.len() {
            let r_deg = r.deg();
            let shift = r_deg - b_deg;
            let coef = r.c[r_deg].mul(inv_lead, ctx);
            q[shift] = coef;
            r.c[r_deg] = Qp::ZERO;
            for i in 0..b_deg {
                if !b.c[i].is_zero() {
                    r.c[shift + i] = r.c[shift + i].sub(coef.mul(b.c[i], ctx), ctx);
                }
            }
            r.trim(ctx.m);
        }
        let mut q_poly = Self { c: q };
        q_poly.trim(ctx.m);
        (q_poly, r)
    }

    fn xgcd(a: &Self, b: &Self, ctx: &QpCtx) -> (Self, Self, Self) {
        let mut r0 = a.clone();
        let mut r1 = b.clone();
        let mut s0 = Self {
            c: vec![Qp::from_i64(1, ctx)],
        };
        let mut s1 = Self::zero();
        let mut t0 = Self::zero();
        let mut t1 = Self {
            c: vec![Qp::from_i64(1, ctx)],
        };
        while !r1.is_zero() {
            let (q, r2) = r0.divrem(&r1, ctx);
            r0 = r1;
            r1 = r2;
            let s2 = s0.sub(&q.mul(&s1, ctx), ctx);
            s0 = s1;
            s1 = s2;
            let t2 = t0.sub(&q.mul(&t1, ctx), ctx);
            t0 = t1;
            t1 = t2;
        }
        let inv_lead = r0.c[r0.deg()].inv(ctx);
        (
            r0.scale(inv_lead, ctx),
            s0.scale(inv_lead, ctx),
            t0.scale(inv_lead, ctx),
        )
    }
}

/// Laurent polynomial in `Y = Q(x)` with coefficients in `Qp[x]` of degree `< deg(Q)`:
/// represents `sum_{i=0}^{coeffs.len()-1} coeffs[i](x) * Q(x)^{min_pow + i}`.
#[derive(Clone, Debug)]
struct LaurentQ {
    min_pow: i32,
    coeffs: Vec<PolyQp>,
}

impl LaurentQ {
    fn from_poly(p: PolyQp, q_poly: &PolyQp, ctx: &QpCtx) -> Self {
        let mut cur = p;
        let mut coeffs = Vec::new();
        while !cur.is_zero() {
            let (quo, rem) = cur.divrem(q_poly, ctx);
            coeffs.push(rem);
            cur = quo;
        }
        Self { min_pow: 0, coeffs }
    }

    fn normalize(&mut self, q_poly: &PolyQp, min_pole_keep: i32, ctx: &QpCtx) {
        // Upward carry propagation: `C(x) Q^k = rem(x) Q^k + quo(x) Q^{k+1}`
        let mut idx = 0usize;
        while idx < self.coeffs.len() {
            if self.coeffs[idx].c.len() >= q_poly.c.len() {
                let (quo, rem) = self.coeffs[idx].divrem(q_poly, ctx);
                self.coeffs[idx] = rem;
                if !quo.is_zero() {
                    if idx + 1 == self.coeffs.len() {
                        self.coeffs.push(quo);
                    } else {
                        self.coeffs[idx + 1] = self.coeffs[idx + 1].add(&quo, ctx);
                    }
                }
            }
            idx += 1;
        }
        // Truncate overly deep negative poles below `min_pole_keep`
        if self.min_pow < min_pole_keep {
            let drop = (min_pole_keep - self.min_pow) as usize;
            if drop >= self.coeffs.len() {
                self.coeffs.clear();
                self.min_pow = 0;
            } else {
                self.coeffs.drain(0..drop);
                self.min_pow = min_pole_keep;
            }
        }
        while let Some(first) = self.coeffs.first() {
            if first.is_zero() {
                self.coeffs.remove(0);
                self.min_pow += 1;
            } else {
                break;
            }
        }
        while let Some(last) = self.coeffs.last() {
            if last.is_zero() {
                self.coeffs.pop();
            } else {
                break;
            }
        }
        if self.coeffs.is_empty() {
            self.min_pow = 0;
        }
    }

    fn add(&self, rhs: &Self, q_poly: &PolyQp, min_pole_keep: i32, ctx: &QpCtx) -> Self {
        if self.coeffs.is_empty() {
            return rhs.clone();
        }
        if rhs.coeffs.is_empty() {
            return self.clone();
        }
        let lo = self.min_pow.min(rhs.min_pow);
        let hi =
            (self.min_pow + self.coeffs.len() as i32).max(rhs.min_pow + rhs.coeffs.len() as i32);
        let mut coeffs = vec![PolyQp::zero(); (hi - lo) as usize];
        for (i, c) in self.coeffs.iter().enumerate() {
            let pos = (self.min_pow + i as i32 - lo) as usize;
            coeffs[pos] = coeffs[pos].add(c, ctx);
        }
        for (i, c) in rhs.coeffs.iter().enumerate() {
            let pos = (rhs.min_pow + i as i32 - lo) as usize;
            coeffs[pos] = coeffs[pos].add(c, ctx);
        }
        let mut out = Self {
            min_pow: lo,
            coeffs,
        };
        out.normalize(q_poly, min_pole_keep, ctx);
        out
    }

    fn scale(&self, s: Qp, ctx: &QpCtx) -> Self {
        if s.is_zero() || self.coeffs.is_empty() {
            return Self {
                min_pow: 0,
                coeffs: Vec::new(),
            };
        }
        Self {
            min_pow: self.min_pow,
            coeffs: self.coeffs.iter().map(|c| c.scale(s, ctx)).collect(),
        }
    }

    fn mul(&self, rhs: &Self, q_poly: &PolyQp, min_pole_keep: i32, ctx: &QpCtx) -> Self {
        if self.coeffs.is_empty() || rhs.coeffs.is_empty() {
            return Self {
                min_pow: 0,
                coeffs: Vec::new(),
            };
        }
        let min_pow = self.min_pow + rhs.min_pow;
        let mut coeffs = vec![PolyQp::zero(); self.coeffs.len() + rhs.coeffs.len() - 1];
        for (i, ci) in self.coeffs.iter().enumerate() {
            if ci.is_zero() {
                continue;
            }
            for (j, cj) in rhs.coeffs.iter().enumerate() {
                if !cj.is_zero() {
                    let k_pow = min_pow + (i + j) as i32;
                    // Note: a carry from k_pow == min_pole_keep - 1 can reach min_pole_keep!
                    if k_pow >= min_pole_keep - 1 {
                        coeffs[i + j] = coeffs[i + j].add(&ci.mul(cj, ctx), ctx);
                    }
                }
            }
        }
        let mut out = Self { min_pow, coeffs };
        out.normalize(q_poly, min_pole_keep, ctx);
        out
    }
}

/// Compute exact Weil `L`-polynomial `L(T) = 1 + a_1 T + ... + a_{2g} T^{2g}` for
/// any monic squarefree odd-degree hyperelliptic curve `y^2 = f(x)` (`deg f = 2g + 1`)
/// over `F_p` (`p >= 5`) via Kedlaya's Monsky-Washnitzer algorithm.
pub fn kedlaya_l_polynomial_any_genus(p: u64, f_coeffs: &[u64]) -> Vec<i128> {
    assert!(p >= 5 && f_coeffs.len() >= 4 && f_coeffs.len().is_multiple_of(2));
    let d_q = f_coeffs.len() - 1; // 2g + 1
    let g = d_q / 2;
    let dim = 2 * g;
    assert_eq!(f_coeffs[d_q], 1);

    // Choose p-adic precision: need `p^k_read > 2 * C(2g, g) * p^{g/2}`.
    // At g <= 8, C(16, 8) = 12870, so 2 * 12870 * p^4 <= 25740 * p^4.
    let mut k_read = (g / 2) + 1;
    let mut bound_rem = 2u128 * binomial_u128(dim, g);
    if g % 2 == 1 {
        bound_rem *= p as u128;
    }
    while bound_rem > 0 {
        k_read += 1;
        bound_rem /= p as u128;
    }
    let k_series = k_read + 2; // binomial series terms in (1 + W)^{-1/2} (tame p > 2g + 1)
    let m_prec = (k_read + 3) as i32; // fits u64 (< 2^62) for p in 23..=103 -> 1-insn u128%u64 fast path!
    let ctx = QpCtx::new(p, m_prec);

    let q_poly = PolyQp {
        c: f_coeffs
            .iter()
            .map(|&c| Qp::from_i64(c as i64, &ctx))
            .collect(),
    };
    let dq_poly = q_poly.deriv(&ctx);
    let (gcd_chk, _a_bez, b_bez) = PolyQp::xgcd(&q_poly, &dq_poly, &ctx);
    assert_eq!(gcd_chk.c.len(), 1, "Q and Q' must be coprime in Qp[x]");

    // Compute X_p = x^p in base Q(x)
    let x_laurent = LaurentQ::from_poly(
        PolyQp {
            c: vec![Qp::ZERO, Qp::from_i64(1, &ctx)],
        },
        &q_poly,
        &ctx,
    );
    let mut xp_laurent = LaurentQ::from_poly(
        PolyQp {
            c: vec![Qp::from_i64(1, &ctx)],
        },
        &q_poly,
        &ctx,
    );
    let mut base = x_laurent.clone();
    let mut exp = p;
    while exp > 0 {
        if (exp & 1) == 1 {
            xp_laurent = xp_laurent.mul(&base, &q_poly, 0, &ctx);
        }
        exp >>= 1;
        if exp > 0 {
            base = base.mul(&base, &q_poly, 0, &ctx);
        }
    }

    // Evaluate Q(x^p) in base Q(x) by Horner
    let mut q_of_xp = LaurentQ {
        min_pow: 0,
        coeffs: vec![PolyQp {
            c: vec![Qp::from_i64(1, &ctx)],
        }],
    };
    for i in (0..d_q).rev() {
        q_of_xp = q_of_xp.mul(&xp_laurent, &q_poly, 0, &ctx);
        if f_coeffs[i] != 0 {
            let cst = LaurentQ {
                min_pow: 0,
                coeffs: vec![PolyQp {
                    c: vec![Qp::from_i64(f_coeffs[i] as i64, &ctx)],
                }],
            };
            q_of_xp = q_of_xp.add(&cst, &q_poly, 0, &ctx);
        }
    }
    // Subtract Q(x)^p (`1 * Y^p`) and divide by Q(x)^p (`min_pow -= p`) to get W = Q(x^p)/Q(x)^p - 1
    let mut neg_yp = LaurentQ {
        min_pow: p as i32,
        coeffs: vec![PolyQp {
            c: vec![Qp::from_i64(-1, &ctx)],
        }],
    };
    neg_yp.normalize(&q_poly, 0, &ctx);
    let mut w_series = q_of_xp.add(&neg_yp, &q_poly, 0, &ctx);
    w_series.min_pow -= p as i32;

    let min_pole_sigma = -((k_series as i32) * (p as i32) + ((p as i32 - 1) / 2) + 2);
    // Compute Sigma = sum_{j=0}^{k_series-1} binom(-1/2, j) * W^j
    let mut sigma_series = LaurentQ {
        min_pow: 0,
        coeffs: vec![PolyQp {
            c: vec![Qp::from_i64(1, &ctx)],
        }],
    };
    let mut w_pow = sigma_series.clone();
    let mut binom = Qp::from_i64(1, &ctx);
    let minus_half = Qp::from_i64(-1, &ctx).mul(Qp::from_i64(2, &ctx).inv(&ctx), &ctx);
    for j in 1..k_series {
        w_pow = w_pow.mul(&w_series, &q_poly, min_pole_sigma, &ctx);
        // binom(-1/2, j) = binom(-1/2, j-1) * (-1/2 - (j-1)) / j = binom * (-(2j-1)) / (2j)
        let num = Qp::from_i64(-(2 * (j as i64) - 1), &ctx);
        let den = Qp::from_i64(2 * (j as i64), &ctx).inv(&ctx);
        binom = binom.mul(num, &ctx).mul(den, &ctx);
        let term = w_pow.scale(binom, &ctx);
        sigma_series = sigma_series.add(&term, &q_poly, min_pole_sigma, &ctx);
        let _ = minus_half;
    }

    // Shift Sigma by Q(x)^{-(p-1)/2} and multiply by p:
    let mut base_kernel = sigma_series.scale(Qp::from_i64(p as i64, &ctx), &ctx);
    base_kernel.min_pow -= ((p - 1) / 2) as i32;

    // Also compute x^{p-1} in base Q(x) so for i = 0..2g-1 we step by X_p!
    let mut x_pm1_poly = PolyQp {
        c: vec![Qp::ZERO; p as usize],
    };
    x_pm1_poly.c[(p - 1) as usize] = Qp::from_i64(1, &ctx);
    let mut cur_x_factor = LaurentQ::from_poly(x_pm1_poly, &q_poly, &ctx);

    let two_qp = Qp::from_i64(2, &ctx);
    let mut frob_mat = vec![vec![Qp::ZERO; dim]; dim];

    #[allow(clippy::needless_range_loop)]
    for col in 0..dim {
        if col > 0 {
            cur_x_factor = cur_x_factor.mul(&xp_laurent, &q_poly, min_pole_sigma, &ctx);
        }
        let diff_series = cur_x_factor.mul(&base_kernel, &q_poly, min_pole_sigma, &ctx);

        // Split into negative powers Q^{-m} (m >= 1) and non-negative powers Q^t (t >= 0)
        let m_max = if diff_series.min_pow < 0 {
            (-diff_series.min_pow) as usize
        } else {
            0
        };
        let mut neg_buckets = vec![PolyQp::zero(); m_max + 1]; // index m holds coeff of Q^{-m}
        let mut pos_buckets: Vec<PolyQp> = Vec::new(); // index t holds coeff of Q^t
        for (idx, c_poly) in diff_series.coeffs.iter().enumerate() {
            let k_pow = diff_series.min_pow + idx as i32;
            if k_pow <= 0 {
                let m = (-k_pow) as usize;
                neg_buckets[m] = neg_buckets[m].add(c_poly, &ctx);
            } else {
                let t = k_pow as usize;
                if pos_buckets.len() <= t {
                    pos_buckets.resize(t + 1, PolyQp::zero());
                }
                pos_buckets[t] = pos_buckets[t].add(c_poly, &ctx);
            }
        }

        // 1. Vertical reduction: m = m_max down to 1
        for m in (1..=m_max).rev() {
            let cm = core::mem::replace(&mut neg_buckets[m], PolyQp::zero());
            if cm.is_zero() {
                continue;
            }
            let s_poly = cm.mul(&b_bez, &ctx).divrem(&q_poly, &ctx).1;
            let diff_c = cm.sub(&s_poly.mul(&dq_poly, &ctx), &ctx);
            let (t_poly, _rem) = diff_c.divrem(&q_poly, &ctx);
            let ds = s_poly.deriv(&ctx);
            let scale_ds = two_qp.mul(Qp::from_i64((2 * m - 1) as i64, &ctx).inv(&ctx), &ctx);
            let contrib = t_poly.add(&ds.scale(scale_ds, &ctx), &ctx);
            neg_buckets[m - 1] = neg_buckets[m - 1].add(&contrib, &ctx);
        }

        // 2. Reconstruct ordinary polynomial P_0(x) = neg_buckets[0] + sum_{t>=1} pos_buckets[t] * Q(x)^t
        let mut p0 = if pos_buckets.is_empty() {
            neg_buckets[0].clone()
        } else {
            let mut horner = pos_buckets.last().unwrap().clone();
            for t in (1..(pos_buckets.len() - 1)).rev() {
                horner = horner.mul(&q_poly, &ctx).add(&pos_buckets[t], &ctx);
            }
            horner.mul(&q_poly, &ctx).add(&neg_buckets[0], &ctx)
        };

        // 3. Horizontal reduction: reduce degree d >= 2g down to <= 2g - 1
        while p0.c.len() > dim {
            let deg_cur = p0.deg(); // >= 2g = d_q - 1
            let r = deg_cur - (d_q - 1);
            let lead = p0.c[deg_cur];
            p0.c[deg_cur] = Qp::ZERO;
            if !lead.is_zero() {
                // P_r(x) = sum_{j=0}^{d_q} (2r + j) c_j x^{r + j - 1} (for r=0, j>=1)
                let denom = Qp::from_i64((2 * r + d_q) as i64, &ctx).inv(&ctx);
                let factor = lead.mul(denom, &ctx);
                let j_start = if r == 0 { 1 } else { 0 };
                for (j, &cj) in f_coeffs.iter().enumerate().take(d_q).skip(j_start) {
                    if cj != 0 {
                        let pos = r + j - 1;
                        let coef_j = Qp::from_i64(((2 * r + j) as u64 * cj) as i64, &ctx);
                        p0.c[pos] = p0.c[pos].sub(factor.mul(coef_j, &ctx), &ctx);
                    }
                }
            }
            p0.trim(ctx.m);
        }

        for (row, val) in p0.c.iter().enumerate().take(dim) {
            frob_mat[row][col] = *val;
        }
    }

    // 4. Faddeev-Leverrier for L(T) = det(I - T * frob_mat) = 1 + a_1 T + ... + a_{2g} T^{2g}
    let mut a_coeffs = vec![0i128; dim + 1];
    a_coeffs[0] = 1;
    let mut b_mat = frob_mat.clone();
    for (k, ak_slot) in a_coeffs.iter_mut().enumerate().take(g + 1).skip(1) {
        let mut tr = Qp::ZERO;
        for (i, row) in b_mat.iter().enumerate() {
            tr = tr.add(row[i], &ctx);
        }
        let ak_qp = tr
            .neg(&ctx)
            .mul(Qp::from_i64(k as i64, &ctx).inv(&ctx), &ctx);
        *ak_slot = ak_qp.to_signed_i128(k_read, &ctx);

        if k < g {
            // B_{k+1} = M * (B_k + ak_exact * I)
            let ak_exact = Qp::from_i128(*ak_slot, &ctx);
            for (i, row) in b_mat.iter_mut().enumerate() {
                row[i] = row[i].add(ak_exact, &ctx);
            }
            let mut next_b = vec![vec![Qp::ZERO; dim]; dim];
            for r in 0..dim {
                for s in 0..dim {
                    let m_rs = frob_mat[r][s];
                    if m_rs.is_zero() {
                        continue;
                    }
                    for c in 0..dim {
                        if !b_mat[s][c].is_zero() {
                            next_b[r][c] = next_b[r][c].add(m_rs.mul(b_mat[s][c], &ctx), &ctx);
                        }
                    }
                }
            }
            b_mat = next_b;
        }
    }

    // Complete symmetric half via Weil functional equation `a_{2g - k} = p^{g - k} * a_k`
    for k in 0..g {
        let p_pow = (p as i128).pow((g - k) as u32);
        a_coeffs[dim - k] = p_pow * a_coeffs[k];
    }
    a_coeffs
}

pub fn kedlaya_l_polynomial(curve: &Curve8) -> [i128; 2 * GENUS + 1] {
    let v = kedlaya_l_polynomial_any_genus(curve.p(), &curve.f.c[..curve.f.n]);
    let mut arr = [0i128; 17];
    arr.copy_from_slice(&v);
    arr
}

/// Recover exact curve point counts `N_1..=N_8` from `L(T) = exp(sum_{r>=1} (N_r - p^r - 1) T^r / r)`
/// via Newton's identities (`k * a_k = sum_{i=1}^k s_i * a_{k-i}` where `s_i = N_i - p^i - 1`).
pub fn newton_counts_from_l_poly(p: u64, l_poly: &[i128; 2 * GENUS + 1]) -> [u128; GENUS] {
    let mut s = [0i128; GENUS + 1];
    let mut counts = [0u128; GENUS];
    for k in 1..=GENUS {
        let mut sum_prev = 0i128;
        for i in 1..k {
            sum_prev += s[i] * l_poly[k - i];
        }
        s[k] = (k as i128) * l_poly[k] - sum_prev;
        let p_pow = (p as i128).pow(k as u32);
        let nk = p_pow + 1 + s[k];
        assert!(nk >= 0, "curve point count N_{k} must be non-negative");
        counts[k - 1] = nk as u128;
    }
    counts
}

/// Exact curve point count `#C_8(F_{p^r})` (`r in 3..=4`, used for `p = 17` where `p = 2g + 1`).
fn count_curve_fpr_small(curve: &Curve8, r_ext: usize) -> u64 {
    let p = curve.p();
    assert!((3..=4).contains(&r_ext));
    let mut is_sq = vec![false; p as usize];
    is_sq[0] = true;
    for y in 1..p {
        is_sq[((y * y) % p) as usize] = true;
    }

    // Find a monic irreducible polynomial `m(T)` of degree `r_ext` over `F_p`
    let f_mod = &curve.k;
    let saved = curve.ops();
    let mod_poly = {
        let mut cand = crate::field::Poly::ZERO;
        cand.n = r_ext + 1;
        cand.c[r_ext] = 1;
        let total = p.pow(r_ext as u32);
        let mut found = None;
        for code in 1..total {
            let mut tmp = code;
            for slot in cand.c.iter_mut().take(r_ext) {
                *slot = tmp % p;
                tmp /= p;
            }
            // Irreducible of degree 3 or 4 iff gcd(T^p - T, m) == 1 and (for deg 4) gcd(T^{p^2} - T, m) == 1
            let tp = f_mod.poly_pow_x_mod(p, &cand);
            if f_mod
                .poly_gcd(&f_mod.poly_sub(&tp, &crate::field::Poly::x_poly()), &cand)
                .deg()
                != 0
            {
                continue;
            }
            if r_ext == 4 {
                let tp2 = f_mod.poly_compose_mod(&tp, &tp, &cand);
                if f_mod
                    .poly_gcd(&f_mod.poly_sub(&tp2, &crate::field::Poly::x_poly()), &cand)
                    .deg()
                    != 0
                {
                    continue;
                }
            }
            let tpr = if r_ext == 3 {
                let tp2 = f_mod.poly_compose_mod(&tp, &tp, &cand);
                f_mod.poly_compose_mod(&tp2, &tp, &cand)
            } else {
                let tp2 = f_mod.poly_compose_mod(&tp, &tp, &cand);
                f_mod.poly_compose_mod(&tp2, &tp2, &cand)
            };
            if tpr == crate::field::Poly::x_poly() {
                found = Some(cand);
                break;
            }
        }
        found.expect("irreducible polynomial exists")
    };

    // Fast stack arithmetic in F_{p^r} = F_p[T]/(mod_poly) for r in {3, 4}
    let m_c: [u64; 4] = [mod_poly.c[0], mod_poly.c[1], mod_poly.c[2], mod_poly.c[3]];
    let mul_ext = |a: [u64; 4], b: [u64; 4]| -> [u64; 4] {
        let mut t = [0u64; 7];
        for i in 0..r_ext {
            let ai = a[i];
            if ai == 0 {
                continue;
            }
            for j in 0..r_ext {
                t[i + j] += ai * b[j];
            }
        }
        for v in t.iter_mut().take(2 * r_ext - 1) {
            *v %= p;
        }
        for deg in (r_ext..(2 * r_ext - 1)).rev() {
            let lead = t[deg];
            if lead != 0 {
                let shift = deg - r_ext;
                for j in 0..r_ext {
                    t[shift + j] = (t[shift + j] + p * p - lead * m_c[j]) % p;
                }
            }
        }
        [t[0] % p, t[1] % p, t[2] % p, t[3] % p]
    };

    let norm_exp = (p.pow(r_ext as u32) - 1) / (p - 1);
    let total_elems = p.pow(r_ext as u32);
    let mut n_pts = 1u64; // point at infinity
    let f_len = curve.f.n;
    for code in 0..total_elems {
        let mut tmp = code;
        let mut elem = [0u64; 4];
        for slot in elem.iter_mut().take(r_ext) {
            *slot = tmp % p;
            tmp /= p;
        }
        let mut val = [curve.f.c[f_len - 1], 0, 0, 0];
        for i in (0..(f_len - 1)).rev() {
            val = mul_ext(val, elem);
            val[0] = (val[0] + curve.f.c[i]) % p;
        }
        if val[0] == 0 && val[1] == 0 && val[2] == 0 && val[3] == 0 {
            n_pts += 1;
        } else {
            let mut acc = [1u64, 0, 0, 0];
            let mut base = val;
            let mut e = norm_exp;
            while e > 0 {
                if (e & 1) == 1 {
                    acc = mul_ext(acc, base);
                }
                e >>= 1;
                if e > 0 {
                    base = mul_ext(base, base);
                }
            }
            if is_sq[acc[0] as usize] {
                n_pts += 2;
            }
        }
    }
    curve.reset_ops();
    curve.k.charge(saved);
    n_pts
}

/// Cartier-Manin `L(1) mod p` via Hasse-Witt matrix `H_{i,j} = [x^{p(i+1)-(j+1)}] f(x)^{(p-1)/2}`.
fn cartier_manin_l1_mod_p(curve: &Curve8) -> u64 {
    let p = curve.p();
    let exp = ((p - 1) / 2) as usize;
    // Multiply `f(x)^exp` over `F_p` in a dynamic `Vec<u64>`
    let f_slice = &curve.f.c[..curve.f.n];
    let mut acc = vec![1u64];
    for _ in 0..exp {
        let mut next = vec![0u64; acc.len() + f_slice.len() - 1];
        for (i, &ai) in acc.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            for (j, &bj) in f_slice.iter().enumerate() {
                next[i + j] = (next[i + j] + ai * bj) % p;
            }
        }
        acc = next;
    }
    // We want `det(I_8 - H) mod p` (`T = 1`) by Gaussian elimination over `F_p`!
    let mut mat = [[0u64; GENUS]; GENUS];
    for (i, row) in mat.iter_mut().enumerate() {
        for (j, cell) in row.iter_mut().enumerate() {
            let idx = (p as usize) * (i + 1) - (j + 1);
            let h_ij = acc.get(idx).copied().unwrap_or(0);
            let diag = if i == j { 1u64 } else { 0u64 };
            *cell = (diag + p - h_ij) % p;
        }
    }
    let mut det = 1u64;
    for col in 0..GENUS {
        let Some(piv) = (col..GENUS).find(|&r| mat[r][col] != 0) else {
            return 0;
        };
        if piv != col {
            mat.swap(col, piv);
            det = (p - det) % p;
        }
        let pv = mat[col][col];
        det = (det * pv) % p;
        let inv_pv = crate::field::inv_mod_u64_uncounted(pv, p);
        for r in (col + 1)..GENUS {
            let factor = (mat[r][col] * inv_pv) % p;
            if factor != 0 {
                for c in col..GENUS {
                    let sub = (factor * mat[col][c]) % p;
                    mat[r][c] = (mat[r][c] + p - sub) % p;
                }
            }
        }
    }
    det
}

/// Exact certified Jacobian order at `p = 17` (`p == 2g + 1`, wild infinity where
/// Monsky-Washnitzer overconvergence needs `p > 2g + 1`), combining exact `N_1..N_4`
/// trace Taylor bounds, Cartier-Manin `L(1) mod 17`, and certified window search.
fn exact_order_p17(curve: &Curve8, seed: u64) -> Result<U256, String> {
    let p = curve.p();
    assert_eq!(p, 17);
    let n1 = count_curve_fp(curve) as i128;
    let n2 = count_curve_fp2(curve) as i128;
    let n3 = count_curve_fpr_small(curve, 3) as i128;
    let n4 = count_curve_fpr_small(curve, 4) as i128;

    let pf = p as i128;
    let s1 = n1 - (pf + 1);
    let s2 = n2 - (pf * pf + 1);
    let s3 = n3 - (pf.pow(3) + 1);
    let s4 = n4 - (pf.pow(4) + 1);

    // Real Frobenius trace sums `sum_{j=1}^8 t_j^k`
    let t_sum1 = -s1;
    let t_sum2 = -s2 + 16 * pf;
    let t_sum3 = -s3 + 3 * pf * t_sum1;
    let t_sum4 = -s4 + 4 * pf * t_sum2 - 16 * pf * pf;

    let q1 = (p + 1) as f64;
    let x1 = (t_sum1 as f64) / q1;
    let x2 = (t_sum2 as f64) / q1.powi(2);
    let x3 = (t_sum3 as f64) / q1.powi(3);
    let x4 = (t_sum4 as f64) / q1.powi(4);

    let log_center = 8.0 * q1.ln() - (x1 + x2 / 2.0 + x3 / 3.0 + x4 / 4.0);
    let r_max = 2.0 * (p as f64).sqrt() / q1;
    let delta = 8.0 * r_max.powi(5) / (5.0 * (1.0 - r_max)) + 1.0e-3;
    let lo_raw = (log_center - delta).exp().floor() as u64;
    let hi_raw = (log_center + delta).exp().ceil() as u64;

    let rem17 = cartier_manin_l1_mod_p(curve);
    let lo_mod = lo_raw % p;
    let shift = if rem17 >= lo_mod {
        rem17 - lo_mod
    } else {
        p + rem17 - lo_mod
    };
    let n_start = lo_raw + shift;
    let steps_total = (hi_raw.saturating_sub(n_start)) / p + 1;
    let m = ((steps_total as f64).sqrt().ceil() as u64).max(1);

    let saved = curve.ops();
    let mut rng = Prng::new(seed ^ 0x1717_2026);
    let mut candidates = Vec::new();
    for _ in 0..8 {
        let d0 = curve.random_divisor_counted(&mut rng);
        let d_step = curve.mul_u64(d0, p);
        // Baby steps: `j * (17 * D0)` for `j = 0..=m`
        let mut baby: std::collections::HashMap<Div8, Vec<u64>> =
            std::collections::HashMap::with_capacity((m + 1) as usize);
        let mut cur = Div8::IDENTITY;
        let mut small_ord = false;
        for j in 0..=m {
            if j > 0 && cur.is_identity() {
                small_ord = true;
                break;
            }
            baby.entry(cur).or_default().push(j);
            cur = curve.add(cur, d_step);
        }
        if small_ord {
            continue;
        }
        // Giant steps: `-[n_start] D0 - i * m * (17 * D0)`: match `== j * (17 * D0)` -> `(n_start + (i*m + j)*17) D0 == O`
        let mut giant = curve.neg(curve.mul_u64(d0, n_start));
        let giant_stride = curve.neg(curve.mul_u64(d_step, m));
        let n_giants = steps_total / m + 1;
        for i in 0..=n_giants {
            if let Some(js) = baby.get(&giant) {
                for &j in js {
                    let s = i * m + j;
                    if s <= steps_total {
                        let cand = n_start + s * p;
                        if curve.mul_u64(d0, cand).is_identity() {
                            candidates.push(cand);
                        }
                    }
                }
            }
            giant = curve.add(giant, giant_stride);
        }
        if !candidates.is_empty() {
            break;
        }
    }
    candidates.sort_unstable();
    candidates.dedup();
    let probes: Vec<Div8> = (0..24)
        .map(|_| curve.random_divisor_counted(&mut rng))
        .collect();
    candidates.retain(|&n| probes.iter().all(|&t| curve.mul_u64(t, n).is_identity()));
    curve.reset_ops();
    curve.k.charge(saved);

    match candidates.as_slice() {
        [ord] => Ok(U256::from_u64(*ord)),
        [] => Err("p=17 exact window found 0 order candidates".into()),
        many => Err(format!("p=17 exact window had {} candidates", many.len())),
    }
}

/// Compute and certify `#J(C_8)(F_p)` and its largest multiplicity-1 prime subgroup `r | #J`:
/// - Uses Jacobi sums in `Z[zeta_{17}]` when `curve` is `y^2 = x^{17} + a` (`p = 1 mod 34`),
/// - Uses Kedlaya `p`-adic Monsky-Washnitzer `L(T)` on general monic `y^2 = f_{17}(x)` for `p > 17`
///   and `N_1..N_4` + Cartier-Manin exact window certification at `p = 17`,
/// - Verifies `N_1` (and `N_2` when `p <= 250`) against direct enumeration and
///   verifies `[#J] D == O` on 16 independent random divisors in `Jac(C_8)(F_p)`.
pub fn certify_jacobian_order(curve: &Curve8, verify_seed: u64) -> Result<CertifiedOrder, String> {
    let p = curve.p();
    let (order, l_poly, counts) = if let Some(a) = curve.cyclic_a {
        let ord = jacobi_sum_order_x17(p, a);
        let (lp, cnts) = if p <= 1021 {
            let lp = jacobi_sum_l_poly_x17(p, a);
            let cnts = newton_counts_from_l_poly(p, &lp);
            let n1_emp = count_curve_fp(curve) as u128;
            if cnts[0] != n1_emp {
                return Err(format!("N_1 mismatch: L-poly={} vs enum={n1_emp}", cnts[0]));
            }
            if p <= 250 {
                let n2_emp = count_curve_fp2(curve) as u128;
                if cnts[1] != n2_emp {
                    return Err(format!("N_2 mismatch: L-poly={} vs enum={n2_emp}", cnts[1]));
                }
            }
            (Some(lp), Some(cnts))
        } else {
            (None, None)
        };
        (ord, lp, cnts)
    } else if p == 17 {
        let ord = exact_order_p17(curve, verify_seed)?;
        (ord, None, None)
    } else {
        let lp = kedlaya_l_polynomial(curve);
        let cnts = newton_counts_from_l_poly(p, &lp);
        let n1_emp = count_curve_fp(curve) as u128;
        if cnts[0] != n1_emp {
            return Err(format!(
                "Kedlaya N_1 mismatch: {} vs enum {n1_emp}",
                cnts[0]
            ));
        }
        if p <= 250 {
            let n2_emp = count_curve_fp2(curve) as u128;
            if cnts[1] != n2_emp {
                return Err(format!(
                    "Kedlaya N_2 mismatch: {} vs enum {n2_emp}",
                    cnts[1]
                ));
            }
        }
        let l1: i128 = lp.iter().sum();
        if l1 <= 0 {
            return Err(format!("Invalid non-positive L(1) = {l1}"));
        }
        (U256::from_u128(l1 as u128), Some(lp), Some(cnts))
    };

    // Group-law annihilation certificate on 16 random reduced degree-8 divisors
    let saved_ops = curve.ops();
    let mut rng = Prng::new(verify_seed ^ 0xCE_47_1F_1E_D8);
    for trial in 0..16 {
        let d: Div8 = curve.random_divisor_counted(&mut rng);
        let ann = curve.mul_u256(d, order);
        if !ann.is_identity() {
            return Err(format!(
                "Order certificate failed on random divisor #{trial}: [#J]D != O"
            ));
        }
    }
    curve.reset_ops();
    curve.k.charge(saved_ops);

    let factors = factor_u256(order);
    let best_r = factors
        .iter()
        .rev()
        .find(|&&(q, mult)| mult == 1 && q > U256::from_u64(17))
        .map(|&(q, _)| q)
        .ok_or_else(|| "No multiplicity-1 prime factor r > 17 found in #J".to_string())?;
    let (cofactor_h, rem_zero) = order.div_rem(best_r);
    assert!(rem_zero.is_zero());

    Ok(CertifiedOrder {
        p,
        order,
        prime_subgroup_r: best_r,
        cofactor_h,
        l_poly,
        curve_counts_n1_to_n8: counts,
    })
}

fn binomial_u128(n: usize, k: usize) -> u128 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut acc = 1u128;
    for i in 0..k {
        acc = acc * ((n - i) as u128) / ((i + 1) as u128);
    }
    acc
}

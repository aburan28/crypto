//! Pure algebraic exact Multi-Genus (`g = 2..=9`) Jacobian order `#J(C_g)(F_p)` and Weil
//! `L`-polynomial engine via Kedlaya's `p`-adic Monsky-Washnitzer cohomology
//! (`p > 2g + 1`), strictly pure algebraic cohomology.

use crate::bigint::{factor_u256, Prng, U256};
use crate::curve::{validate_subgroup, CurveG, DivG};

/// Certified Jacobian order record for a general ordinary non-special `Jac(C_g)(F_p)`.
#[derive(Clone, Debug)]
pub struct CertifiedOrder {
    pub genus: usize,
    pub p: u64,
    pub order: U256,
    /// Largest multiplicity-1 prime subgroup order `r | #J` passing `validate_subgroup`.
    pub prime_subgroup_r: U256,
    /// Cofactor `h = #J / r`.
    pub cofactor_h: U256,
    /// Full Weil `L`-polynomial coefficients `a_0..=a_{2g}` (`a_0 = 1`).
    pub l_poly: Vec<i128>,
    /// Curve point counts `N_1..=N_g` derived from `L(T)` via Newton-Girard identities.
    pub curve_counts: Vec<u128>,
}

pub fn count_curve_fp(curve: &CurveG) -> u64 {
    let p = curve.p();
    let mut is_sq = vec![0i8; p as usize];
    for y in 1..p {
        let s = ((u128::from(y) * u128::from(y)) % u128::from(p)) as usize;
        is_sq[s] = 1;
    }
    let mut count = 1u64;
    for x in 0..p {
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

pub fn count_curve_fp2(curve: &CurveG) -> u64 {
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
    let mut count = 1u64;
    for a in 0..p {
        for b in 0..=((p - 1) / 2) {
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
// Kedlaya p-adic Monsky-Washnitzer cohomology (p >= 19)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct QpCtx {
    p: u64,
    m: i32,
    p_pows: Vec<U256>,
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

pub fn kedlaya_l_polynomial_any_genus(p: u64, f_coeffs: &[u64]) -> Vec<i128> {
    assert!(p >= 5 && f_coeffs.len() >= 4 && f_coeffs.len().is_multiple_of(2));
    let d_q = f_coeffs.len() - 1;
    let g = d_q / 2;
    let dim = 2 * g;
    assert_eq!(f_coeffs[d_q], 1);
    assert!(
        p > d_q as u64,
        "tame odd-model Kedlaya requires p > 2g + 1 = {d_q}"
    );

    // Need exact p^{k_read} > 2 * C(2g, g) * p^{g/2} (for g=8: p^{k_read - 4} > 25,740).
    let mut k_read = g.div_ceil(2);
    let target_bound = 2u128 * binomial_u128(dim, g);
    let mut p_extra = 1u128;
    while p_extra <= target_bound {
        k_read += 1;
        p_extra *= p as u128;
    }
    let extra_guard = if p <= 37 { 2 } else { 1 };
    let k_series = k_read + 2 + extra_guard;
    let m_prec = (k_read + 3 + extra_guard) as i32;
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
    let mut base = x_laurent;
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
    let mut sigma_series = LaurentQ {
        min_pow: 0,
        coeffs: vec![PolyQp {
            c: vec![Qp::from_i64(1, &ctx)],
        }],
    };
    let mut w_pow = sigma_series.clone();
    let mut binom = Qp::from_i64(1, &ctx);
    for j in 1..k_series {
        w_pow = w_pow.mul(&w_series, &q_poly, min_pole_sigma, &ctx);
        let num = Qp::from_i64(-(2 * (j as i64) - 1), &ctx);
        let den = Qp::from_i64(2 * (j as i64), &ctx).inv(&ctx);
        binom = binom.mul(num, &ctx).mul(den, &ctx);
        let term = w_pow.scale(binom, &ctx);
        sigma_series = sigma_series.add(&term, &q_poly, min_pole_sigma, &ctx);
    }

    let mut base_kernel = sigma_series.scale(Qp::from_i64(p as i64, &ctx), &ctx);
    base_kernel.min_pow -= ((p - 1) / 2) as i32;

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

        let m_max = if diff_series.min_pow < 0 {
            (-diff_series.min_pow) as usize
        } else {
            0
        };
        let mut neg_buckets = vec![PolyQp::zero(); m_max + 1];
        let mut pos_buckets: Vec<PolyQp> = Vec::new();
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

        let mut p0 = if pos_buckets.is_empty() {
            neg_buckets[0].clone()
        } else {
            let mut horner = pos_buckets.last().unwrap().clone();
            for t in (1..(pos_buckets.len() - 1)).rev() {
                horner = horner.mul(&q_poly, &ctx).add(&pos_buckets[t], &ctx);
            }
            horner.mul(&q_poly, &ctx).add(&neg_buckets[0], &ctx)
        };

        while p0.c.len() > dim {
            let deg_cur = p0.deg();
            let r = deg_cur - (d_q - 1);
            let lead = p0.c[deg_cur];
            p0.c[deg_cur] = Qp::ZERO;
            if !lead.is_zero() {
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

    for k in 0..g {
        let p_pow = (p as i128).pow((g - k) as u32);
        a_coeffs[dim - k] = p_pow * a_coeffs[k];
    }
    a_coeffs
}

pub fn kedlaya_l_polynomial(curve: &CurveG) -> Vec<i128> {
    kedlaya_l_polynomial_any_genus(curve.p(), &curve.f.c[..curve.f.n])
}

pub fn newton_counts_from_l_poly(p: u64, genus: usize, l_poly: &[i128]) -> Vec<u128> {
    let mut s = vec![0i128; genus + 1];
    let mut counts = vec![0u128; genus];
    for k in 1..=genus {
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

/// Pure algebraic Jacobian order certification via Kedlaya `L(T)` (`p > 2g + 1`),
/// cross-checked against direct `#C_g(F_p)`, `#C_g(F_{p^2})` (when `p <= 200`),
/// `[#J] D == O` on 16 random divisors, and `validate_subgroup` (non-anomalous,
/// embedding degree > 12, prime `r`, `4 * |FB|^2 < r`).
pub fn certify_jacobian_order(
    curve: &CurveG,
    verify_seed: u64,
    max_fb_cap: Option<usize>,
) -> Result<CertifiedOrder, String> {
    certify_jacobian_order_min_bits(curve, verify_seed, max_fb_cap, 0)
}

pub fn certify_jacobian_order_min_bits(
    curve: &CurveG,
    verify_seed: u64,
    max_fb_cap: Option<usize>,
    min_r_bits: u32,
) -> Result<CertifiedOrder, String> {
    let p = curve.p();
    let g = curve.genus;
    let lp = kedlaya_l_polynomial(curve);
    let cnts = newton_counts_from_l_poly(p, g, &lp);
    let n1_emp = count_curve_fp(curve) as u128;
    if cnts[0] != n1_emp {
        return Err(format!(
            "Kedlaya N_1 mismatch: {} vs enum {n1_emp}",
            cnts[0]
        ));
    }
    let l1: i128 = lp.iter().sum();
    if l1 <= 0 {
        return Err(format!("Invalid non-positive L(1) = {l1}"));
    }
    let order = U256::from_u128(l1 as u128);

    let factors = factor_u256(order);
    let natural_fb = count_non_weierstrass_pairs(curve);
    let fb_upper = match max_fb_cap {
        Some(cap) => natural_fb.min(cap),
        None => natural_fb,
    };
    let best_r = factors
        .iter()
        .rev()
        .find(|&&(q, mult)| {
            mult == 1
                && q.bits() >= min_r_bits
                && validate_subgroup(p, g, order, q, Some(fb_upper)).is_ok()
        })
        .map(|&(q, _)| q)
        .ok_or_else(|| {
            format!(
                "No multiplicity-1 non-anomalous high-embedding prime r >= 2^{min_r_bits} satisfying 4*|FB|^2 < r (|FB|={fb_upper})"
            )
        })?;

    if p <= 200 {
        let n2_emp = count_curve_fp2(curve) as u128;
        if cnts[1] != n2_emp {
            return Err(format!(
                "Kedlaya N_2 mismatch: {} vs enum {n2_emp}",
                cnts[1]
            ));
        }
    }

    let saved_ops = curve.ops();
    let saved_jops = curve.jops();
    let mut rng = Prng::new(verify_seed ^ 0xCE_47_1F_1E_D8 ^ (g as u64));
    for trial in 0..16 {
        let d: DivG = curve.random_divisor_counted(&mut rng);
        let ann = curve.mul_u256(d, order);
        if !ann.is_identity() {
            curve.restore_counters(saved_ops, saved_jops);
            return Err(format!(
                "Order certificate failed on random divisor #{trial}: [#J]D != O"
            ));
        }
    }
    curve.restore_counters(saved_ops, saved_jops);

    let (cofactor_h, rem_zero) = order.div_rem(best_r);
    assert!(rem_zero.is_zero());

    Ok(CertifiedOrder {
        genus: g,
        p,
        order,
        prime_subgroup_r: best_r,
        cofactor_h,
        l_poly: lp,
        curve_counts: cnts,
    })
}

/// Count distinct non-Weierstrass `x in F_p` with `f(x)` a non-zero square (`|FB|`).
pub fn count_non_weierstrass_pairs(curve: &CurveG) -> usize {
    let p = curve.p();
    let mut is_sq = vec![false; p as usize];
    for y in 1..p {
        let s = ((u128::from(y) * u128::from(y)) % u128::from(p)) as usize;
        is_sq[s] = true;
    }
    let mut pairs = 0usize;
    for x in 0..p {
        let mut val = 0u64;
        for i in (0..curve.f.n).rev() {
            val = ((u128::from(val) * u128::from(x) + u128::from(curve.f.c[i])) % u128::from(p))
                as u64;
        }
        if val != 0 && is_sq[val as usize] {
            pairs += 1;
        }
    }
    pairs
}

/// Deterministically sample a general ordinary non-special Genus-`g` curve over `F_p`
/// (`p > 2g + 1`) whose certified Jacobian order contains a large multiplicity-1 prime
/// subgroup `r` passing all non-anomalous, embedding-degree, and `4*|FB|^2 < r` gates.
pub fn sample_ordinary_general_with_r(
    p: u64,
    genus: usize,
    seed: u64,
    min_r_bits: u32,
    max_fb_cap: Option<usize>,
) -> Result<(CurveG, CertifiedOrder), String> {
    let min_fb = genus + 3;
    for attempt in 0..512u64 {
        let curve =
            CurveG::sample_general_ordinary(p, genus, seed.wrapping_add(attempt.wrapping_mul(17)));
        if count_non_weierstrass_pairs(&curve) < min_fb {
            continue;
        }
        if let Ok(ord) =
            certify_jacobian_order_min_bits(&curve, seed ^ attempt, max_fb_cap, min_r_bits)
        {
            return Ok((curve, ord));
        }
    }
    Err(format!(
        "Failed to find general ordinary genus-{genus} curve at p={p} with r >= 2^{min_r_bits}"
    ))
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

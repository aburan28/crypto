//! Stack-allocated dense polynomials over `F_p`, modular residue rings `F_p[x]/(u)`,
//! Pellet-Stickelberger discriminant characters, Cantor-Zassenhaus, and deterministic
//! quadratic/cubic/quartic factor extractors with exact operation counting.

use crate::field::{
    fp_add, fp_batch_inv, fp_inv, fp_mul, fp_neg, fp_sqr, fp_sub, FieldTables, OpCounter,
    SplitMix64,
};

/// Stack capacity covering all `g = 5` Cantor intermediates (`deg <= 20`) and
/// `Phi_5` polynomial-cubic constructions (`deg F_{12}^2 = 24`).
pub const POLY_CAP: usize = 28;

/// Polynomial over `F_p` stored lowest degree first (`c[0..n]`, `c[n - 1] != 0` when `n > 0`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Poly {
    pub c: [u64; POLY_CAP],
    pub n: usize,
}

impl Default for Poly {
    fn default() -> Self {
        Self::ZERO
    }
}

impl Poly {
    pub const ZERO: Poly = Poly {
        c: [0; POLY_CAP],
        n: 0,
    };

    #[inline]
    pub fn constant(a: u64, p: u64) -> Self {
        let v = a % p;
        if v == 0 {
            Self::ZERO
        } else {
            let mut q = Self::ZERO;
            q.c[0] = v;
            q.n = 1;
            q
        }
    }

    #[inline]
    pub fn x_minus(root: u64, p: u64) -> Self {
        let mut q = Self::ZERO;
        q.c[0] = if root == 0 { 0 } else { p - (root % p) };
        q.c[1] = 1;
        q.n = 2;
        q
    }

    pub fn from_slice(s: &[u64], p: u64) -> Self {
        assert!(s.len() <= POLY_CAP, "polynomial exceeds POLY_CAP");
        let mut q = Self::ZERO;
        for (i, &v) in s.iter().enumerate() {
            q.c[i] = v % p;
        }
        q.n = s.len();
        q.trim();
        q
    }

    #[inline]
    pub fn trim(&mut self) {
        while self.n > 0 && self.c[self.n - 1] == 0 {
            self.n -= 1;
        }
    }

    #[inline]
    pub const fn is_zero(&self) -> bool {
        self.n == 0
    }

    #[inline]
    pub const fn deg(&self) -> usize {
        self.n.saturating_sub(1)
    }

    #[inline]
    pub const fn lead(&self) -> u64 {
        if self.n == 0 {
            0
        } else {
            self.c[self.n - 1]
        }
    }

    #[inline]
    pub fn as_slice(&self) -> &[u64] {
        &self.c[..self.n]
    }

    pub fn add(&self, b: &Poly, p: u64, ops: &mut OpCounter) -> Poly {
        let mut q = Poly::ZERO;
        let n = self.n.max(b.n);
        for i in 0..n {
            q.c[i] = fp_add(p, self.c[i], b.c[i], ops);
        }
        q.n = n;
        q.trim();
        q
    }

    pub fn sub(&self, b: &Poly, p: u64, ops: &mut OpCounter) -> Poly {
        let mut q = Poly::ZERO;
        let n = self.n.max(b.n);
        for i in 0..n {
            q.c[i] = fp_sub(p, self.c[i], b.c[i], ops);
        }
        q.n = n;
        q.trim();
        q
    }

    pub fn neg(&self, p: u64, ops: &mut OpCounter) -> Poly {
        let mut q = Poly::ZERO;
        for i in 0..self.n {
            q.c[i] = fp_neg(p, self.c[i], ops);
        }
        q.n = self.n;
        q
    }

    pub fn scale(&self, s: u64, p: u64, ops: &mut OpCounter) -> Poly {
        if s == 0 || self.is_zero() {
            return Poly::ZERO;
        }
        if s == 1 {
            return *self;
        }
        let mut q = Poly::ZERO;
        for i in 0..self.n {
            q.c[i] = fp_mul(p, self.c[i], s, ops);
        }
        q.n = self.n;
        q.trim();
        q
    }

    pub fn mul(&self, b: &Poly, p: u64, ops: &mut OpCounter) -> Poly {
        if self.is_zero() || b.is_zero() {
            return Poly::ZERO;
        }
        let out_n = self.n + b.n - 1;
        assert!(out_n <= POLY_CAP, "Poly::mul overflow ({out_n})");
        let mut acc = [0u128; POLY_CAP];
        for i in 0..self.n {
            let ai = u128::from(self.c[i]);
            for j in 0..b.n {
                acc[i + j] += ai * u128::from(b.c[j]);
            }
        }
        ops.fmul += (self.n * b.n) as u64;
        ops.fadd += ((self.n - 1) * (b.n - 1)) as u64;
        let mut q = Poly::ZERO;
        let pm = u128::from(p);
        for i in 0..out_n {
            q.c[i] = (acc[i] % pm) as u64;
        }
        q.n = out_n;
        q.trim();
        q
    }

    /// Symmetric polynomial squaring charging `n` squarings (`fsqr`) and `n(n-1)/2` products (`fmul`).
    pub fn sqr(&self, p: u64, ops: &mut OpCounter) -> Poly {
        if self.is_zero() {
            return Poly::ZERO;
        }
        let out_n = 2 * self.n - 1;
        assert!(out_n <= POLY_CAP, "Poly::sqr overflow ({out_n})");
        let mut acc = [0u128; POLY_CAP];
        for i in 0..self.n {
            let ai = u128::from(self.c[i]);
            acc[2 * i] += ai * ai;
            for j in (i + 1)..self.n {
                let prod = ai * u128::from(self.c[j]);
                acc[i + j] += 2 * prod;
            }
        }
        ops.fsqr += self.n as u64;
        ops.fmul += (self.n * (self.n - 1) / 2) as u64;
        ops.fadd += (self.n * (self.n - 1)) as u64;
        let mut q = Poly::ZERO;
        let pm = u128::from(p);
        for i in 0..out_n {
            q.c[i] = (acc[i] % pm) as u64;
        }
        q.n = out_n;
        q.trim();
        q
    }

    pub fn divrem(&self, b: &Poly, p: u64, ops: &mut OpCounter) -> (Poly, Poly) {
        assert!(!b.is_zero(), "Poly::divrem by zero");
        let mut r = *self;
        let mut q = Poly::ZERO;
        if r.n < b.n {
            return (q, r);
        }
        let db = b.deg();
        let monic = b.lead() == 1;
        let inv_lead = if monic { 1 } else { fp_inv(p, b.lead(), ops) };
        while r.n >= b.n && !r.is_zero() {
            let shift = r.deg() - db;
            let coef = if monic {
                r.lead()
            } else {
                fp_mul(p, r.lead(), inv_lead, ops)
            };
            q.c[shift] = coef;
            for j in 0..db {
                let t = fp_mul(p, coef, b.c[j], ops);
                r.c[shift + j] = fp_sub(p, r.c[shift + j], t, ops);
            }
            r.c[shift + db] = 0;
            r.trim();
        }
        q.n = self.n - b.n + 1;
        q.trim();
        (q, r)
    }

    #[inline]
    pub fn rem(&self, b: &Poly, p: u64, ops: &mut OpCounter) -> Poly {
        self.divrem(b, p, ops).1
    }

    /// Exact quotient `self / b` for monic `b` dividing `self` (no remainder check overhead).
    pub fn div_exact_monic(&self, b: &Poly, p: u64, ops: &mut OpCounter) -> Poly {
        debug_assert!(!b.is_zero() && b.lead() == 1);
        if self.is_zero() || self.n < b.n {
            return Poly::ZERO;
        }
        let db = b.deg();
        let mut r = *self;
        let mut q = Poly::ZERO;
        let q_len = self.n - db;
        for shift in (0..q_len).rev() {
            let coef = r.c[shift + db];
            q.c[shift] = coef;
            if coef != 0 {
                for j in 0..db {
                    let t = fp_mul(p, coef, b.c[j], ops);
                    r.c[shift + j] = fp_sub(p, r.c[shift + j], t, ops);
                }
            }
        }
        q.n = q_len;
        q.trim();
        q
    }

    pub fn monic(&self, p: u64, ops: &mut OpCounter) -> Poly {
        if self.is_zero() || self.lead() == 1 {
            return *self;
        }
        let inv = fp_inv(p, self.lead(), ops);
        let mut q = Poly::ZERO;
        for i in 0..(self.n - 1) {
            q.c[i] = fp_mul(p, self.c[i], inv, ops);
        }
        q.c[self.n - 1] = 1;
        q.n = self.n;
        q
    }

    pub fn gcd_monic(&self, b: &Poly, p: u64, ops: &mut OpCounter) -> Poly {
        let (mut r0, mut r1) = (*self, *b);
        while !r1.is_zero() {
            let rem = r0.rem(&r1, p, ops);
            r0 = r1;
            r1 = rem;
        }
        r0.monic(p, ops)
    }

    /// Extended Euclidean algorithm returning `(g, s, t)` with `g` monic and `s*self + t*b = g`.
    pub fn xgcd(&self, b: &Poly, p: u64, ops: &mut OpCounter) -> (Poly, Poly, Poly) {
        let (mut r0, mut r1) = (*self, *b);
        let (mut s0, mut s1) = (Poly::constant(1, p), Poly::ZERO);
        let (mut t0, mut t1) = (Poly::ZERO, Poly::constant(1, p));
        while !r1.is_zero() {
            let (q, r) = r0.divrem(&r1, p, ops);
            r0 = r1;
            r1 = r;
            let qs1 = q.mul(&s1, p, ops);
            let s_next = s0.sub(&qs1, p, ops);
            s0 = s1;
            s1 = s_next;
            let qt1 = q.mul(&t1, p, ops);
            let t_next = t0.sub(&qt1, p, ops);
            t0 = t1;
            t1 = t_next;
        }
        if r0.is_zero() || r0.lead() == 1 {
            return (r0, s0, t0);
        }
        let inv = fp_inv(p, r0.lead(), ops);
        (
            r0.scale(inv, p, ops),
            s0.scale(inv, p, ops),
            t0.scale(inv, p, ops),
        )
    }

    /// Horner evaluation of `self` at `x`.
    #[inline]
    pub fn eval(&self, x: u64, p: u64, ops: &mut OpCounter) -> u64 {
        if self.n == 0 {
            return 0;
        }
        let mut acc = self.c[self.n - 1];
        for i in (0..(self.n - 1)).rev() {
            acc = fp_add(p, fp_mul(p, acc, x, ops), self.c[i], ops);
        }
        acc
    }

    pub fn deriv(&self, p: u64, ops: &mut OpCounter) -> Poly {
        if self.n <= 1 {
            return Poly::ZERO;
        }
        let mut q = Poly::ZERO;
        for i in 1..self.n {
            q.c[i - 1] = fp_mul(p, self.c[i], (i as u64) % p, ops);
        }
        q.n = self.n - 1;
        q.trim();
        q
    }

    /// Composition `self(inner(x))`.
    pub fn compose(&self, inner: &Poly, p: u64, ops: &mut OpCounter) -> Poly {
        if self.n == 0 {
            return Poly::ZERO;
        }
        let mut acc = Poly::constant(self.c[self.n - 1], p);
        for i in (0..(self.n - 1)).rev() {
            acc = acc.mul(inner, p, ops);
            acc = acc.add(&Poly::constant(self.c[i], p), p, ops);
        }
        acc
    }
}

/// Build `u(x) = prod_i (x - xs[i])` and the unique degree-`< k` Lagrange/Newton interpolant
/// `v(x)` satisfying `v(xs[i]) = ys[i]` using a single Montgomery batch inversion over all
/// `k(k-1)/2` pairwise differences `(xs[j] - xs[i])`.
pub fn build_mumford_from_points(
    p: u64,
    xs: &[u64],
    ys: &[u64],
    ops: &mut OpCounter,
) -> (Poly, Poly) {
    let k = xs.len();
    debug_assert_eq!(k, ys.len());
    let mut u = Poly::constant(1, p);
    for &x in xs {
        u = u.mul(&Poly::x_minus(x, p), p, ops);
    }
    if k == 0 {
        return (u, Poly::ZERO);
    }
    if k == 1 {
        return (u, Poly::constant(ys[0], p));
    }
    // Collect all k*(k-1)/2 denominators (xs[j] - xs[i]) for 0 <= i < j < k.
    let mut diffs = Vec::with_capacity(k * (k - 1) / 2);
    for step in 1..k {
        for i in 0..(k - step) {
            let d = fp_sub(p, xs[i + step], xs[i], ops);
            diffs.push(d);
        }
    }
    let inv_diffs = fp_batch_inv(p, &diffs, ops);
    let mut dd = ys.to_vec();
    let mut ptr = 0usize;
    let mut newton_coefs = vec![0u64; k];
    newton_coefs[0] = dd[0];
    for (step, coef_slot) in newton_coefs.iter_mut().enumerate().take(k).skip(1) {
        for i in 0..(k - step) {
            let num = fp_sub(p, dd[i + 1], dd[i], ops);
            dd[i] = fp_mul(p, num, inv_diffs[ptr], ops);
            ptr += 1;
        }
        *coef_slot = dd[0];
    }
    // Expand Newton basis c_0 + c_1(x - x_0) + ... into monomial basis via nested Horner.
    let mut v = Poly::constant(newton_coefs[k - 1], p);
    for i in (0..(k - 1)).rev() {
        v = v.mul(&Poly::x_minus(xs[i], p), p, ops);
        v = v.add(&Poly::constant(newton_coefs[i], p), p, ops);
    }
    (u, v)
}

// ── Fixed-degree residue ring F_p[x]/(u(x)), deg u <= 6 ─────────────────

pub const MODU_MAX: usize = 6;
pub type ResVec = [u64; MODU_MAX];

#[derive(Clone, Copy, Debug)]
pub struct ModU {
    pub p: u64,
    pub d: usize,
    /// Non-leading coefficients `u[0..d]` of monic `u(x) = x^d + u[d-1]x^{d-1} + ... + u[0]`.
    pub u: [u64; MODU_MAX],
}

impl ModU {
    pub fn from_poly(p: u64, u_poly: &Poly) -> Self {
        let d = u_poly.deg();
        debug_assert!((1..=MODU_MAX).contains(&d) && u_poly.lead() == 1);
        let mut u = [0u64; MODU_MAX];
        u[..d].copy_from_slice(&u_poly.c[..d]);
        Self { p, d, u }
    }

    pub fn base_xpa(&self, shift: u64) -> ResVec {
        let mut out = [0u64; MODU_MAX];
        if self.d == 1 {
            out[0] = (shift + self.p - self.u[0]) % self.p;
        } else {
            out[0] = shift % self.p;
            out[1] = 1;
        }
        out
    }

    pub fn mul(&self, a: &ResVec, b: &ResVec, ops: &mut OpCounter) -> ResVec {
        let (p, d) = (self.p, self.d);
        let mut t = [0u128; 2 * MODU_MAX];
        for i in 0..d {
            let ai = u128::from(a[i]);
            for j in 0..d {
                t[i + j] += ai * u128::from(b[j]);
            }
        }
        ops.fmul += (d * d) as u64;
        ops.fadd += ((d - 1) * (d - 1)) as u64;
        let pm = u128::from(p);
        let mut r = [0u64; 2 * MODU_MAX];
        for k in 0..(2 * d - 1) {
            r[k] = (t[k] % pm) as u64;
        }
        for k in (d..(2 * d - 1)).rev() {
            let c = r[k];
            if c != 0 {
                for j in 0..d {
                    let sub = fp_mul(p, c, self.u[j], ops);
                    r[k - d + j] = fp_sub(p, r[k - d + j], sub, ops);
                }
            }
        }
        let mut out = [0u64; MODU_MAX];
        out[..d].copy_from_slice(&r[..d]);
        out
    }

    pub fn sqr(&self, a: &ResVec, ops: &mut OpCounter) -> ResVec {
        let (p, d) = (self.p, self.d);
        let mut t = [0u128; 2 * MODU_MAX];
        for i in 0..d {
            let ai = u128::from(a[i]);
            t[2 * i] += ai * ai;
            for j in (i + 1)..d {
                t[i + j] += 2 * ai * u128::from(a[j]);
            }
        }
        ops.fsqr += d as u64;
        ops.fmul += (d * (d - 1) / 2) as u64;
        ops.fadd += (d * (d - 1)) as u64;
        let pm = u128::from(p);
        let mut r = [0u64; 2 * MODU_MAX];
        for k in 0..(2 * d - 1) {
            r[k] = (t[k] % pm) as u64;
        }
        for k in (d..(2 * d - 1)).rev() {
            let c = r[k];
            if c != 0 {
                for j in 0..d {
                    let sub = fp_mul(p, c, self.u[j], ops);
                    r[k - d + j] = fp_sub(p, r[k - d + j], sub, ops);
                }
            }
        }
        let mut out = [0u64; MODU_MAX];
        out[..d].copy_from_slice(&r[..d]);
        out
    }

    /// Multiply residue `a` by `(x + shift)` modulo `u`.
    pub fn mul_xpa(&self, a: &ResVec, shift: u64, ops: &mut OpCounter) -> ResVec {
        let (p, d) = (self.p, self.d);
        let top = a[d - 1];
        let mut out = [0u64; MODU_MAX];
        out[1..d].copy_from_slice(&a[..(d - 1)]);
        for j in 0..d {
            if top != 0 {
                let m = fp_mul(p, top, self.u[j], ops);
                out[j] = fp_sub(p, out[j], m, ops);
            }
            if shift != 0 {
                let m2 = fp_mul(p, shift, a[j], ops);
                out[j] = fp_add(p, out[j], m2, ops);
            }
        }
        out
    }

    /// Compute `(x + shift)^exp mod u` (`exp >= 1`).
    pub fn pow_xpa(&self, shift: u64, exp: u64, ops: &mut OpCounter) -> ResVec {
        debug_assert!(exp >= 1);
        let mut res = self.base_xpa(shift);
        let bits = 64 - exp.leading_zeros();
        for bit in (0..(bits - 1)).rev() {
            res = self.sqr(&res, ops);
            if ((exp >> bit) & 1) == 1 {
                res = self.mul_xpa(&res, shift, ops);
            }
        }
        res
    }

    pub fn to_poly(&self, r: &ResVec) -> Poly {
        Poly::from_slice(&r[..self.d], self.p)
    }
}

/// Evaluate `h(h(x)) mod q_rem(x)` for `deg q_rem == 4` and `deg h <= 3` via Horner in `F_p[x]/(q_rem)`
/// (only 2 residue multiplications, replacing an `O(log p)` exponentiation!).
pub fn compose_self_mod_deg4(h: &Poly, q_rem: &Poly, p: u64, ops: &mut OpCounter) -> Poly {
    debug_assert_eq!(q_rem.deg(), 4);
    let ctx = ModU::from_poly(p, q_rem);
    let mut h_res = [0u64; MODU_MAX];
    let copy_len = h.n.min(4);
    h_res[..copy_len].copy_from_slice(&h.c[..copy_len]);
    // h(Y) = c_3 Y^3 + c_2 Y^2 + c_1 Y + c_0 evaluated at Y = h_res
    let c3 = if h.n > 3 { h.c[3] } else { 0 };
    let c2 = if h.n > 2 { h.c[2] } else { 0 };
    let c1 = if h.n > 1 { h.c[1] } else { 0 };
    let c0 = if h.n > 0 { h.c[0] } else { 0 };

    if c3 == 0 && c2 == 0 {
        let mut out = [0u64; MODU_MAX];
        for j in 0..4 {
            out[j] = fp_mul(p, c1, h_res[j], ops);
        }
        out[0] = fp_add(p, out[0], c0, ops);
        return ctx.to_poly(&out);
    }

    let mut acc = [0u64; MODU_MAX];
    if c3 != 0 {
        for j in 0..4 {
            acc[j] = fp_mul(p, c3, h_res[j], ops);
        }
        acc[0] = fp_add(p, acc[0], c2, ops);
        acc = ctx.mul(&acc, &h_res, ops);
        acc[0] = fp_add(p, acc[0], c1, ops);
        acc = ctx.mul(&acc, &h_res, ops);
        acc[0] = fp_add(p, acc[0], c0, ops);
    } else {
        // deg 2
        for j in 0..4 {
            acc[j] = fp_mul(p, c2, h_res[j], ops);
        }
        acc[0] = fp_add(p, acc[0], c1, ops);
        acc = ctx.mul(&acc, &h_res, ops);
        acc[0] = fp_add(p, acc[0], c0, ops);
    }
    ctx.to_poly(&acc)
}

// ── Pellet-Stickelberger Parity Prefilter ────────────────────────────────

/// `chi_p(disc(u))` via pseudo-remainder chain on `(u, u')` (zero inversions, matching `genus_ladder.rs`).
pub fn disc_character(u: &Poly, tab: &FieldTables, ops: &mut OpCounter) -> i8 {
    let p = tab.p;
    let d = u.deg();
    if d <= 1 {
        return 1;
    }
    let mut a = *u;
    let mut b = u.deriv(p, ops);
    let mut sign: i8 = if (d * (d - 1) / 2) % 2 == 1 {
        tab.chi[(p - 1) as usize]
    } else {
        1
    };
    loop {
        if b.is_zero() {
            return 0;
        }
        let m = a.deg();
        let nn = b.deg();
        if nn == 0 {
            return if m % 2 == 1 {
                sign * tab.chi[b.c[0] as usize]
            } else {
                sign
            };
        }
        let lb = b.c[nn];
        let delta = m - nn + 1;
        let mut r = a;
        for step in 0..delta {
            let top = m - step;
            let c = r.c[top];
            for coeff in r.c.iter_mut().take(top) {
                *coeff = fp_mul(p, *coeff, lb, ops);
            }
            for j in 0..nn {
                let t = fp_mul(p, c, b.c[j], ops);
                r.c[top - nn + j] = fp_sub(p, r.c[top - nn + j], t, ops);
            }
            r.c[top] = 0;
        }
        r.n = nn;
        r.trim();
        if r.is_zero() {
            return 0;
        }
        let dr = r.deg();
        if (m + dr + delta * nn) % 2 == 1 {
            sign *= tab.chi[lb as usize];
        }
        if (m * nn) % 2 == 1 {
            sign *= tab.chi[(p - 1) as usize];
        }
        a = b;
        b = r;
    }
}

// ── Root Extraction & Irreducible Quadratic Factoring ────────────────────

/// Extract the two distinct `F_p` roots of a split monic quadratic `x^2 + b x + c` via `tab.sqrt`.
#[inline]
pub fn quad_roots_det(b: u64, c: u64, tab: &FieldTables, ops: &mut OpCounter) -> Option<[u64; 2]> {
    let p = tab.p;
    let b2 = fp_sqr(p, b, ops);
    let four_c = fp_mul(p, 4 % p, c, ops);
    let disc = fp_sub(p, b2, four_c, ops);
    if tab.chi[disc as usize] != 1 {
        return None;
    }
    let sd = u64::from(tab.sqrt[disc as usize]);
    let neg_b = fp_neg(p, b, ops);
    let r1 = fp_mul(p, fp_add(p, neg_b, sd, ops), tab.inv2, ops);
    let r2 = fp_mul(p, fp_sub(p, neg_b, sd, ops), tab.inv2, ops);
    Some(if r1 <= r2 { [r1, r2] } else { [r2, r1] })
}

/// Check whether a monic degree-2 polynomial `Q_2(x) = x^2 + b x + c` is irreducible over `F_p`.
#[inline]
pub fn is_irreducible_quadratic(q2: &Poly, tab: &FieldTables, ops: &mut OpCounter) -> bool {
    if q2.deg() != 2 || q2.lead() != 1 {
        return false;
    }
    let p = tab.p;
    let b2 = fp_sqr(p, q2.c[1], ops);
    let four_c = fp_mul(p, 4 % p, q2.c[0], ops);
    let disc = fp_sub(p, b2, four_c, ops);
    tab.chi[disc as usize] == -1
}

/// Deterministic root extraction for a split squarefree monic cubic `g_3(x)` (`deg g_3 == 3`).
pub fn cubic_roots_det(g3: &Poly, tab: &FieldTables, ops: &mut OpCounter) -> Option<[u64; 3]> {
    debug_assert_eq!(g3.deg(), 3);
    let p = tab.p;
    let ctx = ModU::from_poly(p, g3);
    for shift in 0..p {
        let h = ctx.pow_xpa(shift, (p - 1) / 2, ops);
        let mut hm1 = ctx.to_poly(&h);
        hm1.c[0] = fp_sub(p, hm1.c[0], 1, ops);
        hm1.n = hm1.n.max(1);
        hm1.trim();
        if hm1.is_zero() {
            continue;
        }
        let g = g3.gcd_monic(&hm1, p, ops);
        match g.deg() {
            1 => {
                let r0 = fp_neg(p, g.c[0], ops);
                let q2 = g3.div_exact_monic(&g, p, ops);
                let [r1, r2] = quad_roots_det(q2.c[1], q2.c[0], tab, ops)?;
                let mut out = [r0, r1, r2];
                out.sort_unstable();
                return Some(out);
            }
            2 => {
                let lin = g3.div_exact_monic(&g, p, ops);
                let r0 = fp_neg(p, lin.c[0], ops);
                let [r1, r2] = quad_roots_det(g.c[1], g.c[0], tab, ops)?;
                let mut out = [r0, r1, r2];
                out.sort_unstable();
                return Some(out);
            }
            _ => continue,
        }
    }
    None
}

/// Deterministic Cantor-Zassenhaus / quadratic-assisted root extraction for a split squarefree monic
/// polynomial `u` (`deg u <= 6`).
pub fn cz_roots(
    u: &Poly,
    tab: &FieldTables,
    rng: &mut SplitMix64,
    use_quad_shortcut: bool,
    ops: &mut OpCounter,
) -> Option<Vec<u64>> {
    let d = u.deg();
    let p = tab.p;
    if d == 0 {
        return Some(Vec::new());
    }
    if d == 1 {
        return Some(vec![fp_neg(p, u.c[0], ops)]);
    }
    if use_quad_shortcut && d == 2 {
        let [r1, r2] = quad_roots_det(u.c[1], u.c[0], tab, ops)?;
        return Some(vec![r1, r2]);
    }
    for _ in 0..96 {
        let shift = rng.gen_range_u64(p);
        let ctx = ModU::from_poly(p, u);
        let h = ctx.pow_xpa(shift, (p - 1) / 2, ops);
        let mut hm1 = ctx.to_poly(&h);
        hm1.c[0] = fp_sub(p, hm1.c[0], 1, ops);
        hm1.n = hm1.n.max(1);
        hm1.trim();
        if hm1.is_zero() {
            continue;
        }
        let g = u.gcd_monic(&hm1, p, ops);
        let dg = g.deg();
        if dg == 0 || dg == d {
            continue;
        }
        let q = u.div_exact_monic(&g, p, ops);
        let mut left = cz_roots(&g, tab, rng, use_quad_shortcut, ops)?;
        let right = cz_roots(&q, tab, rng, use_quad_shortcut, ops)?;
        left.extend(right);
        left.sort_unstable();
        return Some(left);
    }
    None
}

/// Deterministic trace-subalgebra decomposition of a squarefree monic quartic
/// `q_rem(x) = Q_{2,a}(x) * Q_{2,b}(x)` (`h_1(x) = x^p mod q_rem`) into its two distinct
/// irreducible monic quadratics over `F_p`, using ZERO random retries:
/// - `S(x) = h_1(x) + x mod q_rem` takes scalar values `-b_a` mod `Q_{2,a}` and `-b_b` mod `Q_{2,b}`.
/// - When `b_a != b_b` (`deg S >= 1`), `S(x)^2 - sigma_1 S(x) + sigma_2 == 0 (mod q_rem)` gives a
///   direct scalar quadratic equation over `F_p` solved by ONE table square root + ONE `gcd`.
/// - When `b_a == b_b` (`deg S == 0`), `c_a + c_b` and `c_a * c_b` are read directly off `q_rem`
///   and solved by ONE table square root.
pub fn split_two_irred_quadratics_det(
    q_rem: &Poly,
    h1_mod_q: &Poly,
    tab: &FieldTables,
    ops: &mut OpCounter,
) -> Option<[Poly; 2]> {
    if q_rem.deg() != 4 || q_rem.lead() != 1 {
        return None;
    }
    let p = tab.p;
    let x_poly = Poly::x_minus(0, p);
    let s_poly = h1_mod_q.add(&x_poly, p, ops);

    let (qa, qb) = if s_poly.n <= 1 {
        // Equal trace case: b_a == b_b == -s_0
        let s0 = if s_poly.n == 1 { s_poly.c[0] } else { 0 };
        let b = fp_neg(p, s0, ops);
        // q_rem = (x^2 + b x + c_a)(x^2 + b x + c_b)
        // coeff x^2 = b^2 + c_a + c_b, coeff x^0 = c_a * c_b
        let b2 = fp_sqr(p, b, ops);
        let sum_c = fp_sub(p, q_rem.c[2], b2, ops);
        let prod_c = q_rem.c[0];
        let [ca, cb] = quad_roots_det(fp_neg(p, sum_c, ops), prod_c, tab, ops)?;
        let qa = Poly::from_slice(&[ca, b, 1], p);
        let qb = Poly::from_slice(&[cb, b, 1], p);
        (qa, qb)
    } else {
        // Distinct trace case: deg S >= 1, find highest non-zero non-constant index k >= 1.
        let k = s_poly.deg();
        let sk = s_poly.c[k];
        let ctx = ModU::from_poly(p, q_rem);
        let mut s_res = [0u64; MODU_MAX];
        s_res[..s_poly.n].copy_from_slice(&s_poly.c[..s_poly.n]);
        let s2_res = ctx.sqr(&s_res, ops);
        // S^2 - sigma_1 * S + sigma_2 == 0 => at degree k >= 1: s2_res[k] == sigma_1 * sk
        let inv_sk = fp_inv(p, sk, ops);
        let sigma1 = fp_mul(p, s2_res[k], inv_sk, ops);
        let sigma2 = fp_sub(p, fp_mul(p, sigma1, s_res[0], ops), s2_res[0], ops);
        let [lam_a, _lam_b] = quad_roots_det(fp_neg(p, sigma1, ops), sigma2, tab, ops)?;
        let mut shifted = s_poly;
        shifted.c[0] = fp_sub(p, shifted.c[0], lam_a, ops);
        shifted.n = shifted.n.max(1);
        shifted.trim();
        let qa = q_rem.gcd_monic(&shifted, p, ops);
        if qa.deg() != 2 {
            return None;
        }
        let qb = q_rem.div_exact_monic(&qa, p, ops);
        (qa, qb)
    };

    if qa == qb
        || !is_irreducible_quadratic(&qa, tab, ops)
        || !is_irreducible_quadratic(&qb, tab, ops)
    {
        return None;
    }
    // Canonical order by (c[1], c[0])
    if (qa.c[1], qa.c[0]) <= (qb.c[1], qb.c[0]) {
        Some([qa, qb])
    } else {
        Some([qb, qa])
    }
}

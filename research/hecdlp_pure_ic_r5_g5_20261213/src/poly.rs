//! Univariate polynomials over `F_p` with exact op counting:
//! - Stack-allocated `Poly` (`POLY_CAP = 28`) for fast genus-5 Cantor, Padé, and point splitting.
//! - Arbitrary-degree `BigPoly` (`Vec<u64>`) with counted Karatsuba multiplication and Newton-
//!   reciprocal `divrem_monic` for Bernstein subproduct / remainder trees (Lead R2-L2).

use crate::field::{
    fp_add, fp_batch_inv, fp_inv, fp_mul, fp_neg, fp_sqr, fp_sub, FieldTables, OpCounter,
    SplitMix64,
};

pub const POLY_CAP: usize = 28;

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
    pub const ZERO: Self = Self {
        c: [0u64; POLY_CAP],
        n: 0,
    };

    #[inline]
    pub fn from_slice(coeffs: &[u64], p: u64) -> Self {
        let mut out = Self::ZERO;
        let len = coeffs.len().min(POLY_CAP);
        for (i, &val) in coeffs.iter().take(len).enumerate() {
            out.c[i] = val % p;
        }
        out.n = len;
        out.trim();
        out
    }

    #[inline]
    pub fn constant(v: u64, p: u64) -> Self {
        let v = v % p;
        if v == 0 {
            Self::ZERO
        } else {
            let mut out = Self::ZERO;
            out.c[0] = v;
            out.n = 1;
            out
        }
    }

    #[inline]
    pub fn x_minus(a: u64, p: u64) -> Self {
        let mut out = Self::ZERO;
        let a = a % p;
        out.c[0] = if a == 0 { 0 } else { p - a };
        out.c[1] = 1;
        out.n = 2;
        out
    }

    #[inline]
    pub fn trim(&mut self) {
        while self.n > 0 && self.c[self.n - 1] == 0 {
            self.n -= 1;
        }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.n == 0
    }

    #[inline]
    pub fn deg(&self) -> isize {
        self.n as isize - 1
    }

    #[inline]
    pub fn lead(&self) -> u64 {
        if self.n == 0 {
            0
        } else {
            self.c[self.n - 1]
        }
    }

    #[inline]
    pub fn coeff(&self, i: usize) -> u64 {
        if i < self.n {
            self.c[i]
        } else {
            0
        }
    }

    #[inline]
    pub fn eval(&self, x: u64, p: u64, ops: &mut OpCounter) -> u64 {
        if self.n == 0 {
            return 0;
        }
        let mut acc = self.c[self.n - 1];
        for i in (0..self.n - 1).rev() {
            acc = fp_mul(p, acc, x, ops);
            acc = fp_add(p, acc, self.c[i], ops);
        }
        acc
    }

    pub fn add(&self, rhs: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let mut out = Self::ZERO;
        let len = self.n.max(rhs.n);
        for i in 0..len {
            let a = if i < self.n { self.c[i] } else { 0 };
            let b = if i < rhs.n { rhs.c[i] } else { 0 };
            out.c[i] = fp_add(p, a, b, ops);
        }
        out.n = len;
        out.trim();
        out
    }

    pub fn sub(&self, rhs: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let mut out = Self::ZERO;
        let len = self.n.max(rhs.n);
        for i in 0..len {
            let a = if i < self.n { self.c[i] } else { 0 };
            let b = if i < rhs.n { rhs.c[i] } else { 0 };
            out.c[i] = fp_sub(p, a, b, ops);
        }
        out.n = len;
        out.trim();
        out
    }

    pub fn neg(&self, p: u64, ops: &mut OpCounter) -> Self {
        let mut out = Self::ZERO;
        for i in 0..self.n {
            out.c[i] = fp_neg(p, self.c[i], ops);
        }
        out.n = self.n;
        out
    }

    pub fn scale(&self, s: u64, p: u64, ops: &mut OpCounter) -> Self {
        if s == 0 || self.n == 0 {
            return Self::ZERO;
        }
        if s == 1 {
            return *self;
        }
        let mut out = Self::ZERO;
        for i in 0..self.n {
            out.c[i] = fp_mul(p, self.c[i], s, ops);
        }
        out.n = self.n;
        out.trim();
        out
    }

    pub fn make_monic(&self, p: u64, ops: &mut OpCounter) -> Self {
        if self.n == 0 {
            return Self::ZERO;
        }
        let lc = self.c[self.n - 1];
        if lc == 1 {
            return *self;
        }
        let inv = fp_inv(p, lc, ops);
        self.scale(inv, p, ops)
    }

    pub fn mul(&self, rhs: &Self, p: u64, ops: &mut OpCounter) -> Self {
        if self.n == 0 || rhs.n == 0 {
            return Self::ZERO;
        }
        let out_n = self.n + rhs.n - 1;
        debug_assert!(out_n <= POLY_CAP);
        let mut out = Self::ZERO;
        for i in 0..self.n {
            let ai = self.c[i];
            if ai == 0 {
                continue;
            }
            for j in 0..rhs.n {
                let bj = rhs.c[j];
                if bj == 0 {
                    continue;
                }
                let prod = fp_mul(p, ai, bj, ops);
                out.c[i + j] = fp_add(p, out.c[i + j], prod, ops);
            }
        }
        out.n = out_n;
        out.trim();
        out
    }

    pub fn sqr(&self, p: u64, ops: &mut OpCounter) -> Self {
        if self.n == 0 {
            return Self::ZERO;
        }
        let out_n = 2 * self.n - 1;
        debug_assert!(out_n <= POLY_CAP);
        let mut out = Self::ZERO;
        for i in 0..self.n {
            let ai = self.c[i];
            if ai == 0 {
                continue;
            }
            let diag = fp_sqr(p, ai, ops);
            out.c[2 * i] = fp_add(p, out.c[2 * i], diag, ops);
            for j in (i + 1)..self.n {
                let aj = self.c[j];
                if aj == 0 {
                    continue;
                }
                let cross = fp_mul(p, ai, aj, ops);
                let dbl = fp_add(p, cross, cross, ops);
                out.c[i + j] = fp_add(p, out.c[i + j], dbl, ops);
            }
        }
        out.n = out_n;
        out.trim();
        out
    }

    pub fn divrem(&self, b: &Self, p: u64, ops: &mut OpCounter) -> (Self, Self) {
        debug_assert!(!b.is_zero());
        let mut r = *self;
        if r.n < b.n {
            return (Self::ZERO, r);
        }
        let b_lc = b.c[b.n - 1];
        let inv_lc = if b_lc == 1 { 1 } else { fp_inv(p, b_lc, ops) };
        let q_len = r.n - b.n + 1;
        let mut q = Self::ZERO;
        q.n = q_len;
        for shift in (0..q_len).rev() {
            let top = r.c[shift + b.n - 1];
            if top == 0 {
                continue;
            }
            let factor = if inv_lc == 1 {
                top
            } else {
                fp_mul(p, top, inv_lc, ops)
            };
            q.c[shift] = factor;
            r.c[shift + b.n - 1] = 0;
            for j in 0..(b.n - 1) {
                let bj = b.c[j];
                if bj != 0 {
                    let sub = fp_mul(p, factor, bj, ops);
                    r.c[shift + j] = fp_sub(p, r.c[shift + j], sub, ops);
                }
            }
        }
        q.trim();
        r.n = b.n - 1;
        r.trim();
        (q, r)
    }

    pub fn rem(&self, b: &Self, p: u64, ops: &mut OpCounter) -> Self {
        self.divrem(b, p, ops).1
    }

    pub fn div_exact_monic(&self, b: &Self, p: u64, ops: &mut OpCounter) -> Self {
        if self.is_zero() || self.n < b.n {
            return Self::ZERO;
        }
        let (q, _r) = self.divrem(b, p, ops);
        q
    }

    pub fn deriv(&self, p: u64, ops: &mut OpCounter) -> Self {
        if self.n <= 1 {
            return Self::ZERO;
        }
        let mut out = Self::ZERO;
        for i in 1..self.n {
            let ci = self.c[i];
            if ci != 0 {
                out.c[i - 1] = fp_mul(p, ci, (i as u64) % p, ops);
            }
        }
        out.n = self.n - 1;
        out.trim();
        out
    }

    pub fn gcd_monic(&self, other: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let mut a = *self;
        let mut b = *other;
        while !b.is_zero() {
            let r = a.rem(&b, p, ops);
            a = b;
            b = r;
        }
        a.make_monic(p, ops)
    }

    /// Extended GCD returning monic `(g, s, t)` with `s * self + t * other == g`.
    pub fn xgcd(&self, other: &Self, p: u64, ops: &mut OpCounter) -> (Self, Self, Self) {
        let mut old_r = *self;
        let mut r = *other;
        let mut old_s = Self::constant(1, p);
        let mut s = Self::ZERO;
        let mut old_t = Self::ZERO;
        let mut t = Self::constant(1, p);
        while !r.is_zero() {
            let (q, rem) = old_r.divrem(&r, p, ops);
            old_r = r;
            r = rem;
            let qs = q.mul(&s, p, ops);
            let next_s = old_s.sub(&qs, p, ops);
            old_s = s;
            s = next_s;
            let qt = q.mul(&t, p, ops);
            let next_t = old_t.sub(&qt, p, ops);
            old_t = t;
            t = next_t;
        }
        if old_r.is_zero() {
            return (Self::ZERO, Self::ZERO, Self::ZERO);
        }
        let lc = old_r.lead();
        if lc == 1 {
            (old_r, old_s, old_t)
        } else {
            let inv = fp_inv(p, lc, ops);
            (
                old_r.scale(inv, p, ops),
                old_s.scale(inv, p, ops),
                old_t.scale(inv, p, ops),
            )
        }
    }

    pub fn compose(&self, inner: &Self, p: u64, ops: &mut OpCounter) -> Self {
        if self.n == 0 {
            return Self::ZERO;
        }
        let mut acc = Self::constant(self.c[self.n - 1], p);
        for i in (0..self.n - 1).rev() {
            acc = acc.mul(inner, p, ops);
            if self.c[i] != 0 {
                acc = acc.add(&Self::constant(self.c[i], p), p, ops);
            }
        }
        acc
    }

    /// Evaluate `self` modulo a fixed degree-`<= 5` monic `u` via `ModU`.
    pub fn pow_mod(&self, mut exp: u64, m: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let mut base = self.rem(m, p, ops);
        let mut acc = Self::constant(1, p);
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(&base, p, ops).rem(m, p, ops);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.sqr(p, ops).rem(m, p, ops);
            }
        }
        acc
    }
}

/// Build monic `u(x) = prod (x - xs[i])` and Newton-interpolated `v(x)` (`v(xs[i]) = ys[i]`)
/// with Montgomery batch inversion (only 1 `finv` total!).
pub fn build_mumford_from_points(
    p: u64,
    xs: &[u64],
    ys: &[u64],
    ops: &mut OpCounter,
) -> (Poly, Poly) {
    let k = xs.len();
    debug_assert_eq!(k, ys.len());
    if k == 0 {
        return (Poly::constant(1, p), Poly::ZERO);
    }
    let mut u = Poly::constant(1, p);
    for &x in xs {
        u = u.mul(&Poly::x_minus(x, p), p, ops);
    }
    // Newton divided differences using batched denominator inversions per level.
    let mut dd = ys.to_vec();
    let mut c_newton = vec![0u64; k];
    c_newton[0] = dd[0];
    for level in 1..k {
        let mut denoms = Vec::with_capacity(k - level);
        for i in level..k {
            denoms.push(fp_sub(p, xs[i], xs[i - level], ops));
        }
        let invs = fp_batch_inv(p, &denoms, ops);
        for i in (level..k).rev() {
            let num = fp_sub(p, dd[i], dd[i - 1], ops);
            dd[i] = fp_mul(p, num, invs[i - level], ops);
        }
        c_newton[level] = dd[level];
    }
    let mut v = Poly::constant(c_newton[k - 1], p);
    for level in (0..k - 1).rev() {
        v = v.mul(&Poly::x_minus(xs[level], p), p, ops);
        if c_newton[level] != 0 {
            v = v.add(&Poly::constant(c_newton[level], p), p, ops);
        }
    }
    (u, v)
}

/// Fast modular arithmetic in `F_p[x] / (u(x))` for monic `u` of degree `d <= 6`.
#[derive(Clone, Debug)]
pub struct ModU {
    pub p: u64,
    pub d: usize,
    pub u: [u64; 7],
}

impl ModU {
    pub fn from_poly(p: u64, u_poly: &Poly) -> Self {
        let d = u_poly.deg() as usize;
        debug_assert!((1..=6).contains(&d));
        let mut u = [0u64; 7];
        u[..=d].copy_from_slice(&u_poly.c[..=d]);
        Self { p, d, u }
    }

    pub fn base_xpa(&self, shift: u64) -> [u64; 6] {
        let mut a = [0u64; 6];
        if self.d == 1 {
            a[0] = (shift + self.p - self.u[0]) % self.p;
        } else {
            a[0] = shift % self.p;
            a[1] = 1;
        }
        a
    }

    pub fn mul(&self, a: &[u64; 6], b: &[u64; 6], ops: &mut OpCounter) -> [u64; 6] {
        let p = self.p;
        let d = self.d;
        let mut tmp = [0u64; 12];
        for i in 0..d {
            let ai = a[i];
            if ai == 0 {
                continue;
            }
            for j in 0..d {
                let bj = b[j];
                if bj == 0 {
                    continue;
                }
                let prod = fp_mul(p, ai, bj, ops);
                tmp[i + j] = fp_add(p, tmp[i + j], prod, ops);
            }
        }
        self.reduce(&mut tmp, ops)
    }

    pub fn sqr(&self, a: &[u64; 6], ops: &mut OpCounter) -> [u64; 6] {
        let p = self.p;
        let d = self.d;
        let mut tmp = [0u64; 12];
        for i in 0..d {
            let ai = a[i];
            if ai == 0 {
                continue;
            }
            let diag = fp_sqr(p, ai, ops);
            tmp[2 * i] = fp_add(p, tmp[2 * i], diag, ops);
            for j in (i + 1)..d {
                let aj = a[j];
                if aj == 0 {
                    continue;
                }
                let cross = fp_mul(p, ai, aj, ops);
                let dbl = fp_add(p, cross, cross, ops);
                tmp[i + j] = fp_add(p, tmp[i + j], dbl, ops);
            }
        }
        self.reduce(&mut tmp, ops)
    }

    #[inline]
    fn reduce(&self, tmp: &mut [u64; 12], ops: &mut OpCounter) -> [u64; 6] {
        let p = self.p;
        let d = self.d;
        for k in (d..2 * d - 1).rev() {
            let top = tmp[k];
            if top == 0 {
                continue;
            }
            tmp[k] = 0;
            let shift = k - d;
            for j in 0..d {
                let uj = self.u[j];
                if uj != 0 {
                    let sub = fp_mul(p, top, uj, ops);
                    tmp[shift + j] = fp_sub(p, tmp[shift + j], sub, ops);
                }
            }
        }
        let mut out = [0u64; 6];
        out[..d].copy_from_slice(&tmp[..d]);
        out
    }

    pub fn pow_xpa(&self, shift: u64, mut exp: u64, ops: &mut OpCounter) -> [u64; 6] {
        let mut base = self.base_xpa(shift);
        let mut acc = [0u64; 6];
        acc[0] = 1;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul(&acc, &base, ops);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(&base, ops);
            }
        }
        acc
    }

    pub fn to_poly(&self, a: &[u64; 6]) -> Poly {
        Poly::from_slice(&a[..self.d], self.p)
    }
}

/// Pellet's discriminant character `chi(disc(u))` via resultant `Res(u, u')`.
pub fn disc_character(u: &Poly, tab: &FieldTables, ops: &mut OpCounter) -> i8 {
    let p = tab.p;
    let mut a = u.make_monic(p, ops);
    let mut b = a.deriv(p, ops);
    if b.is_zero() {
        return 0;
    }
    let mut sign = 1i8;
    while b.deg() > 0 {
        let da = a.deg() as u64;
        let db = b.deg() as u64;
        let lc_b = b.lead();
        let (_, r) = a.divrem(&b, p, ops);
        if r.is_zero() {
            return 0;
        }
        let dr = r.deg() as u64;
        if (da & 1) == 1 && (db & 1) == 1 && (p & 3) == 3 {
            sign = -sign;
        }
        if ((da - dr) & 1) == 1 {
            sign *= tab.legendre_charged(lc_b, ops);
        }
        a = b;
        b = r;
    }
    let da = a.deg() as u64;
    if (da & 1) == 1 {
        sign *= tab.legendre_charged(b.lead(), ops);
    }
    let deg_u = u.deg() as u64;
    if ((deg_u * (deg_u.saturating_sub(1)) / 2) & 1) == 1 && (p & 3) == 3 {
        sign = -sign;
    }
    sign
}

/// Deterministic quadratic roots of monic `x^2 + b x + c = 0` over `F_p`.
pub fn quad_roots_det(q: &Poly, tab: &FieldTables, ops: &mut OpCounter) -> Option<[u64; 2]> {
    debug_assert_eq!(q.deg(), 2);
    let p = tab.p;
    let c0 = q.c[0];
    let c1 = q.c[1];
    let disc = fp_sub(p, fp_sqr(p, c1, ops), fp_mul(p, 4 % p, c0, ops), ops);
    let sd = tab.sqrt_charged(disc, ops)?;
    let neg_c1 = fp_neg(p, c1, ops);
    let r1 = fp_mul(p, fp_add(p, neg_c1, sd, ops), tab.inv2, ops);
    let r2 = fp_mul(p, fp_sub(p, neg_c1, sd, ops), tab.inv2, ops);
    Some(if r1 <= r2 { [r1, r2] } else { [r2, r1] })
}

#[inline]
pub fn is_irreducible_quadratic(q: &Poly, tab: &FieldTables, ops: &mut OpCounter) -> bool {
    if q.deg() != 2 || q.lead() != 1 {
        return false;
    }
    let p = tab.p;
    let disc = fp_sub(
        p,
        fp_sqr(p, q.c[1], ops),
        fp_mul(p, 4 % p, q.c[0], ops),
        ops,
    );
    tab.legendre_charged(disc, ops) == -1
}

/// Cantor-Zassenhaus distinct-root extraction for split squarefree polynomial `g`.
pub fn cz_roots(
    g: &Poly,
    tab: &FieldTables,
    rng: &mut SplitMix64,
    sorted: bool,
    ops: &mut OpCounter,
) -> Option<Vec<u64>> {
    let p = tab.p;
    let d = g.deg();
    if d <= 0 {
        return Some(Vec::new());
    }
    let mut roots = Vec::with_capacity(d as usize);
    let mut stack = vec![g.make_monic(p, ops)];
    let half = (p - 1) / 2;
    let mut guard = 0usize;
    while let Some(cur) = stack.pop() {
        let cd = cur.deg();
        if cd == 1 {
            roots.push(fp_neg(p, cur.c[0], ops));
            continue;
        }
        if cd == 2 {
            let [r1, r2] = quad_roots_det(&cur, tab, ops)?;
            if r1 == r2 {
                return None;
            }
            roots.push(r1);
            roots.push(r2);
            continue;
        }
        let mut split_done = false;
        for _ in 0..48 {
            guard += 1;
            if guard > 512 {
                return None;
            }
            let a = rng.gen_range_u64(p);
            let h = if cd <= 6 {
                let ctx = ModU::from_poly(p, &cur);
                ctx.to_poly(&ctx.pow_xpa(a, half, ops))
            } else {
                Poly::from_slice(&[a, 1], p).pow_mod(half, &cur, p, ops)
            };
            let h_minus_1 = h.sub(&Poly::constant(1, p), p, ops);
            let fac = cur.gcd_monic(&h_minus_1, p, ops);
            if fac.deg() > 0 && fac.deg() < cd {
                let cof = cur.div_exact_monic(&fac, p, ops);
                stack.push(fac);
                stack.push(cof);
                split_done = true;
                break;
            }
        }
        if !split_done {
            return None;
        }
    }
    if sorted {
        roots.sort_unstable();
    }
    Some(roots)
}

/// Fast `h(h(x)) mod q` for monic quartic `q` using only 2 modular multiplications + 1 squaring.
pub fn compose_self_mod_deg4(h: &Poly, q: &Poly, p: u64, ops: &mut OpCounter) -> Poly {
    debug_assert_eq!(q.deg(), 4);
    let ctx = ModU::from_poly(p, q);
    let mut hv = [0u64; 6];
    let len = h.n.min(4);
    hv[..len].copy_from_slice(&h.c[..len]);
    let h2 = ctx.sqr(&hv, ops);
    let h3 = ctx.mul(&h2, &hv, ops);
    let mut acc = [0u64; 6];
    acc[0] = hv[0];
    for j in 0..4 {
        if hv[1] != 0 && hv[j] != 0 {
            acc[j] = fp_add(p, acc[j], fp_mul(p, hv[1], hv[j], ops), ops);
        }
        if hv[2] != 0 && h2[j] != 0 {
            acc[j] = fp_add(p, acc[j], fp_mul(p, hv[2], h2[j], ops), ops);
        }
        if hv[3] != 0 && h3[j] != 0 {
            acc[j] = fp_add(p, acc[j], fp_mul(p, hv[3], h3[j], ops), ops);
        }
    }
    ctx.to_poly(&acc)
}

/// Deterministic Frobenius trace-subalgebra split of a quartic `q = q_a * q_b` into two distinct
/// monic irreducible quadratics (zero randomness!).
pub fn split_two_irred_quadratics_det(
    q: &Poly,
    h1: &Poly,
    tab: &FieldTables,
    ops: &mut OpCounter,
) -> Option<(Poly, Poly)> {
    let p = tab.p;
    if q.deg() != 4 || q.lead() != 1 {
        return None;
    }
    let x_poly = Poly::from_slice(&[0, 1], p);
    let tr_x = h1.add(&x_poly, p, ops).rem(q, p, ops);
    let (elem, use_norm) = if tr_x.deg() >= 1 {
        (tr_x, false)
    } else {
        let nm_x = h1.mul(&x_poly, p, ops).rem(q, p, ops);
        if nm_x.deg() < 1 {
            return None;
        }
        (nm_x, true)
    };
    let _ = use_norm;
    let elem2 = elem.sqr(p, ops).rem(q, p, ops);
    // Find linear dependence `elem^2 + c1 * elem + c0 = 0 mod q` via two highest nonzero degrees.
    let e_deg = elem.deg() as usize;
    let inv_lc = fp_inv(p, elem.c[e_deg], ops);
    let neg_c1 = fp_mul(p, elem2.coeff(e_deg), inv_lc, ops);
    let c1 = fp_neg(p, neg_c1, ops);
    let rem = elem2.add(&elem.scale(c1, p, ops), p, ops);
    if rem.deg() > 0 {
        // Fallback: try `x^2 + h1(x)^2` (symmetric norm/trace combo).
        let x2 = Poly::from_slice(&[0, 0, 1], p);
        let tr2 = h1.sqr(p, ops).add(&x2, p, ops).rem(q, p, ops);
        if tr2.deg() < 1 {
            return None;
        }
        let d2 = tr2.deg() as usize;
        let tr2_sq = tr2.sqr(p, ops).rem(q, p, ops);
        let inv2 = fp_inv(p, tr2.c[d2], ops);
        let c1_b = fp_neg(p, fp_mul(p, tr2_sq.coeff(d2), inv2, ops), ops);
        let rem_b = tr2_sq.add(&tr2.scale(c1_b, p, ops), p, ops);
        if rem_b.deg() > 0 {
            return None;
        }
        let c0_b = rem_b.coeff(0);
        let minpoly = Poly::from_slice(&[c0_b, c1_b, 1], p);
        let [t1, t2] = quad_roots_det(&minpoly, tab, ops)?;
        if t1 == t2 {
            return None;
        }
        let qa = q.gcd_monic(&tr2.sub(&Poly::constant(t1, p), p, ops), p, ops);
        if qa.deg() != 2 {
            return None;
        }
        let qb = q.div_exact_monic(&qa, p, ops);
        if qb.deg() == 2
            && qa != qb
            && is_irreducible_quadratic(&qa, tab, ops)
            && is_irreducible_quadratic(&qb, tab, ops)
        {
            return Some((qa, qb));
        }
        return None;
    }
    let c0 = rem.coeff(0);
    let minpoly = Poly::from_slice(&[c0, c1, 1], p);
    let [t1, t2] = quad_roots_det(&minpoly, tab, ops)?;
    if t1 == t2 {
        return None;
    }
    let qa = q.gcd_monic(&elem.sub(&Poly::constant(t1, p), p, ops), p, ops);
    if qa.deg() != 2 {
        return None;
    }
    let qb = q.div_exact_monic(&qa, p, ops);
    if qb.deg() == 2
        && qa != qb
        && is_irreducible_quadratic(&qa, tab, ops)
        && is_irreducible_quadratic(&qb, tab, ops)
    {
        Some((qa, qb))
    } else {
        None
    }
}

// ============================================================================
// Arbitrary-degree `BigPoly` (`Vec<u64>`) with counted Karatsuba + Newton `divrem`
// ============================================================================

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BigPoly {
    pub c: Vec<u64>,
}

const KARATSUBA_CUTOFF: usize = 24;
const NEWTON_DIV_CUTOFF: usize = 24;

impl BigPoly {
    pub fn zero() -> Self {
        Self { c: Vec::new() }
    }

    pub fn from_vec(mut c: Vec<u64>, p: u64) -> Self {
        for v in &mut c {
            *v %= p;
        }
        let mut out = Self { c };
        out.trim();
        out
    }

    pub fn from_poly(poly: &Poly) -> Self {
        Self {
            c: poly.c[..poly.n].to_vec(),
        }
    }

    pub fn to_poly(&self, p: u64) -> Poly {
        Poly::from_slice(&self.c, p)
    }

    pub fn x_minus(a: u64, p: u64) -> Self {
        let a = a % p;
        Self {
            c: vec![if a == 0 { 0 } else { p - a }, 1],
        }
    }

    pub fn trim(&mut self) {
        while matches!(self.c.last(), Some(&0)) {
            self.c.pop();
        }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    #[inline]
    pub fn deg(&self) -> isize {
        self.c.len() as isize - 1
    }

    pub fn add(&self, rhs: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let n = self.c.len().max(rhs.c.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let a = if i < self.c.len() { self.c[i] } else { 0 };
            let b = if i < rhs.c.len() { rhs.c[i] } else { 0 };
            out.push(fp_add(p, a, b, ops));
        }
        let mut r = Self { c: out };
        r.trim();
        r
    }

    pub fn sub(&self, rhs: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let n = self.c.len().max(rhs.c.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let a = if i < self.c.len() { self.c[i] } else { 0 };
            let b = if i < rhs.c.len() { rhs.c[i] } else { 0 };
            out.push(fp_sub(p, a, b, ops));
        }
        let mut r = Self { c: out };
        r.trim();
        r
    }

    pub fn mul(&self, rhs: &Self, p: u64, ops: &mut OpCounter) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let c = karatsuba_mul(&self.c, &rhs.c, p, ops);
        let mut out = Self { c };
        out.trim();
        out
    }

    pub fn mul_trunc(&self, rhs: &Self, trunc: usize, p: u64, ops: &mut OpCounter) -> Self {
        if trunc == 0 || self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let a_slice = &self.c[..self.c.len().min(trunc)];
        let b_slice = &rhs.c[..rhs.c.len().min(trunc)];
        let mut c = karatsuba_mul(a_slice, b_slice, p, ops);
        if c.len() > trunc {
            c.truncate(trunc);
        }
        let mut out = Self { c };
        out.trim();
        out
    }

    /// Counted Euclidean remainder `self mod b` where `b` is monic (`b.c.last() == Some(&1)`),
    /// switching from schoolbook to Newton reciprocal division when `(deg a - deg b) >= 24`.
    pub fn rem_monic(&self, b: &Self, p: u64, ops: &mut OpCounter) -> Self {
        debug_assert!(!b.is_zero() && *b.c.last().unwrap() == 1);
        if self.c.len() < b.c.len() {
            return self.clone();
        }
        let deg_a = self.c.len() - 1;
        let deg_b = b.c.len() - 1;
        if deg_b == 0 {
            return Self::zero();
        }
        let k = deg_a - deg_b + 1;
        if k < NEWTON_DIV_CUTOFF || deg_b < NEWTON_DIV_CUTOFF {
            return self.rem_monic_schoolbook(b, p, ops);
        }
        // Newton reciprocal of `rev(b)` mod `x^k`.
        let mut rev_b = Vec::with_capacity((deg_b + 1).min(k));
        for i in 0..(deg_b + 1).min(k) {
            rev_b.push(b.c[deg_b - i]);
        }
        let rev_b_poly = Self { c: rev_b };
        let inv_rev_b = inv_power_series(&rev_b_poly, k, p, ops);

        let mut rev_a_top = Vec::with_capacity(k);
        for i in 0..k {
            rev_a_top.push(self.c[deg_a - i]);
        }
        let rev_q = Self { c: rev_a_top }.mul_trunc(&inv_rev_b, k, p, ops);
        let mut q_c = vec![0u64; k];
        for i in 0..rev_q.c.len().min(k) {
            q_c[k - 1 - i] = rev_q.c[i];
        }
        let mut q = Self { c: q_c };
        q.trim();
        let qb = q.mul(b, p, ops);
        let mut r = Vec::with_capacity(deg_b);
        for i in 0..deg_b {
            let ai = if i < self.c.len() { self.c[i] } else { 0 };
            let qbi = if i < qb.c.len() { qb.c[i] } else { 0 };
            r.push(fp_sub(p, ai, qbi, ops));
        }
        let mut out = Self { c: r };
        out.trim();
        out
    }

    pub fn rem_monic_schoolbook(&self, b: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let mut r = self.c.clone();
        let bn = b.c.len();
        if r.len() < bn {
            return self.clone();
        }
        for shift in (0..=r.len() - bn).rev() {
            let top = r[shift + bn - 1];
            if top == 0 {
                continue;
            }
            r[shift + bn - 1] = 0;
            for j in 0..(bn - 1) {
                let bj = b.c[j];
                if bj != 0 {
                    let sub = fp_mul(p, top, bj, ops);
                    r[shift + j] = fp_sub(p, r[shift + j], sub, ops);
                }
            }
        }
        r.truncate(bn - 1);
        let mut out = Self { c: r };
        out.trim();
        out
    }
}

fn schoolbook_mul(a: &[u64], b: &[u64], p: u64, ops: &mut OpCounter) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            let prod = fp_mul(p, ai, bj, ops);
            out[i + j] = fp_add(p, out[i + j], prod, ops);
        }
    }
    out
}

fn karatsuba_mul(a: &[u64], b: &[u64], p: u64, ops: &mut OpCounter) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    if a.len().min(b.len()) <= KARATSUBA_CUTOFF {
        return schoolbook_mul(a, b, p, ops);
    }
    let n = a.len().max(b.len());
    let mid = n / 2;

    let a_lo = &a[..a.len().min(mid)];
    let a_hi = if a.len() > mid { &a[mid..] } else { &[] };
    let b_lo = &b[..b.len().min(mid)];
    let b_hi = if b.len() > mid { &b[mid..] } else { &[] };

    let z0 = karatsuba_mul(a_lo, b_lo, p, ops);
    let z2 = karatsuba_mul(a_hi, b_hi, p, ops);

    let a_sum_len = a_lo.len().max(a_hi.len());
    let mut a_sum = Vec::with_capacity(a_sum_len);
    for i in 0..a_sum_len {
        let lo = if i < a_lo.len() { a_lo[i] } else { 0 };
        let hi = if i < a_hi.len() { a_hi[i] } else { 0 };
        a_sum.push(fp_add(p, lo, hi, ops));
    }
    let b_sum_len = b_lo.len().max(b_hi.len());
    let mut b_sum = Vec::with_capacity(b_sum_len);
    for i in 0..b_sum_len {
        let lo = if i < b_lo.len() { b_lo[i] } else { 0 };
        let hi = if i < b_hi.len() { b_hi[i] } else { 0 };
        b_sum.push(fp_add(p, lo, hi, ops));
    }

    let z1 = karatsuba_mul(&a_sum, &b_sum, p, ops);

    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &v) in z0.iter().enumerate() {
        out[i] = fp_add(p, out[i], v, ops);
    }
    for (i, &v) in z2.iter().enumerate() {
        if i + 2 * mid < out.len() {
            out[i + 2 * mid] = fp_add(p, out[i + 2 * mid], v, ops);
        }
    }
    let mid_len = z1.len().max(z0.len()).max(z2.len());
    for i in 0..mid_len {
        let v1 = if i < z1.len() { z1[i] } else { 0 };
        let v0 = if i < z0.len() { z0[i] } else { 0 };
        let v2 = if i < z2.len() { z2[i] } else { 0 };
        let m = fp_sub(p, fp_sub(p, v1, v0, ops), v2, ops);
        if i + mid < out.len() && m != 0 {
            out[i + mid] = fp_add(p, out[i + mid], m, ops);
        }
    }
    out
}

/// Newton inversion of power series `f` (`f(0) == 1`) modulo `x^k`.
fn inv_power_series(f: &BigPoly, k: usize, p: u64, ops: &mut OpCounter) -> BigPoly {
    debug_assert!(!f.is_zero() && f.c[0] == 1);
    let mut g = BigPoly { c: vec![1] };
    let mut prec = 1usize;
    while prec < k {
        let next = (prec * 2).min(k);
        let fg = f.mul_trunc(&g, next, p, ops);
        let mut two_minus_fg = vec![0u64; next];
        for (i, slot) in two_minus_fg.iter_mut().enumerate() {
            let v = if i < fg.c.len() { fg.c[i] } else { 0 };
            *slot = if i == 0 {
                fp_sub(p, 2 % p, v, ops)
            } else {
                fp_neg(p, v, ops)
            };
        }
        let mut rhs = BigPoly { c: two_minus_fg };
        rhs.trim();
        g = g.mul_trunc(&rhs, next, p, ops);
        prec = next;
    }
    g
}

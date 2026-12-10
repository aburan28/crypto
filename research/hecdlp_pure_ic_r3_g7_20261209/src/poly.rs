//! Stack-allocated (`Poly`, `CAP = 36`) and dynamic (`VecPoly`) univariate polynomials over `F_p`
//! with exact `OpCounter` accounting.

use crate::field::{fp_add, fp_batch_inv, fp_inv, fp_mul, fp_neg, fp_sqr, fp_sub, OpCounter};

/// Stack capacity: holds all genus-7 odd/even Cantor and Pade intermediates (`deg <= 32`).
pub const POLY_CAP: usize = 36;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Poly {
    pub c: [u64; POLY_CAP],
    pub len: usize,
}

impl Default for Poly {
    fn default() -> Self {
        Self::ZERO
    }
}

impl Poly {
    pub const ZERO: Self = Self {
        c: [0; POLY_CAP],
        len: 0,
    };

    #[inline]
    pub fn constant(v: u64, p: u64) -> Self {
        let vr = v % p;
        if vr == 0 {
            Self::ZERO
        } else {
            let mut c = [0u64; POLY_CAP];
            c[0] = vr;
            Self { c, len: 1 }
        }
    }

    #[inline]
    pub fn x_poly() -> Self {
        let mut c = [0u64; POLY_CAP];
        c[1] = 1;
        Self { c, len: 2 }
    }

    pub fn from_slice(coeffs: &[u64], p: u64) -> Self {
        assert!(coeffs.len() <= POLY_CAP, "Poly degree exceeds POLY_CAP");
        let mut out = Self::ZERO;
        for (i, &v) in coeffs.iter().enumerate() {
            out.c[i] = v % p;
        }
        out.len = coeffs.len();
        out.normalize();
        out
    }

    #[inline]
    pub fn normalize(&mut self) {
        while self.len > 0 && self.c[self.len - 1] == 0 {
            self.len -= 1;
        }
    }

    #[inline]
    pub const fn is_zero(&self) -> bool {
        self.len == 0
    }

    #[inline]
    pub const fn deg(&self) -> isize {
        self.len as isize - 1
    }

    #[inline]
    pub const fn lead(&self) -> u64 {
        if self.len == 0 {
            0
        } else {
            self.c[self.len - 1]
        }
    }

    #[inline]
    pub const fn is_monic(&self) -> bool {
        self.len > 0 && self.c[self.len - 1] == 1
    }

    #[inline]
    pub fn coeff(&self, idx: usize) -> u64 {
        if idx < self.len {
            self.c[idx]
        } else {
            0
        }
    }

    pub fn add(&self, rhs: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let m = self.len.max(rhs.len);
        let mut out = Self::ZERO;
        for (i, slot) in out.c.iter_mut().enumerate().take(m) {
            let a = self.coeff(i);
            let b = rhs.coeff(i);
            *slot = if a == 0 {
                b
            } else if b == 0 {
                a
            } else {
                fp_add(p, a, b, ops)
            };
        }
        out.len = m;
        out.normalize();
        out
    }

    pub fn sub(&self, rhs: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let m = self.len.max(rhs.len);
        let mut out = Self::ZERO;
        for (i, slot) in out.c.iter_mut().enumerate().take(m) {
            let a = self.coeff(i);
            let b = rhs.coeff(i);
            *slot = if b == 0 {
                a
            } else if a == 0 {
                fp_neg(p, b, ops)
            } else {
                fp_sub(p, a, b, ops)
            };
        }
        out.len = m;
        out.normalize();
        out
    }

    pub fn neg(&self, p: u64, ops: &mut OpCounter) -> Self {
        let mut out = Self::ZERO;
        for i in 0..self.len {
            out.c[i] = fp_neg(p, self.c[i], ops);
        }
        out.len = self.len;
        out
    }

    pub fn scale(&self, s: u64, p: u64, ops: &mut OpCounter) -> Self {
        let sr = s % p;
        if sr == 0 || self.is_zero() {
            return Self::ZERO;
        }
        if sr == 1 {
            return *self;
        }
        let mut out = Self::ZERO;
        for i in 0..self.len {
            if self.c[i] != 0 {
                out.c[i] = fp_mul(p, self.c[i], sr, ops);
            }
        }
        out.len = self.len;
        out.normalize();
        out
    }

    pub fn mul(&self, rhs: &Self, p: u64, ops: &mut OpCounter) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::ZERO;
        }
        let out_len = self.len + rhs.len - 1;
        assert!(out_len <= POLY_CAP, "Poly::mul overflow past POLY_CAP");
        let mut out = Self::ZERO;
        for i in 0..self.len {
            let ai = self.c[i];
            if ai == 0 {
                continue;
            }
            for j in 0..rhs.len {
                let bj = rhs.c[j];
                if bj == 0 {
                    continue;
                }
                let prod = if ai == 1 {
                    bj
                } else if bj == 1 {
                    ai
                } else {
                    fp_mul(p, ai, bj, ops)
                };
                out.c[i + j] = if out.c[i + j] == 0 {
                    prod
                } else {
                    fp_add(p, out.c[i + j], prod, ops)
                };
            }
        }
        out.len = out_len;
        out.normalize();
        out
    }

    pub fn sqr(&self, p: u64, ops: &mut OpCounter) -> Self {
        if self.is_zero() {
            return Self::ZERO;
        }
        let out_len = 2 * self.len - 1;
        assert!(out_len <= POLY_CAP, "Poly::sqr overflow past POLY_CAP");
        let mut out = Self::ZERO;
        for i in 0..self.len {
            let ai = self.c[i];
            if ai == 0 {
                continue;
            }
            let sq = if ai == 1 { 1 } else { fp_sqr(p, ai, ops) };
            out.c[2 * i] = if out.c[2 * i] == 0 {
                sq
            } else {
                fp_add(p, out.c[2 * i], sq, ops)
            };
            for j in (i + 1)..self.len {
                let aj = self.c[j];
                if aj == 0 {
                    continue;
                }
                let prod = fp_mul(p, ai, aj, ops);
                let twice = fp_add(p, prod, prod, ops);
                out.c[i + j] = if out.c[i + j] == 0 {
                    twice
                } else {
                    fp_add(p, out.c[i + j], twice, ops)
                };
            }
        }
        out.len = out_len;
        out.normalize();
        out
    }

    pub fn mul_linear(&self, root: u64, p: u64, ops: &mut OpCounter) -> Self {
        if self.is_zero() {
            return Self::ZERO;
        }
        assert!(self.len < POLY_CAP);
        let neg_r = fp_neg(p, root % p, ops);
        let mut out = Self::ZERO;
        out.len = self.len + 1;
        for i in 0..self.len {
            let ci = self.c[i];
            out.c[i + 1] = ci;
            if ci != 0 && neg_r != 0 {
                let prod = fp_mul(p, ci, neg_r, ops);
                out.c[i] = if out.c[i] == 0 {
                    prod
                } else {
                    fp_add(p, out.c[i], prod, ops)
                };
            }
        }
        out.normalize();
        out
    }

    pub fn div_linear(&self, root: u64, p: u64, ops: &mut OpCounter) -> (Self, u64) {
        if self.is_zero() {
            return (Self::ZERO, 0);
        }
        if self.len == 1 {
            return (Self::ZERO, self.c[0]);
        }
        let r = root % p;
        let mut q = Self::ZERO;
        q.len = self.len - 1;
        let mut carry = self.c[self.len - 1];
        for i in (0..(self.len - 1)).rev() {
            q.c[i] = carry;
            let prod = if r == 0 || carry == 0 {
                0
            } else {
                fp_mul(p, carry, r, ops)
            };
            carry = if prod == 0 {
                self.c[i]
            } else {
                fp_add(p, self.c[i], prod, ops)
            };
        }
        q.normalize();
        (q, carry)
    }

    pub fn make_monic(&self, p: u64, ops: &mut OpCounter) -> Self {
        if self.is_zero() || self.is_monic() {
            return *self;
        }
        let inv_lead = fp_inv(p, self.lead(), ops);
        let mut out = self.scale(inv_lead, p, ops);
        out.c[out.len - 1] = 1;
        out
    }

    pub fn div_rem(&self, divisor: &Self, p: u64, ops: &mut OpCounter) -> (Self, Self) {
        assert!(!divisor.is_zero(), "Poly division by zero");
        if self.len < divisor.len {
            return (Self::ZERO, *self);
        }
        let d_len = divisor.len;
        let d_lead = divisor.lead();
        let inv_d_lead = if d_lead == 1 {
            1
        } else {
            fp_inv(p, d_lead, ops)
        };
        let mut rem = *self;
        let mut quot = Self::ZERO;
        quot.len = self.len - d_len + 1;
        while rem.len >= d_len && !rem.is_zero() {
            let shift = rem.len - d_len;
            let r_lead = rem.lead();
            let factor = if inv_d_lead == 1 {
                r_lead
            } else {
                fp_mul(p, r_lead, inv_d_lead, ops)
            };
            quot.c[shift] = factor;
            rem.c[rem.len - 1] = 0;
            for j in 0..(d_len - 1) {
                let dj = divisor.c[j];
                if dj != 0 {
                    let prod = if factor == 1 {
                        dj
                    } else {
                        fp_mul(p, factor, dj, ops)
                    };
                    rem.c[shift + j] = fp_sub(p, rem.c[shift + j], prod, ops);
                }
            }
            rem.normalize();
        }
        quot.normalize();
        (quot, rem)
    }

    #[inline]
    pub fn rem(&self, divisor: &Self, p: u64, ops: &mut OpCounter) -> Self {
        if self.len < divisor.len {
            return *self;
        }
        let d_len = divisor.len;
        let d_lead = divisor.lead();
        let inv_d_lead = if d_lead == 1 {
            1
        } else {
            fp_inv(p, d_lead, ops)
        };
        let mut rem = *self;
        while rem.len >= d_len && !rem.is_zero() {
            let shift = rem.len - d_len;
            let r_lead = rem.lead();
            let factor = if inv_d_lead == 1 {
                r_lead
            } else {
                fp_mul(p, r_lead, inv_d_lead, ops)
            };
            rem.c[rem.len - 1] = 0;
            for j in 0..(d_len - 1) {
                let dj = divisor.c[j];
                if dj != 0 {
                    let prod = if factor == 1 {
                        dj
                    } else {
                        fp_mul(p, factor, dj, ops)
                    };
                    rem.c[shift + j] = fp_sub(p, rem.c[shift + j], prod, ops);
                }
            }
            rem.normalize();
        }
        rem
    }

    #[inline]
    pub fn div_exact(&self, divisor: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let (q, r) = self.div_rem(divisor, p, ops);
        debug_assert!(r.is_zero(), "Poly::div_exact non-zero remainder");
        q
    }

    pub fn gcd(&self, rhs: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let mut a = *self;
        let mut b = *rhs;
        while !b.is_zero() {
            let r = a.rem(&b, p, ops);
            a = b;
            b = r;
        }
        a.make_monic(p, ops)
    }

    pub fn xgcd(&self, rhs: &Self, p: u64, ops: &mut OpCounter) -> (Self, Self, Self) {
        let mut old_r = *self;
        let mut r = *rhs;
        let mut old_s = Self::constant(1, p);
        let mut s = Self::ZERO;
        let mut old_t = Self::ZERO;
        let mut t = Self::constant(1, p);
        while !r.is_zero() {
            let (q, rem) = old_r.div_rem(&r, p, ops);
            old_r = r;
            r = rem;
            let next_s = old_s.sub(&q.mul(&s, p, ops), p, ops);
            old_s = s;
            s = next_s;
            let next_t = old_t.sub(&q.mul(&t, p, ops), p, ops);
            old_t = t;
            t = next_t;
        }
        if old_r.is_zero() {
            return (Self::ZERO, Self::ZERO, Self::ZERO);
        }
        if old_r.is_monic() {
            (old_r, old_s, old_t)
        } else {
            let inv_l = fp_inv(p, old_r.lead(), ops);
            let mut g = old_r.scale(inv_l, p, ops);
            g.c[g.len - 1] = 1;
            (g, old_s.scale(inv_l, p, ops), old_t.scale(inv_l, p, ops))
        }
    }

    /// Half-GCD / Pade rational reconstruction: given `u` (`deg = d`) and `w` (`deg < d`),
    /// finds `(b, r)` with `b` non-zero, `deg(b) <= max_b_deg`, `deg(r) <= d - 1 - deg(b)`,
    /// and `r == b * w (mod u)`.
    pub fn pade_reconstruct(
        u: &Self,
        w: &Self,
        max_b_deg: usize,
        p: u64,
        ops: &mut OpCounter,
    ) -> (Self, Self) {
        let d = u.deg().max(0) as usize;
        let mut old_r = *u;
        let mut r = w.rem(u, p, ops);
        let mut old_t = Self::ZERO;
        let mut t = Self::constant(1, p);
        while !r.is_zero() {
            let deg_b = t.deg().max(0) as usize;
            let deg_r = r.deg().max(0) as usize;
            if deg_b <= max_b_deg && deg_r + deg_b < d {
                return (t, r);
            }
            let (q, rem) = old_r.div_rem(&r, p, ops);
            old_r = r;
            r = rem;
            let next_t = old_t.sub(&q.mul(&t, p, ops), p, ops);
            old_t = t;
            t = next_t;
            if t.deg() > max_b_deg as isize {
                return (old_t, old_r);
            }
        }
        (old_t, old_r)
    }

    pub fn eval(&self, x: u64, p: u64, ops: &mut OpCounter) -> u64 {
        if self.is_zero() {
            return 0;
        }
        let xr = x % p;
        let mut acc = self.c[self.len - 1];
        for i in (0..(self.len - 1)).rev() {
            acc = fp_mul(p, acc, xr, ops);
            if self.c[i] != 0 {
                acc = fp_add(p, acc, self.c[i], ops);
            }
        }
        acc
    }

    pub fn deriv(&self, p: u64, ops: &mut OpCounter) -> Self {
        if self.len <= 1 {
            return Self::ZERO;
        }
        let mut out = Self::ZERO;
        for i in 1..self.len {
            if self.c[i] != 0 {
                out.c[i - 1] = fp_mul(p, self.c[i], (i as u64) % p, ops);
            }
        }
        out.len = self.len - 1;
        out.normalize();
        out
    }

    pub fn is_squarefree(&self, p: u64, ops: &mut OpCounter) -> bool {
        if self.len <= 1 {
            return !self.is_zero();
        }
        let df = self.deriv(p, ops);
        if df.is_zero() {
            return false;
        }
        self.gcd(&df, p, ops).len == 1
    }

    /// Inversion-free Pellet-Stickelberger discriminant quadratic character `chi2(disc(self))`.
    pub fn pellet_disc_chi2(&self, p: u64, chi2: &[i8], ops: &mut OpCounter) -> i8 {
        assert!(self.is_monic());
        let d = self.deg();
        if d <= 1 {
            return 1;
        }
        let mut sign: i8 = if ((d * (d - 1)) / 2) & 1 == 1 {
            chi2[(p - 1) as usize]
        } else {
            1
        };
        let mut a = *self;
        let mut b = self.deriv(p, ops);
        while !b.is_zero() {
            let m = a.deg();
            let n = b.deg();
            let bn = b.lead();
            let chi_bn = chi2[bn as usize];
            if n == 0 {
                if (m & 1) == 1 {
                    sign *= chi_bn;
                }
                return sign;
            }
            if ((m * n) & 1) == 1 {
                sign *= chi2[(p - 1) as usize];
            }
            let mut rem = a;
            let mut steps: isize = 0;
            while rem.len >= b.len && !rem.is_zero() {
                let shift = rem.len - b.len;
                let r_lead = rem.lead();
                steps += 1;
                if bn != 1 {
                    for idx in 0..(rem.len - 1) {
                        if rem.c[idx] != 0 {
                            rem.c[idx] = fp_mul(p, rem.c[idx], bn, ops);
                        }
                    }
                }
                rem.c[rem.len - 1] = 0;
                for j in 0..(b.len - 1) {
                    let bj = b.c[j];
                    if bj != 0 {
                        let prod = fp_mul(p, r_lead, bj, ops);
                        rem.c[shift + j] = fp_sub(p, rem.c[shift + j], prod, ops);
                    }
                }
                rem.normalize();
            }
            if rem.is_zero() {
                return 0;
            }
            let k = rem.deg();
            if (m - k - steps * n).rem_euclid(2) == 1 {
                sign *= chi_bn;
            }
            a = b;
            b = rem;
        }
        0
    }

    pub fn x_pow_p_mod(&self, p: u64, ops: &mut OpCounter) -> Self {
        assert!(self.len >= 2);
        if self.len == 2 {
            return Self::constant(fp_neg(p, self.c[0], ops), p);
        }
        let top_bit = 63 - p.leading_zeros() as usize;
        let mut acc = Self::x_poly();
        for bit in (0..top_bit).rev() {
            acc = acc.sqr(p, ops).rem(self, p, ops);
            if ((p >> bit) & 1) == 1 {
                let mut shifted = Self::ZERO;
                for i in 0..acc.len {
                    shifted.c[i + 1] = acc.c[i];
                }
                shifted.len = if acc.is_zero() { 0 } else { acc.len + 1 };
                acc = if shifted.len >= self.len {
                    shifted.rem(self, p, ops)
                } else {
                    shifted
                };
            }
        }
        acc
    }

    pub fn pow_mod(&self, mut exp: u128, modulus: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let mut base = self.rem(modulus, p, ops);
        let mut acc = Self::constant(1, p);
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc.mul(&base, p, ops).rem(modulus, p, ops);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.sqr(p, ops).rem(modulus, p, ops);
            }
        }
        acc
    }

    /// Brent-Kung modular polynomial composition `g(h(x)) mod modulus(x)` using block powers.
    pub fn compose_mod(g: &Self, h: &Self, modulus: &Self, p: u64, ops: &mut OpCounter) -> Self {
        if g.is_zero() {
            return Self::ZERO;
        }
        if g.len == 1 {
            return *g;
        }
        let h_red = h.rem(modulus, p, ops);
        let mut acc = Self::constant(g.c[g.len - 1], p);
        for i in (0..(g.len - 1)).rev() {
            acc = acc.mul(&h_red, p, ops).rem(modulus, p, ops);
            if g.c[i] != 0 {
                acc.c[0] = if acc.len == 0 {
                    g.c[i]
                } else {
                    fp_add(p, acc.c[0], g.c[i], ops)
                };
                if acc.len == 0 && acc.c[0] != 0 {
                    acc.len = 1;
                }
                acc.normalize();
            }
        }
        acc
    }
}

pub fn interpolate_points(
    xs: &[u64],
    ys: &[u64],
    p: u64,
    inv_buf: &mut Vec<u64>,
    ops: &mut OpCounter,
) -> (Poly, Poly) {
    let k = xs.len();
    assert_eq!(k, ys.len());
    if k == 0 {
        return (Poly::constant(1, p), Poly::ZERO);
    }
    let mut u = Poly::constant(1, p);
    for &xi in xs {
        u = u.mul_linear(xi, p, ops);
    }
    let du = u.deriv(p, ops);
    let mut weights: Vec<u64> = xs.iter().map(|&xi| du.eval(xi, p, ops)).collect();
    fp_batch_inv(p, &mut weights, inv_buf, ops);
    let mut v = Poly::ZERO;
    for i in 0..k {
        if ys[i] == 0 {
            continue;
        }
        let coeff = fp_mul(p, ys[i], weights[i], ops);
        let (basis, _) = u.div_linear(xs[i], p, ops);
        v = v.add(&basis.scale(coeff, p, ops), p, ops);
    }
    (u, v)
}

// ── Dynamic-Degree Polynomials for Bernstein Subproduct / Remainder Trees ─

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct VecPoly {
    pub c: Vec<u64>,
}

impl VecPoly {
    pub fn zero() -> Self {
        Self { c: Vec::new() }
    }

    pub fn one() -> Self {
        Self { c: vec![1] }
    }

    pub fn div_rem(&self, d: &Self, p: u64, ops: &mut OpCounter) -> (Self, Self) {
        let mut r = self.clone();
        r.normalize();
        let dd = d.c.len() as isize - 1;
        if dd < 0 {
            return (Self::zero(), r);
        }
        let ddu = dd as usize;
        if r.c.len() <= ddu {
            return (Self::zero(), r);
        }
        let inv_lc = fp_inv(p, d.c[ddu], ops);
        let mut q = vec![0u64; r.c.len() - ddu];
        while r.c.len() > ddu {
            let rd = r.c.len() - 1;
            let shift = rd - ddu;
            let factor = fp_mul(p, r.c[rd], inv_lc, ops);
            q[shift] = factor;
            r.c[rd] = 0;
            for i in 0..ddu {
                if d.c[i] != 0 {
                    let prod = fp_mul(p, factor, d.c[i], ops);
                    r.c[shift + i] = fp_sub(p, r.c[shift + i], prod, ops);
                }
            }
            r.normalize();
        }
        let mut qp = Self { c: q };
        qp.normalize();
        (qp, r)
    }

    pub fn from_poly(poly: &Poly) -> Self {
        Self {
            c: poly.c[..poly.len].to_vec(),
        }
    }

    pub fn to_poly(&self) -> Poly {
        assert!(self.c.len() <= POLY_CAP);
        let mut out = Poly::ZERO;
        for (i, &v) in self.c.iter().enumerate() {
            out.c[i] = v;
        }
        out.len = self.c.len();
        out.normalize();
        out
    }

    pub fn normalize(&mut self) {
        while self.c.last() == Some(&0) {
            self.c.pop();
        }
    }

    pub fn mul(&self, rhs: &Self, p: u64, ops: &mut OpCounter) -> Self {
        if self.c.is_empty() || rhs.c.is_empty() {
            return Self { c: Vec::new() };
        }
        let mut out = vec![0u64; self.c.len() + rhs.c.len() - 1];
        for (i, &ai) in self.c.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            for (j, &bj) in rhs.c.iter().enumerate() {
                if bj == 0 {
                    continue;
                }
                let prod = if ai == 1 {
                    bj
                } else if bj == 1 {
                    ai
                } else {
                    fp_mul(p, ai, bj, ops)
                };
                out[i + j] = if out[i + j] == 0 {
                    prod
                } else {
                    fp_add(p, out[i + j], prod, ops)
                };
            }
        }
        let mut vp = Self { c: out };
        vp.normalize();
        vp
    }

    pub fn rem(&self, divisor: &Self, p: u64, ops: &mut OpCounter) -> Self {
        assert!(!divisor.c.is_empty());
        if self.c.len() < divisor.c.len() {
            return self.clone();
        }
        let d_len = divisor.c.len();
        let d_lead = *divisor.c.last().unwrap();
        let inv_d = if d_lead == 1 {
            1
        } else {
            fp_inv(p, d_lead, ops)
        };
        let mut rem = self.c.clone();
        while rem.len() >= d_len {
            let shift = rem.len() - d_len;
            let r_lead = *rem.last().unwrap();
            rem.pop();
            if r_lead != 0 {
                let factor = if inv_d == 1 {
                    r_lead
                } else {
                    fp_mul(p, r_lead, inv_d, ops)
                };
                for (j, &dj) in divisor.c[..(d_len - 1)].iter().enumerate() {
                    if dj != 0 {
                        let prod = if factor == 1 {
                            dj
                        } else {
                            fp_mul(p, factor, dj, ops)
                        };
                        rem[shift + j] = fp_sub(p, rem[shift + j], prod, ops);
                    }
                }
            }
            while rem.last() == Some(&0) {
                rem.pop();
            }
        }
        Self { c: rem }
    }

    /// Balanced binary product tree `prod_i (x - roots[i])`.
    pub fn product_of_linears(roots: &[u64], p: u64, ops: &mut OpCounter) -> Self {
        if roots.is_empty() {
            return Self { c: vec![1] };
        }
        let mut layer: Vec<Self> = roots
            .iter()
            .map(|&r| Self {
                c: vec![fp_neg(p, r % p, ops), 1],
            })
            .collect();
        while layer.len() > 1 {
            let mut next = Vec::with_capacity(layer.len().div_ceil(2));
            let mut i = 0;
            while i < layer.len() {
                if i + 1 < layer.len() {
                    next.push(layer[i].mul(&layer[i + 1], p, ops));
                } else {
                    next.push(layer[i].clone());
                }
                i += 2;
            }
            layer = next;
        }
        layer.pop().unwrap()
    }
}

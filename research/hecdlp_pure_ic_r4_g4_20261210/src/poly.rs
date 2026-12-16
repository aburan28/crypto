//! Stack-allocated univariate polynomials (`Poly`, `POLY_CAP = 32`), dynamic polynomials
//! (`PolyVec` for frozen schoolbook/Karatsuba baselines), exact operation counting, and
//! deterministic Zero-CZ degree-`<= 4` splitting oracles over `F_p`.

use crate::field::{torus_mul, torus_sqr, FieldTables, Fp, OpCounter, Rng64};

pub const POLY_CAP: usize = 32;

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
    pub fn constant(a: u64) -> Self {
        let mut p = Self::ZERO;
        if a != 0 {
            p.c[0] = a;
            p.n = 1;
        }
        p
    }

    #[inline]
    pub fn x_minus(r: u64, fp: &Fp, ops: &mut OpCounter) -> Self {
        Self::from_slice(&[fp.neg(r, ops), 1])
    }

    pub fn from_slice(s: &[u64]) -> Self {
        assert!(s.len() <= POLY_CAP, "Poly exceeds POLY_CAP");
        let mut p = Self::ZERO;
        p.c[..s.len()].copy_from_slice(s);
        p.n = s.len();
        p.trim();
        p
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
    pub fn deg(&self) -> usize {
        self.n.saturating_sub(1)
    }

    #[inline]
    pub fn lead(&self) -> u64 {
        if self.n == 0 {
            0
        } else {
            self.c[self.n - 1]
        }
    }

    pub fn add(&self, rhs: &Poly, fp: &Fp, ops: &mut OpCounter) -> Poly {
        let mut out = Poly::ZERO;
        let n = self.n.max(rhs.n);
        for i in 0..n {
            out.c[i] = fp.add(self.c[i], rhs.c[i], ops);
        }
        out.n = n;
        out.trim();
        out
    }

    pub fn sub(&self, rhs: &Poly, fp: &Fp, ops: &mut OpCounter) -> Poly {
        let mut out = Poly::ZERO;
        let n = self.n.max(rhs.n);
        for i in 0..n {
            out.c[i] = fp.sub(self.c[i], rhs.c[i], ops);
        }
        out.n = n;
        out.trim();
        out
    }

    pub fn neg(&self, fp: &Fp, ops: &mut OpCounter) -> Poly {
        let mut out = *self;
        for slot in out.c.iter_mut().take(self.n) {
            *slot = fp.neg(*slot, ops);
        }
        out
    }

    pub fn scale(&self, s: u64, fp: &Fp, ops: &mut OpCounter) -> Poly {
        if self.is_zero() || s == 0 {
            return Poly::ZERO;
        }
        if s == 1 {
            return *self;
        }
        let mut out = Poly::ZERO;
        for i in 0..self.n {
            out.c[i] = fp.mul(self.c[i], s, ops);
        }
        out.n = self.n;
        out.trim();
        out
    }

    pub fn mul(&self, rhs: &Poly, fp: &Fp, ops: &mut OpCounter) -> Poly {
        if self.is_zero() || rhs.is_zero() {
            return Poly::ZERO;
        }
        let n = self.n + rhs.n - 1;
        assert!(n <= POLY_CAP, "Poly::mul overflow");
        let mut acc = [0u128; POLY_CAP];
        for i in 0..self.n {
            let ai = u128::from(self.c[i]);
            for j in 0..rhs.n {
                acc[i + j] += ai * u128::from(rhs.c[j]);
            }
        }
        ops.fmul += (self.n * rhs.n) as u64;
        ops.fadd += ((self.n - 1) * (rhs.n - 1)) as u64;
        let mut out = Poly::ZERO;
        let p = u128::from(fp.p);
        for i in 0..n {
            out.c[i] = (acc[i] % p) as u64;
        }
        out.n = n;
        out.trim();
        out
    }

    pub fn sqr(&self, fp: &Fp, ops: &mut OpCounter) -> Poly {
        if self.is_zero() {
            return Poly::ZERO;
        }
        let n = 2 * self.n - 1;
        assert!(n <= POLY_CAP, "Poly::sqr overflow");
        let mut acc = [0u128; POLY_CAP];
        for i in 0..self.n {
            let ai = u128::from(self.c[i]);
            acc[2 * i] += ai * ai;
            for j in (i + 1)..self.n {
                let prod = ai * u128::from(self.c[j]);
                acc[i + j] += prod + prod;
            }
        }
        ops.fsqr += self.n as u64;
        let pairs = (self.n * (self.n - 1)) / 2;
        ops.fmul += pairs as u64;
        ops.fadd += (2 * pairs) as u64;
        let mut out = Poly::ZERO;
        let p = u128::from(fp.p);
        for i in 0..n {
            out.c[i] = (acc[i] % p) as u64;
        }
        out.n = n;
        out.trim();
        out
    }

    pub fn divrem(&self, b: &Poly, fp: &Fp, ops: &mut OpCounter) -> (Poly, Poly) {
        assert!(!b.is_zero(), "Poly::divrem by zero");
        let mut r = *self;
        let mut q = Poly::ZERO;
        if self.n < b.n {
            return (q, r);
        }
        let monic = b.lead() == 1;
        let li = if monic { 1 } else { fp.inv(b.lead(), ops) };
        let db = b.deg();
        while r.n >= b.n && !r.is_zero() {
            let shift = r.deg() - db;
            let coef = if monic {
                r.lead()
            } else {
                fp.mul(r.lead(), li, ops)
            };
            q.c[shift] = coef;
            for j in 0..db {
                let t = fp.mul(coef, b.c[j], ops);
                r.c[shift + j] = fp.sub(r.c[shift + j], t, ops);
            }
            r.c[shift + db] = 0;
            r.trim();
        }
        q.n = self.n - b.n + 1;
        q.trim();
        (q, r)
    }

    #[inline]
    pub fn rem(&self, b: &Poly, fp: &Fp, ops: &mut OpCounter) -> Poly {
        self.divrem(b, fp, ops).1
    }

    #[inline]
    pub fn div_exact(&self, b: &Poly, fp: &Fp, ops: &mut OpCounter) -> Poly {
        let (q, r) = self.divrem(b, fp, ops);
        debug_assert!(r.is_zero(), "Poly::div_exact non-zero remainder");
        q
    }

    pub fn make_monic(&self, fp: &Fp, ops: &mut OpCounter) -> Poly {
        if self.is_zero() || self.lead() == 1 {
            return *self;
        }
        let inv_l = fp.inv(self.lead(), ops);
        let mut out = *self;
        let d = self.deg();
        for ci in out.c.iter_mut().take(d) {
            *ci = fp.mul(*ci, inv_l, ops);
        }
        out.c[d] = 1;
        out
    }

    pub fn gcd_monic(&self, rhs: &Poly, fp: &Fp, ops: &mut OpCounter) -> Poly {
        let (mut a, mut b) = (*self, *rhs);
        while !b.is_zero() {
            let r = a.rem(&b, fp, ops);
            a = b;
            b = r;
        }
        a.make_monic(fp, ops)
    }

    pub fn xgcd(&self, rhs: &Poly, fp: &Fp, ops: &mut OpCounter) -> (Poly, Poly, Poly) {
        let (mut r0, mut r1) = (*self, *rhs);
        let (mut s0, mut s1) = (Poly::constant(1), Poly::ZERO);
        let (mut t0, mut t1) = (Poly::ZERO, Poly::constant(1));
        while !r1.is_zero() {
            let (q, r) = r0.divrem(&r1, fp, ops);
            r0 = r1;
            r1 = r;
            let qs1 = q.mul(&s1, fp, ops);
            let s = s0.sub(&qs1, fp, ops);
            s0 = s1;
            s1 = s;
            let qt1 = q.mul(&t1, fp, ops);
            let t = t0.sub(&qt1, fp, ops);
            t0 = t1;
            t1 = t;
        }
        if r0.is_zero() || r0.lead() == 1 {
            return (r0, s0, t0);
        }
        let li = fp.inv(r0.lead(), ops);
        let d = r0.deg();
        let mut g = r0;
        for ci in g.c.iter_mut().take(d) {
            *ci = fp.mul(*ci, li, ops);
        }
        g.c[d] = 1;
        (g, s0.scale(li, fp, ops), t0.scale(li, fp, ops))
    }

    pub fn compose(&self, inner: &Poly, fp: &Fp, ops: &mut OpCounter) -> Poly {
        if self.n == 0 {
            return Poly::ZERO;
        }
        let mut acc = Poly::constant(self.c[self.n - 1]);
        for i in (0..self.n - 1).rev() {
            acc = acc.mul(inner, fp, ops);
            if self.c[i] != 0 {
                acc.c[0] = fp.add(acc.c[0], self.c[i], ops);
                if acc.n == 0 && acc.c[0] != 0 {
                    acc.n = 1;
                }
            }
        }
        acc.trim();
        acc
    }

    #[inline]
    pub fn eval(&self, x: u64, fp: &Fp, ops: &mut OpCounter) -> u64 {
        if self.n == 0 {
            return 0;
        }
        let mut acc = self.c[self.n - 1];
        for i in (0..self.n - 1).rev() {
            acc = fp.add(fp.mul(acc, x, ops), self.c[i], ops);
        }
        acc
    }

    pub fn deriv(&self, fp: &Fp, ops: &mut OpCounter) -> Poly {
        if self.n <= 1 {
            return Poly::ZERO;
        }
        let mut d = Poly::ZERO;
        for i in 1..self.n {
            d.c[i - 1] = fp.mul(self.c[i], (i as u64) % fp.p, ops);
        }
        d.n = self.n - 1;
        d.trim();
        d
    }
}

/// Interpolate `(u(x), v(x))` with `u(x) = prod (x - xs[i])` and `v(xs[i]) = ys[i]`
/// for distinct `xs` (`len <= 16`) via Newton divided differences.
pub fn interpolate_lagrange(xs: &[u64], ys: &[u64], fp: &Fp, ops: &mut OpCounter) -> (Poly, Poly) {
    let k = xs.len();
    assert_eq!(ys.len(), k);
    let mut u = Poly::constant(1);
    for &x in xs {
        let lin = Poly::x_minus(x, fp, ops);
        u = u.mul(&lin, fp, ops);
    }
    if k == 0 {
        return (u, Poly::ZERO);
    }
    let mut dd = ys.to_vec();
    for step in 1..k {
        let count = k - step;
        let mut diffs = Vec::with_capacity(count);
        for i in 0..count {
            diffs.push(fp.sub(xs[i + step], xs[i], ops));
        }
        let mut invs = vec![0u64; count];
        fp.batch_inv(&diffs, &mut invs, ops);
        for i in (step..k).rev() {
            let num = fp.sub(dd[i], dd[i - 1], ops);
            dd[i] = fp.mul(num, invs[i - step], ops);
        }
    }
    let mut v = Poly::constant(dd[k - 1]);
    for i in (0..(k - 1)).rev() {
        let lin = Poly::x_minus(xs[i], fp, ops);
        v = v.mul(&lin, fp, ops);
        v.c[0] = fp.add(v.c[0], dd[i], ops);
        if v.n == 0 && v.c[0] != 0 {
            v.n = 1;
        }
    }
    v.trim();
    (u, v)
}

/// Dynamic polynomial over `F_p` preserving Round 2's schoolbook/Karatsuba baseline
/// (`Frozen-R2-Schoolbook-RemTree`) alongside Lead R3-L1's Multi-Prime NTT + Newton-Reciprocal engine.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyVec {
    pub c: Vec<u64>,
}

impl PolyVec {
    pub fn zero() -> Self {
        Self { c: Vec::new() }
    }

    pub fn from_poly(p: &Poly) -> Self {
        Self {
            c: p.c[..p.n].to_vec(),
        }
    }

    pub fn to_poly_small(&self) -> Poly {
        Poly::from_slice(&self.c)
    }

    pub fn trim(&mut self) {
        while self.c.last() == Some(&0) {
            self.c.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    pub fn deg(&self) -> usize {
        self.c.len().saturating_sub(1)
    }

    /// Frozen Round-2 Karatsuba polynomial multiplication above threshold 16.
    pub fn mul_schoolbook_karatsuba(&self, rhs: &Self, fp: &Fp, ops: &mut OpCounter) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let out_slice = karatsuba_slice(&self.c, &rhs.c, fp, ops);
        let mut res = Self { c: out_slice };
        res.trim();
        res
    }

    /// Frozen Round-2 schoolbook monic remainder `self mod m` (`O((deg self - deg m) * deg m)`).
    pub fn rem_monic_schoolbook(&self, m: &Self, fp: &Fp, ops: &mut OpCounter) -> Self {
        assert_eq!(m.c.last(), Some(&1), "rem_monic requires monic modulus");
        if self.c.len() < m.c.len() {
            return self.clone();
        }
        let dm = m.deg();
        let mut r = self.c.clone();
        for top in (dm..r.len()).rev() {
            let coef = r[top];
            if coef != 0 {
                for j in 0..dm {
                    let mj = m.c[j];
                    if mj != 0 {
                        let t = fp.mul(coef, mj, ops);
                        r[top - dm + j] = fp.sub(r[top - dm + j], t, ops);
                    }
                }
            }
            r.pop();
        }
        let mut out = Self { c: r };
        out.trim();
        out
    }
}

fn karatsuba_slice(a: &[u64], b: &[u64], fp: &Fp, ops: &mut OpCounter) -> Vec<u64> {
    let na = a.len();
    let nb = b.len();
    if na == 0 || nb == 0 {
        return Vec::new();
    }
    if na.min(nb) <= 16 {
        let mut acc = vec![0u128; na + nb - 1];
        for (i, &ai) in a.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            let ai128 = u128::from(ai);
            for (j, &bj) in b.iter().enumerate() {
                if bj != 0 {
                    acc[i + j] += ai128 * u128::from(bj);
                    ops.fmul += 1;
                    ops.fadd += 1;
                }
            }
        }
        let p128 = u128::from(fp.p);
        return acc.into_iter().map(|v| (v % p128) as u64).collect();
    }

    let m = na.max(nb) / 2;
    let (a0, a1) = if m < na { a.split_at(m) } else { (a, &[][..]) };
    let (b0, b1) = if m < nb { b.split_at(m) } else { (b, &[][..]) };

    let z0 = karatsuba_slice(a0, b0, fp, ops);
    let z2 = karatsuba_slice(a1, b1, fp, ops);

    let len_a = a0.len().max(a1.len());
    let mut asum = vec![0u64; len_a];
    for (i, slot) in asum.iter_mut().enumerate() {
        let x = a0.get(i).copied().unwrap_or(0);
        let y = a1.get(i).copied().unwrap_or(0);
        *slot = fp.add(x, y, ops);
    }
    while asum.last() == Some(&0) {
        asum.pop();
    }

    let len_b = b0.len().max(b1.len());
    let mut bsum = vec![0u64; len_b];
    for (i, slot) in bsum.iter_mut().enumerate() {
        let x = b0.get(i).copied().unwrap_or(0);
        let y = b1.get(i).copied().unwrap_or(0);
        *slot = fp.add(x, y, ops);
    }
    while bsum.last() == Some(&0) {
        bsum.pop();
    }

    let mut z1 = karatsuba_slice(&asum, &bsum, fp, ops);
    let max_sub = z0.len().max(z2.len()).max(z1.len());
    z1.resize(max_sub, 0);
    for (i, &v) in z0.iter().enumerate() {
        if v != 0 {
            z1[i] = fp.sub(z1[i], v, ops);
        }
    }
    for (i, &v) in z2.iter().enumerate() {
        if v != 0 {
            z1[i] = fp.sub(z1[i], v, ops);
        }
    }

    let mut out = vec![0u64; na + nb - 1];
    for (i, &v) in z0.iter().enumerate() {
        if i < out.len() && v != 0 {
            out[i] = fp.add(out[i], v, ops);
        }
    }
    for (i, &v) in z1.iter().enumerate() {
        if i + m < out.len() && v != 0 {
            out[i + m] = fp.add(out[i + m], v, ops);
        }
    }
    for (i, &v) in z2.iter().enumerate() {
        if i + 2 * m < out.len() && v != 0 {
            out[i + 2 * m] = fp.add(out[i + 2 * m], v, ops);
        }
    }
    out
}

/// Residue ring `F_p[x] / (u(x))` for monic `u` (`1 <= deg u <= 4`).
#[derive(Clone, Copy, Debug)]
pub struct ModU4 {
    pub fp: Fp,
    pub d: usize,
    pub u: [u64; 4],
}

impl ModU4 {
    pub fn new(fp: Fp, u_poly: &Poly) -> Self {
        let d = u_poly.deg();
        assert!((1..=4).contains(&d) && u_poly.lead() == 1);
        let mut u = [0u64; 4];
        u[..d].copy_from_slice(&u_poly.c[..d]);
        Self { fp, d, u }
    }

    pub fn sqr(&self, a: &[u64; 4], ops: &mut OpCounter) -> [u64; 4] {
        let d = self.d;
        let fp = &self.fp;
        let mut t = [0u64; 8];
        for i in 0..d {
            let sq = fp.sqr(a[i], ops);
            t[2 * i] = fp.add(t[2 * i], sq, ops);
            for j in (i + 1)..d {
                let pr = fp.dbl(fp.mul(a[i], a[j], ops), ops);
                t[i + j] = fp.add(t[i + j], pr, ops);
            }
        }
        for k in (d..(2 * d - 1)).rev() {
            let c = t[k];
            if c == 0 {
                continue;
            }
            for j in 0..d {
                let term = fp.mul(c, self.u[j], ops);
                t[k - d + j] = fp.sub(t[k - d + j], term, ops);
            }
        }
        [t[0], t[1], t[2], t[3]]
    }

    pub fn mul_x_plus(&self, a: &[u64; 4], shift: u64, ops: &mut OpCounter) -> [u64; 4] {
        let d = self.d;
        let fp = &self.fp;
        let top = a[d - 1];
        let mut out = [0u64; 4];
        out[1..d].copy_from_slice(&a[..(d - 1)]);
        if shift == 0 {
            if top != 0 {
                for j in 0..d {
                    let sub_term = fp.mul(top, self.u[j], ops);
                    out[j] = fp.sub(out[j], sub_term, ops);
                }
            }
        } else {
            for j in 0..d {
                let add_term = fp.mul(shift, a[j], ops);
                let mut v = fp.add(out[j], add_term, ops);
                if top != 0 {
                    let sub_term = fp.mul(top, self.u[j], ops);
                    v = fp.sub(v, sub_term, ops);
                }
                out[j] = v;
            }
        }
        out
    }

    pub fn base_x_plus(&self, shift: u64, ops: &mut OpCounter) -> [u64; 4] {
        let mut b = [0u64; 4];
        if self.d == 1 {
            b[0] = self.fp.sub(shift, self.u[0], ops);
        } else {
            b[0] = shift;
            b[1] = 1;
        }
        b
    }

    pub fn pow_x_plus(&self, shift: u64, exp: u64, ops: &mut OpCounter) -> [u64; 4] {
        assert!(exp >= 1);
        let mut res = self.base_x_plus(shift, ops);
        let bits = 64 - exp.leading_zeros();
        for bit in (0..(bits - 1)).rev() {
            res = self.sqr(&res, ops);
            if (exp >> bit) & 1 == 1 {
                res = self.mul_x_plus(&res, shift, ops);
            }
        }
        res
    }

    pub fn res_to_poly(&self, r: &[u64; 4]) -> Poly {
        Poly::from_slice(&r[..self.d])
    }

    /// **Lead R4-L1a**: Fixed-`p` addition-chain / top-monomial-window Frobenius `x^p mod u(x)`,
    /// bypassing redundant low-degree squarings on monomials `x^1, x^2, x^3` and `x^4 == -u_{<4}`.
    pub fn pow_x_frobenius_addition_chain(&self, exp: u64, ops: &mut OpCounter) -> [u64; 4] {
        assert!(exp >= 1);
        let fp = &self.fp;
        if exp < (self.d as u64) {
            let mut r = [0u64; 4];
            r[exp as usize] = 1;
            return r;
        }
        let bits = 64 - exp.leading_zeros();
        if self.d == 4 && bits >= 3 {
            // Take top 3 bits (`top_e in 4..=7`) directly without polynomial squarings:
            let shift_top = bits - 3;
            let top_e = ((exp >> shift_top) & 7) as usize;
            // x^4 mod u = [-u_0, -u_1, -u_2, -u_3] (`0` multiplications!):
            let mut res = [
                fp.neg(self.u[0], ops),
                fp.neg(self.u[1], ops),
                fp.neg(self.u[2], ops),
                fp.neg(self.u[3], ops),
            ];
            for _ in 4..top_e {
                res = self.mul_x_plus(&res, 0, ops);
            }
            for bit in (0..shift_top).rev() {
                res = self.sqr(&res, ops);
                if (exp >> bit) & 1 == 1 {
                    res = self.mul_x_plus(&res, 0, ops);
                }
            }
            return res;
        }
        if self.d == 3 && bits >= 2 {
            let shift_top = bits - 2;
            let top_e = ((exp >> shift_top) & 3) as usize;
            let mut res = if top_e == 2 {
                [0, 0, 1, 0]
            } else {
                [
                    fp.neg(self.u[0], ops),
                    fp.neg(self.u[1], ops),
                    fp.neg(self.u[2], ops),
                    0,
                ]
            };
            for bit in (0..shift_top).rev() {
                res = self.sqr(&res, ops);
                if (exp >> bit) & 1 == 1 {
                    res = self.mul_x_plus(&res, 0, ops);
                }
            }
            return res;
        }
        self.pow_x_plus(0, exp, ops)
    }
}

/// **Lead R4-L1a**: Division-free subresultant discriminant `Delta(u) mod p` for monic `u(x)`
/// of degree `d in {2, 3, 4}` (`0 finv`), paired with zero-`fmul` integer Jacobi symbol `(Delta(u) | p)`.
pub fn subresultant_disc_monic(u: &Poly, fp: &Fp, ops: &mut OpCounter) -> u64 {
    let d = u.deg();
    assert!((2..=4).contains(&d) && u.lead() == 1);
    match d {
        2 => {
            let b = u.c[1];
            let c = u.c[0];
            fp.sub(fp.sqr(b, ops), fp.dbl(fp.dbl(c, ops), ops), ops)
        }
        3 => cubic_discriminant(fp, u.c[2], u.c[1], u.c[0], ops),
        4 => {
            // Exact depressed quartic discriminant == monic quartic discriminant (translation-invariant!):
            let (c0, c1, c2, c3) = (u.c[0], u.c[1], u.c[2], u.c[3]);
            let alpha = fp.mul(c3, fp.inv4, ops);
            let a2 = fp.sqr(alpha, ops);
            let a3 = fp.mul(a2, alpha, ops);
            let a4 = fp.sqr(a2, ops);
            let two_a2 = fp.dbl(a2, ops);
            let six_a2 = fp.add(fp.dbl(two_a2, ops), two_a2, ops);
            let cap_p = fp.sub(c2, six_a2, ops);
            let eight_a3 = fp.dbl(fp.dbl(fp.dbl(a3, ops), ops), ops);
            let two_c2_a = fp.dbl(fp.mul(c2, alpha, ops), ops);
            let cap_q = fp.add(fp.sub(eight_a3, two_c2_a, ops), c1, ops);
            let three_a4 = fp.add(fp.dbl(a4, ops), a4, ops);
            let cap_r = fp.add(
                fp.sub(
                    fp.sub(fp.mul(c2, a2, ops), three_a4, ops),
                    fp.mul(c1, alpha, ops),
                    ops,
                ),
                c0,
                ops,
            );
            // Discriminant of Ferrari cubic resolvent y^3 + 2 P y^2 + (P^2 - 4 R) y - Q^2 equals disc(u)!
            let e2 = fp.dbl(cap_p, ops);
            let e1 = fp.sub(fp.sqr(cap_p, ops), fp.dbl(fp.dbl(cap_r, ops), ops), ops);
            let e0 = fp.neg(fp.sqr(cap_q, ops), ops);
            cubic_discriminant(fp, e2, e1, e0, ops)
        }
        _ => unreachable!(),
    }
}

pub fn disc_character(fp: &Fp, u: &Poly, chi: &[i8], ops: &mut OpCounter) -> i8 {
    let d = u.deg();
    assert!(d >= 2 && u.lead() == 1);
    let mut a = *u;
    let mut b = u.deriv(fp, ops);
    let mut sign: i8 = if (d * (d - 1) / 2) % 2 == 1 {
        chi[(fp.p - 1) as usize]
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
                sign * chi[b.c[0] as usize]
            } else {
                sign
            };
        }
        let lb = b.lead();
        let delta = m - nn + 1;
        let mut r = a;
        for step in 0..delta {
            let top = m - step;
            let c = r.c[top];
            for rj in r.c.iter_mut().take(top) {
                *rj = fp.mul(*rj, lb, ops);
            }
            for j in 0..nn {
                let t = fp.mul(c, b.c[j], ops);
                r.c[top - nn + j] = fp.sub(r.c[top - nn + j], t, ops);
            }
            r.c[top] = 0;
        }
        r.n = m + 1 - delta;
        r.trim();
        if r.is_zero() {
            return 0;
        }
        let dr = r.deg();
        if (m + dr + delta * nn) % 2 == 1 {
            sign *= chi[lb as usize];
        }
        if (m * nn) % 2 == 1 {
            sign *= chi[(fp.p - 1) as usize];
        }
        a = b;
        b = r;
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SplitOutcome {
    Rejected {
        prefilter_rejected: bool,
    },
    LinearRoots(Vec<u64>),
    Quad1Lp {
        linear_roots: [u64; 2],
        quad_u: [u64; 2],
        quad_v_can: [u64; 2],
        quad_sign: i8,
    },
}

#[inline]
pub fn split_monic_quadratic(
    tables: &FieldTables,
    b: u64,
    c: u64,
    ops: &mut OpCounter,
) -> Option<[u64; 2]> {
    let fp = &tables.fp;
    let four_c = fp.dbl(fp.dbl(c, ops), ops);
    let disc = fp.sub(fp.sqr(b, ops), four_c, ops);
    if tables.chi[disc as usize] != 1 {
        return None;
    }
    let s = u64::from(tables.sqrt[disc as usize]);
    let nb = fp.neg(b, ops);
    let r1 = fp.mul(fp.add(nb, s, ops), fp.inv2, ops);
    let r2 = fp.mul(fp.sub(nb, s, ops), fp.inv2, ops);
    Some([r1, r2])
}

pub fn cz_roots_of(
    fp: &Fp,
    u: &Poly,
    sqrt_tab: &[u32],
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<Vec<u64>> {
    let d = u.deg();
    if d == 0 {
        return Some(Vec::new());
    }
    if d == 1 {
        return Some(vec![fp.neg(u.c[0], ops)]);
    }
    if d == 2 {
        let b = u.c[1];
        let c = u.c[0];
        let disc = fp.sub(fp.sqr(b, ops), fp.mul(4 % fp.p, c, ops), ops);
        let sq = sqrt_tab[disc as usize];
        if sq == u32::MAX || sq == 0 {
            return None;
        }
        let s = u64::from(sq);
        let nb = fp.neg(b, ops);
        return Some(vec![
            fp.mul(fp.add(nb, s, ops), fp.inv2, ops),
            fp.mul(fp.sub(nb, s, ops), fp.inv2, ops),
        ]);
    }
    let ctx = ModU4::new(*fp, u);
    let exp = (fp.p - 1) / 2;
    for _ in 0..64 {
        let shift = rng.gen_range_u64(fp.p);
        let h = ctx.pow_x_plus(shift, exp, ops);
        let mut hm1 = ctx.res_to_poly(&h);
        hm1.c[0] = fp.sub(hm1.c[0], 1, ops);
        if hm1.n == 0 && hm1.c[0] != 0 {
            hm1.n = 1;
        }
        hm1.trim();
        if hm1.is_zero() {
            continue;
        }
        let g = u.gcd_monic(&hm1, fp, ops);
        let dg = g.deg();
        if dg == 0 || dg == d {
            continue;
        }
        let q = u.div_exact(&g, fp, ops);
        let mut out = cz_roots_of(fp, &g, sqrt_tab, rng, ops)?;
        out.extend(cz_roots_of(fp, &q, sqrt_tab, rng, ops)?);
        return Some(out);
    }
    None
}

/// Frozen Round-1 Pellet + Frobenius + CZ complete-splitting baseline.
pub fn split_r1_pellet_cz(
    tables: &FieldTables,
    u: &Poly,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> SplitOutcome {
    let fp = &tables.fp;
    let d = u.deg();
    if d == 0 {
        return SplitOutcome::LinearRoots(Vec::new());
    }
    if d == 1 {
        return SplitOutcome::LinearRoots(vec![fp.neg(u.c[0], ops)]);
    }
    if d == 2 {
        return match split_monic_quadratic(tables, u.c[1], u.c[0], ops) {
            Some([r1, r2]) => {
                let mut v = vec![r1, r2];
                v.sort_unstable();
                SplitOutcome::LinearRoots(v)
            }
            None => SplitOutcome::Rejected {
                prefilter_rejected: true,
            },
        };
    }
    if disc_character(fp, u, &tables.chi, ops) != 1 {
        return SplitOutcome::Rejected {
            prefilter_rejected: true,
        };
    }
    let ctx = ModU4::new(*fp, u);
    let xp = ctx.pow_x_plus(0, fp.p, ops);
    if xp[..d] != ctx.base_x_plus(0, ops)[..d] {
        return SplitOutcome::Rejected {
            prefilter_rejected: false,
        };
    }
    match cz_roots_of(fp, u, &tables.sqrt, rng, ops) {
        Some(mut rs) => {
            rs.sort_unstable();
            SplitOutcome::LinearRoots(rs)
        }
        None => SplitOutcome::Rejected {
            prefilter_rejected: false,
        },
    }
}

#[inline]
pub fn cubic_discriminant(fp: &Fp, e2: u64, e1: u64, e0: u64, ops: &mut OpCounter) -> u64 {
    let e2_sq = fp.sqr(e2, ops);
    let e1_sq = fp.sqr(e1, ops);
    let e0_sq = fp.sqr(e0, ops);
    let t1 = fp.mul(e2_sq, e1_sq, ops);
    let four_e1_cu = fp.dbl(fp.dbl(fp.mul(e1_sq, e1, ops), ops), ops);
    let four_e2_cu_e0 = fp.dbl(fp.dbl(fp.mul(fp.mul(e2_sq, e2, ops), e0, ops), ops), ops);
    let s3 = fp.add(fp.dbl(e0_sq, ops), e0_sq, ops);
    let s9 = fp.add(fp.dbl(s3, ops), s3, ops);
    let s27 = fp.add(fp.dbl(s9, ops), s9, ops);
    let p120 = fp.mul(fp.mul(e2, e1, ops), e0, ops);
    let p3 = fp.add(fp.dbl(p120, ops), p120, ops);
    let p9 = fp.add(fp.dbl(p3, ops), p3, ops);
    let p18 = fp.dbl(p9, ops);
    let mut d = fp.sub(t1, four_e1_cu, ops);
    d = fp.sub(d, four_e2_cu_e0, ops);
    d = fp.sub(d, s27, ops);
    fp.add(d, p18, ops)
}

pub fn solve_square_disc_cubic_zero_cz(
    tables: &FieldTables,
    e2: u64,
    e1: u64,
    e0: u64,
    disc_e: u64,
    ops: &mut OpCounter,
) -> Option<[u64; 3]> {
    let fp = &tables.fp;
    let shift3 = fp.mul(e2, fp.inv3, ops);
    let p_e = fp.sub(e1, fp.mul(fp.sqr(e2, ops), fp.inv3, ops), ops);
    let s3_cu = fp.mul(fp.sqr(shift3, ops), shift3, ops);
    let q_e = fp.add(
        fp.sub(e0, fp.mul(e1, shift3, ops), ops),
        fp.dbl(s3_cu, ops),
        ops,
    );

    if let Some(cdata) = tables.cbrt_fp {
        if p_e == 0 {
            let z0 = tables.cbrt_in_fp(fp.neg(q_e, ops), ops)?;
            let z1 = fp.mul(z0, cdata.omega, ops);
            let z2 = fp.mul(z0, cdata.omega2, ops);
            return Some([
                fp.sub(z0, shift3, ops),
                fp.sub(z1, shift3, ops),
                fp.sub(z2, shift3, ops),
            ]);
        }
        let sd = u64::from(tables.sqrt[disc_e as usize]);
        let rad = fp.mul(sd, cdata.inv_3_sqrt_neg3, ops);
        let nq = fp.neg(q_e, ops);
        let mut alpha3 = fp.mul(fp.add(nq, rad, ops), fp.inv2, ops);
        if alpha3 == 0 {
            alpha3 = fp.mul(fp.sub(nq, rad, ops), fp.inv2, ops);
        }
        let alpha = tables.cbrt_in_fp(alpha3, ops)?;
        let inv_3a = fp.inv(fp.add(fp.dbl(alpha, ops), alpha, ops), ops);
        let beta = fp.mul(fp.neg(p_e, ops), inv_3a, ops);
        let z0 = fp.add(alpha, beta, ops);
        let z1 = fp.add(
            fp.mul(cdata.omega, alpha, ops),
            fp.mul(cdata.omega2, beta, ops),
            ops,
        );
        let z2 = fp.add(
            fp.mul(cdata.omega2, alpha, ops),
            fp.mul(cdata.omega, beta, ops),
            ops,
        );
        Some([
            fp.sub(z0, shift3, ops),
            fp.sub(z1, shift3, ops),
            fp.sub(z2, shift3, ops),
        ])
    } else {
        let tdata = tables.cbrt_torus.expect("torus data exists");
        let pp = fp.add(fp.dbl(p_e, ops), p_e, ops);
        let pp_cu = fp.mul(fp.sqr(pp, ops), pp, ops);
        let inv_pp_cu = fp.inv(pp_cu, ops);
        let d3 = fp.add(fp.dbl(disc_e, ops), disc_e, ops);
        let d9 = fp.add(fp.dbl(d3, ops), d3, ops);
        let d27 = fp.add(fp.dbl(d9, ops), d9, ops);
        let t_luc = fp.add(2, fp.mul(d27, inv_pp_cu, ops), ops);
        if tables.lucas_v(t_luc, tdata.m, ops) != 2 {
            return None;
        }
        if let Some(e_inv3) = tdata.lucas_inv3 {
            let ve = tables.lucas_v(t_luc, e_inv3, ops);
            let s2 = fp.mul(fp.neg(pp, ops), fp.add(ve, 2, ops), ops);
            let r = u64::from(tables.sqrt[s2 as usize]);
            let cand = fp.mul(r, fp.inv3, ops);
            let eval_z = |z: u64, ops: &mut OpCounter| -> u64 {
                let z3 = fp.mul(fp.sqr(z, ops), z, ops);
                fp.add(fp.add(z3, fp.mul(p_e, z, ops), ops), q_e, ops)
            };
            let z0 = if eval_z(cand, ops) == 0 {
                cand
            } else {
                fp.neg(cand, ops)
            };
            let w1 = fp.sub(z0, shift3, ops);
            let bq = fp.add(e2, w1, ops);
            let cq = fp.add(e1, fp.mul(w1, bq, ops), ops);
            let [w2, w3] = split_monic_quadratic(tables, bq, cq, ops)?;
            Some([w1, w2, w3])
        } else {
            let sd = u64::from(tables.sqrt[disc_e as usize]);
            let inv18 = fp.mul(fp.sqr(fp.inv3, ops), fp.inv2, ops);
            let re_z = fp.mul(fp.neg(q_e, ops), fp.inv2, ops);
            let im_z = fp.mul(sd, inv18, ops);
            let z0_tor = (re_z, im_z);
            let g0 = fp.mul(fp.neg(p_e, ops), fp.inv3, ops);
            let c9 = 9 % fp.p;
            let c729 = fp.mul(fp.sqr(c9, ops), c9, ops);
            let inv_g0_cu = fp.neg(fp.mul(c729, inv_pp_cu, ops), ops);
            let conj_sq = torus_sqr(fp, (re_z, fp.neg(im_z, ops)), ops);
            let u_norm1 = (
                fp.mul(conj_sq.0, inv_g0_cu, ops),
                fp.mul(conj_sq.1, inv_g0_cu, ops),
            );
            let xi = tables.cbrt_in_torus(u_norm1, ops)?;
            let inv_g0 = fp.mul(fp.sqr(g0, ops), inv_g0_cu, ops);
            let prod = torus_mul(fp, z0_tor, xi, ops);
            let alpha_tor = (fp.mul(prod.0, inv_g0, ops), fp.mul(prod.1, inv_g0, ops));
            let alpha_w1 = torus_mul(fp, alpha_tor, tdata.omega, ops);
            let omega2 = torus_sqr(fp, tdata.omega, ops);
            let alpha_w2 = torus_mul(fp, alpha_tor, omega2, ops);
            Some([
                fp.sub(fp.dbl(alpha_tor.0, ops), shift3, ops),
                fp.sub(fp.dbl(alpha_w1.0, ops), shift3, ops),
                fp.sub(fp.dbl(alpha_w2.0, ops), shift3, ops),
            ])
        }
    }
}

/// Extract ALL distinct `F_p`-rational roots of a non-zero polynomial `poly` of degree `<= 3`
/// deterministically (ZERO Cantor-Zassenhaus randomness!), handling `(1,1,1)`, `(1,2)`, `(3)`,
/// and repeated-root (`disc == 0`) cases for Lead R3-L3 Node-Pencil Cubic Fibration.
pub fn all_distinct_fp_roots_deg_le3(
    tables: &FieldTables,
    poly: &Poly,
    ops: &mut OpCounter,
) -> Vec<u64> {
    assert!(!poly.is_zero() && poly.deg() <= 3);
    let fp = &tables.fp;
    let m = poly.make_monic(fp, ops);
    match m.deg() {
        0 => Vec::new(),
        1 => vec![fp.neg(m.c[0], ops)],
        2 => {
            let b = m.c[1];
            let c = m.c[0];
            let four_c = fp.dbl(fp.dbl(c, ops), ops);
            let disc = fp.sub(fp.sqr(b, ops), four_c, ops);
            match tables.chi[disc as usize] {
                1 => {
                    let s = u64::from(tables.sqrt[disc as usize]);
                    let nb = fp.neg(b, ops);
                    let mut out = vec![
                        fp.mul(fp.add(nb, s, ops), fp.inv2, ops),
                        fp.mul(fp.sub(nb, s, ops), fp.inv2, ops),
                    ];
                    out.sort_unstable();
                    out.dedup();
                    out
                }
                0 => vec![fp.mul(fp.neg(b, ops), fp.inv2, ops)],
                _ => Vec::new(),
            }
        }
        3 => {
            let (e0, e1, e2) = (m.c[0], m.c[1], m.c[2]);
            let disc = cubic_discriminant(fp, e2, e1, e0, ops);
            match tables.chi[disc as usize] {
                1 => {
                    if let Some(mut r3) =
                        solve_square_disc_cubic_zero_cz(tables, e2, e1, e0, disc, ops)
                    {
                        r3.sort_unstable();
                        let mut v = r3.to_vec();
                        v.dedup();
                        v
                    } else {
                        Vec::new()
                    }
                }
                -1 => {
                    // Cycle type (1, 2): unique F_p root extracted deterministically via gcd(u^p - u, m(u))!
                    let ctx = ModU4::new(*fp, &m);
                    let up = ctx.pow_x_plus(0, fp.p, ops);
                    let mut h_minus_u = ctx.res_to_poly(&up);
                    if h_minus_u.n < 2 {
                        h_minus_u.n = 2;
                    }
                    h_minus_u.c[1] = fp.sub(h_minus_u.c[1], 1, ops);
                    h_minus_u.trim();
                    let g = m.gcd_monic(&h_minus_u, fp, ops);
                    if g.deg() == 1 {
                        vec![fp.neg(g.c[0], ops)]
                    } else {
                        Vec::new()
                    }
                }
                _ => {
                    // Repeated root (disc == 0): over F_p (p > 5), all roots of a repeated-root cubic lie in F_p!
                    let dm = m.deriv(fp, ops);
                    let g = m.gcd_monic(&dm, fp, ops);
                    let q = m.div_exact(&g, fp, ops);
                    let mut out = all_distinct_fp_roots_deg_le3(tables, &g, ops);
                    out.extend(all_distinct_fp_roots_deg_le3(tables, &q, ops));
                    out.sort_unstable();
                    out.dedup();
                    out
                }
            }
        }
        _ => unreachable!(),
    }
}

/// Deterministic Euler-Ferrari Zero-CZ complete-splitting oracle for monic `u(x)` (`deg u <= 4`).
pub fn split_ferrari_zero_cz(tables: &FieldTables, u: &Poly, ops: &mut OpCounter) -> SplitOutcome {
    let fp = &tables.fp;
    match u.deg() {
        0 => SplitOutcome::LinearRoots(Vec::new()),
        1 => SplitOutcome::LinearRoots(vec![fp.neg(u.c[0], ops)]),
        2 => match split_monic_quadratic(tables, u.c[1], u.c[0], ops) {
            Some([r1, r2]) => {
                let mut v = vec![r1, r2];
                v.sort_unstable();
                SplitOutcome::LinearRoots(v)
            }
            None => SplitOutcome::Rejected {
                prefilter_rejected: true,
            },
        },
        3 => {
            let (e0, e1, e2) = (u.c[0], u.c[1], u.c[2]);
            let disc = cubic_discriminant(fp, e2, e1, e0, ops);
            if tables.chi[disc as usize] != 1 {
                return SplitOutcome::Rejected {
                    prefilter_rejected: true,
                };
            }
            match solve_square_disc_cubic_zero_cz(tables, e2, e1, e0, disc, ops) {
                Some([r1, r2, r3]) => {
                    let mut v = vec![r1, r2, r3];
                    v.sort_unstable();
                    SplitOutcome::LinearRoots(v)
                }
                None => SplitOutcome::Rejected {
                    prefilter_rejected: false,
                },
            }
        }
        4 => {
            let (c0, c1, c2, c3) = (u.c[0], u.c[1], u.c[2], u.c[3]);
            let alpha = fp.mul(c3, fp.inv4, ops);
            let a2 = fp.sqr(alpha, ops);
            let a3 = fp.mul(a2, alpha, ops);
            let a4 = fp.sqr(a2, ops);
            let two_a2 = fp.dbl(a2, ops);
            let six_a2 = fp.add(fp.dbl(two_a2, ops), two_a2, ops);
            let cap_p = fp.sub(c2, six_a2, ops);
            let eight_a3 = fp.dbl(fp.dbl(fp.dbl(a3, ops), ops), ops);
            let two_c2_a = fp.dbl(fp.mul(c2, alpha, ops), ops);
            let cap_q = fp.add(fp.sub(eight_a3, two_c2_a, ops), c1, ops);
            let three_a4 = fp.add(fp.dbl(a4, ops), a4, ops);
            let cap_r = fp.add(
                fp.sub(
                    fp.sub(fp.mul(c2, a2, ops), three_a4, ops),
                    fp.mul(c1, alpha, ops),
                    ops,
                ),
                c0,
                ops,
            );

            if cap_q == 0 {
                if cap_r == 0 {
                    return SplitOutcome::Rejected {
                        prefilter_rejected: true,
                    };
                }
                let Some([z1, z2]) = split_monic_quadratic(tables, cap_p, cap_r, ops) else {
                    return SplitOutcome::Rejected {
                        prefilter_rejected: true,
                    };
                };
                if tables.chi[z1 as usize] != 1 || tables.chi[z2 as usize] != 1 {
                    return SplitOutcome::Rejected {
                        prefilter_rejected: false,
                    };
                }
                let s1 = u64::from(tables.sqrt[z1 as usize]);
                let s2 = u64::from(tables.sqrt[z2 as usize]);
                let mut roots = vec![
                    fp.sub(s1, alpha, ops),
                    fp.sub(fp.neg(s1, ops), alpha, ops),
                    fp.sub(s2, alpha, ops),
                    fp.sub(fp.neg(s2, ops), alpha, ops),
                ];
                roots.sort_unstable();
                return SplitOutcome::LinearRoots(roots);
            }

            let e2 = fp.dbl(cap_p, ops);
            let e1 = fp.sub(fp.sqr(cap_p, ops), fp.dbl(fp.dbl(cap_r, ops), ops), ops);
            let e0 = fp.neg(fp.sqr(cap_q, ops), ops);
            let disc_e = cubic_discriminant(fp, e2, e1, e0, ops);
            if tables.chi[disc_e as usize] != 1 {
                return SplitOutcome::Rejected {
                    prefilter_rejected: true,
                };
            }
            let Some([w1, w2, w3]) =
                solve_square_disc_cubic_zero_cz(tables, e2, e1, e0, disc_e, ops)
            else {
                return SplitOutcome::Rejected {
                    prefilter_rejected: false,
                };
            };
            if tables.chi[w1 as usize] != 1
                || tables.chi[w2 as usize] != 1
                || tables.chi[w3 as usize] != 1
            {
                return SplitOutcome::Rejected {
                    prefilter_rejected: false,
                };
            }
            let s1 = u64::from(tables.sqrt[w1 as usize]);
            let s2 = u64::from(tables.sqrt[w2 as usize]);
            let mut s3 = u64::from(tables.sqrt[w3 as usize]);
            if fp.mul(fp.mul(s1, s2, ops), s3, ops) != fp.neg(cap_q, ops) {
                s3 = fp.neg(s3, ops);
            }
            let sp = fp.add(s2, s3, ops);
            let sm = fp.sub(s2, s3, ops);
            let y1 = fp.mul(fp.add(s1, sp, ops), fp.inv2, ops);
            let y2 = fp.mul(fp.sub(s1, sp, ops), fp.inv2, ops);
            let y3 = fp.mul(fp.sub(sm, s1, ops), fp.inv2, ops);
            let y4 = fp.neg(fp.add(y1, fp.add(y2, y3, ops), ops), ops);
            let mut roots = vec![
                fp.sub(y1, alpha, ops),
                fp.sub(y2, alpha, ops),
                fp.sub(y3, alpha, ops),
                fp.sub(y4, alpha, ops),
            ];
            roots.sort_unstable();
            SplitOutcome::LinearRoots(roots)
        }
        _ => SplitOutcome::Rejected {
            prefilter_rejected: false,
        },
    }
}

/// Canonicalize an irreducible quadratic `[x^2 + q1 x + q0, v(x) mod q]` (`chi(q1^2 - 4 q0) == -1`)
/// into `(quad_v_can, sign in {-1, 0, +1})`.
pub fn canonicalize_irreducible_quad_divisor(
    tables: &FieldTables,
    q0: u64,
    q1: u64,
    v: &Poly,
    ops: &mut OpCounter,
) -> Option<([u64; 2], i8)> {
    let fp = &tables.fp;
    let four_q0 = fp.dbl(fp.dbl(q0, ops), ops);
    let disc_q = fp.sub(fp.sqr(q1, ops), four_q0, ops);
    if tables.chi[disc_q as usize] != -1 {
        return None;
    }
    let q_poly = Poly::from_slice(&[q0, q1, 1]);
    let v_rem = v.rem(&q_poly, fp, ops);
    let v0 = v_rem.c[0];
    let v1 = v_rem.c[1];
    let half = (fp.p - 1) / 2;
    let res = if v0 == 0 && v1 == 0 {
        ([0, 0], 0i8)
    } else if v1 != 0 {
        if v1 <= half {
            ([v0, v1], 1i8)
        } else {
            ([fp.neg(v0, ops), fp.neg(v1, ops)], -1i8)
        }
    } else if v0 <= half {
        ([v0, 0], 1i8)
    } else {
        ([fp.neg(v0, ops), 0], -1i8)
    };
    Some(res)
}

/// Frozen Round-1/Round-2 Euler-Ferrari + `(1,1,2)` `Quad-1LP` splitter.
pub fn split_ferrari_and_quad1lp(
    tables: &FieldTables,
    u: &Poly,
    v: &Poly,
    ops: &mut OpCounter,
) -> SplitOutcome {
    if u.deg() < 4 {
        return split_ferrari_zero_cz(tables, u, ops);
    }
    let fp = &tables.fp;
    let (c2, c3) = (u.c[2], u.c[3]);
    let ch = disc_character(fp, u, &tables.chi, ops);
    match ch {
        0 => SplitOutcome::Rejected {
            prefilter_rejected: true,
        },
        1 => split_ferrari_zero_cz(tables, u, ops),
        _ => {
            let ctx = ModU4::new(*fp, u);
            let xp = ctx.pow_x_plus(0, fp.p, ops);
            let mut h_minus_x = ctx.res_to_poly(&xp);
            if h_minus_x.n < 2 {
                h_minus_x.n = 2;
            }
            h_minus_x.c[1] = fp.sub(h_minus_x.c[1], 1, ops);
            h_minus_x.trim();
            if h_minus_x.is_zero() {
                return SplitOutcome::Rejected {
                    prefilter_rejected: false,
                };
            }
            let g1 = u.gcd_monic(&h_minus_x, fp, ops);
            if g1.deg() != 2 {
                return SplitOutcome::Rejected {
                    prefilter_rejected: false,
                };
            }
            let Some(mut lin_roots) = split_monic_quadratic(tables, g1.c[1], g1.c[0], ops) else {
                return SplitOutcome::Rejected {
                    prefilter_rejected: false,
                };
            };
            lin_roots.sort_unstable();
            let q1 = fp.sub(c3, g1.c[1], ops);
            let q0 = fp.sub(fp.sub(c2, g1.c[0], ops), fp.mul(g1.c[1], q1, ops), ops);
            let Some((quad_v_can, quad_sign)) =
                canonicalize_irreducible_quad_divisor(tables, q0, q1, v, ops)
            else {
                return SplitOutcome::Rejected {
                    prefilter_rejected: false,
                };
            };
            SplitOutcome::Quad1Lp {
                linear_roots: lin_roots,
                quad_u: [q0, q1],
                quad_v_can,
                quad_sign,
            }
        }
    }
}

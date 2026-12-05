//! Stack-allocated univariate polynomials over `F_p` with exact operation counting,
//! modular arithmetic modulo monic `u(x)` (`deg u <= 4`), Pellet-Stickelberger
//! discriminant character, and baseline Cantor-Zassenhaus root extraction.

use crate::field::{Fp, OpCounter, Rng64};

/// Polynomial capacity (`deg <= 23`, sufficient for all genus-4 Cantor and Cartier-Manin steps).
pub const POLY_CAP: usize = 24;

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

    pub fn from_slice(s: &[u64]) -> Self {
        assert!(s.len() <= POLY_CAP, "polynomial exceeds POLY_CAP");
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
        for i in 0..self.n {
            out.c[i] = fp.neg(self.c[i], ops);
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

    /// Polynomial squaring exploiting symmetry: `n` squarings and `n(n-1)/2` multiplications.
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

    /// Extended GCD `(g, s, t)` with `g` monic and `s * self + t * rhs == g`.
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

/// Residue ring `F_p[x] / (u(x))` for monic `u` of degree `1 <= d <= 4`.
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

    /// Multiply residue `a` by `(x + shift)` modulo `u`.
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

    /// `(x + shift)^exp mod u`, `exp >= 1`.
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
}

/// Pellet-Stickelberger discriminant character `chi(disc u)` by pseudo-remainder chain
/// (baseline prefilter from `genus_ladder.rs`: zero inversions, exact operations counted).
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

/// Baseline Frobenius complete-splitting test: `u | (x^p - x)`.
pub fn splits_completely_frobenius(fp: &Fp, u: &Poly, ops: &mut OpCounter) -> bool {
    let d = u.deg();
    if d <= 1 {
        return true;
    }
    let ctx = ModU4::new(*fp, u);
    let xp = ctx.pow_x_plus(0, fp.p, ops);
    let x = ctx.base_x_plus(0, ops);
    xp[..d] == x[..d]
}

/// Baseline randomized Cantor-Zassenhaus root extraction for a monic squarefree `u` (`deg <= 4`)
/// known to split completely over `F_p`.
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
        // Quadratic formula for fair recursion termination on degree-2 factors:
        let b = u.c[1];
        let c = u.c[0];
        let disc = fp.sub(fp.sqr(b, ops), fp.mul(4 % fp.p, c, ops), ops);
        let sq = sqrt_tab[disc as usize];
        if sq == u32::MAX || sq == 0 {
            return None;
        }
        let s = u64::from(sq);
        let nb = fp.neg(b, ops);
        let r1 = fp.mul(fp.add(nb, s, ops), fp.inv2, ops);
        let r2 = fp.mul(fp.sub(nb, s, ops), fp.inv2, ops);
        return Some(vec![r1, r2]);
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
        out.extend(cz_roots_of(&fp.clone(), &q, sqrt_tab, rng, ops)?);
        return Some(out);
    }
    None
}

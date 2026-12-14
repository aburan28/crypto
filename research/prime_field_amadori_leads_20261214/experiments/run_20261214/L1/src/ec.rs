use std::ops::AddAssign;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pt {
    O,
    A(u64, u64),
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    pub field_add: u64,
    pub field_mul: u64,
    pub field_sqr: u64,
    pub field_inv: u64,
    pub group_add: u64,
    pub group_dbl: u64,
    pub scalar_ops: u64,
    pub legendre: u64,
    pub sqrt: u64,
    pub quad_solves: u64,
    pub nonrational_disc: u64,
    pub hash_probes: u64,
    pub s3_evals: u64,
    pub sign_checks: u64,
    pub scan_pairs: u64,
}

impl AddAssign<&Counts> for Counts {
    fn add_assign(&mut self, o: &Counts) {
        self.field_add += o.field_add;
        self.field_mul += o.field_mul;
        self.field_sqr += o.field_sqr;
        self.field_inv += o.field_inv;
        self.group_add += o.group_add;
        self.group_dbl += o.group_dbl;
        self.scalar_ops += o.scalar_ops;
        self.legendre += o.legendre;
        self.sqrt += o.sqrt;
        self.quad_solves += o.quad_solves;
        self.nonrational_disc += o.nonrational_disc;
        self.hash_probes += o.hash_probes;
        self.s3_evals += o.s3_evals;
        self.sign_checks += o.sign_checks;
        self.scan_pairs += o.scan_pairs;
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
}

pub enum QuadSol {
    Roots(Vec<u64>),
    Zero,
    NoRoot,
}

pub struct Ctx {
    pub cv: Curve,
    pub c: Counts,
}

pub fn pow_raw(mut b: u64, mut e: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    b %= m;
    while e > 0 {
        if e & 1 == 1 {
            acc = ((acc as u128 * b as u128) % m as u128) as u64;
        }
        b = ((b as u128 * b as u128) % m as u128) as u64;
        e >>= 1;
    }
    acc
}

pub fn legendre_raw(x: u64, p: u64) -> i8 {
    let x = x % p;
    if x == 0 {
        0
    } else if pow_raw(x, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2u64;
    while d * d <= n {
        if n % d == 0 {
            return false;
        }
        d += 1;
    }
    true
}

impl Ctx {
    pub fn new(cv: Curve) -> Ctx {
        Ctx { cv, c: Counts::default() }
    }

    pub fn fadd(&mut self, x: u64, y: u64) -> u64 {
        self.c.field_add += 1;
        let s = x + y;
        if s >= self.cv.p {
            s - self.cv.p
        } else {
            s
        }
    }

    pub fn fsub(&mut self, x: u64, y: u64) -> u64 {
        self.c.field_add += 1;
        if x >= y {
            x - y
        } else {
            x + self.cv.p - y
        }
    }

    pub fn fneg(&mut self, x: u64) -> u64 {
        self.c.field_add += 1;
        if x == 0 {
            0
        } else {
            self.cv.p - x
        }
    }

    pub fn fmul(&mut self, x: u64, y: u64) -> u64 {
        self.c.field_mul += 1;
        ((x as u128 * y as u128) % self.cv.p as u128) as u64
    }

    pub fn fsqr(&mut self, x: u64) -> u64 {
        self.c.field_sqr += 1;
        ((x as u128 * x as u128) % self.cv.p as u128) as u64
    }

    pub fn finv(&mut self, x: u64) -> u64 {
        self.c.field_inv += 1;
        pow_raw(x, self.cv.p - 2, self.cv.p)
    }

    fn pow(&mut self, base: u64, e: u64) -> u64 {
        let mut acc = 1u64;
        let bits = 64 - e.leading_zeros();
        for i in (0..bits).rev() {
            acc = self.fsqr(acc);
            if (e >> i) & 1 == 1 {
                acc = self.fmul(acc, base);
            }
        }
        acc
    }

    pub fn legendre(&mut self, x: u64) -> i8 {
        self.c.legendre += 1;
        let p = self.cv.p;
        let x = x % p;
        if x == 0 {
            return 0;
        }
        if self.pow(x, (p - 1) / 2) == 1 {
            1
        } else {
            -1
        }
    }

    pub fn sqrt(&mut self, n: u64) -> Option<u64> {
        self.c.sqrt += 1;
        let p = self.cv.p;
        let n = n % p;
        if n == 0 {
            return Some(0);
        }
        if self.legendre(n) != 1 {
            return None;
        }
        if p % 4 == 3 {
            return Some(self.pow(n, (p + 1) / 4));
        }
        let mut q = p - 1;
        let mut s = 0u32;
        while q % 2 == 0 {
            q /= 2;
            s += 1;
        }
        let mut z = 2u64;
        while self.legendre(z) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(n, q);
        let mut root = self.pow(n, (q + 1) / 2);
        loop {
            if t == 1 {
                return Some(root);
            }
            let mut i = 0u32;
            let mut tt = t;
            while tt != 1 {
                tt = self.fsqr(tt);
                i += 1;
                if i == m {
                    return None;
                }
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.fsqr(b);
            }
            m = i;
            c = self.fsqr(b);
            t = self.fmul(t, c);
            root = self.fmul(root, b);
        }
    }

    pub fn on_curve(&self, pt: Pt) -> bool {
        match pt {
            Pt::O => true,
            Pt::A(x, y) => {
                let p = self.cv.p as u128;
                let (x, y) = (x as u128, y as u128);
                let a = self.cv.a as u128;
                let b = self.cv.b as u128;
                (y * y) % p == (x * x % p * x % p + a * x % p + b) % p
            }
        }
    }

    pub fn neg(&mut self, pt: Pt) -> Pt {
        match pt {
            Pt::O => Pt::O,
            Pt::A(x, y) => Pt::A(x, self.fneg(y)),
        }
    }

    pub fn add(&mut self, p1: Pt, p2: Pt) -> Pt {
        match (p1, p2) {
            (Pt::O, q) => q,
            (pp, Pt::O) => pp,
            (Pt::A(x1, y1), Pt::A(x2, y2)) => {
                if x1 == x2 {
                    let s = self.fadd(y1, y2);
                    if s == 0 {
                        return Pt::O;
                    }
                    return self.dbl(p1);
                }
                let num = self.fsub(y2, y1);
                let den = self.fsub(x2, x1);
                let inv = self.finv(den);
                let lam = self.fmul(num, inv);
                let l2 = self.fsqr(lam);
                let t = self.fsub(l2, x1);
                let x3 = self.fsub(t, x2);
                let d = self.fsub(x1, x3);
                let m = self.fmul(lam, d);
                let y3 = self.fsub(m, y1);
                self.c.group_add += 1;
                Pt::A(x3, y3)
            }
        }
    }

    pub fn dbl(&mut self, pt: Pt) -> Pt {
        match pt {
            Pt::O => Pt::O,
            Pt::A(x, y) => {
                if y == 0 {
                    return Pt::O;
                }
                let a = self.cv.a;
                let xx = self.fsqr(x);
                let t = self.fadd(xx, xx);
                let t3 = self.fadd(t, xx);
                let num = self.fadd(t3, a);
                let den = self.fadd(y, y);
                let inv = self.finv(den);
                let lam = self.fmul(num, inv);
                let l2 = self.fsqr(lam);
                let x2 = self.fadd(x, x);
                let x3 = self.fsub(l2, x2);
                let d = self.fsub(x, x3);
                let m = self.fmul(lam, d);
                let y3 = self.fsub(m, y);
                self.c.group_dbl += 1;
                Pt::A(x3, y3)
            }
        }
    }

    pub fn smul(&mut self, pt: Pt, k: u64) -> Pt {
        let mut acc = Pt::O;
        for i in (0..64).rev() {
            if acc != Pt::O {
                acc = self.dbl(acc);
            }
            if (k >> i) & 1 == 1 {
                acc = self.add(acc, pt);
            }
        }
        acc
    }

    pub fn radd(&mut self, a: u64, b: u64) -> u64 {
        self.c.scalar_ops += 1;
        let s = a + b;
        if s >= self.cv.r {
            s - self.cv.r
        } else {
            s
        }
    }

    pub fn rneg(&mut self, a: u64) -> u64 {
        self.c.scalar_ops += 1;
        if a == 0 {
            0
        } else {
            self.cv.r - a
        }
    }

    pub fn rmul(&mut self, a: u64, b: u64) -> u64 {
        self.c.scalar_ops += 1;
        ((a as u128 * b as u128) % self.cv.r as u128) as u64
    }

    pub fn rinv(&mut self, a: u64) -> Option<u64> {
        self.c.scalar_ops += 1;
        let r = self.cv.r as i128;
        let (mut old_r, mut rr) = (a as i128 % r, r);
        let (mut old_s, mut s) = (1i128, 0i128);
        while rr != 0 {
            let q = old_r / rr;
            let nr = old_r - q * rr;
            old_r = rr;
            rr = nr;
            let ns = old_s - q * s;
            old_s = s;
            s = ns;
        }
        if old_r != 1 {
            return None;
        }
        Some(((old_s % r + r) % r) as u64)
    }

    pub fn solve_quad(&mut self, a2: u64, a1: u64, a0: u64) -> QuadSol {
        self.c.quad_solves += 1;
        if a2 == 0 {
            if a1 != 0 {
                let n = self.fneg(a0);
                let inv = self.finv(a1);
                let t = self.fmul(n, inv);
                return QuadSol::Roots(vec![t]);
            }
            return if a0 == 0 { QuadSol::Zero } else { QuadSol::NoRoot };
        }
        let t = self.fmul(a2, a0);
        let t2 = self.fadd(t, t);
        let t4 = self.fadd(t2, t2);
        let s1 = self.fsqr(a1);
        let disc = self.fsub(s1, t4);
        let twoa = self.fadd(a2, a2);
        let nb = self.fneg(a1);
        if disc == 0 {
            let inv = self.finv(twoa);
            let t = self.fmul(nb, inv);
            return QuadSol::Roots(vec![t]);
        }
        if self.legendre(disc) != 1 {
            self.c.nonrational_disc += 1;
            return QuadSol::NoRoot;
        }
        let s = self.sqrt(disc).expect("disc is a residue");
        let inv = self.finv(twoa);
        let r1p = self.fadd(nb, s);
        let r1 = self.fmul(r1p, inv);
        let r2p = self.fsub(nb, s);
        let r2 = self.fmul(r2p, inv);
        QuadSol::Roots(vec![r1, r2])
    }

    /// S3(x1,x2,x3) = (x1-x2)^2 x3^2 - 2[(x1+x2)(x1x2+a)+2b] x3 + (x1x2-a)^2 - 4b(x1+x2)
    pub fn s3(&mut self, x1: u64, x2: u64, x3: u64) -> u64 {
        self.c.s3_evals += 1;
        let a = self.cv.a;
        let b = self.cv.b;
        let d = self.fsub(x1, x2);
        let d2 = self.fsqr(d);
        let sm = self.fadd(x1, x2);
        let pr = self.fmul(x1, x2);
        let pa = self.fadd(pr, a);
        let m = self.fmul(sm, pa);
        let b2 = self.fadd(b, b);
        let k1 = self.fadd(m, b2);
        let k2 = self.fadd(k1, k1);
        let x3sq = self.fsqr(x3);
        let t1 = self.fmul(d2, x3sq);
        let t2 = self.fmul(k2, x3);
        let pm = self.fsub(pr, a);
        let pm2 = self.fsqr(pm);
        let b4 = self.fadd(b2, b2);
        let t4 = self.fmul(b4, sm);
        let u = self.fsub(t1, t2);
        let u = self.fadd(u, pm2);
        self.fsub(u, t4)
    }

    /// Coefficients (A2,A1,A0) with S3(c,t,Y) = A2 t^2 + A1 t + A0 in the unknown t = x2.
    pub fn anch_coeffs(&mut self, c: u64, y: u64) -> (u64, u64, u64) {
        let a = self.cv.a;
        let b = self.cv.b;
        let cc = self.fsqr(c);
        let yy = self.fsqr(y);
        let dyc = self.fsub(y, c);
        let a2 = self.fsqr(dyc);
        let t1 = self.fmul(c, yy);
        let t1 = self.fadd(t1, t1);
        let ca = self.fadd(cc, a);
        let t2 = self.fmul(y, ca);
        let t2 = self.fadd(t2, t2);
        let ac = self.fmul(a, c);
        let t3 = self.fadd(ac, ac);
        let b2 = self.fadd(b, b);
        let b4 = self.fadd(b2, b2);
        let s = self.fadd(t1, t2);
        let s = self.fadd(s, t3);
        let s = self.fadd(s, b4);
        let a1 = self.fneg(s);
        let u1 = self.fmul(cc, yy);
        let acb = self.fadd(ac, b2);
        let u2 = self.fmul(y, acb);
        let u2 = self.fadd(u2, u2);
        let asq = self.fsqr(a);
        let bc4 = self.fmul(b4, c);
        let a0 = self.fsub(u1, u2);
        let a0 = self.fadd(a0, asq);
        let a0 = self.fsub(a0, bc4);
        (a2, a1, a0)
    }

    /// Coefficients (a2,a1,a0) with S3(x1,x2,Y) = a2 Y^2 + a1 Y + a0 in the unknown Y = x3.
    pub fn std_coeffs(&mut self, x1: u64, x2: u64) -> (u64, u64, u64) {
        let a = self.cv.a;
        let b = self.cv.b;
        let d = self.fsub(x1, x2);
        let a2 = self.fsqr(d);
        let sm = self.fadd(x1, x2);
        let pr = self.fmul(x1, x2);
        let pa = self.fadd(pr, a);
        let m = self.fmul(sm, pa);
        let b2 = self.fadd(b, b);
        let k1 = self.fadd(m, b2);
        let k2 = self.fadd(k1, k1);
        let a1 = self.fneg(k2);
        let pm = self.fsub(pr, a);
        let pm2 = self.fsqr(pm);
        let b4 = self.fadd(b2, b2);
        let t4 = self.fmul(b4, sm);
        let a0 = self.fsub(pm2, t4);
        (a2, a1, a0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const T101: Curve = Curve { p: 101, a: 59, b: 6, r: 107 };

    #[test]
    fn anch_and_std_coeffs_match_s3() {
        let mut cx = Ctx::new(T101);
        for c in 0..101u64 {
            for t in (0..101u64).step_by(7) {
                let y = (c * 13 + t * 5 + 3) % 101;
                let s = cx.s3(c, t, y);
                let (a2, a1, a0) = cx.anch_coeffs(c, y);
                let t2 = cx.fsqr(t);
                let lhs = {
                    let x = cx.fmul(a2, t2);
                    let y1 = cx.fmul(a1, t);
                    let z = cx.fadd(x, y1);
                    cx.fadd(z, a0)
                };
                assert_eq!(lhs, s);
                let (b2, b1, b0) = cx.std_coeffs(c, t);
                let lhs2 = {
                    let yy = cx.fsqr(y);
                    let x = cx.fmul(b2, yy);
                    let y1 = cx.fmul(b1, y);
                    let z = cx.fadd(x, y1);
                    cx.fadd(z, b0)
                };
                assert_eq!(lhs2, s);
            }
        }
    }

    #[test]
    fn curve_group_order_small() {
        let mut cx = Ctx::new(T101);
        let g = Pt::A(78, 4);
        assert!(cx.on_curve(g));
        assert_eq!(cx.smul(g, 107), Pt::O);
        assert_ne!(cx.smul(g, 106), Pt::O);
    }

    #[test]
    fn sqrt_both_primes() {
        for &p in &[101u64, 211, 1009] {
            let cv = Curve { p, a: 1, b: 1, r: 1 };
            let mut cx = Ctx::new(cv);
            for n in 1..p {
                let leg = legendre_raw(n, p);
                match cx.sqrt(n) {
                    Some(s) => {
                        assert_eq!(leg, 1);
                        assert_eq!(s * s % p, n);
                    }
                    None => assert_eq!(leg, -1),
                }
            }
        }
    }
}

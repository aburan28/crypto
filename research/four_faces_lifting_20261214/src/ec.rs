//! Elliptic curve arithmetic for the lifting demo.
//!
//! `CurveFp`: short Weierstrass  y^2 = x^3 + a x + b  over F_p
//! (the slide's base curve E / F_257); points are affine, `Option`
//! encodes the point at infinity.
//!
//! `CurveQ`: general Weierstrass
//!     y^2 + a1 x y + a3 y = x^3 + a2 x^2 + a4 x + a6
//! over QQ with exact rational arithmetic (the lifted curves, which
//! may have a1, a3 != 0).
//!
//! Group laws (general Weierstrass, char != 2, 3):
//!   negation:   -(x, y) = (x, -y - a1 x - a3)
//!   addition (x1 != x2):  s = (y2-y1)/(x2-x1),  nu = y1 - s x1
//!     x3 = s^2 + a1 s - a2 - x1 - x2          (sum of the three roots of
//!     y3 = -(s x3 + nu) - a1 x3 - a3           the cubic cut by y = s x + nu)
//!   doubling:   s = (3x1^2 + 2a2 x1 + a4 - a1 y1) / (2y1 + a1 x1 + a3)

use num_bigint::BigInt;
use num_rational::BigRational as Rat;
use num_traits::{Signed, Zero};

/// Rational from an i64 (BigRational = Ratio<BigInt>; no From<i64>).
pub fn rat(i: i64) -> Rat {
    Rat::from(BigInt::from(i))
}

// ----------------------------------------------------------------------------
// F_p curves
// ----------------------------------------------------------------------------

pub struct CurveFp {
    pub p: i64,
    pub a: i64,
    pub b: i64,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct PtFp {
    pub x: i64,
    pub y: i64,
}

fn norm(a: i64, p: i64) -> i64 {
    ((a % p) + p) % p
}
fn madd(a: i64, b: i64, p: i64) -> i64 {
    norm(a + b, p)
}
fn msub(a: i64, b: i64, p: i64) -> i64 {
    norm(a - b, p)
}
fn mmul(a: i64, b: i64, p: i64) -> i64 {
    norm((a as i128 * b as i128 % p as i128) as i64, p)
}
fn mpow(base: i64, e: u64, p: i64) -> i64 {
    let mut r = 1i64;
    let mut bbase = norm(base, p);
    let mut e = e;
    while e > 0 {
        if e & 1 == 1 {
            r = mmul(r, bbase, p);
        }
        bbase = mmul(bbase, bbase, p);
        e >>= 1;
    }
    r
}
pub fn modinv(a: i64, p: i64) -> i64 {
    // extended Euclid; p prime, a != 0 mod p
    let a = norm(a, p);
    let mut old_r = a;
    let mut r = p;
    let mut old_s = 1i64;
    let mut s = 0i64;
    while r != 0 {
        let q = old_r / r;
        let t = old_r - q * r;
        old_r = r;
        r = t;
        let t2 = old_s - q * s;
        old_s = s;
        s = t2;
    }
    norm(old_s, p)
}

impl CurveFp {
    pub fn on_curve(&self, pt: &PtFp) -> bool {
        let p = self.p;
        let lhs = mmul(pt.y, pt.y, p);
        let rhs = madd(
            madd(mmul(mmul(pt.x, pt.x, p), pt.x, p), mmul(self.a, pt.x, p), p),
            self.b,
            p,
        );
        lhs == rhs
    }

    pub fn add(&self, p: &Option<PtFp>, q: &Option<PtFp>) -> Option<PtFp> {
        let (p, q) = (*p, *q); // Option<PtFp> is Copy
        match (p, q) {
            (None, _) => q,
            (_, None) => p,
            (Some(p), Some(q)) => {
                let s = self.p;
                if p.x == q.x {
                    if madd(p.y, q.y, s) == 0 {
                        return None; // p + (-p) = O
                    }
                    return self.dbl(p);
                }
                let lam = mmul(msub(q.y, p.y, s), modinv(msub(q.x, p.x, s), s), s);
                let x3 = msub(msub(mmul(lam, lam, s), p.x, s), q.x, s);
                let y3 = msub(mmul(lam, msub(p.x, x3, s), s), p.y, s);
                Some(PtFp { x: x3, y: y3 })
            }
        }
    }

    pub fn dbl(&self, pt: PtFp) -> Option<PtFp> {
        let s = self.p;
        let den = mmul(2, pt.y, s);
        if den == 0 {
            return None; // 2P = O
        }
        // short Weierstrass y^2 = x^3 + a x + b:  lambda = (3x^2 + a) / (2y)
        let num = madd(mmul(3, mmul(pt.x, pt.x, s), s), self.a, s);
        let lam = mmul(num, modinv(den, s), s);
        let x3 = msub(msub(mmul(lam, lam, s), pt.x, s), pt.x, s);
        let y3 = msub(mmul(lam, msub(pt.x, x3, s), s), pt.y, s);
        Some(PtFp { x: x3, y: y3 })
    }

    pub fn neg(&self, pt: PtFp) -> PtFp {
        PtFp { x: pt.x, y: msub(0, pt.y, self.p) }
    }

    pub fn smul(&self, k: i64, pt: &Option<PtFp>) -> Option<PtFp> {
        let mut acc = None;
        let mut cur = *pt;
        let mut k = k;
        if k < 0 {
            k = -k;
            cur = cur.map(|p| self.neg(p));
        }
        let mut kk = k as u64;
        while kk > 0 {
            if kk & 1 == 1 {
                acc = self.add(&acc, &cur);
            }
            cur = cur.and_then(|p| self.dbl(p));
            kk >>= 1;
        }
        acc
    }

    /// Number of points of E(F_p) (brute force; p is tiny here).
    pub fn count(&self) -> u64 {
        let p = self.p;
        let mut n = 1u64; // O
        for x in 0..p {
            let r = madd(
                madd(mmul(mmul(x, x, p), x, p), mmul(self.a, x, p), p),
                self.b,
                p,
            );
            if r == 0 {
                n += 1;
            } else if mpow(r, (p - 1) as u64 / 2, p) == 1 {
                n += 2;
            }
        }
        n
    }

    /// Order of a point (brute force up to the Hasse bound).
    pub fn order_of(&self, pt: PtFp) -> u64 {
        assert!(self.on_curve(&pt));
        let bound = (self.p as u64) + 2 * ((self.p as f64).sqrt() as u64) + 10;
        for k in 1..=bound {
            if self.smul(k as i64, &Some(pt)).is_none() {
                return k;
            }
        }
        panic!("point order exceeds Hasse bound");
    }

    /// Brute-force discrete log T = m*S (S of known order).
    pub fn dlog_bruteforce(&self, s: PtFp, t: PtFp) -> Option<u64> {
        let ord = self.order_of(s);
        (0..=ord).find(|&m| self.smul(m as i64, &Some(s)) == Some(t))
    }
}

// ----------------------------------------------------------------------------
// QQ curves (general Weierstrass)
// ----------------------------------------------------------------------------

pub struct CurveQ {
    pub a1: Rat,
    pub a2: Rat,
    pub a3: Rat,
    pub a4: Rat,
    pub a6: Rat,
}

impl CurveQ {
    pub fn short(a4: i64, a6: i64) -> Self {
        CurveQ {
            a1: Rat::zero(),
            a2: Rat::zero(),
            a3: Rat::zero(),
            a4: rat(a4),
            a6: rat(a6),
        }
    }

    pub fn on_curve(&self, pt: &PtQ) -> bool {
        let x = &pt.x;
        let y = &pt.y;
        y.clone() * y.clone() + &self.a1 * x.clone() * y.clone() + &self.a3 * y.clone()
            == x.clone() * x.clone() * x.clone() + &self.a2 * x.clone() * x.clone()
                + &self.a4 * x.clone() + &self.a6
    }

    pub fn neg_pt(&self, pt: &PtQ) -> PtQ {
        PtQ {
            x: pt.x.clone(),
            y: -&pt.y - &self.a1 * &pt.x - &self.a3,
        }
    }

    pub fn dbl(&self, pt: &PtQ) -> Option<PtQ> {
        let num = rat(3) * &pt.x * &pt.x + rat(2) * &self.a2 * &pt.x + &self.a4
            - &self.a1 * &pt.y;
        let den = rat(2) * &pt.y + &self.a1 * &pt.x + &self.a3;
        if den.is_zero() {
            return None; // 2P = O
        }
        let s = num / den;
        let nu = &pt.y - s.clone() * &pt.x;
        let x3 = s.clone() * s.clone() + &self.a1 * &s - &self.a2 - rat(2) * &pt.x;
        let y3 = -(s.clone() * x3.clone() + nu) - &self.a1 * x3.clone() - &self.a3;
        Some(PtQ { x: x3, y: y3 })
    }

    pub fn add(&self, p: &Option<PtQ>, q: &Option<PtQ>) -> Option<PtQ> {
        match (p, q) {
            (None, _) => q.clone(),
            (_, None) => p.clone(),
            (Some(p), Some(q)) => {
                if p.x == q.x {
                    let nq = self.neg_pt(q);
                    if p.y == nq.y {
                        return None; // p + (-p) = O
                    }
                    self.dbl(p)
                } else {
                    let s = (&q.y - &p.y) / (&q.x - &p.x);
                    let nu = &p.y - s.clone() * &p.x;
                    let x3 = s.clone() * s.clone() + &self.a1 * &s - &self.a2
                        - &p.x - &q.x;
                    let y3 = -(s.clone() * x3.clone() + nu) - &self.a1 * x3.clone()
                        - &self.a3;
                    Some(PtQ { x: x3, y: y3 })
                }
            }
        }
    }

    pub fn smul(&self, k: i64, pt: &Option<PtQ>) -> Option<PtQ> {
        let mut acc = None;
        let mut cur = pt.clone().map(|p| if k < 0 { self.neg_pt(&p) } else { p });
        let mut kk = k.unsigned_abs();
        while kk > 0 {
            if kk & 1 == 1 {
                acc = self.add(&acc, &cur);
            }
            cur = cur.and_then(|p| self.dbl(&p));
            kk >>= 1;
        }
        acc
    }
}

#[derive(Clone, PartialEq)]
pub struct PtQ {
    pub x: Rat,
    pub y: Rat,
}

impl std::fmt::Debug for PtQ {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "{}", self)
    }
}

impl std::fmt::Display for PtQ {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "({} : {} : 1)", self.x, self.y)
    }
}

/// Numerator/denominator bit lengths of a rational, for the bit-size story.
pub fn rat_bits(r: &Rat) -> (usize, usize) {
    let n: &BigInt = r.numer();
    let d: &BigInt = r.denom();
    (n.bits() as usize, d.bits() as usize)
}

/// Decimal digit count of |numerator| / |denominator|.
pub fn rat_digits(r: &Rat) -> (usize, usize) {
    let n = r.numer().abs().to_string();
    let d = r.denom().to_string();
    (n.len(), d.len())
}
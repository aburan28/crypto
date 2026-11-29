//! Affine short-Weierstrass arithmetic on y^2 = x^3 + a x + b with a counted
//! group-addition (GA) tally: every affine add or double of two affine points,
//! including its inversion, counts 1. Adding the point at infinity is free.

use crate::field::Fp;
use std::cell::Cell;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

thread_local! {
    static GA: Cell<u64> = const { Cell::new(0) };
}

/// Group additions performed so far on this thread.
pub fn ga_get() -> u64 {
    GA.with(|c| c.get())
}

#[inline]
fn ga_inc() {
    GA.with(|c| c.set(c.get() + 1));
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub f: Fp,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    /// E_K: y^2 = x^3 - 3x + 40 over F_(2^K - 1).
    pub fn e40(k: u32) -> Curve {
        let f = Fp::new(k);
        Curve { f, a: f.p - 3, b: 40 }
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let f = self.f;
        let x2 = f.sqr(x);
        f.add(f.add(f.mul(x2, x), f.mul(self.a, x)), self.b)
    }

    pub fn on_curve(&self, p: Point) -> bool {
        match p {
            Point::Inf => true,
            Point::Aff(x, y) => x < self.f.p && y < self.f.p && self.f.sqr(y) == self.rhs(x),
        }
    }

    /// Point with abscissa x and y <= (p-1)/2, if f(x) is a nonzero square.
    pub fn lift_x(&self, x: u64) -> Option<Point> {
        let v = self.rhs(x);
        if v == 0 {
            return None;
        }
        let y = self.f.sqrt(v)?;
        Some(Point::Aff(x, self.f.canon_y(y)))
    }

    pub fn neg(&self, p: Point) -> Point {
        match p {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, self.f.neg(y)),
        }
    }

    pub fn dbl(&self, p: Point) -> Point {
        match p {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                ga_inc();
                let f = self.f;
                if y == 0 {
                    return Point::Inf;
                }
                let num = f.add(f.mul(3, f.sqr(x)), self.a);
                let l = f.mul(num, f.inv(f.add(y, y)));
                let x3 = f.sub(f.sqr(l), f.add(x, x));
                let y3 = f.sub(f.mul(l, f.sub(x, x3)), y);
                Point::Aff(x3, y3)
            }
        }
    }

    pub fn add(&self, p: Point, q: Point) -> Point {
        match (p, q) {
            (Point::Inf, _) => q,
            (_, Point::Inf) => p,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.dbl(p);
                    }
                    ga_inc();
                    return Point::Inf;
                }
                ga_inc();
                let f = self.f;
                let l = f.mul(f.sub(y2, y1), f.inv(f.sub(x2, x1)));
                let x3 = f.sub(f.sub(f.sqr(l), x1), x2);
                let y3 = f.sub(f.mul(l, f.sub(x1, x3)), y1);
                Point::Aff(x3, y3)
            }
        }
    }

    #[cfg(test)]
    pub fn sub(&self, p: Point, q: Point) -> Point {
        self.add(p, self.neg(q))
    }

    /// Left-to-right double-and-add; charged by the additions it performs.
    pub fn mul(&self, p: Point, k: u64) -> Point {
        let mut acc = Point::Inf;
        if k == 0 {
            return acc;
        }
        let top = 63 - k.leading_zeros();
        for bit in (0..=top).rev() {
            acc = self.dbl(acc);
            if (k >> bit) & 1 == 1 {
                acc = self.add(acc, p);
            }
        }
        acc
    }

    /// Sum of signed points sum s_i * P_i.
    pub fn signed_sum(&self, terms: &[(Point, i8)]) -> Point {
        let mut acc = Point::Inf;
        for &(pt, s) in terms {
            let q = if s > 0 { pt } else { self.neg(pt) };
            acc = self.add(acc, q);
        }
        acc
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Xs64;

    fn rand_point(c: &Curve, r: &mut Xs64) -> Point {
        loop {
            if let Some(p) = c.lift_x(r.next() % c.f.p) {
                return p;
            }
        }
    }

    #[test]
    fn add_double_consistency() {
        for &k in &[17u32, 19, 31, 61] {
            let c = Curve::e40(k);
            let mut r = Xs64::new(5).unwrap();
            for _ in 0..50 {
                let p = rand_point(&c, &mut r);
                let q = rand_point(&c, &mut r);
                assert!(c.on_curve(p));
                assert_eq!(c.dbl(p), c.add(p, p));
                assert_eq!(c.mul(p, 2), c.add(p, p));
                let s = c.add(p, q);
                assert!(c.on_curve(s));
                assert_eq!(s, c.add(q, p));
                assert_eq!(c.add(p, c.neg(p)), Point::Inf);
                assert_eq!(c.sub(s, q), p);
                let a = r.next() >> 8;
                let b = r.next() >> 8;
                assert_eq!(c.mul(p, a + b), c.add(c.mul(p, a), c.mul(p, b)));
                assert_eq!(c.mul(c.mul(p, a & 0xffff), b & 0xffff), c.mul(p, (a & 0xffff) * (b & 0xffff)));
            }
        }
    }
}

//! Short Weierstrass curves y² = x³ + ax + b over F₁₇ and the affine group
//! law used by the zero test: P₃ = −(P₁+P₂) with sign choices consistent by
//! construction (the group law picks the collinear representative).

use crate::f17::{self as f, F};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Point {
    /// Point at infinity (group identity).
    O,
    /// Affine point (x, y) with y² = x³ + ax + b.
    Affine(F, F),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub a: F,
    pub b: F,
}

impl Curve {
    /// Builds a smooth short Weierstrass curve; panics on 4a³+27b² = 0.
    pub fn new(a: F, b: F) -> Self {
        let disc = f::add(
            f::mul(4, f::pow(a, 3)),
            f::mul(27, f::sqr(b)),
        );
        assert_ne!(disc, 0, "singular curve 4a^3+27b^2 = 0");
        Curve { a, b }
    }

    /// The curve polynomial u(x) = x³ + ax + b.
    pub fn u(&self, x: F) -> F {
        f::add(f::add(f::pow(x, 3), f::mul(self.a, x)), self.b)
    }

    pub fn on_curve(&self, p: Point) -> bool {
        match p {
            Point::O => true,
            Point::Affine(x, y) => f::sqr(y) == self.u(x),
        }
    }

    pub fn neg(&self, p: Point) -> Point {
        match p {
            Point::O => Point::O,
            Point::Affine(x, y) => Point::Affine(x, f::neg(y)),
        }
    }

    /// Affine addition with identity handling: O + q = q + O = q.
    /// `p + q = O` iff q = −p (for affine p, q).
    pub fn add(&self, p: Point, q: Point) -> Point {
        if p == Point::O {
            return q;
        }
        if q == Point::O {
            return p;
        }
        let (px, py) = affine(p);
        let (qx, qy) = affine(q);
        if px == qx {
            if f::add(py, qy) == 0 {
                return Point::O; // vertical line: p + (−p) = O
            }
            return self.dbl(Point::Affine(px, py));
        }
        let lam = f::mul(f::sub(qy, py), f::inv(f::sub(qx, px)));
        let x3 = f::sub(f::sub(f::sqr(lam), px), qx);
        let y3 = f::sub(f::mul(lam, f::sub(px, x3)), py);
        Point::Affine(x3, y3)
    }

    /// Point doubling; O doubles to O. 2-torsion doubles to O.
    pub fn dbl(&self, p: Point) -> Point {
        if p == Point::O {
            return Point::O;
        }
        let (x, y) = affine(p);
        if y == 0 {
            return Point::O;
        }
        let lam = f::mul(f::add(f::mul(3, f::sqr(x)), self.a), f::inv(f::mul(2, y)));
        let x3 = f::sub(f::sqr(lam), f::mul(2, x));
        let y3 = f::sub(f::mul(lam, f::sub(x, x3)), y);
        Point::Affine(x3, y3)
    }

    /// All affine F₁₇-points, in lexicographic (x, y) order.
    pub fn affine_points(&self) -> Vec<(F, F)> {
        let mut pts = Vec::new();
        for x in 0..f::P {
            for y in 0..f::P {
                if f::sqr(y) == self.u(x) {
                    pts.push((x, y));
                }
            }
        }
        pts
    }

    /// x-coordinates of the affine F₁₇-points that have a lift (u a QR).
    pub fn x_with_lift(&self) -> Vec<F> {
        let mut xs = Vec::new();
        for x in 0..f::P {
            if f::is_qr(self.u(x)) {
                xs.push(x);
            }
        }
        xs
    }
}

fn affine(p: Point) -> (F, F) {
    match p {
        Point::Affine(x, y) => (x, y),
        Point::O => panic!("Point::O passed to affine group-law helper"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pts(c: &Curve) -> Vec<Point> {
        let mut v: Vec<Point> = c.affine_points().into_iter().map(|(x, y)| Point::Affine(x, y)).collect();
        v.push(Point::O);
        v
    }

    #[test]
    fn group_law_on_instance_curves() {
        // The three frozen-study instances (seed 20261210 of the lane script).
        let curves = [Curve::new(10, 16), Curve::new(5, 14), Curve::new(12, 5)];
        for c in &curves {
            let v = pts(c);
            // closure + on-curve
            for p in &v {
                assert!(c.on_curve(*p));
                for q in &v {
                    let s = c.add(*p, *q);
                    assert!(c.on_curve(s), "closure failed");
                    assert_eq!(c.add(s, c.neg(*q)), *p, "inverse law failed");
                }
            }
            // commutativity + associativity spot checks
            for i in 0..v.len() {
                for j in 0..v.len() {
                    assert_eq!(c.add(v[i], v[j]), c.add(v[j], v[i]));
                    for k in 0..v.len().min(6) {
                        assert_eq!(
                            c.add(c.add(v[i], v[j]), v[k]),
                            c.add(v[i], c.add(v[j], v[k])),
                            "associativity failed"
                        );
                    }
                }
            }
            // doubling consistency
            for p in &v {
                assert_eq!(c.dbl(*p), c.add(*p, *p));
            }
        }
    }

    #[test]
    fn two_torsion_and_negation() {
        // Curve (10,16) has odd group order (13 points), hence no 2-torsion;
        // check the 2-torsion behaviour on a curve that has one (a=2, b=0:
        // x^3+2x = x(x^2+2) has roots 0 and the roots of x^2 = -2).
        for (a, b) in [(10u64, 16u64), (2, 0), (5, 14), (12, 5)] {
            let c = Curve::new(a, b);
            let v = pts(&c);
            let mut two_torsion = 0;
            for p in &v {
                if let Point::Affine(_, y) = p {
                    if *y == 0 {
                        two_torsion += 1;
                        assert_eq!(c.dbl(*p), Point::O);
                    }
                }
            }
            if two_torsion > 0 {
                assert_eq!(two_torsion % 2, 1, "odd number of 2-torsion points");
            }
            for p in &v {
                assert_eq!(c.add(*p, c.neg(*p)), Point::O);
                assert_eq!(c.add(*p, Point::O), *p);
                assert_eq!(c.add(Point::O, *p), *p);
            }
        }
    }

    #[test]
    fn singular_curve_rejected() {
        // 4a^3 + 27b^2 = 0 mod 17: a=2, b: 27b^2 = -32 => b^2 = -32*inv(27)
        // just probe a few (a,b) and require new() to panic or not.
        let mut panicked = 0;
        for a in 1..17u64 {
            for b in 1..17u64 {
                let r = std::panic::catch_unwind(|| Curve::new(a, b));
                if r.is_err() {
                    panicked += 1;
                }
            }
        }
        assert!(panicked > 0, "expected some singular (a,b) pairs");
    }

    #[test]
    fn add_matches_negation_convention() {
        // P3 = -(P1+P2) makes P1+P2+P3 = O by construction.
        let c = Curve::new(5, 14);
        let v = pts(&c);
        for p in &v {
            for q in &v {
                let s = c.add(*p, *q);
                assert_eq!(c.add(s, c.neg(s)), Point::O);
            }
        }
    }
}

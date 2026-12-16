//! An independent projection check. Factor only after constructing
//! the divisors. Add each closed point's full Frobenius orbit on E.
use crate::{carrier::*, elliptic::*, field::*, poly::*, residue::*};

// The input is a product of distinct degree-d factors over K.
// Traces of the F_p basis separate components by nondegeneracy of
// finite field trace and the Chinese remainder theorem.
fn separate(a: &Poly, d: usize, out: &mut Vec<Poly>) {
    if a.degree() == d {
        out.push(a.clone());
        return;
    }
    let x = poly(&[Z, O]);
    for j in 0..a.degree() {
        for i in 0..4 {
            let mut v = x.pow(j).scale(Field(P.pow(i)));
            let mut t = Poly::zero();
            for _ in 0..4 * d {
                t = t.add(&v);
                v = v.powmod(P, a);
            }
            if t.0.len() <= 1 {
                continue;
            }
            for c in (0..P).map(f) {
                let part = a.xgcd(&t.sub(&poly(&[c]))).0;
                if part.degree() > 0 && part != *a {
                    separate(&part, d, out);
                    separate(&a.exact(&part), d, out);
                    return;
                }
            }
        }
    }
    panic!("no separating trace")
}
pub fn factors(a: &Poly) -> Vec<Poly> {
    assert!(a.squarefree() && a.lead() == O);
    let x = poly(&[Z, O]);
    let mut z = x.clone();
    let mut left = a.clone();
    let mut parts = vec![];
    for d in 1..=a.degree() {
        z = z.powmod(SIZE, a);
        let piece = left.xgcd(&z.sub(&x)).0;
        if piece.degree() != 0 {
            separate(&piece, d, &mut parts);
            left = left.exact(&piece);
        }
        if left == Poly::one() {
            break;
        }
    }
    assert_eq!(parts.iter().fold(Poly::one(), |p, t| p.mul(t)), *a);
    // Verify each orbit has exactly the declared degree.
    for g in &parts {
        let v = x.rem(g);
        let mut u = v.clone();
        for i in 1..=g.degree() {
            u = u.powmod(SIZE, g);
            assert_eq!(u == v, i == g.degree());
        }
    }
    parts
}

type RP = Option<(Poly, Poly)>;
fn on_curve(e: &Poly, g: &Poly, x: &Poly, y: &Poly) -> bool {
    let value =
        e.0.iter()
            .rev()
            .fold(Poly::zero(), |r, &c| r.mul(x).add(&poly(&[c])).rem(g));
    value == y.pow(2).rem(g)
}
fn plus(e: &Poly, g: &Poly, p: RP, q: &(Poly, Poly)) -> RP {
    let Some((x, y)) = p else {
        return Some(q.clone());
    };
    let (z, w) = q;
    let slope = if x == *z {
        if y == w.scale(-O) {
            return None;
        }
        assert_eq!(y, *w);
        x.pow(2)
            .scale(f(3))
            .add(&x.scale(f(2) * e.coeff(2)))
            .add(&poly(&[e.coeff(1)]))
            .quotient_mod(&y.scale(f(2)), g)
    } else {
        w.sub(&y).quotient_mod(&z.sub(&x), g)
    };
    let u = slope.pow(2).sub(&poly(&[e.coeff(2)])).sub(&x).sub(z).rem(g);
    let v = slope.mul(&x.sub(&u)).sub(&y).rem(g);
    assert!(on_curve(e, g, &u, &v));
    Some((u, v))
}
pub fn project(m: &Map, d: &Divisor, parts: &[Poly]) -> Point {
    assert!(d.regular(m));
    assert_eq!(parts.iter().fold(Poly::one(), |p, g| p.mul(g)), d.a);
    let mut total = None;
    for g in parts {
        let mut p = (
            m.x.quotient_mod(&m.den, g),
            m.m.mul(&d.b).quotient_mod(&m.div, g),
        );
        let start = p.clone();
        let mut sum = None;
        for _ in 0..g.degree() {
            assert!(on_curve(&m.e, g, &p.0, &p.1));
            sum = plus(&m.e, g, sum, &p);
            p = (p.0.powmod(SIZE, g), p.1.powmod(SIZE, g));
        }
        assert_eq!(p, start);
        if let Some((x, y)) = sum {
            assert!(x.0.len() <= 1 && y.0.len() <= 1);
            total = add(&m.e, total, Some((x.coeff(0), y.coeff(0))));
        }
    }
    total
}

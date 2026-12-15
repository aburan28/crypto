//! Project the small F17 divisor directly. Work modulo the irreducible
//! cubic for its finite support, without adjoining any of its roots.
use crate::{carrier::*, elliptic::*, field::*, poly::*};

fn ratio(a: &Poly, b: &Poly, modulus: &Poly) -> Poly {
    let (d, s, _) = b.xgcd(modulus);
    assert_eq!(d, Poly::one());
    a.mul(&s).rem(modulus)
}

// Write z = c0+c1*x+c2*x^2 in the residue algebra. The v, v^2 rows
// determine c1,c2. A nonzero determinant certifies three distinct X values.
fn express(x: &Poly, x2: &Poly, z: &Poly) -> Poly {
    let det = x.coeff(1) * x2.coeff(2) - x.coeff(2) * x2.coeff(1);
    let c1 = (z.coeff(1) * x2.coeff(2) - z.coeff(2) * x2.coeff(1)) * det.inv();
    let c2 = (x.coeff(1) * z.coeff(2) - x.coeff(2) * z.coeff(1)) * det.inv();
    let c0 = z.coeff(0) - c1 * x.coeff(0) - c2 * x2.coeff(0);
    assert_eq!(poly(&[c0]).add(&x.scale(c1)).add(&x2.scale(c2)), *z);
    poly(&[c0, c1, c2])
}

pub fn project(m: &Map, a: &Poly, b: &Poly) -> Point {
    assert_eq!(a.degree(), 3);
    assert!((0..P).all(|i| a.eval(f(i)) != Z));
    let x = ratio(&m.x, &m.den, a);
    let y = ratio(&m.m.mul(b), &m.div, a);
    let x2 = x.pow(2).rem(a);
    let minimal = poly(&[Z, Z, Z, O]).sub(&express(&x, &x2, &x2.mul(&x).rem(a)));
    assert!(minimal.squarefree());
    let parabola = express(&x, &x2, &y);
    // y-parabola(X) has a pole at O of order 4 (or 3 in the line case).
    let rest = parabola.pow(2).sub(&m.e).exact(&minimal);
    let finite = match rest.degree() {
        1 => {
            let r = -rest.coeff(0) * rest.lead().inv();
            Some((r, -parabola.eval(r)))
        }
        0 => None,
        _ => unreachable!(),
    };
    assert_eq!(m.x.degree(), m.den.degree());
    assert_eq!(m.m.degree() + 5, m.div.degree());
    let plus = (
        m.x.lead() * m.den.lead().inv(),
        m.m.lead() * m.div.lead().inv(),
    );
    assert_eq!(m.e.eval(plus.0), plus.1.sq());
    add(&m.e, finite, Some(plus))
}

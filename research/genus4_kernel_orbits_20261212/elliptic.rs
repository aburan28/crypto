//! Arithmetic adapted from #7941 (446120acb3d5).
//! Ordinary addition on the monic cubic with infinity as origin.
use crate::{field::*, poly::*};
pub type Pair = (L, L);
pub type Point = Option<Pair>;
pub fn add(e: &Poly, p: Point, q: Point) -> Point {
    let (Some((x, y)), Some((z, w))) = (p, q) else {
        return p.or(q);
    };
    let m = if x == z {
        if y == -w {
            return None;
        }
        assert_eq!(y, w);
        (f(3) * x.sq() + f(2) * e.coeff(2) * x + e.coeff(1)) * (f(2) * y).inv()
    } else {
        (w - y) * (z - x).inv()
    };
    let u = m.sq() - e.coeff(2) - x - z;
    let v = m * (x - u) - y;
    assert_eq!(e.eval(u), v.sq());
    Some((u, v))
}
pub fn times(e: &Poly, p: Pair, mut n: u32) -> Point {
    assert_eq!(p.1.sq(), e.eval(p.0));
    let (mut a, mut b) = (Some(p), None);
    while n > 0 {
        if n % 2 == 1 {
            b = add(e, b, a)
        }
        a = add(e, a, a);
        n /= 2
    }
    b
}

pub fn packed(p: Point) -> String {
    match p {
        Some((x, y)) => format!("{},{}", x.0, y.0),
        None => "O".into(),
    }
}

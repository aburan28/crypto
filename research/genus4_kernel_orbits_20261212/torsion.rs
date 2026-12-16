//! Product coordinates. One hex digit a + 4b per factor, where
//! a and b multiply the two chosen halves of the elliptic branch points.
use crate::{elliptic::*, field::*, jacobian::*, model::*, poly::*};
use std::collections::BTreeSet;
pub const R: [L; 3] = [L(2990), L(5394), L(11930)];

fn half(e: &Poly, a: L, b: L, c: L) -> Pair {
    let (u, v) = ((a - b).root(), (a - c).root());
    let q = (a + u * v, u * v * (u + v));
    assert_eq!(times(e, q, 2), Some((a, Z)));
    assert_eq!(times(e, q, 4), None);
    q
}
fn sigma(p: Point) -> Point {
    p.map(|(x, y)| (x.sigma(), y.sigma()))
}
pub fn digit(x: u16, i: usize) -> usize {
    usize::from((x >> (4 * i)) & 15)
}
pub fn plus(x: u16, y: u16) -> u16 {
    // Independent addition modulo four in eight base-four digits.
    let carry = (x & y & 0x5555) << 1;
    x ^ y ^ carry
}
pub fn twice(x: u16) -> u16 {
    (x & 0x5555) << 1
}
pub fn order(x: u16) -> usize {
    if x == 0 {
        1
    } else if twice(x) == 0 {
        2
    } else {
        4
    }
}

// An elliptic branch point has a pullback given by the simple branch
// part of the equation plus whole hyperelliptic pairs. All nonbranch
// points needed here have finite ordinary fibres, checked before use.
pub fn pull(m: &Model, p: Point) -> Class {
    let Some((x, y)) = p else {
        return Class::zero();
    };
    assert_eq!(m.e.eval(x), y.sq());
    let a = m.n.sub(&m.j.scale(x)).monic();
    assert_eq!(a.degree(), 4);
    let positive = if y == Z {
        let part = a.xgcd(&m.r).0;
        let rest = a.exact(&part);
        assert!(rest.coprime(&m.r));
        let d = rest.xgcd(&derivative(&rest)).0;
        assert_eq!(rest, d.pow(2));
        assert!(d.squarefree());
        from_residue(&part, &Poly::zero(), W, &m.h)
    } else {
        assert!(a.squarefree() && a.coprime(&m.j) && a.coprime(&m.l) && a.coprime(&m.r));
        let (g, inv, _) = m.m.xgcd(&a);
        assert_eq!(g, Poly::one());
        let b = m.l.scale(y).mul(&inv).rem(&a);
        assert_eq!(b.pow(2).sub(&m.r).rem(&a), Poly::zero());
        from_residue(&a, &b, W, &m.h)
    };
    positive.add(&m.correction, &m.h)
}
pub struct Product {
    pub coordinates: Vec<Vec<Point>>,
    pub images: Vec<Vec<Class>>,
    pub wrap: [u16; 16],
}
impl Product {
    pub fn new(m: &Model) -> Self {
        let [a, b, c] = R;
        let p = half(&m.e, a, b, c);
        let q = half(&m.e, b, a, c);
        let first = (0..16)
            .map(|x| add(&m.e, times(&m.e, p, x % 4), times(&m.e, q, x / 4)))
            .collect::<Vec<_>>();
        assert_eq!(first.iter().collect::<BTreeSet<_>>().len(), 16);
        assert_eq!(first[10], Some((c, Z)));
        let initial = first.iter().map(|&x| pull(m, x)).collect::<Vec<_>>();
        let mut coordinates = vec![first];
        let mut images = vec![initial];
        for i in 0..3 {
            coordinates.push(coordinates[i].iter().copied().map(sigma).collect());
            images.push(images[i].iter().map(Class::sigma).collect());
        }
        let mut e = m.e.clone();
        for i in 0..4 {
            let pts = &coordinates[i];
            let row = &images[i];
            for x in 0..16 {
                if let Some((a, b)) = pts[x] {
                    assert_eq!(e.eval(a), b.sq())
                }
                for y in 0..16 {
                    let z = plus(x as u16, y as u16) as usize;
                    assert_eq!(pts[z], add(&e, pts[x], pts[y]));
                    assert_eq!(row[z], row[x].add(&row[y], &m.h));
                }
            }
            e = e.sigma();
        }
        let wrap = std::array::from_fn(|i| {
            let t = sigma(coordinates[3][i]);
            let j = coordinates[0].iter().position(|&s| s == t).unwrap();
            assert_eq!(images[3][i].sigma(), images[0][j]);
            j as u16
        });
        for i in 0..16 {
            assert_eq!(wrap[wrap[i] as usize], i as u16)
        }
        Self {
            coordinates,
            images,
            wrap,
        }
    }
    pub fn frob(&self, x: u16) -> u16 {
        (x << 4) | self.wrap[digit(x, 3)]
    }
    pub fn tuple(&self, x: u16) -> [Point; 4] {
        std::array::from_fn(|i| self.coordinates[i][digit(x, i)])
    }
    pub fn check_tuple(&self, x: u16) {
        let mut shifted = self.tuple(x).map(sigma);
        shifted.rotate_right(1);
        assert_eq!(self.tuple(self.frob(x)), shifted);
    }
    pub fn trace(&self, m: &Model, x: u16) -> Class {
        let d = |i: usize| &self.images[i][digit(x, i)];
        d(0).add(d(1), &m.h).add(&d(2).add(d(3), &m.h), &m.h)
    }
}

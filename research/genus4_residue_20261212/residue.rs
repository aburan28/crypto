//! A reduced support polynomial A with a chosen sheet Y=B modulo A.
//! No factorization is needed to pull back a point, conjugate, or join fibres.
use crate::{carrier::*, elliptic::*, field::*, poly::*};
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Divisor {
    pub a: Poly,
    pub b: Poly,
}
impl Divisor {
    pub fn valid(&self, r: &Poly) -> bool {
        self.a.lead() == O
            && self.a.squarefree()
            && self.b.0.len() <= self.a.degree()
            && r.sub(&self.b.pow(2)).rem(&self.a) == Poly::zero()
    }
    pub fn sigma(&self) -> Self {
        Self {
            a: self.a.sigma(),
            b: self.b.sigma(),
        }
    }
    pub fn regular(&self, m: &Map) -> bool {
        self.a.coprime(&m.den) && self.a.coprime(&m.div)
    }
    pub fn join(&self, other: &Self) -> Option<Self> {
        // CRT with a monic product. Do not discard a repeated support.
        if !self.a.coprime(&other.a) {
            return None;
        }
        let delta = other.b.sub(&self.b).quotient_mod(&self.a, &other.a);
        let result = Self {
            a: self.a.mul(&other.a),
            b: self.b.add(&self.a.mul(&delta)),
        };
        assert_eq!(result.b.rem(&self.a), self.b);
        assert_eq!(result.b.rem(&other.a), other.b);
        Some(result)
    }
    pub fn rational_count(&self) -> usize {
        let x = poly(&[Z, O]);
        self.a.xgcd(&x.powmod(SIZE, &self.a).sub(&x)).0.degree()
    }
    // Factor degrees for a squarefree polynomial defined over the base.
    pub fn base_degrees(&self) -> Vec<usize> {
        assert_eq!(*self, self.sigma());
        let x = poly(&[Z, O]);
        let mut z = x.clone();
        let mut left = self.a.clone();
        let mut degrees = vec![];
        for d in 1..=self.a.degree() {
            z = z.powmod(P, &self.a);
            let piece = left.xgcd(&z.sub(&x)).0;
            assert_eq!(piece.degree() % d, 0);
            degrees.extend(std::iter::repeat_n(d, piece.degree() / d));
            left = left.exact(&piece);
            if left == Poly::one() {
                break;
            }
        }
        assert_eq!(left, Poly::one());
        degrees
    }
    pub fn print(&self, name: &str) {
        println!("{name} A={:?} B={:?}", self.a.packed(), self.b.packed());
    }
}
pub fn pullback(m: &Map, p: Pair, r: &Poly) -> Option<Divisor> {
    assert_eq!(p.1.sq(), m.e.eval(p.0));
    let equation = m.x.sub(&m.den.scale(p.0));
    if equation.0.len() != 5
        || !equation.squarefree()
        || !equation.coprime(&m.m)
        || !equation.coprime(&m.div)
        || !equation.coprime(&m.den)
    {
        return None;
    }
    let a = equation.monic();
    let b = m.div.scale(p.1).quotient_mod(&m.m, &a);
    let d = Divisor { a, b };
    assert!(d.valid(r));
    assert_eq!(d.b.mul(&m.m).sub(&m.div.scale(p.1)).rem(&d.a), Poly::zero());
    Some(d)
}

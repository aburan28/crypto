//! Arithmetic adapted from #7941 (446120acb3d5).
//! Cantor composition on y² = H(x) of degree 9, with a single infinity.
//! A pair (u,v) uses y=v modulo u. All exact divisions are checked.
use crate::{field::*, poly::*};
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Class {
    pub u: Poly,
    pub v: Poly,
}
impl Class {
    pub fn zero() -> Self {
        Self {
            u: Poly::one(),
            v: Poly::zero(),
        }
    }
    pub fn negative(&self) -> Self {
        Self {
            u: self.u.clone(),
            v: self.v.scale(-O),
        }
    }
    pub fn sigma(&self) -> Self {
        Self {
            u: self.u.sigma(),
            v: self.v.sigma(),
        }
    }
    pub fn word(&self) -> String {
        format!("{:?}/{:?}", self.u.packed(), self.v.packed())
    }
    pub fn point(x: L, y: L) -> Self {
        Self {
            u: poly(&[-x, O]),
            v: poly(&[y]),
        }
    }
    pub fn valid(&self, h: &Poly) -> bool {
        self.u.lead() == O
            && self.u.degree() <= 4
            && self.v.0.len() <= self.u.degree()
            && h.sub(&self.v.pow(2)).rem(&self.u) == Poly::zero()
    }
    fn reduce(mut u: Poly, mut v: Poly, h: &Poly) -> Self {
        while u.degree() > 4 {
            let new = h.sub(&v.pow(2)).exact(&u).monic();
            assert!(new.degree() < u.degree());
            v = v.scale(-O).rem(&new);
            u = new;
        }
        let r = Self { u, v };
        assert!(r.valid(h));
        r
    }
    pub fn add(&self, b: &Self, h: &Poly) -> Self {
        // d = s u1 + t u2 + w (v1 + v2) cancels opposite points.
        let (g, s, t) = self.u.xgcd(&b.u);
        let (d, z, w) = g.xgcd(&self.v.add(&b.v));
        let u = self.u.mul(&b.u).exact(&d.pow(2));
        let v = z
            .mul(&s.mul(&self.u).mul(&b.v).add(&t.mul(&b.u).mul(&self.v)))
            .add(&w.mul(&h.add(&self.v.mul(&b.v))))
            .exact(&d)
            .rem(&u);
        Self::reduce(u, v, h)
    }
    pub fn times(&self, mut n: u32, h: &Poly) -> Self {
        let mut a = self.clone();
        let mut b = Self::zero();
        while n > 0 {
            if n % 2 == 1 {
                b = b.add(&a, h)
            }
            n /= 2;
            if n > 0 {
                a = a.add(&a, h)
            }
        }
        b
    }
}

// Move W=(w,0) to infinity. x=1/(v-w), y=Y*x^5.
pub fn change_chart(rhs: &Poly, w: L) -> Poly {
    let h = rhs.homogeneous(&poly(&[O, w]), &poly(&[Z, O]));
    assert_eq!(h.degree(), 9);
    assert!(h.squarefree());
    h
}
pub fn move_point((v, y): (L, L), w: L, h: &Poly) -> Class {
    let x = (v - w).inv();
    let p = Class::point(x, y * x.pow(5));
    assert!(p.valid(h));
    p
}

// A closed divisor A(v)=0,Y=B(v), minus deg(A) copies of W.
pub fn from_residue(a: &Poly, b: &Poly, w: L, h: &Poly) -> Class {
    let x = poly(&[Z, O]);
    let t = poly(&[O, w]);
    let u = a.homogeneous(&t, &x).monic();
    assert_eq!(u.degree(), a.degree());
    let lift = if b == &Poly::zero() {
        Poly::zero()
    } else {
        let (g, s, _) = x.pow(b.degree()).xgcd(&u);
        assert_eq!(g, Poly::one());
        b.homogeneous(&t, &x).mul(&x.pow(5)).mul(&s).rem(&u)
    };
    Class::reduce(u, lift, h)
}

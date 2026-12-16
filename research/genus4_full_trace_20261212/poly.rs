//! Dense K[x], low degree first. Zero has no coefficients.
use crate::field::*;
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Poly(pub Vec<K>);
pub fn derivative(a: &Poly) -> Poly {
    Poly::new(
        a.0.iter()
            .enumerate()
            .skip(1)
            .map(|(i, &c)| c * f(i as u32))
            .collect(),
    )
}
pub fn poly(c: &[K]) -> Poly {
    Poly::new(c.to_vec())
}
impl Poly {
    pub fn new(mut c: Vec<K>) -> Self {
        while c.last() == Some(&Z) {
            c.pop();
        }
        Self(c)
    }
    pub fn one() -> Self {
        poly(&[O])
    }
    pub fn zero() -> Self {
        poly(&[])
    }
    pub fn base(&self) -> Vec<u32> {
        self.0.iter().map(|x| x.base()).collect()
    }
    pub fn sigma(&self) -> Self {
        Self(self.0.iter().map(|x| x.sigma()).collect())
    }
    pub fn degree(&self) -> usize {
        self.0.len().checked_sub(1).expect("zero polynomial")
    }
    pub fn coeff(&self, i: usize) -> K {
        *self.0.get(i).unwrap_or(&Z)
    }
    pub fn lead(&self) -> K {
        *self.0.last().unwrap()
    }
    pub fn monic(&self) -> Self {
        self.scale(self.lead().inv())
    }
    pub fn eval(&self, x: K) -> K {
        self.0.iter().rev().fold(Z, |r, &a| r * x + a)
    }
    pub fn add(&self, b: &Self) -> Self {
        Self::new(
            (0..self.0.len().max(b.0.len()))
                .map(|i| self.coeff(i) + b.coeff(i))
                .collect(),
        )
    }
    pub fn sub(&self, b: &Self) -> Self {
        self.add(&b.scale(-O))
    }
    pub fn scale(&self, s: K) -> Self {
        Self::new(self.0.iter().map(|&c| c * s).collect())
    }
    pub fn mul(&self, b: &Self) -> Self {
        let mut c = vec![Z; self.0.len() + b.0.len()];
        for (i, &u) in self.0.iter().enumerate() {
            for (j, &v) in b.0.iter().enumerate() {
                c[i + j] = c[i + j] + u * v
            }
        }
        Self::new(c)
    }
    pub fn pow(&self, n: usize) -> Self {
        (0..n).fold(Self::one(), |v, _| v.mul(self))
    }
    pub fn divrem(&self, b: &Self) -> (Self, Self) {
        let inv = b.lead().inv();
        let mut r = self.0.clone();
        let mut q = vec![Z; r.len()];
        while r.len() >= b.0.len() {
            let k = r.len() - b.0.len();
            q[k] = *r.last().unwrap() * inv;
            for (j, c) in b.0.iter().enumerate() {
                r[k + j] = r[k + j] - q[k] * *c
            }
            while r.last() == Some(&Z) {
                r.pop();
            }
        }
        (Self::new(q), Self(r))
    }
    pub fn exact(&self, b: &Self) -> Self {
        let (q, r) = self.divrem(b);
        assert_eq!(r, Self::zero());
        q
    }
    pub fn rem(&self, b: &Self) -> Self {
        self.divrem(b).1
    }
    pub fn xgcd(&self, rhs: &Self) -> (Self, Self, Self) {
        let (mut a, mut b) = (self.clone(), rhs.clone());
        let (mut s, mut t) = (Self::one(), Self::zero());
        let (mut u, mut v) = (Self::zero(), Self::one());
        while b != Self::zero() {
            let (q, r) = a.divrem(&b);
            (a, b) = (b, r);
            (s, t) = (t.clone(), s.sub(&q.mul(&t)));
            (u, v) = (v.clone(), u.sub(&q.mul(&v)));
        }
        let k = a.lead().inv();
        (a.scale(k), s.scale(k), u.scale(k))
    }
    pub fn packed(&self) -> Vec<u32> {
        self.0.iter().map(|c| c.0).collect()
    }
    pub fn quotient_mod(&self, den: &Self, m: &Self) -> Self {
        let (g, inv, _) = den.xgcd(m);
        assert_eq!(g, Self::one());
        self.mul(&inv).rem(m)
    }
    pub fn coprime(&self, b: &Self) -> bool {
        self.xgcd(b).0 == Self::one()
    }
    pub fn squarefree(&self) -> bool {
        self.coprime(&derivative(self))
    }
    // A squarefree input splits over K iff it divides v^|K| - v.
    pub fn split_over_k(&self) -> bool {
        let x = poly(&[Z, O]);
        let (mut n, mut v, mut r) = (SIZE, x.clone(), Self::one());
        while n > 0 {
            if n & 1 == 1 {
                r = r.mul(&v).rem(self)
            }
            n >>= 1;
            if n > 0 {
                v = v.pow(2).rem(self)
            }
        }
        r == x.rem(self)
    }
    // B^deg(self) * self(A/B).
    pub fn homogeneous(&self, a: &Self, b: &Self) -> Self {
        self.0.iter().enumerate().fold(Self::zero(), |r, (i, &c)| {
            r.add(&a.pow(i).mul(&b.pow(self.degree() - i)).scale(c))
        })
    }
}

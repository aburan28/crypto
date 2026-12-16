//! F_31[u] / (u^3 - 3), with canonical representatives.
use std::ops::{Add, Mul, Neg, Sub};
pub const P: i64 = 31;
pub const Q: i64 = P * P * P;
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub struct K(pub [i64; 3]);
pub const Z: K = K([0, 0, 0]);
pub const O: K = K([1, 0, 0]);
pub const U: K = K([0, 1, 0]);
pub fn f(x: i64) -> K {
    K([x.rem_euclid(P), 0, 0])
}
impl K {
    pub fn all() -> impl Iterator<Item = Self> {
        (0..Q).map(|i| K([i % P, (i / P) % P, i / (P * P)]))
    }
    pub fn base(self) -> i64 {
        assert_eq!(self, f(self.0[0]));
        self.0[0]
    }
    pub fn sq(self) -> Self {
        self * self
    }
    pub fn cube(self) -> Self {
        self * self * self
    }
    pub fn pow(self, mut n: i64) -> Self {
        assert!(n >= 0);
        let (mut x, mut y) = (self, O);
        while n > 0 {
            if n % 2 == 1 {
                y = y * x
            }
            x = x.sq();
            n /= 2
        }
        y
    }
    pub fn inv(self) -> Self {
        assert_ne!(self, Z);
        self.pow(Q - 2)
    }
    pub fn chi(self) -> i64 {
        match self.pow((Q - 1) / 2).base() {
            0 => 0,
            1 => 1,
            30 => -1,
            _ => unreachable!(),
        }
    }
    pub fn sqrt(self) -> Option<Self> {
        let y = self.pow((Q + 1) / 4);
        (y.sq() == self).then_some(y)
    }
}
impl Add for K {
    type Output = Self;
    fn add(self, x: Self) -> Self {
        K(std::array::from_fn(|i| (self.0[i] + x.0[i]) % P))
    }
}
impl Sub for K {
    type Output = Self;
    fn sub(self, x: Self) -> Self {
        K(std::array::from_fn(|i| (self.0[i] + P - x.0[i]) % P))
    }
}
impl Neg for K {
    type Output = Self;
    fn neg(self) -> Self {
        Z - self
    }
}
impl Mul for K {
    type Output = Self;
    fn mul(self, x: Self) -> Self {
        let [a, b, c] = self.0;
        let [d, e, g] = x.0;
        K([
            (a * d + 3 * (b * g + c * e)) % P,
            (a * e + b * d + 3 * c * g) % P,
            (a * g + b * e + c * d) % P,
        ])
    }
}

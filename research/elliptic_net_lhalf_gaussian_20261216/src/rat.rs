//! Exact rationals with 128-bit numerator and denominator.
//!
//! Every structural quantity of the kernel lives here: coset shifts, squared
//! distances, the common denominator `R`, the exponents of the weights and the
//! phases. Nothing in this file is approximate. An operation that does not fit
//! in 128 bits panics with the operation named, rather than wrapping.

use std::cmp::Ordering;
use std::fmt;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Rat {
    pub n: i128,
    pub d: i128,
}

fn gcd128(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Least common multiple of positive integers.
pub fn lcm(a: i128, b: i128) -> i128 {
    let g = gcd128(a, b);
    (a / g).checked_mul(b).expect("lcm overflows 128 bits")
}

impl Rat {
    pub fn new(n: i128, d: i128) -> Rat {
        assert!(d != 0, "Rat::new: zero denominator");
        let s = if d < 0 { -1 } else { 1 };
        let g = gcd128(n, d);
        let g = if g == 0 { 1 } else { g };
        Rat {
            n: s * (n / g),
            d: s * (d / g),
        }
    }

    pub const fn int(n: i128) -> Rat {
        Rat { n, d: 1 }
    }

    pub fn zero() -> Rat {
        Rat::int(0)
    }

    pub fn one() -> Rat {
        Rat::int(1)
    }

    pub fn half() -> Rat {
        Rat::new(1, 2)
    }

    pub fn is_zero(self) -> bool {
        self.n == 0
    }

    #[allow(clippy::should_implement_trait)]
    pub fn neg(self) -> Rat {
        Rat {
            n: -self.n,
            d: self.d,
        }
    }

    pub fn abs(self) -> Rat {
        Rat {
            n: self.n.abs(),
            d: self.d,
        }
    }

    #[allow(clippy::should_implement_trait)]
    pub fn add(self, o: Rat) -> Rat {
        let x = self.n.checked_mul(o.d).expect("Rat::add numerator");
        let y = o.n.checked_mul(self.d).expect("Rat::add numerator");
        let d = self.d.checked_mul(o.d).expect("Rat::add denominator");
        Rat::new(x.checked_add(y).expect("Rat::add sum"), d)
    }

    #[allow(clippy::should_implement_trait)]
    pub fn sub(self, o: Rat) -> Rat {
        self.add(o.neg())
    }

    #[allow(clippy::should_implement_trait)]
    pub fn mul(self, o: Rat) -> Rat {
        let n = self.n.checked_mul(o.n).expect("Rat::mul numerator");
        let d = self.d.checked_mul(o.d).expect("Rat::mul denominator");
        Rat::new(n, d)
    }

    #[allow(clippy::should_implement_trait)]
    pub fn div(self, o: Rat) -> Rat {
        assert!(!o.is_zero(), "Rat::div by zero");
        self.mul(Rat::new(o.d, o.n))
    }

    pub fn pow(self, e: u32) -> Rat {
        let mut acc = Rat::one();
        for _ in 0..e {
            acc = acc.mul(self);
        }
        acc
    }

    /// `2^e` as a rational.
    pub fn pow2(e: u32) -> Rat {
        Rat::int(1i128 << e)
    }

    pub fn cmp_rat(self, o: Rat) -> Ordering {
        let x = self.n.checked_mul(o.d).expect("Rat::cmp left");
        let y = o.n.checked_mul(self.d).expect("Rat::cmp right");
        x.cmp(&y)
    }

    pub fn floor(self) -> i128 {
        self.n.div_euclid(self.d)
    }

    pub fn ceil(self) -> i128 {
        -((-self.n).div_euclid(self.d))
    }

    /// The fractional part in `[0, 1)`.
    pub fn frac(self) -> Rat {
        let f = self.floor();
        self.sub(Rat::int(f))
    }

    /// Nearest integer; a half rounds up.
    pub fn round(self) -> i128 {
        self.add(Rat::half()).floor()
    }

    pub fn to_f64(self) -> f64 {
        self.n as f64 / self.d as f64
    }

    pub fn to_i128(self) -> Option<i128> {
        if self.d == 1 {
            Some(self.n)
        } else {
            None
        }
    }
}

impl PartialOrd for Rat {
    fn partial_cmp(&self, other: &Rat) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl std::ops::Add for Rat {
    type Output = Rat;
    fn add(self, o: Rat) -> Rat {
        Rat::add(self, o)
    }
}
impl std::ops::Sub for Rat {
    type Output = Rat;
    fn sub(self, o: Rat) -> Rat {
        Rat::sub(self, o)
    }
}
impl std::ops::Mul for Rat {
    type Output = Rat;
    fn mul(self, o: Rat) -> Rat {
        Rat::mul(self, o)
    }
}
impl std::ops::Div for Rat {
    type Output = Rat;
    fn div(self, o: Rat) -> Rat {
        Rat::div(self, o)
    }
}
impl std::ops::Neg for Rat {
    type Output = Rat;
    fn neg(self) -> Rat {
        Rat::neg(self)
    }
}

impl Ord for Rat {
    fn cmp(&self, other: &Rat) -> Ordering {
        self.cmp_rat(*other)
    }
}

impl fmt::Display for Rat {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.d == 1 {
            write!(f, "{}", self.n)
        } else {
            write!(f, "{}/{}", self.n, self.d)
        }
    }
}

/// Dot product of two rational vectors.
pub fn dot(x: &[Rat], y: &[Rat]) -> Rat {
    assert_eq!(x.len(), y.len(), "dot: length mismatch");
    let mut acc = Rat::zero();
    for i in 0..x.len() {
        acc = acc.add(x[i].mul(y[i]));
    }
    acc
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rat_basics() {
        assert_eq!(Rat::new(6, -4), Rat::new(-3, 2));
        assert_eq!(Rat::new(2, 3).add(Rat::new(1, 6)), Rat::new(5, 6));
        assert_eq!(Rat::new(1, 3).add(Rat::new(1, 6)), Rat::half());
        assert_eq!(Rat::new(-7, 2).floor(), -4);
        assert_eq!(Rat::new(-7, 2).ceil(), -3);
        assert_eq!(Rat::new(3, 2).round(), 2);
        assert_eq!(Rat::new(-1, 2).round(), 0);
        assert_eq!(Rat::new(-7, 3).frac(), Rat::new(2, 3));
        assert!(Rat::new(22, 7) > Rat::int(3));
        assert_eq!(lcm(12, 18), 36);
    }

    #[test]
    fn rat_overflow_is_named() {
        let big = Rat::int(1i128 << 100);
        let r = std::panic::catch_unwind(move || big.mul(big)).is_err();
        assert!(r, "Rat::mul must panic on overflow");
    }
}

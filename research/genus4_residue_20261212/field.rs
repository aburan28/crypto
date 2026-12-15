//! Elements are packed in the power basis, constant coefficient first.
//! Ordinary polynomial multiplication, independent of the original log tables.
use std::ops::{Add, Mul, Neg, Sub};
#[cfg(p11)]
pub const P: u32 = 11;
#[cfg(p41)]
pub const P: u32 = 41;
pub const BRANCH: u32 = if P == 11 { 4 } else { 3 };
pub const ORDER: u32 = if P == 11 { 14768 } else { 2828996 };
pub const ELL: u32 = if P == 11 { 71 } else { 707249 };

// First irreducible z^4 + k z^3 + 1, in the recorded order.
// Exclude a linear or monic quadratic divisor by direct remainders.
const fn quartic() -> i32 {
    let mut k = 0;
    let p = P as i32;
    'search: while k < p {
        let b = k;
        k += 1;
        let mut i = 0;
        while i < p {
            if ((i + b) * i * i * i + 1) % p == 0 {
                continue 'search;
            }
            // Reduce modulo z^2+i*z+j.
            let mut j = 0;
            while j < p {
                let r2 = -j - i * (b - i);
                let r1 = -(b - i) * j - i * r2;
                let r0 = 1 - j * r2;
                if r1 % p == 0 && r0 % p == 0 {
                    continue 'search;
                }
                j += 1;
            }
            i += 1;
        }
        return b;
    }
    panic!("no quartic")
}
pub const QUARTIC: i32 = quartic();
const fn cubic() -> i32 {
    let p = P as i32;
    let mut c = 1;
    while c < p {
        let mut i = 0;
        while i < p && (i * i * i + i + c) % p != 0 {
            i += 1
        }
        if i == p {
            return c;
        }
        c += 1;
    }
    panic!("no cubic")
}
const CUBIC: i32 = cubic();
pub const SIZE: u32 = P * P * P * P;
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Field<const D: usize>(pub u32);
pub type K = Field<4>;
pub const Z: K = Field(0);
pub const O: K = Field(1);
pub fn f(n: u32) -> K {
    Field(n % P)
}
impl<const D: usize> Field<D> {
    pub fn all() -> impl Iterator<Item = Self> {
        (0..P.pow(D as u32)).map(Self)
    }
    pub fn pow(self, mut n: u32) -> Self {
        let (mut x, mut r) = (self, Self(1));
        while n > 0 {
            if n & 1 == 1 {
                r = r * x
            }
            x = x * x;
            n >>= 1
        }
        r
    }
    pub fn sq(self) -> Self {
        self * self
    }
}
impl K {
    pub fn inv(self) -> Self {
        assert_ne!(self, Z);
        self.pow(SIZE - 2)
    }
    pub fn sigma(self) -> Self {
        self.pow(P)
    }
    pub fn base(self) -> u32 {
        assert!(self.0 < P);
        self.0
    }
}
impl<const D: usize> Add for Field<D> {
    type Output = Self;
    fn add(self, r: Self) -> Self {
        let (mut c, mut b) = (0, 1);
        for _ in 0..D {
            c += ((self.0 / b % P + r.0 / b % P) % P) * b;
            b *= P
        }
        Self(c)
    }
}
impl<const D: usize> Sub for Field<D> {
    type Output = Self;
    fn sub(self, r: Self) -> Self {
        let (mut c, mut b) = (0, 1);
        for _ in 0..D {
            c += ((self.0 / b % P + P - r.0 / b % P) % P) * b;
            b *= P
        }
        Self(c)
    }
}
impl<const D: usize> Neg for Field<D> {
    type Output = Self;
    fn neg(self) -> Self {
        Self(0) - self
    }
}
impl<const D: usize> Mul for Field<D> {
    type Output = Self;
    fn mul(self, r: Self) -> Self {
        let modulus = match D {
            1 => [0, 0, 0, 0],
            2 => [if P == 11 { -2 } else { -3 }, 0, 0, 0],
            3 => [CUBIC, 1, 0, 0],
            4 => [1, 0, 0, QUARTIC],
            _ => unreachable!(),
        };
        let mut c = [0i32; 7];
        let mut a = self.0;
        for i in 0..D {
            let mut b = r.0;
            for j in 0..D {
                c[i + j] += ((a % P) * (b % P)) as i32;
                b /= P
            }
            a /= P
        }
        for i in (D..2 * D - 1).rev() {
            for j in 0..D {
                c[i - D + j] -= c[i] * modulus[j]
            }
        }
        Self(
            c[..D]
                .iter()
                .rev()
                .fold(0, |v, &x| v * P + x.rem_euclid(P as i32) as u32),
        )
    }
}

// In a finite ring, a unit with order size-1 exhausts the nonzero elements.
pub fn generator<const D: usize>() -> Field<D> {
    let n = P.pow(D as u32) - 1;
    let mut m = n;
    let mut factors = vec![];
    for i in 2..=n {
        if m == 1 {
            break;
        }
        if m.is_multiple_of(i) {
            factors.push(i);
            while m.is_multiple_of(i) {
                m /= i
            }
        }
    }
    Field::<D>::all()
        .skip(2)
        .find(|&x| x.pow(n) == Field(1) && factors.iter().all(|r| x.pow(n / r) != Field(1)))
        .unwrap()
}

// Count square roots directly. The leading coefficient determines the infinity fibre.
pub fn count<const D: usize>(c: &[u32]) -> u32 {
    assert_eq!(c.len(), 11);
    assert_ne!(c[10], 0);
    generator::<D>();
    let mut mult = vec![0; P.pow(D as u32) as usize];
    for y in Field::<D>::all() {
        mult[y.sq().0 as usize] += 1
    }
    mult[c[10] as usize]
        + Field::<D>::all()
            .map(|x| {
                let value = c.iter().rev().fold(Field(0), |r, &a| r * x + Field(a));
                mult[value.0 as usize]
            })
            .sum::<u32>()
}

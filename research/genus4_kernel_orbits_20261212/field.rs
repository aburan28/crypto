//! K = F11[z]/(z^4+4z^3+1), L = K[w]/(w^2-14).
//! Pack a + b*w as a + 14641*b with a,b in the base-11 power basis.
use std::ops::{Add, Mul, Neg, Sub};
use std::sync::OnceLock;
pub const SIZE: u32 = 14641;
const D: u32 = 14;
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct L(pub u32);
pub const O: L = L(1);
pub const Z: L = L(0);
pub fn f(a: u32) -> L {
    L(a % 11)
}

// The two four-digit halves are independent under addition.
fn digits(mut a: u32, mut b: u32, subtract: bool) -> u32 {
    let mut n = 0;
    let mut power = 1;
    while a != 0 || b != 0 {
        let y = b % 11;
        n += (a % 11 + if subtract { 11 - y } else { y }) % 11 * power;
        a /= 11;
        b /= 11;
        power *= 11;
    }
    n
}
fn product(mut a: u32, b: u32) -> u32 {
    let mut t = [0i32; 7];
    for i in 0..4 {
        let mut c = b;
        for j in 0..4 {
            t[i + j] += ((a % 11) * (c % 11)) as i32;
            c /= 11;
        }
        a /= 11;
    }
    for i in (4..7).rev() {
        t[i - 1] -= 4 * t[i];
        t[i - 4] -= t[i];
    }
    t[..4]
        .iter()
        .rev()
        .fold(0, |x, &y| x * 11 + y.rem_euclid(11) as u32)
}
impl Add for L {
    type Output = Self;
    fn add(self, r: Self) -> Self {
        L(digits(self.0, r.0, false))
    }
}
impl Sub for L {
    type Output = Self;
    fn sub(self, r: Self) -> Self {
        L(digits(self.0, r.0, true))
    }
}
impl Neg for L {
    type Output = Self;
    fn neg(self) -> Self {
        Z - self
    }
}
impl Mul for L {
    type Output = Self;
    fn mul(self, r: Self) -> Self {
        if self == Z || r == Z {
            return Z;
        }
        if self == O {
            return r;
        }
        if r == O {
            return self;
        }
        let (a, b) = (self.0 % SIZE, self.0 / SIZE);
        let (c, d) = (r.0 % SIZE, r.0 / SIZE);
        if b == 0 && d == 0 {
            return L(product(a, c));
        }
        let real = digits(product(a, c), product(D, product(b, d)), false);
        let other = digits(product(a, d), product(b, c), false);
        L(real + SIZE * other)
    }
}
impl L {
    pub fn sq(self) -> Self {
        self * self
    }
    pub fn pow(self, mut n: u32) -> Self {
        let (mut x, mut y) = (self, O);
        while n > 0 {
            if n & 1 != 0 {
                y = y * x
            }
            n >>= 1;
            if n > 0 {
                x = x.sq()
            }
        }
        y
    }
    pub fn inv(self) -> Self {
        assert_ne!(self, Z);
        static INV: OnceLock<Vec<L>> = OnceLock::new();
        let conjugate = L(self.0 % SIZE) - L(self.0 / SIZE * SIZE);
        let norm = (self * conjugate).0;
        assert!((1..SIZE).contains(&norm));
        conjugate
            * INV.get_or_init(|| (0..SIZE).map(|x| L(x).pow(SIZE - 2)).collect())[norm as usize]
    }
    pub fn sigma(self) -> Self {
        self.pow(11)
    }
    // Every K element has a square root among K or w*K.
    pub fn root(self) -> Self {
        assert!(self.0 < SIZE);
        [1, SIZE]
            .into_iter()
            .flat_map(|c| (0..SIZE).map(move |i| L(c * i)))
            .find(|x| x.sq() == self)
            .unwrap()
    }
}
pub fn tower() {
    // A unit of order 14640 exhausts all nonzero residues in K.
    assert_eq!(L(D).pow(SIZE - 1), O);
    assert_eq!(SIZE - 1, 16 * 3 * 5 * 61);
    for p in [2, 3, 5, 61] {
        assert_ne!(L(D).pow((SIZE - 1) / p), O)
    }
    assert_eq!(L(D).pow((SIZE - 1) / 2), -O);
    assert_eq!(L(SIZE).sq(), L(D));
    assert_eq!(L(SIZE).pow(SIZE), -L(SIZE));
    assert_eq!(L(SIZE).pow(SIZE * SIZE), L(SIZE));
}

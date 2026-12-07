//! Finite fields for the chi_18 label: Kb = F_p[z]/(fb) (deg fb = 1 or 7),
//! K2 = Kb[s]/(s^2 - n), K4 = K2[w]/(w^2 - m) — the tower of
//! `research/g3_affine_twist_20261121/fpeval.py`, ported. p < 563 so that
//! |K2| = p^14 < 2^128 (u128 exponents).

pub const DMAX: usize = 7;
pub type E = [u64; DMAX];

pub trait Field {
    type El: Copy + PartialEq + std::fmt::Debug;
    fn zero(&self) -> Self::El;
    fn one(&self) -> Self::El;
    fn add(&self, a: &Self::El, b: &Self::El) -> Self::El;
    fn sub(&self, a: &Self::El, b: &Self::El) -> Self::El;
    fn mul(&self, a: &Self::El, b: &Self::El) -> Self::El;
    fn order(&self) -> u128;
    fn is_zero(&self, a: &Self::El) -> bool {
        *a == self.zero()
    }
}

pub fn pow<F: Field>(f: &F, a: &F::El, mut e: u128) -> F::El {
    let mut r = f.one();
    let mut b = *a;
    while e > 0 {
        if e & 1 == 1 {
            r = f.mul(&r, &b);
        }
        b = f.mul(&b, &b);
        e >>= 1;
    }
    r
}

pub fn inv<F: Field>(f: &F, a: &F::El) -> F::El {
    assert!(!f.is_zero(a), "inverse of zero");
    pow(f, a, f.order() - 2)
}

pub fn is_square<F: Field>(f: &F, a: &F::El) -> bool {
    if f.is_zero(a) {
        return true;
    }
    pow(f, a, (f.order() - 1) / 2) == f.one()
}

/// Square root of a square `a` in F (odd order), Tonelli-Shanks with nonsquare `nonsq`.
pub fn tonelli<F: Field>(f: &F, a: &F::El, nonsq: &F::El) -> F::El {
    if f.is_zero(a) {
        return f.zero();
    }
    let q = f.order();
    let (mut qq, mut s) = (q - 1, 0u32);
    while qq % 2 == 0 {
        qq /= 2;
        s += 1;
    }
    let mut z = pow(f, nonsq, qq);
    let mut x = pow(f, a, (qq + 1) / 2);
    let mut t = pow(f, a, qq);
    let mut m = s;
    while t != f.one() {
        let mut i = 0u32;
        let mut tt = t;
        while tt != f.one() {
            tt = f.mul(&tt, &tt);
            i += 1;
            assert!(i < m, "tonelli: not a square");
        }
        let mut b = z;
        for _ in 0..(m - i - 1) {
            b = f.mul(&b, &b);
        }
        x = f.mul(&x, &b);
        z = f.mul(&b, &b);
        t = f.mul(&t, &z);
        m = i;
    }
    assert!(f.mul(&x, &x) == *a, "tonelli: check failed");
    x
}

pub fn modpow(mut b: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    b %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = r * b % p;
        }
        b = b * b % p;
        e >>= 1;
    }
    r
}

/// Legendre symbol (0, 1 or -1) of x mod p.
pub fn legendre(x: i64, p: u64) -> i64 {
    let x = x.rem_euclid(p as i64) as u64;
    if x == 0 {
        return 0;
    }
    if modpow(x, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}

/// Kb = F_p[z]/(fb), fb monic of degree d (low first, length d+1).
#[derive(Clone)]
pub struct Kb {
    pub p: u64,
    pub d: usize,
    pub fb: [u64; DMAX + 1],
}

impl Kb {
    pub fn new(p: u64, fb: &[u64]) -> Self {
        assert!(p < 563, "p must be < 563 (u128 exponents in K2)");
        let d = fb.len() - 1;
        assert!(d == 1 || d == 7, "degree 1 or 7");
        assert_eq!(fb[d] % p, 1, "fb must be monic");
        let mut a = [0u64; DMAX + 1];
        for (i, &c) in fb.iter().enumerate() {
            a[i] = c % p;
        }
        Kb { p, d, fb: a }
    }
    pub fn c(&self, x: i64) -> E {
        let mut e = [0u64; DMAX];
        e[0] = x.rem_euclid(self.p as i64) as u64;
        e
    }
    pub fn var(&self) -> E {
        let mut e = [0u64; DMAX];
        if self.d == 1 {
            e[0] = (self.p - self.fb[0]) % self.p; // root of the linear fb
        } else {
            e[1] = 1;
        }
        e
    }
}

impl Field for Kb {
    type El = E;
    fn zero(&self) -> E {
        [0; DMAX]
    }
    fn one(&self) -> E {
        let mut e = [0; DMAX];
        e[0] = 1;
        e
    }
    fn add(&self, a: &E, b: &E) -> E {
        let mut r = [0; DMAX];
        for i in 0..self.d {
            r[i] = (a[i] + b[i]) % self.p;
        }
        r
    }
    fn sub(&self, a: &E, b: &E) -> E {
        let mut r = [0; DMAX];
        for i in 0..self.d {
            r[i] = (a[i] + self.p - b[i]) % self.p;
        }
        r
    }
    fn mul(&self, a: &E, b: &E) -> E {
        let p = self.p;
        let d = self.d;
        let mut r = [0u64; DMAX];
        if d == 1 {
            r[0] = a[0] * b[0] % p;
            return r;
        }
        // p < 2^10: products < 2^20, sums of <= 7 products and reductions stay far below 2^64
        let mut t = [0u64; 2 * DMAX - 1];
        for i in 0..d {
            if a[i] == 0 {
                continue;
            }
            for j in 0..d {
                t[i + j] += a[i] * b[j];
            }
        }
        for k in (d..2 * d - 1).rev() {
            let c = t[k] % p;
            if c != 0 {
                for j in 0..d {
                    t[k - d + j] += c * ((p - self.fb[j]) % p);
                }
            }
            t[k] = 0;
        }
        for i in 0..d {
            r[i] = t[i] % p;
        }
        r
    }
    fn order(&self) -> u128 {
        (self.p as u128).pow(self.d as u32)
    }
}

/// F[s]/(s^2 - n).
#[derive(Clone)]
pub struct Quad<F: Field> {
    pub f: F,
    pub n: F::El,
}

impl<F: Field> Field for Quad<F> {
    type El = (F::El, F::El);
    fn zero(&self) -> Self::El {
        (self.f.zero(), self.f.zero())
    }
    fn one(&self) -> Self::El {
        (self.f.one(), self.f.zero())
    }
    fn add(&self, a: &Self::El, b: &Self::El) -> Self::El {
        (self.f.add(&a.0, &b.0), self.f.add(&a.1, &b.1))
    }
    fn sub(&self, a: &Self::El, b: &Self::El) -> Self::El {
        (self.f.sub(&a.0, &b.0), self.f.sub(&a.1, &b.1))
    }
    fn mul(&self, a: &Self::El, b: &Self::El) -> Self::El {
        let f = &self.f;
        let x0y0 = f.mul(&a.0, &b.0);
        let x1y1 = f.mul(&a.1, &b.1);
        let cross = f.sub(&f.sub(&f.mul(&f.add(&a.0, &a.1), &f.add(&b.0, &b.1)), &x0y0), &x1y1);
        (f.add(&x0y0, &f.mul(&self.n, &x1y1)), cross)
    }
    fn order(&self) -> u128 {
        self.f.order().checked_pow(2).expect("Quad order overflows u128 (only K2 is ever inverted)")
    }
}

impl<F: Field> Quad<F> {
    pub fn emb(&self, x: &F::El) -> (F::El, F::El) {
        (*x, self.f.zero())
    }
}

/// splitmix64: the crate's only PRNG (seeded; logical streams documented in PROTOCOL.md).
#[derive(Clone)]
pub struct Rng(pub u64);

impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    pub fn below(&mut self, n: u64) -> u64 {
        // rejection sampling, unbiased
        let zone = u64::MAX - (u64::MAX % n);
        loop {
            let x = self.next();
            if x < zone {
                return x % n;
            }
        }
    }
}

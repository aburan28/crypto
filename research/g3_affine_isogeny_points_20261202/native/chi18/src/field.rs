//! Field tower for the chi_18 evaluator: K = F_p[z]/(f) (degree 7), K2 = K[s]/(s^2 - n),
//! K4 = K2[w]/(w^2 - m). Exact integer arithmetic; p < 2^31, so q = p^7 < 2^217 is NOT used as a
//! number: exponents are (p^7 - 1)/2 etc., which fit u128 for p < 2^18.

pub const D: usize = 7;
pub type K = [u64; D];

pub trait Fld {
    type E: Clone + PartialEq;
    fn zero(&self) -> Self::E;
    fn one(&self) -> Self::E;
    fn add(&self, a: &Self::E, b: &Self::E) -> Self::E;
    fn sub(&self, a: &Self::E, b: &Self::E) -> Self::E;
    fn neg(&self, a: &Self::E) -> Self::E;
    fn mul(&self, a: &Self::E, b: &Self::E) -> Self::E;
    fn is_zero(&self, a: &Self::E) -> bool {
        *a == self.zero()
    }
    fn pow(&self, a: &Self::E, mut e: u128) -> Self::E {
        let mut r = self.one();
        let mut b = a.clone();
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(&r, &b);
            }
            b = self.mul(&b, &b);
            e >>= 1;
        }
        r
    }
}

/// K = F_p[z]/(f), f monic of degree 7 given by its 8 coefficients f[0..8], f[7] = 1.
#[derive(Clone)]
pub struct Kb {
    pub p: u64,
    pub f: [u64; D],
    pub q: u128, // p^7
}

impl Kb {
    pub fn new(p: u64, f8: &[i64]) -> Kb {
        assert!(f8.len() == D + 1 && f8[D] == 1, "septic must be monic");
        let mut f = [0u64; D];
        for i in 0..D {
            f[i] = f8[i].rem_euclid(p as i64) as u64;
        }
        let q = (p as u128).pow(D as u32);
        Kb { p, f, q }
    }
    pub fn c(&self, x: i64) -> K {
        let mut r = [0u64; D];
        r[0] = x.rem_euclid(self.p as i64) as u64;
        r
    }
    /// Quadratic character in K: true iff a is a square (zero counts as a square).
    pub fn is_square(&self, a: &K) -> bool {
        if self.is_zero(a) {
            return true;
        }
        self.pow(a, (self.q - 1) / 2) == self.one()
    }
    pub fn inv(&self, a: &K) -> K {
        assert!(!self.is_zero(a), "inverse of zero");
        self.pow(a, self.q - 2)
    }
    /// Tonelli-Shanks in K for a square `a`, with a fixed non-square `nonsq`.
    pub fn sqrt(&self, a: &K, nonsq: &K) -> K {
        if self.is_zero(a) {
            return self.zero();
        }
        let mut qq = self.q - 1;
        let mut s = 0u32;
        while qq % 2 == 0 {
            qq /= 2;
            s += 1;
        }
        let mut z = self.pow(nonsq, qq);
        let mut x = self.pow(a, (qq + 1) / 2);
        let mut t = self.pow(a, qq);
        let mut m = s;
        let one = self.one();
        while t != one {
            let mut i = 0u32;
            let mut tt = t;
            while tt != one {
                tt = self.mul(&tt, &tt);
                i += 1;
                assert!(i < m, "not a square in K");
            }
            let mut b = z;
            for _ in 0..(m - i - 1) {
                b = self.mul(&b, &b);
            }
            x = self.mul(&x, &b);
            z = self.mul(&b, &b);
            t = self.mul(&t, &z);
            m = i;
        }
        assert!(self.mul(&x, &x) == *a);
        x
    }
}

impl Fld for Kb {
    type E = K;
    fn zero(&self) -> K {
        [0; D]
    }
    fn one(&self) -> K {
        let mut r = [0; D];
        r[0] = 1;
        r
    }
    fn add(&self, a: &K, b: &K) -> K {
        let mut r = [0; D];
        for i in 0..D {
            let s = a[i] + b[i];
            r[i] = if s >= self.p { s - self.p } else { s };
        }
        r
    }
    fn sub(&self, a: &K, b: &K) -> K {
        let mut r = [0; D];
        for i in 0..D {
            r[i] = if a[i] >= b[i] { a[i] - b[i] } else { a[i] + self.p - b[i] };
        }
        r
    }
    fn neg(&self, a: &K) -> K {
        let mut r = [0; D];
        for i in 0..D {
            r[i] = if a[i] == 0 { 0 } else { self.p - a[i] };
        }
        r
    }
    fn mul(&self, a: &K, b: &K) -> K {
        let p = self.p as u128;
        let mut conv = [0u128; 2 * D - 1];
        for i in 0..D {
            if a[i] == 0 {
                continue;
            }
            for j in 0..D {
                conv[i + j] += (a[i] as u128) * (b[j] as u128);
            }
        }
        let mut c = [0u64; 2 * D - 1];
        for i in 0..(2 * D - 1) {
            c[i] = (conv[i] % p) as u64;
        }
        // z^7 = -(f0 + f1 z + ... + f6 z^6)
        for deg in (D..(2 * D - 1)).rev() {
            let t = c[deg];
            if t != 0 {
                c[deg] = 0;
                for i in 0..D {
                    let sub = ((self.f[i] as u128) * (t as u128)) % p;
                    let cur = c[deg - D + i] as u128;
                    c[deg - D + i] = ((cur + p - sub) % p) as u64;
                }
            }
        }
        let mut r = [0; D];
        r.copy_from_slice(&c[..D]);
        r
    }
}

/// F[s]/(s^2 - n) over a base field F, with `n` a non-square of F.
pub struct Quad<F: Fld> {
    pub f: F,
    pub n: F::E,
}

impl<F: Fld> Fld for Quad<F> {
    type E = (F::E, F::E);
    fn zero(&self) -> Self::E {
        (self.f.zero(), self.f.zero())
    }
    fn one(&self) -> Self::E {
        (self.f.one(), self.f.zero())
    }
    fn add(&self, a: &Self::E, b: &Self::E) -> Self::E {
        (self.f.add(&a.0, &b.0), self.f.add(&a.1, &b.1))
    }
    fn sub(&self, a: &Self::E, b: &Self::E) -> Self::E {
        (self.f.sub(&a.0, &b.0), self.f.sub(&a.1, &b.1))
    }
    fn neg(&self, a: &Self::E) -> Self::E {
        (self.f.neg(&a.0), self.f.neg(&a.1))
    }
    fn mul(&self, a: &Self::E, b: &Self::E) -> Self::E {
        let f = &self.f;
        let x0y0 = f.mul(&a.0, &b.0);
        let x1y1 = f.mul(&a.1, &b.1);
        let cross = f.sub(&f.sub(&f.mul(&f.add(&a.0, &a.1), &f.add(&b.0, &b.1)), &x0y0), &x1y1);
        (f.add(&x0y0, &f.mul(&self.n, &x1y1)), cross)
    }
}

/// SplitMix64, the lab's seeded generator.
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
        self.next() % n
    }
}

pub type K2E = (K, K);
pub type K4E = (K2E, K2E);

pub struct Tower {
    pub p: u64,
    pub k2: Quad<Kb>,
    pub k4: Quad<Quad<Kb>>,
    pub n_f: u64,
    pub nonsq: K,
    pub inv_n: K,
    pub m: K2E,
    pub inv_m: K2E,
    pub i4: K4E,
    pub z8: K4E,
}

impl Tower {
    pub fn kb(&self) -> &Kb {
        &self.k2.f
    }
    pub fn new(p: u64, f8: &[i64], rng: &mut Rng) -> Tower {
        let kb = Kb::new(p, f8);
        let mut n = 2u64;
        while pow_mod(n, (p - 1) / 2, p) == 1 {
            n += 1;
        }
        let nonsq = kb.c(n as i64);
        let inv_n = kb.inv(&nonsq);
        let k2 = Quad { f: kb.clone(), n: nonsq };
        // m: a random non-square of K2
        let m = loop {
            let mut a = [0u64; D];
            let mut b = [0u64; D];
            for i in 0..D {
                a[i] = rng.below(p);
                b[i] = rng.below(p);
            }
            let cand: K2E = (a, b);
            if !k2.is_zero(&cand) && !is_square_k2(&k2, &cand) {
                break cand;
            }
        };
        let inv_m = inv_k2(&k2, &m);
        let k4 = Quad { f: Quad { f: kb.clone(), n: nonsq }, n: m };
        let mut t = Tower {
            p,
            k2,
            k4,
            n_f: n,
            nonsq,
            inv_n,
            m,
            inv_m,
            i4: ((kb.zero(), kb.zero()), (kb.zero(), kb.zero())),
            z8: ((kb.zero(), kb.zero()), (kb.zero(), kb.zero())),
        };
        let minus1 = t.kb().c(-1);
        let h = t.sqrt_k_to_k2(&minus1);
        t.i4 = (h, t.k2.zero());
        t.z8 = t.fourth_root(&minus1);
        t
    }

    pub fn emb_k4(&self, d: &K) -> K4E {
        ((*d, self.kb().zero()), self.k2.zero())
    }

    pub fn sqrt_k_to_k2(&self, d: &K) -> K2E {
        let kb = self.kb();
        if kb.is_square(d) {
            return (kb.sqrt(d, &self.nonsq), kb.zero());
        }
        let dn = kb.mul(d, &self.nonsq);
        let r = kb.sqrt(&dn, &self.nonsq);
        (kb.zero(), kb.mul(&r, &self.inv_n)) // (r / n) s squares to d
    }

    pub fn sqrt_k2(&self, a: &K2E) -> K2E {
        let kb = self.kb();
        let n = &self.nonsq;
        if kb.is_zero(&a.1) {
            if kb.is_square(&a.0) {
                return (kb.sqrt(&a.0, n), kb.zero());
            }
            return (kb.zero(), kb.sqrt(&kb.mul(&a.0, &self.inv_n), n));
        }
        let norm = kb.sub(&kb.mul(&a.0, &a.0), &kb.mul(n, &kb.mul(&a.1, &a.1)));
        let r = kb.sqrt(&norm, n);
        let inv2 = kb.c(((self.p + 1) / 2) as i64);
        for sgn in 0..2 {
            let num = if sgn == 0 { kb.add(&a.0, &r) } else { kb.sub(&a.0, &r) };
            let t = kb.mul(&num, &inv2);
            if kb.is_square(&t) {
                let x0 = kb.sqrt(&t, n);
                if kb.is_zero(&x0) {
                    continue;
                }
                let x1 = kb.mul(&a.1, &kb.inv(&kb.add(&x0, &x0)));
                let res = (x0, x1);
                debug_assert!(self.k2.mul(&res, &res) == *a);
                return res;
            }
        }
        panic!("sqrt_k2: element is not a square in K2");
    }

    pub fn sqrt_k2_to_k4(&self, h: &K2E) -> K4E {
        if is_square_k2(&self.k2, h) {
            return (self.sqrt_k2(h), self.k2.zero());
        }
        let hm = self.k2.mul(h, &self.m);
        let r = self.sqrt_k2(&hm);
        (self.k2.zero(), self.k2.mul(&r, &self.inv_m))
    }

    /// A fourth root of d in K4 (d in K).
    pub fn fourth_root(&self, d: &K) -> K4E {
        let h = self.sqrt_k_to_k2(d);
        let r = self.sqrt_k2_to_k4(&h);
        debug_assert!({
            let r2 = self.k4.mul(&r, &r);
            self.k4.mul(&r2, &r2) == self.emb_k4(d)
        });
        r
    }
}

pub fn is_square_k2(k2: &Quad<Kb>, a: &K2E) -> bool {
    let kb = &k2.f;
    let norm = kb.sub(&kb.mul(&a.0, &a.0), &kb.mul(&k2.n, &kb.mul(&a.1, &a.1)));
    kb.is_square(&norm)
}

pub fn inv_k2(k2: &Quad<Kb>, a: &K2E) -> K2E {
    let kb = &k2.f;
    let norm = kb.sub(&kb.mul(&a.0, &a.0), &kb.mul(&k2.n, &kb.mul(&a.1, &a.1)));
    let ni = kb.inv(&norm);
    (kb.mul(&a.0, &ni), kb.neg(&kb.mul(&a.1, &ni)))
}

pub fn pow_mod(mut b: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    b %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = ((r as u128 * b as u128) % p as u128) as u64;
        }
        b = ((b as u128 * b as u128) % p as u128) as u64;
        e >>= 1;
    }
    r
}

/// Legendre symbol of x mod p: 0, 1 or -1.
pub fn legendre(x: i64, p: u64) -> i32 {
    let x = x.rem_euclid(p as i64) as u64;
    if x == 0 {
        0
    } else if pow_mod(x, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}

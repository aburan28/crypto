//! Finite-field tower F_p[z]/(f) -> K2 = Kb[s]/(s^2-n) -> K4 = K2[w]/(w^2-m), written from the
//! specification (fpeval.py class Tower), with its own arithmetic and u64/u128 integers.

use crate::rng::SplitMix64;

pub trait Field {
    type E: Clone + PartialEq + std::fmt::Debug;
    fn zero(&self) -> Self::E;
    fn one(&self) -> Self::E;
    fn add(&self, a: &Self::E, b: &Self::E) -> Self::E;
    fn sub(&self, a: &Self::E, b: &Self::E) -> Self::E;
    fn neg(&self, a: &Self::E) -> Self::E;
    fn mul(&self, a: &Self::E, b: &Self::E) -> Self::E;
    fn from_u64(&self, x: u64) -> Self::E;
    /// Number of elements; panics if it does not fit in u128.
    fn order(&self) -> u128;
}

pub fn pow<F: Field>(f: &F, a: &F::E, mut e: u128) -> F::E {
    let mut r = f.one();
    let mut b = a.clone();
    while e > 0 {
        if e & 1 == 1 {
            r = f.mul(&r, &b);
        }
        e >>= 1;
        if e > 0 {
            b = f.mul(&b, &b);
        }
    }
    r
}

pub fn is_zero<F: Field>(f: &F, a: &F::E) -> bool {
    *a == f.zero()
}

pub fn inv<F: Field>(f: &F, a: &F::E) -> F::E {
    assert!(!is_zero(f, a), "inverse of zero");
    pow(f, a, f.order() - 2)
}

pub fn is_square<F: Field>(f: &F, a: &F::E) -> bool {
    if is_zero(f, a) {
        return true;
    }
    pow(f, a, (f.order() - 1) / 2) == f.one()
}

/// Square root of a square `a` (odd order field); `nonsq` is a non-square.
pub fn tonelli<F: Field>(f: &F, a: &F::E, nonsq: &F::E) -> F::E {
    if is_zero(f, a) {
        return f.zero();
    }
    let q = f.order();
    let mut qq = q - 1;
    let mut s = 0u32;
    while qq % 2 == 0 {
        qq /= 2;
        s += 1;
    }
    let one = f.one();
    let mut z = pow(f, nonsq, qq);
    let mut x = pow(f, a, (qq + 1) / 2);
    let mut t = pow(f, a, qq);
    let mut m = s;
    while t != one {
        let mut i = 0u32;
        let mut tt = t.clone();
        while tt != one {
            tt = f.mul(&tt, &tt);
            i += 1;
            assert!(i < m, "tonelli: not a square");
        }
        let mut b = z.clone();
        for _ in 0..(m - i - 1) {
            b = f.mul(&b, &b);
        }
        x = f.mul(&x, &b);
        z = f.mul(&b, &b);
        t = f.mul(&t, &z);
        m = i;
    }
    assert!(f.mul(&x, &x) == *a, "tonelli: result is not a root");
    x
}

// ---------------------------------------------------------------- Kb = F_p[z]/(f), degree 7

pub const D: usize = 7;
pub type KE = [u64; D];

#[derive(Clone)]
pub struct Kb {
    pub p: u64,
    pub f: [u64; D], // z^7 = -(f[0] + f[1] z + ... + f[6] z^6)
}

impl Field for Kb {
    type E = KE;
    fn zero(&self) -> KE {
        [0; D]
    }
    fn one(&self) -> KE {
        let mut o = [0; D];
        o[0] = 1;
        o
    }
    fn add(&self, a: &KE, b: &KE) -> KE {
        let mut o = [0; D];
        for i in 0..D {
            o[i] = (a[i] + b[i]) % self.p;
        }
        o
    }
    fn sub(&self, a: &KE, b: &KE) -> KE {
        let mut o = [0; D];
        for i in 0..D {
            o[i] = (a[i] + self.p - b[i]) % self.p;
        }
        o
    }
    fn neg(&self, a: &KE) -> KE {
        let mut o = [0; D];
        for i in 0..D {
            o[i] = (self.p - a[i]) % self.p;
        }
        o
    }
    fn mul(&self, a: &KE, b: &KE) -> KE {
        let p = self.p;
        let mut r = [0u64; 2 * D - 1];
        for i in 0..D {
            if a[i] == 0 {
                continue;
            }
            for j in 0..D {
                r[i + j] += a[i] * b[j];
            }
        }
        // p < 2^29 is asserted in Tower::new, so every accumulator stays below 2^62.
        for k in (D..2 * D - 1).rev() {
            let t = r[k] % p;
            if t != 0 {
                let nt = p - t;
                for j in 0..D {
                    r[k - D + j] += nt * self.f[j];
                }
            }
        }
        let mut o = [0; D];
        for i in 0..D {
            o[i] = r[i] % p;
        }
        o
    }
    fn from_u64(&self, x: u64) -> KE {
        let mut o = [0; D];
        o[0] = x % self.p;
        o
    }
    fn order(&self) -> u128 {
        (self.p as u128).pow(D as u32)
    }
}

// ---------------------------------------------------------------- Quad<F> = F[s]/(s^2 - n)

pub struct Quad<F: Field> {
    pub base: F,
    pub n: F::E,
}

impl<F: Field> Quad<F> {
    pub fn emb(&self, x: &F::E) -> (F::E, F::E) {
        (x.clone(), self.base.zero())
    }
}

impl<F: Field> Field for Quad<F> {
    type E = (F::E, F::E);
    fn zero(&self) -> Self::E {
        (self.base.zero(), self.base.zero())
    }
    fn one(&self) -> Self::E {
        (self.base.one(), self.base.zero())
    }
    fn add(&self, a: &Self::E, b: &Self::E) -> Self::E {
        (self.base.add(&a.0, &b.0), self.base.add(&a.1, &b.1))
    }
    fn sub(&self, a: &Self::E, b: &Self::E) -> Self::E {
        (self.base.sub(&a.0, &b.0), self.base.sub(&a.1, &b.1))
    }
    fn neg(&self, a: &Self::E) -> Self::E {
        (self.base.neg(&a.0), self.base.neg(&a.1))
    }
    fn mul(&self, a: &Self::E, b: &Self::E) -> Self::E {
        let f = &self.base;
        // (a0 + a1 s)(b0 + b1 s) = a0 b0 + n a1 b1 + (a0 b1 + a1 b0) s
        let a0b0 = f.mul(&a.0, &b.0);
        let a1b1 = f.mul(&a.1, &b.1);
        let a0b1 = f.mul(&a.0, &b.1);
        let a1b0 = f.mul(&a.1, &b.0);
        (f.add(&a0b0, &f.mul(&self.n, &a1b1)), f.add(&a0b1, &a1b0))
    }
    fn from_u64(&self, x: u64) -> Self::E {
        (self.base.from_u64(x), self.base.zero())
    }
    fn order(&self) -> u128 {
        let q = self.base.order();
        q.checked_mul(q).expect("field order does not fit in u128")
    }
}

pub type K2 = Quad<Kb>;
pub type K2E = (KE, KE);
pub type K4 = Quad<Quad<Kb>>;
pub type K4E = (K2E, K2E);

pub fn legendre(x: u64, p: u64) -> i32 {
    let x = x % p;
    if x == 0 {
        return 0;
    }
    let mut r = 1u128;
    let mut b = x as u128;
    let mut e = (p - 1) / 2;
    let pp = p as u128;
    while e > 0 {
        if e & 1 == 1 {
            r = r * b % pp;
        }
        b = b * b % pp;
        e >>= 1;
    }
    if r == 1 {
        1
    } else {
        -1
    }
}

pub struct Tower {
    pub p: u64,
    pub n: u64,
    pub k4: K4,
    pub inv_n: KE,
    pub inv_m: K2E,
    pub m: K2E,
    pub i4: K4E,
    pub z8: K4E,
}

pub enum NMode {
    Smallest,
    Random,
}

impl Tower {
    pub fn kb(&self) -> &Kb {
        &self.k4.base.base
    }
    pub fn k2(&self) -> &K2 {
        &self.k4.base
    }

    /// `f` is the 8 coefficients, low to high, monic of degree 7 and irreducible over F_p.
    pub fn new(p: u64, f: &[u64; 8], rng: &mut SplitMix64, nmode: &NMode) -> Tower {
        assert!(p < (1u64 << 29), "replay supports p < 2^29 (u64 accumulators)");
        assert!(f[7] == 1, "f must be monic");
        let n = match nmode {
            NMode::Smallest => {
                let mut n = 2u64;
                while legendre(n, p) == 1 {
                    n += 1;
                }
                n
            }
            NMode::Random => loop {
                let n = 2 + rng.below(p - 2);
                if legendre(n, p) == -1 {
                    break n;
                }
            },
        };
        let mut fl = [0u64; 7];
        fl.copy_from_slice(&f[0..7]);
        let kb = Kb { p, f: fl };
        let nk = kb.from_u64(n);
        assert!(!is_square(&kb, &nk), "n must stay a non-square in Kb");
        let inv_n = inv(&kb, &nk);
        let k2 = Quad { base: kb, n: nk };
        // random non-square m of K2
        let m = loop {
            let mut a = [0u64; D];
            let mut b = [0u64; D];
            for i in 0..D {
                a[i] = rng.below(p);
            }
            for i in 0..D {
                b[i] = rng.below(p);
            }
            let cand = (a, b);
            if !is_zero(&k2, &cand) && !is_square(&k2, &cand) {
                break cand;
            }
        };
        let inv_m = inv(&k2, &m);
        let k4 = Quad { base: k2, n: m };
        let mut t = Tower {
            p,
            n,
            k4,
            inv_n,
            inv_m,
            m,
            i4: ((([0; D], [0; D])), (([0; D], [0; D]))),
            z8: ((([0; D], [0; D])), (([0; D], [0; D]))),
        };
        let minus_one = t.kb().from_u64(p - 1);
        let h = t.sqrt_k_to_k2(&minus_one); // sqrt(-1) in K2
        t.i4 = t.k4.emb(&h);
        t.z8 = t.sqrt_k2_to_k4(&h); // fourth root of -1
        t
    }

    pub fn sqrt_k_to_k2(&self, d: &KE) -> K2E {
        let kb = self.kb();
        let nk = kb.from_u64(self.n);
        if is_square(kb, d) {
            (tonelli(kb, d, &nk), kb.zero())
        } else {
            let dn = kb.mul(d, &nk);
            let r = tonelli(kb, &dn, &nk);
            (kb.zero(), kb.mul(&r, &self.inv_n))
        }
    }

    pub fn sqrt_k2_to_k4(&self, h: &K2E) -> K4E {
        let k2 = self.k2();
        if is_square(k2, h) {
            (tonelli(k2, h, &self.m), k2.zero())
        } else {
            let hm = k2.mul(h, &self.m);
            let r = tonelli(k2, &hm, &self.m);
            (k2.zero(), k2.mul(&r, &self.inv_m))
        }
    }

    /// A fourth root of d in K4, verified r^4 = d.
    pub fn fourth_root(&self, d: &KE) -> K4E {
        let h = self.sqrt_k_to_k2(d);
        let r = self.sqrt_k2_to_k4(&h);
        let r2 = self.k4.mul(&r, &r);
        let r4 = self.k4.mul(&r2, &r2);
        let dk4 = self.k4.emb(&self.k2().emb(d));
        assert!(r4 == dk4, "fourth root failed r^4 = d");
        r
    }

    pub fn in_fp(&self, v: &K4E) -> Option<u64> {
        let z = [0u64; D];
        let ((a0, a1), (b0, b1)) = v;
        if *a1 == z && *b0 == z && *b1 == z && a0[1..].iter().all(|&x| x == 0) {
            Some(a0[0])
        } else {
            None
        }
    }
}

/// z^(p^i), i = 0..6, as elements of Kb (z = class of x).
pub fn frobenius_roots(kb: &Kb) -> [KE; 7] {
    let mut z = [0u64; D];
    z[1] = 1;
    let mut roots = [[0u64; D]; 7];
    roots[0] = z;
    for i in 1..7 {
        roots[i] = pow(kb, &roots[i - 1], kb.p as u128);
    }
    assert!(pow(kb, &roots[6], kb.p as u128) == z, "z^(p^7) != z: f is not irreducible of degree 7");
    roots
}

/// f irreducible of degree 7 over F_p: no root in F_p and x^(p^7) = x mod f (7 is prime).
pub fn is_irreducible_septic(p: u64, f: &[u64; 8]) -> bool {
    if f[7] != 1 {
        return false;
    }
    for x in 0..p {
        let mut v = 0u128;
        for i in (0..8).rev() {
            v = (v * x as u128 + f[i] as u128) % p as u128;
        }
        if v == 0 {
            return false;
        }
    }
    let mut fl = [0u64; 7];
    fl.copy_from_slice(&f[0..7]);
    let kb = Kb { p, f: fl };
    let mut z = [0u64; D];
    z[1] = 1;
    let mut a = z;
    for _ in 0..7 {
        a = pow(&kb, &a, p as u128);
    }
    a == z
}

//! Finite fields F_{p^N} = F_p[x]/(g), g monic irreducible of degree N, built from scratch.
//! Elements are `[u64; N]` (coefficients of 1, x, .., x^{N-1}), p < 2^16 so products never overflow.

use crate::util::Rng;
use std::sync::OnceLock;

pub type El<const N: usize> = [u64; N];

// ---------------------------------------------------------------- big naturals (little endian u64 limbs)

pub type Big = Vec<u64>;

pub fn big_trim(a: &mut Big) {
    while a.len() > 1 && *a.last().unwrap() == 0 {
        a.pop();
    }
}
pub fn big_mul_small(a: &Big, m: u64) -> Big {
    let mut out = Vec::with_capacity(a.len() + 1);
    let mut carry: u128 = 0;
    for &x in a {
        let t = x as u128 * m as u128 + carry;
        out.push(t as u64);
        carry = t >> 64;
    }
    if carry > 0 {
        out.push(carry as u64);
    }
    out
}
pub fn big_add_small(a: &Big, s: u64) -> Big {
    let mut out = a.clone();
    let mut carry = s as u128;
    for x in out.iter_mut() {
        let t = *x as u128 + carry;
        *x = t as u64;
        carry = t >> 64;
        if carry == 0 {
            break;
        }
    }
    if carry > 0 {
        out.push(carry as u64);
    }
    out
}
pub fn big_sub_small(a: &Big, s: u64) -> Big {
    let mut out = a.clone();
    let mut borrow = s as u128;
    for x in out.iter_mut() {
        if borrow == 0 {
            break;
        }
        let cur = *x as u128;
        if cur >= borrow {
            *x = (cur - borrow) as u64;
            borrow = 0;
        } else {
            *x = (cur + (1u128 << 64) - borrow) as u64;
            borrow = 1;
        }
    }
    assert!(borrow == 0, "big_sub_small underflow");
    big_trim(&mut out);
    out
}
pub fn big_shr(a: &Big, k: u32) -> Big {
    assert!(k < 64);
    if k == 0 {
        return a.clone();
    }
    let mut out = Vec::with_capacity(a.len());
    for i in 0..a.len() {
        let lo = a[i] >> k;
        let hi = if i + 1 < a.len() { a[i + 1] << (64 - k) } else { 0 };
        out.push(lo | hi);
    }
    big_trim(&mut out);
    out
}
pub fn big_bitlen(a: &Big) -> usize {
    let mut n = a.len();
    while n > 1 && a[n - 1] == 0 {
        n -= 1;
    }
    if n == 1 && a[0] == 0 {
        return 0;
    }
    64 * (n - 1) + (64 - a[n - 1].leading_zeros() as usize)
}
pub fn big_bit(a: &Big, i: usize) -> bool {
    (a[i / 64] >> (i % 64)) & 1 == 1
}
pub fn big_pow_small(base: u64, n: u32) -> Big {
    let mut r: Big = vec![1];
    for _ in 0..n {
        r = big_mul_small(&r, base);
    }
    r
}
pub fn big_is_even(a: &Big) -> bool {
    a[0] & 1 == 0
}
pub fn big_to_u128(a: &Big) -> u128 {
    let mut t = a.clone();
    big_trim(&mut t);
    assert!(t.len() <= 2, "big_to_u128 overflow");
    t[0] as u128 | (if t.len() > 1 { (t[1] as u128) << 64 } else { 0 })
}

// ---------------------------------------------------------------- polynomials over F_p (Vec<u64>, low to high, trimmed)

pub fn fp_pow(mut b: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64 % p;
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
pub fn fp_inv(a: u64, p: u64) -> u64 {
    assert!(a % p != 0, "fp_inv(0)");
    fp_pow(a, p - 2, p)
}
fn ptrim(a: &mut Vec<u64>) {
    while let Some(&0) = a.last() {
        a.pop();
    }
}
pub fn pf_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut r = vec![0u64; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            r[i + j] = (r[i + j] + x * y) % p;
        }
    }
    ptrim(&mut r);
    r
}
pub fn pf_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut r = vec![0u64; n];
    for i in 0..n {
        let x = if i < a.len() { a[i] } else { 0 };
        let y = if i < b.len() { b[i] } else { 0 };
        r[i] = (x + p - y) % p;
    }
    ptrim(&mut r);
    r
}
pub fn pf_divmod(a: &[u64], b: &[u64], p: u64) -> (Vec<u64>, Vec<u64>) {
    assert!(!b.is_empty());
    let mut r = a.to_vec();
    ptrim(&mut r);
    let db = b.len() - 1;
    let lead_inv = fp_inv(*b.last().unwrap(), p);
    if r.len() < b.len() {
        return (vec![], r);
    }
    let mut q = vec![0u64; r.len() - db];
    while r.len() >= b.len() {
        let dr = r.len() - 1;
        let c = r[dr] * lead_inv % p;
        q[dr - db] = c;
        for j in 0..=db {
            r[dr - db + j] = (r[dr - db + j] + (p - c) * b[j]) % p;
        }
        ptrim(&mut r);
        if r.is_empty() {
            break;
        }
    }
    ptrim(&mut q);
    (q, r)
}
pub fn pf_gcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    ptrim(&mut x);
    ptrim(&mut y);
    while !y.is_empty() {
        let (_, r) = pf_divmod(&x, &y, p);
        x = y;
        y = r;
    }
    x
}

fn prime_factors(mut n: usize) -> Vec<usize> {
    let mut v = vec![];
    let mut d = 2;
    while d * d <= n {
        if n % d == 0 {
            v.push(d);
            while n % d == 0 {
                n /= d;
            }
        }
        d += 1;
    }
    if n > 1 {
        v.push(n);
    }
    v
}

// ---------------------------------------------------------------- the field

pub struct Ctx<const N: usize> {
    pub p: u64,
    /// low coefficients g_0..g_{N-1} of the monic modulus x^N + sum g_i x^i
    pub g: Vec<u64>,
    h: [u64; N],
    ftab: Vec<[u64; N]>,
    pub qm1: Big,
    ts: OnceLock<TsData<N>>,
}

struct TsData<const N: usize> {
    s: u32,
    m: Big,
    mp1h: Big,
    c: El<N>,
}

impl<const N: usize> Ctx<N> {
    /// Ring F_p[x]/(x^N + sum g_i x^i); a field iff g is irreducible (see `random_irreducible`).
    pub fn with_modulus(p: u64, g: &[u64]) -> Self {
        assert!(g.len() == N && N >= 1 && 2 * N - 1 <= W);
        assert!(p < (1 << 16) && p % 2 == 1);
        let mut h = [0u64; N];
        for i in 0..N {
            h[i] = (p - g[i] % p) % p;
        }
        let mut c = Ctx { p, g: g.to_vec(), h, ftab: vec![], qm1: big_sub_small(&big_pow_small(p, N as u32), 1), ts: OnceLock::new() };
        let x = c.x();
        let xp = c.pow_u64(&x, p);
        let mut ft = vec![c.one()];
        for j in 1..N {
            let prev = ft[j - 1];
            ft.push(c.mul(&prev, &xp));
        }
        c.ftab = ft;
        c
    }

    pub fn random_irreducible(p: u64, rng: &mut Rng) -> Self {
        loop {
            let mut g = vec![0u64; N];
            for i in 0..N {
                g[i] = rng.below(p);
            }
            if N >= 1 && g[0] == 0 {
                continue;
            }
            let c = Self::with_modulus(p, &g);
            if c.is_irreducible_modulus() {
                return c;
            }
        }
    }

    /// Rabin's test for the modulus: x^{p^N} = x and gcd(x^{p^{N/r}} - x, g) = 1 for each prime r | N.
    pub fn is_irreducible_modulus(&self) -> bool {
        let x = self.x();
        let mut gpoly = self.g.clone();
        gpoly.push(1);
        let mut cur = x;
        let mut pows: Vec<El<N>> = vec![x]; // pows[k] = x^{p^k}
        for _ in 1..=N {
            cur = self.frob(&cur);
            pows.push(cur);
        }
        if pows[N] != x {
            return false;
        }
        for r in prime_factors(N) {
            let e = pows[N / r];
            let mut d = e.to_vec();
            // d = x^{p^{N/r}} - x
            let xv = x;
            for i in 0..N {
                d[i] = (d[i] + self.p - xv[i]) % self.p;
            }
            ptrim(&mut d);
            let gg = pf_gcd(&gpoly, &d, self.p);
            if gg.len() != 1 {
                return false;
            }
        }
        true
    }

    pub fn zero(&self) -> El<N> {
        [0u64; N]
    }
    pub fn one(&self) -> El<N> {
        let mut a = [0u64; N];
        a[0] = 1 % self.p;
        a
    }
    pub fn x(&self) -> El<N> {
        let mut a = [0u64; N];
        if N == 1 {
            a[0] = self.h[0];
        } else {
            a[1] = 1;
        }
        a
    }
    pub fn c(&self, v: i64) -> El<N> {
        let mut a = [0u64; N];
        a[0] = v.rem_euclid(self.p as i64) as u64;
        a
    }
    pub fn is_zero(&self, a: &El<N>) -> bool {
        a.iter().all(|&x| x == 0)
    }
    pub fn add(&self, a: &El<N>, b: &El<N>) -> El<N> {
        let mut r = [0u64; N];
        for i in 0..N {
            let s = a[i] + b[i];
            r[i] = if s >= self.p { s - self.p } else { s };
        }
        r
    }
    pub fn sub(&self, a: &El<N>, b: &El<N>) -> El<N> {
        let mut r = [0u64; N];
        for i in 0..N {
            r[i] = if a[i] >= b[i] { a[i] - b[i] } else { a[i] + self.p - b[i] };
        }
        r
    }
    pub fn neg(&self, a: &El<N>) -> El<N> {
        let mut r = [0u64; N];
        for i in 0..N {
            r[i] = if a[i] == 0 { 0 } else { self.p - a[i] };
        }
        r
    }
    pub fn scale(&self, a: &El<N>, s: u64) -> El<N> {
        let mut r = [0u64; N];
        let s = s % self.p;
        for i in 0..N {
            r[i] = a[i] * s % self.p;
        }
        r
    }
    pub fn mul(&self, a: &El<N>, b: &El<N>) -> El<N> {
        let mut t = [0u64; W];
        for i in 0..N {
            let ai = a[i];
            if ai == 0 {
                continue;
            }
            for j in 0..N {
                t[i + j] += ai * b[j];
            }
        }
        if N > 1 {
            for i in (N..2 * N - 1).rev() {
                let c = t[i] % self.p;
                if c != 0 {
                    for j in 0..N {
                        t[i - N + j] += c * self.h[j];
                    }
                }
            }
        }
        let mut r = [0u64; N];
        for i in 0..N {
            r[i] = t[i] % self.p;
        }
        r
    }
    pub fn sqr(&self, a: &El<N>) -> El<N> {
        self.mul(a, a)
    }
    pub fn pow_u64(&self, a: &El<N>, mut e: u64) -> El<N> {
        let mut r = self.one();
        let mut b = *a;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(&r, &b);
            }
            e >>= 1;
            if e > 0 {
                b = self.mul(&b, &b);
            }
        }
        r
    }
    pub fn pow_big(&self, a: &El<N>, e: &Big) -> El<N> {
        let n = big_bitlen(e);
        let mut r = self.one();
        for i in (0..n).rev() {
            r = self.mul(&r, &r);
            if big_bit(e, i) {
                r = self.mul(&r, a);
            }
        }
        r
    }
    /// a^p via the precomputed table of (x^j)^p.
    pub fn frob(&self, a: &El<N>) -> El<N> {
        let mut t = [0u64; N];
        for j in 0..N {
            let aj = a[j];
            if aj == 0 {
                continue;
            }
            for k in 0..N {
                t[k] += aj * self.ftab[j][k];
            }
        }
        let mut r = [0u64; N];
        for k in 0..N {
            r[k] = t[k] % self.p;
        }
        r
    }
    pub fn frob_k(&self, a: &El<N>, k: usize) -> El<N> {
        let mut r = *a;
        for _ in 0..k {
            r = self.frob(&r);
        }
        r
    }
    /// Norm to F_p (as an integer); asserts the product lies in F_p.
    pub fn norm(&self, a: &El<N>) -> u64 {
        let mut r = *a;
        let mut cur = *a;
        for _ in 1..N {
            cur = self.frob(&cur);
            r = self.mul(&r, &cur);
        }
        assert!(r[1..].iter().all(|&x| x == 0), "norm not in F_p");
        r[0]
    }
    /// Inverse by the extended Euclidean algorithm on F_p[x].
    pub fn inv(&self, a: &El<N>) -> El<N> {
        assert!(!self.is_zero(a), "inverse of zero");
        let p = self.p;
        let mut gpoly = self.g.clone();
        gpoly.push(1);
        let mut r0 = gpoly;
        let mut r1: Vec<u64> = a.to_vec();
        ptrim(&mut r1);
        let mut t0: Vec<u64> = vec![];
        let mut t1: Vec<u64> = vec![1];
        while !r1.is_empty() {
            let (q, r) = pf_divmod(&r0, &r1, p);
            let t2 = pf_sub(&t0, &pf_mul(&q, &t1, p), p);
            r0 = r1;
            r1 = r;
            t0 = t1;
            t1 = t2;
        }
        assert!(r0.len() == 1, "modulus not coprime to element (modulus reducible?)");
        let ci = fp_inv(r0[0], p);
        let mut out = [0u64; N];
        for (i, &c) in t0.iter().enumerate() {
            assert!(i < N, "inverse degree overflow");
            out[i] = c * ci % p;
        }
        out
    }
    pub fn random(&self, rng: &mut Rng) -> El<N> {
        let mut a = [0u64; N];
        for i in 0..N {
            a[i] = rng.below(self.p);
        }
        a
    }
    pub fn is_square(&self, a: &El<N>) -> bool {
        if self.is_zero(a) {
            return true;
        }
        let e = big_shr(&self.qm1, 1);
        self.pow_big(a, &e) == self.one()
    }
    /// Square root by Tonelli-Shanks; None if `a` is not a square.
    pub fn sqrt(&self, a: &El<N>) -> Option<El<N>> {
        if self.is_zero(a) {
            return Some(self.zero());
        }
        if !self.is_square(a) {
            return None;
        }
        let ts = self.ts.get_or_init(|| {
            let mut m = self.qm1.clone();
            let mut s = 0u32;
            while big_is_even(&m) {
                m = big_shr(&m, 1);
                s += 1;
            }
            let mp1h = big_shr(&big_add_small(&m, 1), 1);
            // deterministic non-residue search
            let half = big_shr(&self.qm1, 1);
            let mut k = 1u64;
            let z = loop {
                let mut cand = [0u64; N];
                cand[0] = k % self.p;
                if N > 1 {
                    cand[1] = (k / self.p + 1) % self.p;
                }
                if !self.is_zero(&cand) && self.pow_big(&cand, &half) != self.one() {
                    break cand;
                }
                k += 1;
                assert!(k < 100000, "no non-residue found");
            };
            let c = self.pow_big(&z, &m);
            TsData { s, m, mp1h, c }
        });
        let one = self.one();
        let mut c = ts.c;
        let mut t = self.pow_big(a, &ts.m);
        let mut r = self.pow_big(a, &ts.mp1h);
        let mut mm = ts.s;
        loop {
            if t == one {
                return Some(r);
            }
            let mut i = 0u32;
            let mut tt = t;
            while tt != one {
                tt = self.mul(&tt, &tt);
                i += 1;
                assert!(i < mm + 1, "tonelli-shanks: bad input");
            }
            let mut b = c;
            for _ in 0..(mm - i - 1) {
                b = self.mul(&b, &b);
            }
            r = self.mul(&r, &b);
            c = self.mul(&b, &b);
            t = self.mul(&t, &c);
            mm = i;
        }
    }
}

pub const W: usize = 128;

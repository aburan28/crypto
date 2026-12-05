//! Prime-order genus-3 curves y^2 = f(x), f monic irreducible septic over F_p:
//! Rabin irreducibility, point counts N1..N3, Frobenius charpoly and #J
//! (`research/g3_transfer_gates_20261120/census.py`, ported). N_r uses
//! N_r = p^r + 1 + sum_{x in F_{p^r}} chi(f(x)) (one point at infinity, odd degree),
//! with the sum over F_{p^r} by forward differences in the F_p-coordinate and a
//! square bitset of F_{p^r} (an independent route to the same count).

use crate::ff::{modpow, Rng};

// ------------------------------------------------------------ F_p[x] polynomials (low first)

pub fn trim(mut a: Vec<u64>) -> Vec<u64> {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}

pub fn pmul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut r = vec![0u64; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        if x == 0 {
            continue;
        }
        for (j, &y) in b.iter().enumerate() {
            r[i + j] = (r[i + j] + x * y) % p;
        }
    }
    trim(r)
}

pub fn pmod(a: &[u64], m: &[u64], p: u64) -> Vec<u64> {
    let mut a = trim(a.to_vec());
    let m = trim(m.to_vec());
    let dm = m.len() - 1;
    let inv_lead = modpow(m[dm], p - 2, p);
    while a.len() > dm {
        let k = a.len() - 1;
        let c = a[k] * inv_lead % p;
        if c != 0 {
            for j in 0..=dm {
                a[k - dm + j] = (a[k - dm + j] + p - c * m[j] % p) % p;
            }
        }
        a.pop();
        a = trim(a);
    }
    a
}

pub fn psub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut r = vec![0u64; n];
    for i in 0..n {
        let x = *a.get(i).unwrap_or(&0);
        let y = *b.get(i).unwrap_or(&0);
        r[i] = (x + p - y) % p;
    }
    trim(r)
}

pub fn pgcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut a = trim(a.to_vec());
    let mut b = trim(b.to_vec());
    while !b.is_empty() {
        let r = pmod(&a, &b, p);
        a = b;
        b = r;
    }
    a
}

pub fn ppowmod(a: &[u64], mut e: u64, m: &[u64], p: u64) -> Vec<u64> {
    let mut r = vec![1u64];
    let mut b = pmod(a, m, p);
    while e > 0 {
        if e & 1 == 1 {
            r = pmod(&pmul(&r, &b, p), m, p);
        }
        b = pmod(&pmul(&b, &b, p), m, p);
        e >>= 1;
    }
    r
}

/// Rabin test for f monic over F_p (census.is_irreducible).
pub fn is_irreducible(f: &[u64], p: u64) -> bool {
    let n = f.len() - 1;
    let x = vec![0u64, 1];
    let mut xp = x.clone();
    for _ in 1..=n / 2 {
        xp = ppowmod(&xp, p, f, p);
        if pgcd(f, &psub(&xp, &x, p), p).len() > 1 {
            return false;
        }
    }
    true
}

pub fn random_irreducible_septic(rng: &mut Rng, p: u64) -> Vec<u64> {
    loop {
        let mut f: Vec<u64> = (0..7).map(|_| rng.below(p)).collect();
        f.push(1);
        if f[0] != 0 && is_irreducible(&f, p) {
            return f;
        }
    }
}

// ------------------------------------------------------------ F_{p^r}, r <= 3

pub struct Ext {
    pub p: u64,
    pub r: usize,
    pub g: [u64; 4], // monic irreducible of degree r, low first
    pub sq: Vec<u64>, // bitset: bit idx set iff element idx is a nonzero square
}

impl Ext {
    pub fn new(p: u64, r: usize) -> Self {
        // first monic irreducible of degree r in lexicographic order of (g_0 .. g_{r-1})
        let mut g = [0u64; 4];
        g[r] = 1;
        let total = p.pow(r as u32);
        let mut found = false;
        for code in 0..total {
            let mut c = code;
            for i in 0..r {
                g[i] = c % p;
                c /= p;
            }
            let gv: Vec<u64> = g[..=r].to_vec();
            if gv[0] != 0 && (r == 1 || is_irreducible(&gv, p)) {
                found = true;
                break;
            }
        }
        assert!(found);
        let q = total as usize;
        let mut e = Ext { p, r, g, sq: vec![0u64; q / 64 + 1] };
        // mark squares: a^2 for all nonzero a
        for idx in 1..q {
            let a = e.from_idx(idx);
            let s = e.idx(&e.mul(&a, &a));
            e.sq[s / 64] |= 1u64 << (s % 64);
        }
        e
    }
    pub fn from_idx(&self, mut idx: usize) -> [u64; 3] {
        let mut a = [0u64; 3];
        for i in 0..self.r {
            a[i] = (idx as u64) % self.p;
            idx /= self.p as usize;
        }
        a
    }
    pub fn idx(&self, a: &[u64; 3]) -> usize {
        let mut v = 0usize;
        for i in (0..self.r).rev() {
            v = v * self.p as usize + a[i] as usize;
        }
        v
    }
    pub fn mul(&self, a: &[u64; 3], b: &[u64; 3]) -> [u64; 3] {
        let (p, r) = (self.p, self.r);
        let mut t = [0u64; 5];
        for i in 0..r {
            for j in 0..r {
                t[i + j] += a[i] * b[j];
            }
        }
        for k in (r..2 * r - 1).rev() {
            let c = t[k] % p;
            for j in 0..r {
                t[k - r + j] += c * ((p - self.g[j]) % p);
            }
            t[k] = 0;
        }
        let mut o = [0u64; 3];
        for i in 0..r {
            o[i] = t[i] % p;
        }
        o
    }
    #[inline]
    pub fn chi(&self, a: &[u64; 3]) -> i64 {
        let i = self.idx(a);
        if i == 0 {
            0
        } else if self.sq[i / 64] >> (i % 64) & 1 == 1 {
            1
        } else {
            -1
        }
    }
    fn eval(&self, f: &[u64], x: &[u64; 3]) -> [u64; 3] {
        let mut v = [0u64; 3];
        for &c in f.iter().rev() {
            v = self.mul(&v, x);
            v[0] = (v[0] + c) % self.p;
        }
        v
    }
    fn xprime(&self, xi: usize) -> [u64; 3] {
        let p = self.p;
        let mut xp = [0u64; 3];
        let mut c = xi as u64;
        for i in 1..self.r {
            xp[i] = c % p;
            c /= p;
        }
        xp
    }

    /// sum over c in F_p of chi(f(x' + c)), by forward differences of the degree-7
    /// polynomial c -> f(c + x') (entries stay reduced; one conditional subtraction).
    fn line_sum(&self, f: &[u64], xp: &[u64; 3]) -> i64 {
        let p = self.p;
        let r = self.r;
        let deg = f.len() - 1;
        let mut d: Vec<[u64; 3]> = (0..=deg)
            .map(|j| {
                let mut x = *xp;
                x[0] = j as u64 % p;
                self.eval(f, &x)
            })
            .collect();
        for lvl in 1..=deg {
            for j in (lvl..=deg).rev() {
                for t in 0..r {
                    d[j][t] = (d[j][t] + p - d[j - 1][t]) % p;
                }
            }
        }
        let (pu, p2) = (p as usize, (p * p) as usize);
        let mut s = 0i64;
        for _cc in 0..p {
            let i = d[0][0] as usize + if r > 1 { d[0][1] as usize * pu } else { 0 } + if r > 2 { d[0][2] as usize * p2 } else { 0 };
            if i != 0 {
                s += if self.sq[i >> 6] >> (i & 63) & 1 == 1 { 1 } else { -1 };
            }
            for j in 0..deg {
                for t in 0..r {
                    let v = d[j][t] + d[j + 1][t];
                    d[j][t] = if v >= p { v - p } else { v };
                }
            }
        }
        s
    }

    /// sum over x in F_{p^r} of chi(f(x)), every coset x' + F_p (reference route).
    pub fn char_sum_full(&self, f: &[u64]) -> i64 {
        let nprime = self.p.pow(self.r as u32 - 1) as usize;
        (0..nprime).map(|xi| self.line_sum(f, &self.xprime(xi))).sum()
    }

    /// Same sum. For r = 3, chi(f(x)) is constant on Frobenius orbits (f over F_p) and
    /// Frobenius permutes the cosets x' + F_p, acting on V = F_{p^3}/F_p without nonzero
    /// fixed points (p != 3); so the sum is the F_p line plus 3 x (one coset per orbit).
    pub fn char_sum(&self, f: &[u64]) -> i64 {
        if self.r != 3 || self.p == 3 {
            return self.char_sum_full(f);
        }
        let p = self.p;
        // Frobenius images of y and y^2 (poly basis), constant coordinate dropped
        let mut y = [0u64; 3];
        y[1] = 1;
        let mut yp = [1u64, 0, 0];
        for _ in 0..p {
            yp = self.mul(&yp, &y);
        }
        let y2p = self.mul(&yp, &yp);
        let frob = |xi: usize| -> usize {
            let (a1, a2) = ((xi as u64) % p, (xi as u64) / p);
            let b1 = (a1 * yp[1] + a2 * y2p[1]) % p;
            let b2 = (a1 * yp[2] + a2 * y2p[2]) % p;
            (b1 + b2 * p) as usize
        };
        let mut s = self.line_sum(f, &self.xprime(0));
        let n = (p * p) as usize;
        let mut reps = 0usize;
        for xi in 1..n {
            let i1 = frob(xi);
            let i2 = frob(i1);
            debug_assert_eq!(frob(i2), xi);
            if xi < i1 && xi < i2 {
                s += 3 * self.line_sum(f, &self.xprime(xi));
                reps += 1;
            }
        }
        assert_eq!(3 * reps, n - 1, "Frobenius orbits on V \\ 0 must all have size 3");
        s
    }
}

pub struct Census {
    pub p: u64,
    pub ext: Vec<Ext>, // r = 1, 2, 3
}

impl Census {
    pub fn new(p: u64) -> Self {
        Census { p, ext: (1..=3).map(|r| Ext::new(p, r)).collect() }
    }
    pub fn count_points(&self, f: &[u64]) -> [i128; 3] {
        let p = self.p as i128;
        let mut n = [0i128; 3];
        for r in 0..3 {
            n[r] = p.pow(r as u32 + 1) + 1 + self.ext[r].char_sum(f) as i128;
        }
        n
    }
}

/// P(T) low first, and integrality (census.charpoly_from_counts).
pub fn charpoly_from_counts(p: i128, n: &[i128; 3]) -> ([i128; 7], bool) {
    let s1 = p + 1 - n[0];
    let s2 = p * p + 1 - n[1];
    let s3 = p * p * p + 1 - n[2];
    let e1 = s1;
    let e2n = s1 * s1 - s2;
    let e3n = s1 * s1 * s1 - 3 * s1 * s2 + 2 * s3;
    let integral = e2n.rem_euclid(2) == 0 && e3n.rem_euclid(6) == 0;
    let (e2, e3) = (e2n.div_euclid(2), e3n.div_euclid(6));
    ([p * p * p, -p * p * e1, p * e2, -e3, e2, -e1, 1], integral)
}

pub fn weil_ok(p: i128, pp: &[i128; 7]) -> bool {
    let (e1, e2, e3) = (-pp[5], pp[4], -pp[3]);
    let sp = (p as f64).sqrt();
    (e1.abs() as f64) <= 6.0 * sp + 1e-9 && (e2.abs() as f64) <= 15.0 * p as f64 + 1e-9 && (e3.abs() as f64) <= 20.0 * p as f64 * sp + 1e-9
}

fn mulmod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

fn powmod64(mut b: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1u64;
    b %= m;
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod(r, b, m);
        }
        b = mulmod(b, b, m);
        e >>= 1;
    }
    r
}

/// Deterministic Miller-Rabin for n < 3.3e24 (bases up to 41); #J < 2^40 here.
pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for q in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n % q == 0 {
            return n == q;
        }
    }
    let (mut d, mut s) = (n - 1, 0);
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    'outer: for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = powmod64(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 0..s - 1 {
            x = mulmod(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

//! pplus1-census: the p+1 structure of F_p as a factor-base selector on an
//! ordinary prime-order elliptic curve E/F_p, measured exactly.
//!
//! Every x in F_p other than +-2 is the trace x = z + 1/z of exactly one pair
//! {z, 1/z}, with z in F_p^* (x^2 - 4 a square: the "p-1 half") or z in the
//! norm-one torus mu_{p+1} of F_{p^2} (x^2 - 4 a non-square: the "p+1 half").
//! The p+1 side cuts out abscissa sets with short straight-line membership
//! tests: Dickson fibres {Tr(w h) : h in mu_d}, d | p+1 (D_d(x) = Tr(w^d) on
//! the fibre), their unions over small d, and the subgroup traces Tr(mu_d).
//! This program lifts those sets to a prime-order curve E and measures the
//! additive statistics that index calculus cares about (how many distinct
//! m-fold sums the lifted signed base has, how the sums distribute over E,
//! whether the p+1/p-1 dichotomy of abscissae sees the group law) against
//! random, interval and arithmetic-progression bases of the same size, and
//! lifts the same abscissa sets to the nodal cubic y^2 = x^3 + nu x^2, whose
//! group of nonsingular points IS the torus, as the positive control.
//!
//! No dependencies. Every count is exact; the wall time is not a benchmark.

use std::collections::{HashMap, HashSet};
use std::env;
use std::fmt::Write as _;
use std::time::Instant;

// ---------------------------------------------------------------- PRNG ----

/// SplitMix64 (Steele, Lea, Flood 2014), the stream generator.
struct SplitMix(u64);
impl SplitMix {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        // Rejection sampling, unbiased.
        let zone = u64::MAX - (u64::MAX % n);
        loop {
            let r = self.next();
            if r < zone {
                return r % n;
            }
        }
    }
}

/// FNV-1a 64 over the UTF-8 bytes of a domain string (domain separation).
fn fnv1a(s: &str) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in s.bytes() {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0000_0100_0000_01B3);
    }
    h
}

/// Child stream: master seed xor the domain hash, then SplitMix64.
fn stream(master: u64, domain: &str) -> SplitMix {
    SplitMix(master ^ fnv1a(domain))
}

// ------------------------------------------------------- integer helpers ----

fn mulmod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}
fn powmod(mut b: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1 % m;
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
fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Deterministic Miller-Rabin for n < 2^64 (bases 2..37 suffice).
fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for q in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n.is_multiple_of(q) {
            return n == q;
        }
    }
    let mut d = n - 1;
    let mut s = 0;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    'outer: for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = powmod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mulmod(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

/// Trial-division factorization (n <= 2^40 in practice), as (prime, exponent).
fn factor(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut q = 2u64;
    while q * q <= n {
        if n.is_multiple_of(q) {
            let mut e = 0;
            while n.is_multiple_of(q) {
                n /= q;
                e += 1;
            }
            out.push((q, e));
        }
        q += if q == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

fn divisors(f: &[(u64, u32)]) -> Vec<u64> {
    let mut d = vec![1u64];
    for &(q, e) in f {
        let mut next = Vec::new();
        for &x in &d {
            let mut y = x;
            for _ in 0..=e {
                next.push(y);
                y *= q;
            }
        }
        d = next;
    }
    d.sort_unstable();
    d
}

fn euler_phi(mut n: u64) -> u64 {
    let f = factor(n);
    for &(q, _) in &f {
        n = n / q * (q - 1);
    }
    n
}

// ------------------------------------------------------------- F_p, F_p^2 ----

#[derive(Clone, Copy)]
struct Fp {
    p: u64,
}
impl Fp {
    fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }
    fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }
    fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }
    fn mul(&self, a: u64, b: u64) -> u64 {
        mulmod(a, b, self.p)
    }
    fn pow(&self, b: u64, e: u64) -> u64 {
        powmod(b, e, self.p)
    }
    fn inv(&self, a: u64) -> u64 {
        assert!(a != 0, "inverse of zero");
        self.pow(a, self.p - 2)
    }
    /// Legendre symbol: 1, p-1 (= -1) or 0.
    fn legendre(&self, a: u64) -> u64 {
        self.pow(a, (self.p - 1) / 2)
    }
    /// Tonelli-Shanks. Returns the root r with r <= p - r ("canonical").
    fn sqrt(&self, a: u64) -> Option<u64> {
        let p = self.p;
        if a == 0 {
            return Some(0);
        }
        if self.legendre(a) != 1 {
            return None;
        }
        let r = if p % 4 == 3 {
            self.pow(a, (p + 1) / 4)
        } else {
            let mut q = p - 1;
            let mut s = 0;
            while q.is_multiple_of(2) {
                q /= 2;
                s += 1;
            }
            let mut z = 2;
            while self.legendre(z) != p - 1 {
                z += 1;
            }
            let mut m = s;
            let mut c = self.pow(z, q);
            let mut t = self.pow(a, q);
            let mut r = self.pow(a, q.div_ceil(2));
            while t != 1 {
                let mut i = 0;
                let mut tt = t;
                while tt != 1 {
                    tt = self.mul(tt, tt);
                    i += 1;
                }
                let mut b = c;
                for _ in 0..(m - i - 1) {
                    b = self.mul(b, b);
                }
                m = i;
                c = self.mul(b, b);
                t = self.mul(t, c);
                r = self.mul(r, b);
            }
            r
        };
        debug_assert_eq!(self.mul(r, r), a);
        Some(r.min(p - r))
    }
    fn least_nonsquare(&self) -> u64 {
        (2..self.p)
            .find(|&a| self.legendre(a) == self.p - 1)
            .expect("a non-square")
    }
}

/// F_{p^2} = F_p[s]/(s^2 - nu), nu a non-square. Element u + v s.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct Fp2 {
    u: u64,
    v: u64,
}
#[derive(Clone, Copy)]
struct Fq {
    f: Fp,
    nu: u64,
}
impl Fq {
    fn one(&self) -> Fp2 {
        Fp2 { u: 1, v: 0 }
    }
    fn mul(&self, a: Fp2, b: Fp2) -> Fp2 {
        let f = self.f;
        Fp2 {
            u: f.add(f.mul(a.u, b.u), f.mul(self.nu, f.mul(a.v, b.v))),
            v: f.add(f.mul(a.u, b.v), f.mul(a.v, b.u)),
        }
    }
    fn pow(&self, mut b: Fp2, mut e: u64) -> Fp2 {
        let mut r = self.one();
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, b);
            }
            b = self.mul(b, b);
            e >>= 1;
        }
        r
    }
    fn norm(&self, a: Fp2) -> u64 {
        let f = self.f;
        f.sub(f.mul(a.u, a.u), f.mul(self.nu, f.mul(a.v, a.v)))
    }
    /// Trace z + z^{-1} of a norm-one element is 2u.
    fn trace_norm_one(&self, z: Fp2) -> u64 {
        debug_assert_eq!(self.norm(z), 1);
        self.f.add(z.u, z.u)
    }
    /// z(a) = (a + s)/(a - s), the rational parametrization of mu_{p+1}.
    fn torus_point(&self, a: u64) -> Fp2 {
        let f = self.f;
        let den = f.inv(f.sub(f.mul(a, a), self.nu));
        Fp2 {
            u: f.mul(f.add(f.mul(a, a), self.nu), den),
            v: f.mul(f.add(a, a), den),
        }
    }
}

// ---------------------------------------------------------------- curves ----

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Pt {
    Inf,
    Aff(u64, u64),
}

/// Weierstrass y^2 = x^3 + a2 x^2 + a4 x + a6 over F_p (a2 = 0 for the
/// ordinary target, a4 = a6 = 0 and a2 = nu for the nodal cubic).
#[derive(Clone, Copy)]
struct Curve {
    f: Fp,
    a2: u64,
    a4: u64,
    a6: u64,
}
impl Curve {
    fn rhs(&self, x: u64) -> u64 {
        let f = self.f;
        let x2 = f.mul(x, x);
        f.add(
            f.add(f.mul(x2, x), f.mul(self.a2, x2)),
            f.add(f.mul(self.a4, x), self.a6),
        )
    }
    fn on_curve(&self, p: Pt) -> bool {
        match p {
            Pt::Inf => true,
            Pt::Aff(x, y) => self.f.mul(y, y) == self.rhs(x),
        }
    }
    fn add(&self, p: Pt, q: Pt) -> Pt {
        let f = self.f;
        match (p, q) {
            (Pt::Inf, _) => q,
            (_, Pt::Inf) => p,
            (Pt::Aff(x1, y1), Pt::Aff(x2, y2)) => {
                let lam = if x1 == x2 {
                    if f.add(y1, y2) == 0 {
                        return Pt::Inf;
                    }
                    // tangent: (3x^2 + 2 a2 x + a4) / (2y)
                    let num = f.add(
                        f.add(f.mul(3, f.mul(x1, x1)), f.mul(f.add(self.a2, self.a2), x1)),
                        self.a4,
                    );
                    f.mul(num, f.inv(f.add(y1, y1)))
                } else {
                    f.mul(f.sub(y2, y1), f.inv(f.sub(x2, x1)))
                };
                let x3 = f.sub(f.sub(f.sub(f.mul(lam, lam), self.a2), x1), x2);
                let y3 = f.sub(f.mul(lam, f.sub(x1, x3)), y1);
                Pt::Aff(x3, y3)
            }
        }
    }
    fn mul(&self, mut p: Pt, mut k: u64) -> Pt {
        let mut r = Pt::Inf;
        while k > 0 {
            if k & 1 == 1 {
                r = self.add(r, p);
            }
            p = self.add(p, p);
            k >>= 1;
        }
        r
    }
    /// Points with abscissa x, canonical root first.
    fn lift(&self, x: u64) -> Option<(Pt, Pt)> {
        let y = self.f.sqrt(self.rhs(x))?;
        Some((Pt::Aff(x, y), Pt::Aff(x, self.f.neg(y))))
    }
}

/// A cyclic group of known prime-or-not order with its full logarithm table:
/// xs[k] = abscissa of [k]G, xlog[x] = k for the canonical-root point, and
/// half[k] in {0: p-1 half, 1: p+1 half, 2: x = +-2 or identity}.
struct LogTable {
    order: u64,
    xs: Vec<u32>,
    xlog: Vec<u32>,
    half: Vec<u8>,
    closes: bool,
}

fn build_log_table(c: &Curve, g: Pt, order: u64) -> LogTable {
    let f = c.f;
    let p = f.p;
    let mut xs = vec![u32::MAX; order as usize];
    let mut xlog = vec![u32::MAX; p as usize];
    let mut half = vec![2u8; order as usize];
    assert!(c.on_curve(g), "generator is not on the curve");
    let mut cur = g;
    for k in 1..order {
        let (x, y) = match cur {
            Pt::Aff(x, y) => (x, y),
            Pt::Inf => panic!("the generator has order below {order} (identity at {k})"),
        };
        xs[k as usize] = x as u32;
        if y <= p - y {
            xlog[x as usize] = k as u32;
        }
        let d = f.sub(f.mul(x, x), 4);
        half[k as usize] = if d == 0 {
            2
        } else if f.legendre(d) == 1 {
            0
        } else {
            1
        };
        cur = c.add(cur, g);
    }
    LogTable {
        order,
        xs,
        xlog,
        half,
        closes: cur == Pt::Inf,
    }
}

impl LogTable {
    /// Both logs of the two points above x, if x lifts.
    fn logs_of_abscissa(&self, x: u64) -> Option<[u32; 2]> {
        let k = self.xlog[x as usize];
        if k == u32::MAX {
            None
        } else {
            Some([k, (self.order - u64::from(k)) as u32])
        }
    }
}

// --------------------------------------------------------------- Dickson ----

fn dickson_2(f: &Fp, x: u64) -> u64 {
    f.sub(f.mul(x, x), 2)
}
fn dickson_3(f: &Fp, x: u64) -> u64 {
    f.sub(f.mul(f.mul(x, x), x), f.mul(3, x))
}
/// D_d(x) for d = 2^a 3^b (composition of the degree-2 and degree-3 maps;
/// D_{mn} = D_m o D_n), and by the generic Lucas recurrence otherwise.
fn dickson(f: &Fp, d: u64, x: u64) -> u64 {
    let mut m = d;
    let mut y = x;
    while m.is_multiple_of(2) {
        y = dickson_2(f, y);
        m /= 2;
    }
    while m.is_multiple_of(3) {
        y = dickson_3(f, y);
        m /= 3;
    }
    if m > 1 {
        // Lucas ladder for D_m: D_{2k} = D_k^2 - 2, D_{2k+1} = D_k D_{k+1} - x.
        let (mut a, mut b) = (2u64, y); // D_0, D_1 of the current y
        let bits = 64 - m.leading_zeros();
        for i in (0..bits).rev() {
            if (m >> i) & 1 == 1 {
                a = f.sub(f.mul(a, b), y);
                b = f.sub(f.mul(b, b), 2);
            } else {
                b = f.sub(f.mul(a, b), y);
                a = f.sub(f.mul(a, a), 2);
            }
        }
        y = a;
    }
    y
}

// ----------------------------------------------------------- sum census ----

#[derive(Default, Clone)]
struct SumStats {
    m: usize,
    tuples: u64,
    zero_hits: u64,
    distinct_nonzero: u64,
    coverage: f64,
    hist: [u64; 5], // targets with 0,1,2,3,>=4 representations (nonzero targets)
    max_multiplicity: u64,
    uniform_model_distinct: f64,
    // p+1 half statistics over the distinct nonzero sums
    sums_in_pplus1_half: u64,
    sums_in_pminus1_half: u64,
    sums_boundary: u64,
    // pair contingency (m = 2 only): rows both-p+1, mixed, both-p-1 ; cols sum in p+1, p-1, boundary/zero
    pair_table: [[u64; 3]; 3],
}

fn uniform_model(order: u64, tuples: u64) -> f64 {
    // Sums come in +- pairs: tuples/2 independent draws onto (order-1)/2 unsigned classes.
    let classes = (order as f64 - 1.0) / 2.0;
    let draws = tuples as f64 / 2.0;
    2.0 * classes * (1.0 - (1.0 - 1.0 / classes).powf(draws))
}

fn finish(stats: &mut SumStats, count: &[u32], half: &[u8], order: u64) {
    let mut distinct = 0u64;
    let mut hist = [0u64; 5];
    let mut maxm = 0u64;
    let (mut hp, mut hm, mut hb) = (0u64, 0u64, 0u64);
    for s in 1..order as usize {
        let c = u64::from(count[s]);
        hist[(c.min(4)) as usize] += 1;
        if c > 0 {
            distinct += 1;
            maxm = maxm.max(c);
            match half[s] {
                1 => hp += 1,
                0 => hm += 1,
                _ => hb += 1,
            }
        }
    }
    stats.zero_hits = u64::from(count[0]);
    stats.distinct_nonzero = distinct;
    stats.coverage = distinct as f64 / (order as f64 - 1.0);
    stats.hist = hist;
    stats.max_multiplicity = maxm;
    stats.uniform_model_distinct = uniform_model(order, stats.tuples);
    stats.sums_in_pplus1_half = hp;
    stats.sums_in_pminus1_half = hm;
    stats.sums_boundary = hb;
}

fn class_of_pair(a: u8, b: u8) -> usize {
    match (a, b) {
        (1, 1) => 0,
        (0, 0) => 2,
        _ => 1,
    }
}

/// Exact m-fold sum census of the signed base `logs` in Z/order.
fn sum_census(logs: &[u32], order: u64, m: usize, half: &[u8], count: &mut Vec<u32>) -> SumStats {
    count.clear();
    count.resize(order as usize, 0);
    let n = logs.len();
    let o = order as u32;
    let add = |a: u32, b: u32| -> u32 {
        let s = a + b;
        if s >= o {
            s - o
        } else {
            s
        }
    };
    let mut st = SumStats {
        m,
        ..Default::default()
    };
    match m {
        2 => {
            for i in 0..n {
                for j in (i + 1)..n {
                    let s = add(logs[i], logs[j]);
                    count[s as usize] += 1;
                    st.tuples += 1;
                    let row = class_of_pair(half[logs[i] as usize], half[logs[j] as usize]);
                    let col = if s == 0 {
                        2
                    } else {
                        match half[s as usize] {
                            1 => 0,
                            0 => 1,
                            _ => 2,
                        }
                    };
                    st.pair_table[row][col] += 1;
                }
            }
        }
        3 => {
            for i in 0..n {
                for j in (i + 1)..n {
                    let sij = add(logs[i], logs[j]);
                    for k in (j + 1)..n {
                        let s = add(sij, logs[k]);
                        count[s as usize] += 1;
                    }
                    st.tuples += (n - j - 1) as u64;
                }
            }
        }
        4 => {
            for i in 0..n {
                for j in (i + 1)..n {
                    let sij = add(logs[i], logs[j]);
                    for k in (j + 1)..n {
                        let sijk = add(sij, logs[k]);
                        for l in (k + 1)..n {
                            let s = add(sijk, logs[l]);
                            count[s as usize] += 1;
                        }
                        st.tuples += (n - k - 1) as u64;
                    }
                }
            }
        }
        _ => panic!("m = {m} not supported"),
    }
    finish(&mut st, count, half, order);
    st
}

// ------------------------------------------------------------------ arms ----

struct Arm {
    name: String,
    family: String,
    params: String,
    abscissae: u64,
    lifted_abscissae: u64,
    logs: Vec<u32>,
    checks: Vec<(String, bool, String)>,
    base_in_pplus1_half: u64,
    base_in_pminus1_half: u64,
    base_boundary: u64,
}

impl Arm {
    fn new(name: &str, family: &str, params: &str) -> Self {
        Arm {
            name: name.into(),
            family: family.into(),
            params: params.into(),
            abscissae: 0,
            lifted_abscissae: 0,
            logs: Vec::new(),
            checks: Vec::new(),
            base_in_pplus1_half: 0,
            base_in_pminus1_half: 0,
            base_boundary: 0,
        }
    }
    fn check(&mut self, what: &str, ok: bool, detail: String) {
        self.checks.push((what.into(), ok, detail));
    }
    fn lift_abscissae(&mut self, xs: &[u64], t: &LogTable) {
        self.abscissae = xs.len() as u64;
        for &x in xs {
            if let Some(k) = t.logs_of_abscissa(x) {
                self.lifted_abscissae += 1;
                self.logs.push(k[0]);
                self.logs.push(k[1]);
            }
        }
        self.logs.sort_unstable();
        self.logs.dedup();
        self.count_halves(t);
    }
    fn count_halves(&mut self, t: &LogTable) {
        for &k in &self.logs {
            match t.half[k as usize] {
                1 => self.base_in_pplus1_half += 1,
                0 => self.base_in_pminus1_half += 1,
                _ => self.base_boundary += 1,
            }
        }
    }
}

struct Torus {
    q: Fq,
    g: Fp2,
    order: u64,
    gen_a: u64,
}

fn torus_generator(q: &Fq, factors: &[(u64, u32)]) -> Torus {
    let order = q.f.p + 1;
    for a in 1..q.f.p {
        let z = q.torus_point(a);
        if q.norm(z) != 1 {
            continue;
        }
        if factors.iter().all(|&(l, _)| q.pow(z, order / l) != q.one()) {
            return Torus {
                q: *q,
                g: z,
                order,
                gen_a: a,
            };
        }
    }
    panic!("no torus generator found");
}

impl Torus {
    fn element(&self, e: u64) -> Fp2 {
        self.q.pow(self.g, e % self.order)
    }
    /// Traces of the coset w mu_d, w = g^e. Returns the abscissae in the order of h = g_d^i.
    fn coset_traces(&self, d: u64, e: u64) -> Vec<u64> {
        let gd = self.element(self.order / d);
        let w = self.element(e);
        let mut z = w;
        let mut out = Vec::with_capacity(d as usize);
        for _ in 0..d {
            out.push(self.q.trace_norm_one(z));
            z = self.q.mul(z, gd);
        }
        out
    }
    /// Traces of all elements of order <= bound: union over d | p+1, d <= bound of Tr(mu_d).
    fn small_order_traces(&self, bound: u64, divs: &[u64]) -> (Vec<u64>, Vec<u64>) {
        let mut set = HashSet::new();
        let mut used = Vec::new();
        for &d in divs {
            if d > bound {
                break;
            }
            used.push(d);
            for x in self.coset_traces(d, 0) {
                set.insert(x);
            }
        }
        let mut v: Vec<u64> = set.into_iter().collect();
        v.sort_unstable();
        (v, used)
    }
}

// -------------------------------------------------------------------- JSON ----

struct Json(String);
impl Json {
    fn new() -> Self {
        Json(String::new())
    }
    fn raw(&mut self, s: &str) {
        self.0.push_str(s);
    }
    fn str(&mut self, s: &str) {
        self.0.push('"');
        for c in s.chars() {
            match c {
                '"' => self.0.push_str("\\\""),
                '\\' => self.0.push_str("\\\\"),
                '\n' => self.0.push_str("\\n"),
                c => self.0.push(c),
            }
        }
        self.0.push('"');
    }
    fn key(&mut self, k: &str) {
        self.str(k);
        self.0.push(':');
    }
}

fn fmt_f(x: f64) -> String {
    if x.is_finite() {
        format!("{x:.6}")
    } else {
        "null".into()
    }
}

fn json_stats(j: &mut Json, s: &SumStats) {
    j.raw("{");
    j.key("m");
    let _ = write!(j.0, "{},", s.m);
    j.key("tuples");
    let _ = write!(j.0, "{},", s.tuples);
    j.key("zero_hits");
    let _ = write!(j.0, "{},", s.zero_hits);
    j.key("distinct_nonzero_sums");
    let _ = write!(j.0, "{},", s.distinct_nonzero);
    j.key("coverage");
    let _ = write!(j.0, "{},", fmt_f(s.coverage));
    j.key("uniform_model_distinct");
    let _ = write!(j.0, "{},", fmt_f(s.uniform_model_distinct));
    j.key("targets_by_representations_0_1_2_3_4plus");
    let _ = write!(
        j.0,
        "[{},{},{},{},{}],",
        s.hist[0], s.hist[1], s.hist[2], s.hist[3], s.hist[4]
    );
    j.key("max_multiplicity");
    let _ = write!(j.0, "{},", s.max_multiplicity);
    j.key("distinct_sums_in_pplus1_half");
    let _ = write!(j.0, "{},", s.sums_in_pplus1_half);
    j.key("distinct_sums_in_pminus1_half");
    let _ = write!(j.0, "{},", s.sums_in_pminus1_half);
    j.key("distinct_sums_boundary");
    let _ = write!(j.0, "{},", s.sums_boundary);
    j.key("pplus1_half_fraction_of_distinct_sums");
    let tot = s.sums_in_pplus1_half + s.sums_in_pminus1_half;
    let _ = write!(
        j.0,
        "{}",
        fmt_f(if tot > 0 {
            s.sums_in_pplus1_half as f64 / tot as f64
        } else {
            f64::NAN
        })
    );
    if s.m == 2 {
        j.raw(",");
        j.key("pair_table_rows_bothP_mixed_bothM_cols_sumP_sumM_other");
        let t = &s.pair_table;
        let _ = write!(
            j.0,
            "[[{},{},{}],[{},{},{}],[{},{},{}]]",
            t[0][0], t[0][1], t[0][2], t[1][0], t[1][1], t[1][2], t[2][0], t[2][1], t[2][2]
        );
    }
    j.raw("}");
}

// -------------------------------------------------------------- summaries ----

#[derive(Clone, Default)]
struct Moments {
    n: usize,
    mean: f64,
    sd: f64,
    min: f64,
    max: f64,
}
fn moments(v: &[f64]) -> Moments {
    let n = v.len();
    if n == 0 {
        return Moments::default();
    }
    let mean = v.iter().sum::<f64>() / n as f64;
    let var = if n > 1 {
        v.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / (n as f64 - 1.0)
    } else {
        0.0
    };
    Moments {
        n,
        mean,
        sd: var.sqrt(),
        min: v.iter().cloned().fold(f64::INFINITY, f64::min),
        max: v.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
    }
}
fn z(x: f64, m: &Moments) -> f64 {
    if m.sd > 0.0 {
        (x - m.mean) / m.sd
    } else if x == m.mean {
        0.0
    } else {
        f64::INFINITY.copysign(x - m.mean)
    }
}
fn json_moments(j: &mut Json, m: &Moments) {
    let _ = write!(
        j.0,
        "{{\"n\":{},\"mean\":{},\"sd\":{},\"min\":{},\"max\":{}}}",
        m.n,
        fmt_f(m.mean),
        fmt_f(m.sd),
        fmt_f(m.min),
        fmt_f(m.max)
    );
}

/// The three statistics a non-random arm is compared on, per m.
#[derive(Clone, Default)]
struct Key {
    distinct: f64,
    coverage_hist0: f64,
    pplus1_frac: f64,
}
fn key_of(s: &SumStats) -> Key {
    let tot = s.sums_in_pplus1_half + s.sums_in_pminus1_half;
    Key {
        distinct: s.distinct_nonzero as f64,
        coverage_hist0: s.hist[0] as f64,
        pplus1_frac: if tot > 0 {
            s.sums_in_pplus1_half as f64 / tot as f64
        } else {
            f64::NAN
        },
    }
}

struct RandomRef {
    n: usize,
    arms: usize,
    per_m: Vec<(usize, Moments, Moments, Moments)>, // m, distinct, hist0, pplus1 frac
    stats_rows: Vec<(usize, Vec<SumStats>)>,        // m -> stats of every random arm
    draws: Vec<u64>,
}

// ------------------------------------------------------------- the census ----

struct Config {
    master_seed: u64,
    random_arms: usize,
    m_max: usize,
    m4_max_n: usize,
    coset_ds: Vec<u64>,
    subgroup_ds: Vec<u64>,
    union_bounds: Vec<u64>,
    coset_second_e: u64,
    extra_ls: Vec<u64>,
}

fn pick_curve(fp: &Fp, master: u64) -> (Curve, u64, u64, Vec<(u64, u64, u64, String)>) {
    let p = fp.p;
    let mut rng = stream(master, &format!("pplus1-census/curve/v1/p={p}"));
    let mut attempts = Vec::new();
    loop {
        let a = 1 + rng.below(p - 1);
        let b = 1 + rng.below(p - 1);
        let disc = fp.add(fp.mul(4, fp.mul(a, fp.mul(a, a))), fp.mul(27, fp.mul(b, b)));
        if disc == 0 {
            attempts.push((a, b, 0, "singular".into()));
            continue;
        }
        let c = Curve {
            f: *fp,
            a2: 0,
            a4: a,
            a6: b,
        };
        // Exact point count: p + 1 + sum_x chi(x^3 + a x + b).
        let mut n: i64 = p as i64 + 1;
        for x in 0..p {
            let r = c.rhs(x);
            if r == 0 {
                continue;
            }
            n += if fp.legendre(r) == 1 { 1 } else { -1 };
        }
        let n = n as u64;
        let reason = if !is_prime(n) {
            "order not prime"
        } else if n == p + 1 {
            "supersingular (order p+1)"
        } else if n == p {
            "anomalous (order p)"
        } else if gcd(n, p + 1) != 1 || gcd(n, p - 1) != 1 {
            "order shares a factor with p+1 or p-1"
        } else {
            "accepted"
        };
        attempts.push((a, b, n, reason.into()));
        if reason == "accepted" {
            return (c, n, p + 1 - n, attempts);
        }
    }
}

fn first_point(c: &Curve, from: u64) -> Pt {
    let mut x = from;
    loop {
        if let Some((pt, _)) = c.lift(x) {
            if pt != Pt::Aff(x, 0) {
                return pt;
            }
        }
        x += 1;
    }
}

fn run_instance(p: u64, label: &str, cfg: &Config, out: &mut Json, nodal: bool) {
    let t0 = Instant::now();
    let fp = Fp { p };
    let nu = fp.least_nonsquare();
    let q = Fq { f: fp, nu };
    let fac = factor(p + 1);
    let divs = divisors(&fac);
    eprintln!("[{label}] p = {p}, p+1 = {:?}, nu = {nu}", fac);

    // ---- target curve, generator, log table
    let (curve, n, trace, attempts) = pick_curve(&fp, cfg.master_seed);
    // signed Frobenius trace t = p + 1 - N (pick_curve returns the u64 wrap)
    let trace_signed: i64 = fp.p as i64 + 1 - n as i64;
    let _ = trace;
    let g = first_point(&curve, 0);
    let tab = build_log_table(&curve, g, n);
    eprintln!(
        "[{label}] curve a={} b={} N={n} t={trace_signed} G={:?}, table closes: {}",
        curve.a4, curve.a6, g, tab.closes
    );
    let lifting_x = tab.xlog.iter().filter(|&&k| k != u32::MAX).count() as u64;
    let pplus1_half_points = tab.half.iter().filter(|&&h| h == 1).count() as u64;
    let pminus1_half_points = tab.half.iter().filter(|&&h| h == 0).count() as u64;

    // ---- torus
    let torus = torus_generator(&q, &fac);
    let torus_ok = q.norm(torus.g) == 1 && q.pow(torus.g, p + 1) == q.one();

    // ---- nodal cubic y^2 = x^3 + nu x^2, group of nonsingular points ~ mu_{p+1}
    let nod = Curve {
        f: fp,
        a2: nu,
        a4: 0,
        a6: 0,
    };
    let mut nod_tab: Option<LogTable> = None;
    let mut nod_g = Pt::Inf;
    let mut nod_iso_ok = 0u64;
    let mut nod_iso_fail = 0u64;
    if nodal {
        // generator of order p+1: a point whose order is not a proper divisor
        let mut x = 1;
        loop {
            if let Some((pt, _)) = nod.lift(x) {
                if pt != Pt::Aff(x, 0)
                    && fac
                        .iter()
                        .all(|&(l, _)| nod.mul(pt, (p + 1) / l) != Pt::Inf)
                {
                    nod_g = pt;
                    break;
                }
            }
            x += 1;
        }
        let t = build_log_table(&nod, nod_g, p + 1);
        // isomorphism phi(x, y) = (y + s x)/(y - s x) to mu_{p+1}: phi([k]G) = phi(G)^k, all k.
        let phi = |pt: Pt| -> Fp2 {
            match pt {
                Pt::Inf => q.one(),
                Pt::Aff(x, y) => {
                    let y2 = fp.mul(y, y);
                    let nx2 = fp.mul(nu, fp.mul(x, x));
                    let den = fp.inv(fp.sub(y2, nx2));
                    Fp2 {
                        u: fp.mul(fp.add(y2, nx2), den),
                        v: fp.mul(fp.mul(2, fp.mul(x, y)), den),
                    }
                }
            }
        };
        let phig = phi(nod_g);
        let mut cur = nod_g;
        let mut pw = phig;
        for k in 1..=p {
            // cur = [k]G ; pw = phi(G)^k
            let ok = phi(cur) == pw
                && t.xs[k as usize]
                    == match cur {
                        Pt::Aff(x, _) => x as u32,
                        Pt::Inf => u32::MAX,
                    };
            if ok {
                nod_iso_ok += 1
            } else {
                nod_iso_fail += 1
            }
            cur = nod.add(cur, nod_g);
            pw = q.mul(pw, phig);
        }
        if cur != Pt::Inf || pw != q.one() {
            nod_iso_fail += 1;
        }
        nod_tab = Some(t);
    }

    // ---- arms on E
    let mut arms: Vec<Arm> = Vec::new();
    for &d in &cfg.coset_ds {
        if !(p + 1).is_multiple_of(d) || (p + 1).is_multiple_of(2 * d) && p + 1 == 2 * d {
            continue;
        }
        for (tag, e) in [("a", 1u64), ("b", cfg.coset_second_e)] {
            if (p + 1).is_multiple_of(2 * d) && (2 * d * e) % (p + 1) == 0 {
                continue; // w in mu_{2d}: traces would not be distinct
            }
            let xs = torus.coset_traces(d, e);
            let mut arm = Arm::new(
                &format!("dickson_coset_d{d}_{tag}"),
                "dickson_coset",
                &format!("d={d} w=g^{e} (g = z({}))", torus.gen_a),
            );
            let distinct: HashSet<u64> = xs.iter().cloned().collect();
            arm.check(
                "fibre has d distinct traces",
                distinct.len() as u64 == d,
                format!("{} of {d}", distinct.len()),
            );
            let c_top = q.trace_norm_one(torus.element(e * d));
            let fib_ok = xs.iter().all(|&x| dickson(&fp, d, x) == c_top);
            arm.check(
                "D_d(x) = Tr(w^d) on the whole fibre",
                fib_ok,
                format!("c = {c_top}"),
            );
            let half_ok = xs.iter().all(|&x| {
                let dd = fp.sub(fp.mul(x, x), 4);
                dd == 0 || fp.legendre(dd) == p - 1
            });
            arm.check(
                "every trace lies in the p+1 half (or is +-2)",
                half_ok,
                String::new(),
            );
            arm.lift_abscissae(&xs, &tab);
            arms.push(arm);
        }
    }
    for &d in &cfg.subgroup_ds {
        if !(p + 1).is_multiple_of(d) {
            continue;
        }
        let mut xs = torus.coset_traces(d, 0);
        xs.sort_unstable();
        xs.dedup();
        let mut arm = Arm::new(
            &format!("dickson_subgroup_d{d}"),
            "dickson_subgroup",
            &format!("d={d}, V = Tr(mu_d)"),
        );
        let expect = if d % 2 == 0 { d / 2 + 1 } else { d.div_ceil(2) };
        arm.check(
            "Tr(mu_d) has d/2+1 (d even) distinct traces",
            xs.len() as u64 == expect,
            format!("{} of {expect}", xs.len()),
        );
        arm.check(
            "D_d(x) = 2 on Tr(mu_d)",
            xs.iter().all(|&x| dickson(&fp, d, x) == 2),
            String::new(),
        );
        arm.lift_abscissae(&xs, &tab);
        arms.push(arm);
    }
    let mut union_ladder: Vec<(u64, u64, Vec<u64>, u64, u64)> = Vec::new();
    for &bnd in &cfg.union_bounds {
        let (xs, used) = torus.small_order_traces(bnd, &divs);
        let bound_formula: u64 = 2 + used
            .iter()
            .filter(|&&d| d > 2)
            .map(|&d| euler_phi(d) / 2)
            .sum::<u64>();
        let crude_bound = (bnd / 2) * used.len() as u64 + 2;
        union_ladder.push((
            bnd,
            xs.len() as u64,
            used.clone(),
            bound_formula,
            crude_bound,
        ));
        let mut arm = Arm::new(
            &format!("smooth_order_union_B{bnd}"),
            "smooth_order_union",
            &format!("B={bnd}, divisors used {:?}", used),
        );
        arm.check(
            "size equals 2 + sum phi(d)/2 over used d > 2",
            xs.len() as u64 == bound_formula,
            format!("{} vs {bound_formula}", xs.len()),
        );
        arm.check(
            "every x has ord(z) <= B: D_d(x) = 2 for some used d",
            xs.iter()
                .all(|&x| used.iter().any(|&d| dickson(&fp, d, x) == 2)),
            String::new(),
        );
        arm.lift_abscissae(&xs, &tab);
        arms.push(arm);
    }
    // matched controls: for every distinct lifted count L among the structured arms
    let mut ls: Vec<u64> = arms
        .iter()
        .map(|a| a.lifted_abscissae)
        .filter(|&l| l >= 8)
        .collect();
    ls.extend(cfg.extra_ls.iter().cloned());
    ls.sort_unstable();
    ls.dedup();
    let structured_count = arms.len();
    for &l in &ls {
        // interval base: x = 0, 1, 2, ... until L lift
        let mut xs = Vec::new();
        let mut x = 0u64;
        while (xs.len() as u64) < l {
            if tab.logs_of_abscissa(x).is_some() {
                xs.push(x);
            }
            x += 1;
        }
        let mut arm = Arm::new(
            &format!("interval_L{l}"),
            "interval",
            &format!("x = 0.. until {l} lifts (last x = {})", x - 1),
        );
        arm.lift_abscissae(&xs, &tab);
        arms.push(arm);
        // arithmetic progression +-[i]G, i = 1..L (positive control on E)
        let mut arm = Arm::new(
            &format!("arith_progression_L{l}"),
            "arith_progression",
            &format!("logs +-1..{l}"),
        );
        arm.abscissae = l;
        arm.lifted_abscissae = l;
        for i in 1..=l {
            arm.logs.push(i as u32);
            arm.logs.push((n - i) as u32);
        }
        arm.logs.sort_unstable();
        arm.count_halves(&tab);
        arms.push(arm);
    }

    // ---- census on E
    let mut count: Vec<u32> = Vec::new();
    let ms: Vec<usize> = (2..=cfg.m_max).collect();
    let mut arm_stats: Vec<Vec<SumStats>> = Vec::new();
    for arm in &arms {
        let mut v = Vec::new();
        for &m in &ms {
            if m == 4 && arm.logs.len() > cfg.m4_max_n {
                continue;
            }
            v.push(sum_census(&arm.logs, n, m, &tab.half, &mut count));
        }
        arm_stats.push(v);
    }
    // random reference per matched n
    let mut refs: HashMap<usize, RandomRef> = HashMap::new();
    let mut ns: Vec<usize> = arms.iter().map(|a| a.logs.len()).collect();
    ns.sort_unstable();
    ns.dedup();
    for &nn in &ns {
        let l = nn / 2;
        let mut rows: Vec<(usize, Vec<SumStats>)> = ms.iter().map(|&m| (m, Vec::new())).collect();
        let mut draws = Vec::new();
        for r in 0..cfg.random_arms {
            let mut rng = stream(
                cfg.master_seed,
                &format!("pplus1-census/random/v1/p={p}/n={nn}/arm={r}"),
            );
            let mut seen = HashSet::new();
            let mut logs = Vec::new();
            let mut nd = 0u64;
            while seen.len() < l {
                let x = rng.below(p);
                nd += 1;
                if seen.contains(&x) {
                    continue;
                }
                if let Some(k) = tab.logs_of_abscissa(x) {
                    seen.insert(x);
                    logs.push(k[0]);
                    logs.push(k[1]);
                }
            }
            logs.sort_unstable();
            draws.push(nd);
            for (m, row) in rows.iter_mut() {
                if *m == 4 && nn > cfg.m4_max_n {
                    continue;
                }
                row.push(sum_census(&logs, n, *m, &tab.half, &mut count));
            }
        }
        let per_m = rows
            .iter()
            .filter(|(_, v)| !v.is_empty())
            .map(|(m, v)| {
                let ks: Vec<Key> = v.iter().map(key_of).collect();
                (
                    *m,
                    moments(&ks.iter().map(|k| k.distinct).collect::<Vec<_>>()),
                    moments(&ks.iter().map(|k| k.coverage_hist0).collect::<Vec<_>>()),
                    moments(
                        &ks.iter()
                            .map(|k| k.pplus1_frac)
                            .filter(|x| x.is_finite())
                            .collect::<Vec<_>>(),
                    ),
                )
            })
            .collect();
        refs.insert(
            nn,
            RandomRef {
                n: nn,
                arms: cfg.random_arms,
                per_m,
                stats_rows: rows,
                draws,
            },
        );
    }

    // ---- nodal positive controls: the same Dickson abscissa sets on the nodal cubic
    let mut nodal_arms: Vec<(Arm, Vec<SumStats>)> = Vec::new();
    let mut nodal_refs: HashMap<usize, Vec<(usize, Moments)>> = HashMap::new();
    if let Some(nt) = &nod_tab {
        let lift_nodal = |xs: &[u64], arm: &mut Arm| {
            // tau -> x = 4 nu / (tau - 2); tau = 2 is the identity (skipped)
            let mut got = Vec::new();
            arm.abscissae = xs.len() as u64;
            for &tau in xs {
                if tau == 2 {
                    continue;
                }
                let x = fp.mul(fp.mul(4, nu), fp.inv(fp.sub(tau, 2)));
                got.push(x);
            }
            arm.lift_abscissae(&got, nt);
        };
        for &d in &cfg.coset_ds {
            if !(p + 1).is_multiple_of(d) {
                continue;
            }
            let xs = torus.coset_traces(d, 1);
            let mut arm = Arm::new(
                &format!("nodal_dickson_coset_d{d}"),
                "nodal_dickson_coset",
                &format!("d={d} w=g, lifted to y^2=x^3+{nu}x^2"),
            );
            lift_nodal(&xs, &mut arm);
            // exact: logs form one coset of the index-(p+1)/d subgroup
            let idx = (p + 1) / d;
            let r0 = u64::from(arm.logs[0]) % idx;
            arm.check(
                "lifted logs lie in one coset of the subgroup of order d",
                arm.logs
                    .iter()
                    .all(|&k| u64::from(k) % idx == r0 || u64::from(k) % idx == (idx - r0) % idx),
                format!("residues {r0}, {}", (idx - r0) % idx),
            );
            arm.check(
                "all d traces lift (two points each, except tau = -2)",
                arm.logs.len() as u64
                    == 2 * d
                        - if xs.contains(&(p - 2)) { 1 } else { 0 }
                        - if xs.contains(&2) { 2 } else { 0 },
                format!("{} points", arm.logs.len()),
            );
            let st: Vec<SumStats> = ms
                .iter()
                .filter(|&&m| !(m == 4 && arm.logs.len() > cfg.m4_max_n))
                .map(|&m| sum_census(&arm.logs, p + 1, m, &nt.half, &mut count))
                .collect();
            nodal_arms.push((arm, st));
        }
        for &d in &cfg.subgroup_ds {
            if !(p + 1).is_multiple_of(d) {
                continue;
            }
            let mut xs = torus.coset_traces(d, 0);
            xs.sort_unstable();
            xs.dedup();
            let mut arm = Arm::new(
                &format!("nodal_dickson_subgroup_d{d}"),
                "nodal_dickson_subgroup",
                &format!("d={d}, V = Tr(mu_d), lifted to y^2=x^3+{nu}x^2"),
            );
            lift_nodal(&xs, &mut arm);
            let idx = (p + 1) / d;
            arm.check(
                "lifted logs are exactly the nonidentity elements of the subgroup of order d",
                arm.logs.len() as u64 == d - 1 && arm.logs.iter().all(|&k| u64::from(k) % idx == 0),
                format!("{} points", arm.logs.len()),
            );
            let st: Vec<SumStats> = ms
                .iter()
                .filter(|&&m| !(m == 4 && arm.logs.len() > cfg.m4_max_n))
                .map(|&m| sum_census(&arm.logs, p + 1, m, &nt.half, &mut count))
                .collect();
            nodal_arms.push((arm, st));
        }
        // random reference in the nodal group at matched n (random nonsingular points)
        let mut nns: Vec<usize> = nodal_arms.iter().map(|(a, _)| a.logs.len()).collect();
        nns.sort_unstable();
        nns.dedup();
        for &nn in &nns {
            let mut per_m: Vec<(usize, Vec<f64>)> = ms.iter().map(|&m| (m, Vec::new())).collect();
            for r in 0..cfg.random_arms {
                let mut rng = stream(
                    cfg.master_seed,
                    &format!("pplus1-census/nodal-random/v1/p={p}/n={nn}/arm={r}"),
                );
                let mut set = HashSet::new();
                while set.len() < nn {
                    let k = 1 + rng.below(p); // nonidentity log in Z/(p+1)
                    set.insert(k as u32);
                }
                let mut logs: Vec<u32> = set.into_iter().collect();
                logs.sort_unstable();
                for (m, v) in per_m.iter_mut() {
                    if *m == 4 && nn > cfg.m4_max_n {
                        continue;
                    }
                    v.push(
                        sum_census(&logs, p + 1, *m, &nt.half, &mut count).distinct_nonzero as f64,
                    );
                }
            }
            nodal_refs.insert(
                nn,
                per_m
                    .into_iter()
                    .filter(|(_, v)| !v.is_empty())
                    .map(|(m, v)| (m, moments(&v)))
                    .collect(),
            );
        }
    }

    let wall = t0.elapsed().as_secs_f64();

    // ---- emit
    let j = out;
    j.raw("{");
    j.key("label");
    j.str(label);
    j.raw(",");
    j.key("p");
    let _ = write!(j.0, "{p},");
    j.key("p_plus_1_factorization");
    j.raw("[");
    for (i, (q_, e)) in fac.iter().enumerate() {
        if i > 0 {
            j.raw(",");
        }
        let _ = write!(j.0, "[{q_},{e}]");
    }
    j.raw("],");
    j.key("p_plus_1_divisor_count");
    let _ = write!(j.0, "{},", divs.len());
    j.key("nu");
    let _ = write!(j.0, "{nu},");
    j.key("curve");
    let _ = write!(
        j.0,
        "{{\"model\":\"y^2 = x^3 + a x + b\",\"a\":{},\"b\":{},\"order_N\":{n},\"trace\":{trace_signed},\"N_prime\":{},\"generator\":[{},{}],\"log_table_closes\":{},\"lifting_abscissae\":{lifting_x},\"points_in_pplus1_half\":{pplus1_half_points},\"points_in_pminus1_half\":{pminus1_half_points},\"icv1_prefix\":\"ICV1:fp-{p}:{trace_signed}:{n}\"}},",
        curve.a4,
        curve.a6,
        is_prime(n),
        match g { Pt::Aff(x, _) => x, _ => 0 },
        match g { Pt::Aff(_, y) => y, _ => 0 },
        tab.closes
    );
    j.key("curve_search_attempts");
    j.raw("[");
    for (i, (a, b, nn, why)) in attempts.iter().enumerate() {
        if i > 0 {
            j.raw(",");
        }
        let _ = write!(j.0, "{{\"a\":{a},\"b\":{b},\"order\":{nn},\"outcome\":");
        j.str(why);
        j.raw("}");
    }
    j.raw("],");
    j.key("torus");
    let _ = write!(
        j.0,
        "{{\"generator_parameter_a\":{},\"generator\":[{},{}],\"order\":{},\"norm_one_and_order_divides_p_plus_1\":{torus_ok}}},",
        torus.gen_a, torus.g.u, torus.g.v, torus.order
    );
    j.key("nodal_cubic");
    if nodal {
        let _ = write!(
            j.0,
            "{{\"model\":\"y^2 = x^3 + nu x^2\",\"nu\":{nu},\"group_order\":{},\"generator\":[{},{}],\"log_table_closes\":{},\"isomorphism_phi_checks_ok\":{nod_iso_ok},\"isomorphism_phi_checks_fail\":{nod_iso_fail}}},",
            p + 1,
            match nod_g { Pt::Aff(x, _) => x, _ => 0 },
            match nod_g { Pt::Aff(_, y) => y, _ => 0 },
            nod_tab.as_ref().map(|t| t.closes).unwrap_or(false)
        );
    } else {
        j.raw("null,");
    }
    j.key("union_ladder");
    j.raw("[");
    for (i, (b, size, used, formula, crude)) in union_ladder.iter().enumerate() {
        if i > 0 {
            j.raw(",");
        }
        let _ = write!(j.0, "{{\"B\":{b},\"size\":{size},\"divisors_used\":{:?},\"formula_2_plus_sum_phi_half\":{formula},\"crude_bound_B_half_times_divisors_plus_2\":{crude}}}", used);
    }
    j.raw("],");
    j.key("arms");
    j.raw("[");
    for (ai, arm) in arms.iter().enumerate() {
        if ai > 0 {
            j.raw(",");
        }
        j.raw("{");
        j.key("name");
        j.str(&arm.name);
        j.raw(",");
        j.key("family");
        j.str(&arm.family);
        j.raw(",");
        j.key("params");
        j.str(&arm.params);
        j.raw(",");
        j.key("structured");
        let _ = write!(j.0, "{},", ai < structured_count);
        j.key("abscissae");
        let _ = write!(j.0, "{},", arm.abscissae);
        j.key("lifted_abscissae");
        let _ = write!(j.0, "{},", arm.lifted_abscissae);
        j.key("signed_points_n");
        let _ = write!(j.0, "{},", arm.logs.len());
        j.key("base_in_pplus1_half");
        let _ = write!(j.0, "{},", arm.base_in_pplus1_half);
        j.key("base_in_pminus1_half");
        let _ = write!(j.0, "{},", arm.base_in_pminus1_half);
        j.key("base_boundary");
        let _ = write!(j.0, "{},", arm.base_boundary);
        j.key("checks");
        j.raw("[");
        for (ci, (w, ok, det)) in arm.checks.iter().enumerate() {
            if ci > 0 {
                j.raw(",");
            }
            j.raw("{\"check\":");
            j.str(w);
            let _ = write!(j.0, ",\"ok\":{ok},\"detail\":");
            j.str(det);
            j.raw("}");
        }
        j.raw("],");
        j.key("stats");
        j.raw("[");
        for (si, s) in arm_stats[ai].iter().enumerate() {
            if si > 0 {
                j.raw(",");
            }
            json_stats(j, s);
        }
        j.raw("],");
        j.key("z_against_matched_random");
        j.raw("[");
        if let Some(rf) = refs.get(&arm.logs.len()) {
            let mut first = true;
            for s in &arm_stats[ai] {
                if let Some((m, md, mh, mf)) = rf.per_m.iter().find(|(m, _, _, _)| *m == s.m) {
                    if !first {
                        j.raw(",");
                    }
                    first = false;
                    let k = key_of(s);
                    let _ = write!(
                        j.0,
                        "{{\"m\":{m},\"z_distinct\":{},\"z_uncovered_targets\":{},\"z_pplus1_half_fraction\":{},\"random_distinct\":",
                        fmt_f(z(k.distinct, md)),
                        fmt_f(z(k.coverage_hist0, mh)),
                        fmt_f(if k.pplus1_frac.is_finite() { z(k.pplus1_frac, mf) } else { f64::NAN })
                    );
                    json_moments(j, md);
                    j.raw(",\"random_pplus1_half_fraction\":");
                    json_moments(j, mf);
                    j.raw("}");
                }
            }
        }
        j.raw("]}");
    }
    j.raw("],");
    j.key("random_reference");
    j.raw("[");
    let mut keys: Vec<&usize> = refs.keys().collect();
    keys.sort();
    for (ri, nn) in keys.iter().enumerate() {
        let rf = &refs[nn];
        if ri > 0 {
            j.raw(",");
        }
        let _ = write!(
            j.0,
            "{{\"n\":{},\"arms\":{},\"draws_per_arm\":{:?},\"per_m\":[",
            rf.n, rf.arms, rf.draws
        );
        for (mi, (m, md, mh, mf)) in rf.per_m.iter().enumerate() {
            if mi > 0 {
                j.raw(",");
            }
            let _ = write!(j.0, "{{\"m\":{m},\"distinct\":");
            json_moments(j, md);
            j.raw(",\"uncovered_targets\":");
            json_moments(j, mh);
            j.raw(",\"pplus1_half_fraction\":");
            json_moments(j, mf);
            j.raw(",\"uniform_model_distinct\":");
            let um = rf
                .stats_rows
                .iter()
                .find(|(mm, _)| mm == m)
                .and_then(|(_, v)| v.first())
                .map(|s| s.uniform_model_distinct)
                .unwrap_or(f64::NAN);
            j.raw(&fmt_f(um));
            j.raw(",\"arm_distinct\":[");
            if let Some((_, v)) = rf.stats_rows.iter().find(|(mm, _)| mm == m) {
                for (vi, s) in v.iter().enumerate() {
                    if vi > 0 {
                        j.raw(",");
                    }
                    let _ = write!(j.0, "{}", s.distinct_nonzero);
                }
            }
            j.raw("]}");
        }
        j.raw("]}");
    }
    j.raw("],");
    j.key("nodal_arms");
    j.raw("[");
    for (ai, (arm, st)) in nodal_arms.iter().enumerate() {
        if ai > 0 {
            j.raw(",");
        }
        j.raw("{");
        j.key("name");
        j.str(&arm.name);
        j.raw(",");
        j.key("family");
        j.str(&arm.family);
        j.raw(",");
        j.key("params");
        j.str(&arm.params);
        j.raw(",");
        j.key("abscissae");
        let _ = write!(j.0, "{},", arm.abscissae);
        j.key("signed_points_n");
        let _ = write!(j.0, "{},", arm.logs.len());
        j.key("checks");
        j.raw("[");
        for (ci, (w, ok, det)) in arm.checks.iter().enumerate() {
            if ci > 0 {
                j.raw(",");
            }
            j.raw("{\"check\":");
            j.str(w);
            let _ = write!(j.0, ",\"ok\":{ok},\"detail\":");
            j.str(det);
            j.raw("}");
        }
        j.raw("],");
        j.key("stats");
        j.raw("[");
        for (si, s) in st.iter().enumerate() {
            if si > 0 {
                j.raw(",");
            }
            json_stats(j, s);
        }
        j.raw("],");
        j.key("z_against_matched_random_in_nodal_group");
        j.raw("[");
        if let Some(rf) = nodal_refs.get(&arm.logs.len()) {
            let mut first = true;
            for s in st {
                if let Some((m, md)) = rf.iter().find(|(m, _)| *m == s.m) {
                    if !first {
                        j.raw(",");
                    }
                    first = false;
                    let _ = write!(
                        j.0,
                        "{{\"m\":{m},\"z_distinct\":{},\"random_distinct\":",
                        fmt_f(z(s.distinct_nonzero as f64, md))
                    );
                    json_moments(j, md);
                    j.raw("}");
                }
            }
        }
        j.raw("]}");
    }
    j.raw("],");
    j.key("wall_seconds_not_a_benchmark");
    let _ = write!(j.0, "{}", fmt_f(wall));
    j.raw("}");
    eprintln!("[{label}] done in {wall:.1} s");
}

// ------------------------------------------------------------------ main ----

fn parse_list(s: &str) -> Vec<u64> {
    s.split(',')
        .filter(|t| !t.is_empty())
        .map(|t| t.parse().expect("integer list"))
        .collect()
}

fn usage() -> ! {
    eprintln!(
        "usage:\n  pplus1-census find-primes --bits K --divisor D [--count C]\n      the first C primes p >= 2^K with D | p+1, and the first C with (p+1)/2 prime\n  pplus1-census census --primes p1,p2,... --seed HEX [--random-arms 20] [--m-max 3] [--m4-max-n 260]\n      [--coset-ds 128,144,...] [--subgroup-ds 256,...] [--union-bounds 128,...] [--second-e 3] [--extra-ls 64,128] [--no-nodal]"
    );
    std::process::exit(2)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        usage();
    }
    let mut opts: HashMap<String, String> = HashMap::new();
    let mut i = 2;
    while i < args.len() {
        if let Some(k) = args[i].strip_prefix("--") {
            if i + 1 < args.len() && !args[i + 1].starts_with("--") {
                opts.insert(k.to_string(), args[i + 1].clone());
                i += 2;
            } else {
                opts.insert(k.to_string(), "true".into());
                i += 1;
            }
        } else {
            usage();
        }
    }
    match args[1].as_str() {
        "find-primes" => {
            let bits: u32 = opts
                .get("bits")
                .map(|s| s.parse().unwrap())
                .unwrap_or_else(|| usage());
            let d: u64 = opts.get("divisor").map(|s| s.parse().unwrap()).unwrap_or(1);
            let count: usize = opts.get("count").map(|s| s.parse().unwrap()).unwrap_or(3);
            let lo = 1u64 << bits;
            let mut found = 0;
            let mut m = lo / d + 1;
            println!("{{\"smooth_candidates\":[");
            while found < count {
                let p = m * d - 1;
                if p >= lo && is_prime(p) {
                    let f = factor(p + 1);
                    println!(
                        "{}{{\"p\":{p},\"p_plus_1\":{:?},\"divisors\":{}}}",
                        if found > 0 { "," } else { "" },
                        f,
                        divisors(&f).len()
                    );
                    found += 1;
                }
                m += 1;
            }
            println!("],\"control_candidates\":[");
            let mut found = 0;
            let mut p = lo | 1;
            while found < count {
                if is_prime(p) && (p + 1) % 4 == 2 && is_prime(p.div_ceil(2)) {
                    println!(
                        "{}{{\"p\":{p},\"p_plus_1\":{:?}}}",
                        if found > 0 { "," } else { "" },
                        factor(p + 1)
                    );
                    found += 1;
                }
                p += 2;
            }
            println!("]}}");
        }
        "census" => {
            let primes = parse_list(opts.get("primes").unwrap_or_else(|| usage()));
            let seed = u64::from_str_radix(
                opts.get("seed")
                    .unwrap_or_else(|| usage())
                    .trim_start_matches("0x"),
                16,
            )
            .expect("hex seed");
            let cfg = Config {
                master_seed: seed,
                random_arms: opts
                    .get("random-arms")
                    .map(|s| s.parse().unwrap())
                    .unwrap_or(20),
                m_max: opts.get("m-max").map(|s| s.parse().unwrap()).unwrap_or(3),
                m4_max_n: opts
                    .get("m4-max-n")
                    .map(|s| s.parse().unwrap())
                    .unwrap_or(260),
                coset_ds: opts
                    .get("coset-ds")
                    .map(|s| parse_list(s))
                    .unwrap_or_default(),
                subgroup_ds: opts
                    .get("subgroup-ds")
                    .map(|s| parse_list(s))
                    .unwrap_or_default(),
                union_bounds: opts
                    .get("union-bounds")
                    .map(|s| parse_list(s))
                    .unwrap_or_default(),
                coset_second_e: opts
                    .get("second-e")
                    .map(|s| s.parse().unwrap())
                    .unwrap_or(3),
                extra_ls: opts
                    .get("extra-ls")
                    .map(|s| parse_list(s))
                    .unwrap_or_default(),
            };
            let nodal = !opts.contains_key("no-nodal");
            let mut j = Json::new();
            j.raw("{\"schema\":\"pplus1-census/v1\",");
            j.key("master_seed_hex");
            j.str(&format!("{seed:016x}"));
            j.raw(",\"seed_derivation\":\"child = SplitMix64(master XOR FNV1a64(domain)); domains pplus1-census/curve/v1/p=<p>, pplus1-census/random/v1/p=<p>/n=<n>/arm=<i>, pplus1-census/nodal-random/v1/p=<p>/n=<n>/arm=<i>\",");
            let _ = write!(
                j.0,
                "\"config\":{{\"random_arms\":{},\"m_max\":{},\"m4_max_n\":{},\"coset_ds\":{:?},\"subgroup_ds\":{:?},\"union_bounds\":{:?},\"coset_second_e\":{},\"extra_ls\":{:?},\"nodal\":{nodal}}},",
                cfg.random_arms, cfg.m_max, cfg.m4_max_n, cfg.coset_ds, cfg.subgroup_ds, cfg.union_bounds, cfg.coset_second_e, cfg.extra_ls
            );
            j.key("instances");
            j.raw("[");
            for (k, &p) in primes.iter().enumerate() {
                assert!(is_prime(p), "{p} is not prime");
                assert!(p < (1u64 << 31), "p must be below 2^31 for the tables");
                if k > 0 {
                    j.raw(",");
                }
                run_instance(p, &format!("p{k}"), &cfg, &mut j, nodal);
            }
            j.raw("]}");
            println!("{}", j.0);
        }
        _ => usage(),
    }
}

// ----------------------------------------------------------------- tests ----

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dickson_composition_and_lucas_agree() {
        let f = Fp { p: 1_000_003 };
        for x in [0u64, 1, 2, 3, 17, 999_999] {
            // D_6 = D_3 o D_2 = D_2 o D_3
            assert_eq!(dickson(&f, 6, x), dickson_3(&f, dickson_2(&f, x)));
            assert_eq!(dickson(&f, 6, x), dickson_2(&f, dickson_3(&f, x)));
            // D_5 by the Lucas ladder against the explicit polynomial x^5 - 5x^3 + 5x
            let x3 = f.mul(x, f.mul(x, x));
            let x5 = f.mul(x3, f.mul(x, x));
            let d5 = f.add(f.sub(x5, f.mul(5, x3)), f.mul(5, x));
            assert_eq!(dickson(&f, 5, x), d5);
            // D_10 = D_5 o D_2
            assert_eq!(dickson(&f, 10, x), dickson(&f, 5, dickson_2(&f, x)));
        }
    }

    #[test]
    fn torus_points_have_norm_one_and_trace_identity() {
        let f = Fp { p: 10007 };
        let q = Fq {
            f,
            nu: f.least_nonsquare(),
        };
        for a in 1..200u64 {
            let z = q.torus_point(a);
            assert_eq!(q.norm(z), 1);
            assert_eq!(q.pow(z, 10008), q.one());
            // D_k(Tr z) = Tr(z^k)
            for k in [2u64, 3, 7, 12] {
                assert_eq!(
                    dickson(&f, k, q.trace_norm_one(z)),
                    q.trace_norm_one(q.pow(z, k))
                );
            }
        }
    }

    #[test]
    fn sqrt_is_a_square_root() {
        for p in [10007u64, 10009, 65519, 65521] {
            let f = Fp { p };
            for a in 1..300u64 {
                if let Some(r) = f.sqrt(a) {
                    assert_eq!(f.mul(r, r), a);
                    assert!(r <= p - r);
                } else {
                    assert_eq!(f.legendre(a), p - 1);
                }
            }
        }
    }

    #[test]
    fn nodal_cubic_is_the_torus() {
        let p = 4091u64; // p + 1 = 4092 = 2^2 * 3 * 11 * 31
        let f = Fp { p };
        let nu = f.least_nonsquare();
        let q = Fq { f, nu };
        let c = Curve {
            f,
            a2: nu,
            a4: 0,
            a6: 0,
        };
        let phi = |pt: Pt| -> Fp2 {
            match pt {
                Pt::Inf => q.one(),
                Pt::Aff(x, y) => {
                    let y2 = f.mul(y, y);
                    let nx2 = f.mul(nu, f.mul(x, x));
                    let den = f.inv(f.sub(y2, nx2));
                    Fp2 {
                        u: f.mul(f.add(y2, nx2), den),
                        v: f.mul(f.mul(2, f.mul(x, y)), den),
                    }
                }
            }
        };
        let mut pts = Vec::new();
        for x in 1..p {
            if let Some((a, _)) = c.lift(x) {
                pts.push(a);
            }
        }
        assert_eq!(pts.len() as u64 * 2 - 1, p); // x^2 (x + nu): (p-1)/2 squares among x+nu, minus... check count = p+1 nonsingular points incl. O and (−nu, 0)
        for i in 0..60 {
            for j in 0..60 {
                let s = c.add(pts[i], pts[j]);
                assert!(c.on_curve(s));
                assert_eq!(phi(s), q.mul(phi(pts[i]), phi(pts[j])));
            }
        }
        // trace formula Tr(phi(x,y)) = 2 + 4 nu / x
        for pt in pts.iter().take(50) {
            if let Pt::Aff(x, _) = *pt {
                assert_eq!(
                    q.trace_norm_one(phi(*pt)),
                    f.add(2, f.mul(f.mul(4, nu), f.inv(x)))
                );
            }
        }
    }

    #[test]
    fn small_census_is_exact() {
        // Z/101 with base {+-1, +-2}: pair sums {0 (x2), +-3, +-1, 2, -2, 4, -4...}
        let logs = vec![1u32, 2, 99, 100];
        let half = vec![0u8; 101];
        let mut count = Vec::new();
        let s = sum_census(&logs, 101, 2, &half, &mut count);
        assert_eq!(s.tuples, 6);
        assert_eq!(s.zero_hits, 2);
        // sums: 1+2=3, 1+99=100, 1+100=0, 2+99=0, 2+100=1, 99+100=98 -> nonzero distinct {3,100,1,98}
        assert_eq!(s.distinct_nonzero, 4);
    }
}

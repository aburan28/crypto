//! twist-only analyzer. Reads census_main.jsonl (1000 rows, ten primes 53..97), splits curves into
//! "twist-only" (no kernel labelled jac) and the rest, and tests cheap invariants for association.
//! No dependencies. Usage: twist-only <census_main.jsonl>   (prints a text report on stdout)
//! Seeds: master seed MASTER below; every random stream is SplitMix64(MASTER ^ fnv1a(stream name)).

use std::collections::BTreeMap;

const MASTER: u64 = 20261205;
const B_ROW: usize = 20000; // stratified permutations for row-level omnibus tests
const B_PRIME: usize = 200000; // random prime-level assignments for p-mod features
const ALPHA: f64 = 0.05;

// ------------------------------------------------------------------ PRNG
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: usize) -> usize {
        // rejection-free enough for n << 2^64 (bias < 2^-50)
        (self.next() % n as u64) as usize
    }
    fn unif(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}
fn fnv1a(s: &str) -> u64 {
    let mut h = 0xcbf29ce484222325u64;
    for b in s.bytes() {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h
}
fn stream(name: &str) -> Rng {
    Rng(MASTER ^ fnv1a(name))
}
fn shuffle<T>(v: &mut [T], r: &mut Rng) {
    for i in (1..v.len()).rev() {
        let j = r.below(i + 1);
        v.swap(i, j);
    }
}

// ------------------------------------------------------------------ tiny JSON
#[derive(Debug, Clone)]
enum J {
    N(i64),
    S(String),
    B(bool),
    A(Vec<J>),
    O(Vec<(String, J)>),
}
struct P<'a> {
    s: &'a [u8],
    i: usize,
}
impl<'a> P<'a> {
    fn ws(&mut self) {
        while self.i < self.s.len() && (self.s[self.i] as char).is_whitespace() {
            self.i += 1;
        }
    }
    fn val(&mut self) -> J {
        self.ws();
        match self.s[self.i] {
            b'{' => {
                self.i += 1;
                let mut v = vec![];
                loop {
                    self.ws();
                    if self.s[self.i] == b'}' {
                        self.i += 1;
                        break;
                    }
                    if self.s[self.i] == b',' {
                        self.i += 1;
                        continue;
                    }
                    let k = match self.val() {
                        J::S(k) => k,
                        _ => panic!("key"),
                    };
                    self.ws();
                    assert!(self.s[self.i] == b':');
                    self.i += 1;
                    let x = self.val();
                    v.push((k, x));
                }
                J::O(v)
            }
            b'[' => {
                self.i += 1;
                let mut v = vec![];
                loop {
                    self.ws();
                    if self.s[self.i] == b']' {
                        self.i += 1;
                        break;
                    }
                    if self.s[self.i] == b',' {
                        self.i += 1;
                        continue;
                    }
                    v.push(self.val());
                }
                J::A(v)
            }
            b'"' => {
                self.i += 1;
                let st = self.i;
                while self.s[self.i] != b'"' {
                    self.i += 1;
                }
                let r = String::from_utf8(self.s[st..self.i].to_vec()).unwrap();
                self.i += 1;
                J::S(r)
            }
            b't' => {
                self.i += 4;
                J::B(true)
            }
            b'f' => {
                self.i += 5;
                J::B(false)
            }
            _ => {
                let st = self.i;
                while self.i < self.s.len() && (self.s[self.i] == b'-' || self.s[self.i].is_ascii_digit()) {
                    self.i += 1;
                }
                J::N(std::str::from_utf8(&self.s[st..self.i]).unwrap().parse().expect("integer"))
            }
        }
    }
}
fn get<'a>(o: &'a J, k: &str) -> &'a J {
    match o {
        J::O(v) => &v.iter().find(|(a, _)| a == k).unwrap_or_else(|| panic!("missing {}", k)).1,
        _ => panic!("not object"),
    }
}
fn num(j: &J) -> i64 {
    match j {
        J::N(x) => *x,
        _ => panic!("not number"),
    }
}
fn arr(j: &J) -> &Vec<J> {
    match j {
        J::A(v) => v,
        _ => panic!("not array"),
    }
}
fn st(j: &J) -> &str {
    match j {
        J::S(s) => s,
        _ => panic!("not string"),
    }
}

// ------------------------------------------------------------------ arithmetic mod p
fn pow_mod(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = (r as u128 * a as u128 % p as u128) as u64;
        }
        a = (a as u128 * a as u128 % p as u128) as u64;
        e >>= 1;
    }
    r
}
fn chi(a: i64, p: u64) -> i64 {
    let a = a.rem_euclid(p as i64) as u64;
    if a == 0 {
        return 0;
    }
    if pow_mod(a, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}

// polynomials over F_p as Vec<u64> (low to high), modulo a monic septic f
fn trim(a: &mut Vec<u64>) {
    while a.len() > 1 && *a.last().unwrap() == 0 {
        a.pop();
    }
}
fn mulmod(a: &[u64], b: &[u64], f: &[u64], p: u64) -> Vec<u64> {
    let n = f.len() - 1;
    let mut r = vec![0u64; 2 * n];
    for i in 0..a.len() {
        for j in 0..b.len() {
            r[i + j] = (r[i + j] + a[i] * b[j]) % p;
        }
    }
    for d in (n..2 * n).rev() {
        let c = r[d];
        if c != 0 {
            for k in 0..=n {
                r[d - n + k] = (r[d - n + k] + (p - c) % p * f[k]) % p;
            }
        }
    }
    r.truncate(n);
    r
}
fn powpoly(a: &[u64], mut e: u64, f: &[u64], p: u64) -> Vec<u64> {
    let n = f.len() - 1;
    let mut r = vec![0u64; n];
    r[0] = 1;
    let mut b = a.to_vec();
    b.resize(n, 0);
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod(&r, &b, f, p);
        }
        b = mulmod(&b, &b, f, p);
        e >>= 1;
    }
    r
}
fn polrem(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    trim(&mut r);
    let mut bb = b.to_vec();
    trim(&mut bb);
    let inv = pow_mod(*bb.last().unwrap(), p - 2, p);
    while r.len() >= bb.len() && !(r.len() == 1 && r[0] == 0) {
        let c = *r.last().unwrap() * inv % p;
        let sh = r.len() - bb.len();
        for i in 0..bb.len() {
            r[sh + i] = (r[sh + i] + p - c * bb[i] % p) % p;
        }
        trim(&mut r);
        if r.len() < bb.len() {
            break;
        }
    }
    r
}
fn gcd_deg(a: &[u64], b: &[u64], p: u64) -> usize {
    let (mut x, mut y) = (a.to_vec(), b.to_vec());
    trim(&mut x);
    trim(&mut y);
    while !(y.len() == 1 && y[0] == 0) {
        let r = polrem(&x, &y, p);
        x = y;
        y = r;
        trim(&mut y);
    }
    x.len() - 1
}
/// monic septic is irreducible iff x^(p^7) = x mod f and gcd(x^p - x, f) = 1 (7 is prime).
fn is_irreducible_septic(f: &[u64], p: u64) -> bool {
    let mut x = vec![0u64; 7];
    x[1] = 1;
    let mut z = x.clone();
    let mut zp = vec![];
    for k in 0..7 {
        z = powpoly(&z, p, f, p);
        if k == 0 {
            zp = z.clone();
        }
    }
    if z != x {
        return false;
    }
    let mut d: Vec<u64> = (0..7).map(|i| (zp[i] + p - x[i]) % p).collect();
    trim(&mut d);
    if d.len() == 1 && d[0] == 0 {
        return false;
    }
    gcd_deg(f, &d, p) == 0
}

// ------------------------------------------------------------------ statistics
fn lnfact_table(n: usize) -> Vec<f64> {
    let mut t = vec![0.0; n + 1];
    for i in 1..=n {
        t[i] = t[i - 1] + (i as f64).ln();
    }
    t
}
/// two-sided Fisher exact p for [[a,b],[c,d]] (sum of tables with prob <= observed).
fn fisher(a: usize, b: usize, c: usize, d: usize, lf: &[f64]) -> f64 {
    let r1 = a + b;
    let r2 = c + d;
    let k = a + c;
    let n = r1 + r2;
    let lp = |x: usize| lf[r1] - lf[x] - lf[r1 - x] + lf[r2] - lf[k - x] - lf[r2 - (k - x)] + lf[k] + lf[n - k] - lf[n];
    let lo = if k > r2 { k - r2 } else { 0 };
    let hi = k.min(r1);
    let lobs = lp(a);
    let mut s = 0.0;
    for x in lo..=hi {
        let l = lp(x);
        if l <= lobs + 1e-9 {
            s += l.exp();
        }
    }
    s.min(1.0)
}
fn wilson(k: usize, n: usize) -> (f64, f64, f64) {
    if n == 0 {
        return (f64::NAN, f64::NAN, f64::NAN);
    }
    let z = 1.959964;
    let nf = n as f64;
    let ph = k as f64 / nf;
    let den = 1.0 + z * z / nf;
    let c = (ph + z * z / (2.0 * nf)) / den;
    let h = z * (ph * (1.0 - ph) / nf + z * z / (4.0 * nf * nf)).sqrt() / den;
    (ph, (c - h).max(0.0), (c + h).min(1.0))
}
/// Newcombe hybrid-score interval for p1 - p2.
fn newcombe(k1: usize, n1: usize, k2: usize, n2: usize) -> (f64, f64, f64) {
    let (p1, l1, u1) = wilson(k1, n1);
    let (p2, l2, u2) = wilson(k2, n2);
    let d = p1 - p2;
    (d, d - ((p1 - l1).powi(2) + (u2 - p2).powi(2)).sqrt(), d + ((u1 - p1).powi(2) + (p2 - l2).powi(2)).sqrt())
}
fn chi2_counts(n: &[usize], k: &[usize]) -> f64 {
    // levels x {outcome=1, outcome=0}
    let tn: usize = n.iter().sum();
    let tk: usize = k.iter().sum();
    if tn == 0 {
        return 0.0;
    }
    let q = tk as f64 / tn as f64;
    let mut s = 0.0;
    for i in 0..n.len() {
        let e1 = n[i] as f64 * q;
        let e0 = n[i] as f64 * (1.0 - q);
        if e1 > 0.0 {
            s += (k[i] as f64 - e1).powi(2) / e1;
        }
        if e0 > 0.0 {
            s += ((n[i] - k[i]) as f64 - e0).powi(2) / e0;
        }
    }
    s
}

// ------------------------------------------------------------------ data
struct Row {
    p: u64,
    nn: [i64; 3],
    e1: i64,
    nj: i64,
    t: i64,
    c: i64,
    f: Vec<i64>,
    lab: [String; 2], // stored labels (kappa = chi_p(-1))
}
fn flip(l: &str) -> String {
    match l {
        "jac" => "twist".into(),
        "twist" => "jac".into(),
        o => o.into(),
    }
}

enum FKind {
    Cat { codes: Vec<usize>, names: Vec<String> },
    Cont(Vec<f64>),
}
struct Feat {
    name: String,
    control: bool,     // expected null by construction (model-dependent or random nuisance)
    prime_level: bool, // function of p only: cluster permutation over the 10 primes
    kind: FKind,
}
fn cat_from(vals: &[i64], label: impl Fn(i64) -> String) -> FKind {
    let mut d: Vec<i64> = vals.to_vec();
    d.sort();
    d.dedup();
    let codes = vals.iter().map(|v| d.iter().position(|x| x == v).unwrap()).collect();
    FKind::Cat { codes, names: d.iter().map(|v| label(*v)).collect() }
}

struct Outcome {
    name: &'static str,
    rows: Vec<usize>, // row indices included
    y: Vec<u8>,       // 1 = event (twist-only / agree), aligned with rows
}

fn omnibus(f: &Feat, oc: &Outcome, rows: &[Row], pidx: &[usize], nprimes: usize, bperm: usize, rng: &mut Rng) -> (f64, f64) {
    // returns (statistic, permutation p). Row-level: status shuffled within primes. Prime-level: levels shuffled across primes.
    let m = oc.rows.len();
    let strat: Vec<usize> = oc.rows.iter().map(|&i| pidx[i]).collect();
    match &f.kind {
        FKind::Cat { codes, names } => {
            let nl = names.len();
            let lv: Vec<usize> = oc.rows.iter().map(|&i| codes[i]).collect();
            let stat = |lv: &[usize], y: &[u8]| {
                let mut n = vec![0usize; nl];
                let mut k = vec![0usize; nl];
                for i in 0..m {
                    n[lv[i]] += 1;
                    k[lv[i]] += y[i] as usize;
                }
                chi2_counts(&n, &k)
            };
            let obs = stat(&lv, &oc.y);
            let mut ge = 0usize;
            if f.prime_level {
                // per-prime level (constant within prime); permute the prime->level map
                let mut plev = vec![0usize; nprimes];
                for i in 0..m {
                    plev[strat[i]] = lv[i];
                }
                let mut pn = vec![0usize; nprimes];
                let mut pk = vec![0usize; nprimes];
                for i in 0..m {
                    pn[strat[i]] += 1;
                    pk[strat[i]] += oc.y[i] as usize;
                }
                for _ in 0..bperm {
                    shuffle(&mut plev, rng);
                    let mut n = vec![0usize; nl];
                    let mut k = vec![0usize; nl];
                    for q in 0..nprimes {
                        n[plev[q]] += pn[q];
                        k[plev[q]] += pk[q];
                    }
                    if chi2_counts(&n, &k) >= obs - 1e-9 {
                        ge += 1;
                    }
                }
            } else {
                let mut groups: Vec<Vec<usize>> = vec![vec![]; nprimes];
                for i in 0..m {
                    groups[strat[i]].push(i);
                }
                let mut y = oc.y.clone();
                for _ in 0..bperm {
                    for g in &groups {
                        let mut vals: Vec<u8> = g.iter().map(|&i| y[i]).collect();
                        shuffle(&mut vals, rng);
                        for (a, &i) in g.iter().enumerate() {
                            y[i] = vals[a];
                        }
                    }
                    if stat(&lv, &y) >= obs - 1e-9 {
                        ge += 1;
                    }
                }
            }
            (obs, (ge as f64 + 1.0) / (bperm as f64 + 1.0))
        }
        FKind::Cont(x) => {
            let xv: Vec<f64> = oc.rows.iter().map(|&i| x[i]).collect();
            let diff = |y: &[u8]| {
                let (mut s1, mut n1, mut s0, mut n0) = (0.0, 0.0, 0.0, 0.0);
                for i in 0..m {
                    if y[i] == 1 {
                        s1 += xv[i];
                        n1 += 1.0;
                    } else {
                        s0 += xv[i];
                        n0 += 1.0;
                    }
                }
                (s1 / n1 - s0 / n0).abs()
            };
            let obs = diff(&oc.y);
            let mut groups: Vec<Vec<usize>> = vec![vec![]; nprimes];
            for i in 0..m {
                groups[strat[i]].push(i);
            }
            let mut y = oc.y.clone();
            let mut ge = 0usize;
            for _ in 0..bperm {
                for g in &groups {
                    let mut vals: Vec<u8> = g.iter().map(|&i| y[i]).collect();
                    shuffle(&mut vals, rng);
                    for (a, &i) in g.iter().enumerate() {
                        y[i] = vals[a];
                    }
                }
                if diff(&y) >= obs - 1e-12 {
                    ge += 1;
                }
            }
            let _ = rows;
            (obs, (ge as f64 + 1.0) / (bperm as f64 + 1.0))
        }
    }
}

/// Frobenius characteristic polynomial of the genus-3 Jacobian from N_1,N_2,N_3 (coefficients c0..c6, c6 = 1).
fn charpoly(p: i128, n: [i64; 3]) -> [i128; 7] {
    let s = |k: u32| p.pow(k) + 1 - n[(k - 1) as usize] as i128;
    let (s1, s2, s3) = (s(1), s(2), s(3));
    let e1 = s1;
    let e2 = (e1 * s1 - s2) / 2;
    let e3 = (e2 * s1 - e1 * s2 + s3) / 3;
    [p * p * p, -p * p * e1, p * e2, -e3, e2, -e1, 1]
}
fn peval(c: &[i128; 7], x: i128) -> i128 {
    c.iter().rev().fold(0, |a, &co| a * x + co)
}
/// Necessary condition for an F-stable Lagrangian in J[l] (l odd prime != p): P = Q * Q^dagger mod l with
/// Q cubic monic over F_l and Q^dagger having roots p/lambda_i (Weil pairing duality).
fn lagrangian_necessary(c: &[i128; 7], p: i128, l: i128) -> bool {
    let inv = |a: i128| -> i128 { let mut r = 1i128; let mut b = a.rem_euclid(l); let mut e = l - 2; while e > 0 { if e & 1 == 1 { r = r * b % l } b = b * b % l; e >>= 1 } r };
    let pm = p.rem_euclid(l);
    for s1 in 0..l {
        for s2 in 0..l {
            for s3 in 1..l {
                let i3 = inv(s3);
                let (f1, f2, f3) = (pm * s2 % l * i3 % l, pm * pm % l * s1 % l * i3 % l, pm * pm % l * pm % l * i3 % l);
                // Q = x^3 - s1 x^2 + s2 x - s3 ; Qd = x^3 - f1 x^2 + f2 x - f3
                let q = [-s3, s2, -s1, 1i128];
                let d = [-f3, f2, -f1, 1i128];
                let mut prod = [0i128; 7];
                for i in 0..4 { for j in 0..4 { prod[i + j] += q[i] * d[j]; } }
                if (0..7).all(|k| (prod[k] - c[k]).rem_euclid(l) == 0) { return true; }
            }
        }
    }
    false
}
fn is_prime(n: i64) -> bool {
    if n < 2 { return false; }
    let mut d = 2;
    while d * d <= n { if n % d == 0 { return false; } d += 1; }
    true
}

 fn main() {
    let path = std::env::args().nth(1).expect("usage: twist-only census_main.jsonl");
    let text = std::fs::read_to_string(&path).expect("read");
    let mut rows: Vec<Row> = vec![];
    for line in text.lines() {
        if line.trim().is_empty() {
            continue;
        }
        let j = P { s: line.as_bytes(), i: 0 }.val();
        let n = arr(get(&j, "N"));
        let p = num(get(&j, "p")) as u64;
        let ks = arr(get(&j, "kernels"));
        rows.push(Row {
            p,
            nn: [num(&n[0]), num(&n[1]), num(&n[2])],
            e1: p as i64 + 1 - num(&n[0]),
            nj: num(get(&j, "nJ")),
            t: num(get(&j, "t")),
            c: num(get(&j, "c")),
            f: arr(get(&j, "f")).iter().map(num).collect(),
            lab: [st(get(&ks[0], "label")).to_string(), st(get(&ks[1], "label")).to_string()],
        });
    }
    let nrows = rows.len();
    let mut primes: Vec<u64> = rows.iter().map(|r| r.p).collect();
    primes.sort();
    primes.dedup();
    let pidx: Vec<usize> = rows.iter().map(|r| primes.iter().position(|&q| q == r.p).unwrap()).collect();
    let np = primes.len();
    let lf = lnfact_table(2000);

    println!("# twist-only analyzer output (master seed {}, B_row {}, B_prime {})", MASTER, B_ROW, B_PRIME);
    println!("rows {}  primes {:?}", nrows, primes);

    // ---- sanity: irreducibility, f(0) != 0, t/c relation, nJ not divisible by 3
    let mut irr = 0;
    let mut c_ok = 0;
    for r in &rows {
        let fu: Vec<u64> = r.f.iter().map(|&x| x.rem_euclid(r.p as i64) as u64).collect();
        if r.f.len() == 8 && fu[7] == 1 && is_irreducible_septic(&fu, r.p) {
            irr += 1;
        }
        let mut v = 0i128;
        for co in r.f.iter().rev() {
            v = (v * r.t as i128 + *co as i128) % r.p as i128;
        }
        if v as i64 == r.c {
            c_ok += 1;
        }
    }
    println!("sanity: f monic irreducible septic {}/{}; c == f(t) mod p {}/{}", irr, nrows, c_ok, nrows);

    // ---- label census
    let mut cnt: BTreeMap<String, usize> = BTreeMap::new();
    for r in &rows {
        let mut a = [r.lab[0].clone(), r.lab[1].clone()];
        a.sort();
        *cnt.entry(format!("{}+{}", a[0], a[1])).or_default() += 1;
    }
    println!("label pairs (stored kappa = chi_p(-1)): {:?}", cnt);

    // ---- outcomes
    let s1: Vec<u8> = rows.iter().map(|r| (!(r.lab[0] == "jac" || r.lab[1] == "jac")) as u8).collect();
    let s2: Vec<u8> = rows
        .iter()
        .map(|r| {
            let (a, b) = if r.p % 4 == 3 { (flip(&r.lab[0]), flip(&r.lab[1])) } else { (r.lab[0].clone(), r.lab[1].clone()) };
            (!(a == "jac" || b == "jac")) as u8
        })
        .collect();
    let allrows: Vec<usize> = (0..nrows).collect();
    let nd: Vec<usize> = (0..nrows).filter(|&i| rows[i].lab[0] != "degenerate" && rows[i].lab[1] != "degenerate").collect();
    let outcomes = vec![
        Outcome { name: "S1 twist-only (stored kappa=chi_p(-1))", rows: allrows.clone(), y: s1.clone() },
        Outcome { name: "S2 twist-only (kappa=+1)", rows: allrows.clone(), y: s2.clone() },
        Outcome {
            name: "AGREE kernels carry equal sign (kappa-free, non-degenerate rows)",
            rows: nd.clone(),
            y: nd.iter().map(|&i| (rows[i].lab[0] == rows[i].lab[1]) as u8).collect(),
        },
    ];
    for oc in &outcomes {
        let k: usize = oc.y.iter().map(|&v| v as usize).sum();
        let (ph, lo, hi) = wilson(k, oc.rows.len());
        println!("outcome {}: {}/{} = {:.4} [{:.4}, {:.4}]", oc.name, k, oc.rows.len(), ph, lo, hi);
    }
    // independence reference for S1: among the 973 non-degenerate rows, (twist,twist) count
    {
        let tt = rows.iter().filter(|r| r.lab[0] == "twist" && r.lab[1] == "twist").count();
        let dt = rows.iter().filter(|r| (r.lab[0] == "degenerate") != (r.lab[1] == "degenerate") && (r.lab[0] == "twist" || r.lab[1] == "twist")).count();
        let (ph, lo, hi) = wilson(tt, nd.len());
        println!("twist+twist {} ({:.4} [{:.4}, {:.4}] of {} non-degenerate rows), degenerate+twist {}, degenerate+degenerate {}", tt, ph, lo, hi, nd.len(),
            dt, rows.iter().filter(|r| r.lab[0] == "degenerate" && r.lab[1] == "degenerate").count());
        // fraction of twist among the 1946 non-degenerate kernel labels, and the independence expectation q^2
        let mut tw = 0;
        let mut nk = 0;
        for &i in &nd {
            for l in &rows[i].lab {
                nk += 1;
                if l == "twist" {
                    tw += 1;
                }
            }
        }
        let q = tw as f64 / nk as f64;
        println!("independence reference: P(twist) per non-degenerate kernel {:.4} -> q^2 = {:.4} vs observed twist+twist share {:.4}", q, q * q, tt as f64 / nd.len() as f64);
    }

    // ---- per-prime table for S1 and heterogeneity test
    {
        println!("\n## per-prime S1 (twist-only) rate");
        let mut n = vec![0usize; np];
        let mut k = vec![0usize; np];
        for i in 0..nrows {
            n[pidx[i]] += 1;
            k[pidx[i]] += s1[i] as usize;
        }
        for q in 0..np {
            let (ph, lo, hi) = wilson(k[q], n[q]);
            println!("p={:3} p%3={} p%4={} p%8={}  {:3}/{:3} = {:.3} [{:.3}, {:.3}]", primes[q], primes[q] % 3, primes[q] % 4, primes[q] % 8, k[q], n[q], ph, lo, hi);
        }
        let obs = chi2_counts(&n, &k);
        let mut rng = stream("heterogeneity");
        let mut y = s1.clone();
        let mut ge = 0;
        let bb = 20000;
        for _ in 0..bb {
            shuffle(&mut y, &mut rng);
            let mut n2 = vec![0usize; np];
            let mut k2 = vec![0usize; np];
            for i in 0..nrows {
                n2[pidx[i]] += 1;
                k2[pidx[i]] += y[i] as usize;
            }
            if chi2_counts(&n2, &k2) >= obs - 1e-9 {
                ge += 1;
            }
        }
        println!("heterogeneity across the 10 primes: chi2 = {:.3} (9 df), permutation p = {:.4} (B={})", obs, (ge as f64 + 1.0) / (bb as f64 + 1.0), bb);
    }

    // ---- charpoly-derived sanity checks and Part B quantities
    let cps: Vec<[i128; 7]> = rows.iter().map(|r| charpoly(r.p as i128, r.nn)).collect();
    let p1_ok = (0..nrows).filter(|&i| peval(&cps[i], 1) == rows[i].nj as i128).count();
    let prime_ok = rows.iter().filter(|r| is_prime(r.nj)).count();
    let phi7_ok = (0..nrows).filter(|&i| (1..=5).all(|k| cps[i][k].rem_euclid(2) == 1)).count();
    let ordinary = (0..nrows).filter(|&i| cps[i][3].rem_euclid(rows[i].p as i128) != 0).count();
    let r_div_twist = (0..nrows).filter(|&i| peval(&cps[i], -1).rem_euclid(rows[i].nj as i128) == 0).count();
    println!("charpoly from N1,N2,N3: P(1) == #J on {}/{} rows; #J prime {}/{}; P mod 2 == x^6+x^5+...+1 (Phi_7 mod 2) {}/{}; a3 != 0 mod p (ordinary) {}/{}; #J divides P(-1) on {}/{} rows",
        p1_ok, nrows, prime_ok, nrows, phi7_ok, nrows, ordinary, nrows, r_div_twist, nrows);
    let e1_all_odd = rows.iter().filter(|r| r.e1.rem_euclid(2) == 1).count();
    println!("e1 = p+1-N1 odd on {}/{} rows", e1_all_odd, nrows);
    let nec: Vec<Vec<bool>> = [3i128, 5, 7].iter().map(|&l| (0..nrows).map(|i| lagrangian_necessary(&cps[i], rows[i].p as i128, l)).collect()).collect();
    println!("\n## Part B data: necessary condition for an F-stable Lagrangian in J[l] (P = Q Q^dagger mod l), by p mod l and twist-only status (S1)");
    for (li, l) in [3i64, 5, 7].iter().enumerate() {
        for cls in 0..*l {
            let (mut n_all, mut ok_all, mut n_t, mut ok_t) = (0, 0, 0, 0);
            for i in 0..nrows {
                if rows[i].p as i64 % l != cls { continue; }
                n_all += 1; if nec[li][i] { ok_all += 1; }
                if s1[i] == 1 { n_t += 1; if nec[li][i] { ok_t += 1; } }
            }
            if n_all == 0 { continue; }
            let (a, b, c) = wilson(ok_all, n_all);
            let (a2, b2, c2) = wilson(ok_t, n_t);
            println!("l={} p mod l={}: all rows {}/{} = {:.3} [{:.3}, {:.3}]; twist-only rows {}/{} = {:.3} [{:.3}, {:.3}]", l, cls, ok_all, n_all, a, b, c, ok_t, n_t, a2, b2, c2);
        }
    }

    // ---- features
    let mut feats: Vec<Feat> = vec![];
    let lab_chi0 = |x: i64| match x { -1 => "nonsquare".to_string(), 0 => "zero".to_string(), _ => "square".to_string() };
    let pv: Vec<i64> = rows.iter().map(|r| r.p as i64).collect();
    for m in [3i64, 4, 8] {
        let v: Vec<i64> = pv.iter().map(|p| p % m).collect();
        feats.push(Feat { name: format!("p mod {}", m), control: false, prime_level: true, kind: cat_from(&v, |x| format!("{}", x)) });
    }
    let e1: Vec<i64> = rows.iter().map(|r| r.e1).collect();
    feats.push(Feat { name: "N1 vs p+1 (sign of e1 = p+1-N1)".into(), control: false, prime_level: false, kind: cat_from(&e1.iter().map(|x| x.signum()).collect::<Vec<_>>(), |x| match x { -1 => "N1>p+1".into(), 0 => "N1=p+1".into(), _ => "N1<p+1".into() }) });
    for m in [2i64, 3, 5, 7] {
        let v: Vec<i64> = e1.iter().map(|x| x.rem_euclid(m)).collect();
        feats.push(Feat { name: format!("e1 mod {}", m), control: false, prime_level: false, kind: cat_from(&v, |x| format!("{}", x)) });
    }
    feats.push(Feat { name: "e1/sqrt(p) (mean difference)".into(), control: false, prime_level: false, kind: FKind::Cont(rows.iter().map(|r| r.e1 as f64 / (r.p as f64).sqrt()).collect()) });
    let nj: Vec<i64> = rows.iter().map(|r| r.nj).collect();
    for m in [3i64, 8] {
        let v: Vec<i64> = nj.iter().map(|x| x.rem_euclid(m)).collect();
        feats.push(Feat { name: format!("#J mod {}", m), control: false, prime_level: false, kind: cat_from(&v, |x| format!("{}", x)) });
    }
    feats.push(Feat { name: "#J/p^3 (mean difference)".into(), control: false, prime_level: false, kind: FKind::Cont(rows.iter().map(|r| r.nj as f64 / (r.p as f64).powi(3)).collect()) });
    let jac_leg = |a: i64, m: i64| -> i64 { let a = a.rem_euclid(m) as u64; if a == 0 { 0 } else if pow_mod(a, ((m - 1) / 2) as u64, m as u64) == 1 { 1 } else { -1 } };
    feats.push(Feat { name: "(#J / p) Legendre".into(), control: false, prime_level: false, kind: cat_from(&rows.iter().map(|r| chi(r.nj, r.p)).collect::<Vec<_>>(), &lab_chi0) });
    feats.push(Feat { name: "(p / #J) Legendre".into(), control: false, prime_level: false, kind: cat_from(&rows.iter().map(|r| jac_leg(r.p as i64, r.nj)).collect::<Vec<_>>(), &lab_chi0) });
    for (li, l) in [3i64, 5, 7].iter().enumerate() {
        feats.push(Feat { name: format!("PartB: l={} Lagrangian necessary condition holds", l), control: false, prime_level: false, kind: cat_from(&(0..nrows).map(|i| nec[li][i] as i64).collect::<Vec<_>>(), |x| format!("{}", x)) });
    }
    // controls: model-dependent coefficients (status is an isomorphism invariant, these are not), random nuisance t, c
    let chiv = |g: &dyn Fn(&Row) -> i64| -> Vec<i64> { rows.iter().map(|r| chi(g(r), r.p)).collect() };
    let lab_chi = |x: i64| match x { -1 => "nonsquare".to_string(), 0 => "zero".to_string(), _ => "square".to_string() };
    feats.push(Feat { name: "[control] chi(-f(0)) = chi(norm of a root of f)".into(), control: true, prime_level: false, kind: cat_from(&chiv(&|r| -r.f[0]), &lab_chi) });
    feats.push(Feat { name: "[control] chi(f(1))".into(), control: true, prime_level: false, kind: cat_from(&chiv(&|r| r.f.iter().sum::<i64>()), &lab_chi) });
    feats.push(Feat { name: "[control] chi(f(-1))".into(), control: true, prime_level: false, kind: cat_from(&chiv(&|r| r.f.iter().enumerate().map(|(i, c)| if i % 2 == 0 { *c } else { -*c }).sum::<i64>()), &lab_chi) });
    feats.push(Feat { name: "[control] f[6]==0 (trace of root zero)".into(), control: true, prime_level: false, kind: cat_from(&rows.iter().map(|r| (r.f[6].rem_euclid(r.p as i64) == 0) as i64).collect::<Vec<_>>(), |x| format!("{}", x)) });
    feats.push(Feat { name: "[control] t mod 2 (random tower parameter)".into(), control: true, prime_level: false, kind: cat_from(&rows.iter().map(|r| r.t.rem_euclid(2)).collect::<Vec<_>>(), |x| format!("{}", x)) });
    feats.push(Feat { name: "[control] chi(c), c = f(t) (enters the label formula)".into(), control: true, prime_level: false, kind: cat_from(&chiv(&|r| r.c), &lab_chi) });

    // ---- omnibus tests
    println!("\n## omnibus tests (permutation p; row-level features: outcome shuffled within primes; p-mod features: level map shuffled across the 10 primes)");
    struct Res { oc: usize, name: String, control: bool, stat: f64, p: f64 }
    let mut res: Vec<Res> = vec![];
    for (oi, oc) in outcomes.iter().enumerate() {
        for f in &feats {
            let mut rng = stream(&format!("omni/{}/{}", oi, f.name));
            let b = if f.prime_level { B_PRIME } else { B_ROW };
            let (stat, p) = omnibus(f, oc, &rows, &pidx, np, b, &mut rng);
            res.push(Res { oc: oi, name: f.name.clone(), control: f.control, stat, p });
        }
    }
    let m_primary = feats.iter().filter(|f| !f.control).count();
    let m_all = m_primary * outcomes.len();
    println!("tests per outcome (non-control features): {}; across the 3 outcomes: {}", m_primary, m_all);
    println!("Bonferroni thresholds at alpha {}: one outcome {:.5}; three outcomes {:.5}", ALPHA, ALPHA / m_primary as f64, ALPHA / m_all as f64);
    for (oi, oc) in outcomes.iter().enumerate() {
        println!("\n### outcome {}", oc.name);
        let mut v: Vec<&Res> = res.iter().filter(|r| r.oc == oi).collect();
        v.sort_by(|a, b| a.p.partial_cmp(&b.p).unwrap());
        for r in v {
            let tag = if r.control { "control" } else { "feature" };
            let surv1 = !r.control && r.p < ALPHA / m_primary as f64;
            let surv3 = !r.control && r.p < ALPHA / m_all as f64;
            println!("{:8} {:58} stat {:9.4}  p {:.5}  raw<0.05:{}  bonf(one outcome):{}  bonf(three outcomes):{}", tag, r.name, r.stat, r.p, r.p < ALPHA, surv1, surv3);
        }
        let nsig = res.iter().filter(|r| r.oc == oi && !r.control && r.p < ALPHA).count();
        println!("non-control features with raw p<0.05: {} of {} (about {:.1} expected under the global null)", nsig, m_primary, ALPHA * m_primary as f64);
    }

    // ---- level-by-level Fisher table for S1 (and AGREE) with Wilson and Newcombe intervals
    for oi in [0usize, 2] {
        let oc = &outcomes[oi];
        println!("\n## level-by-level (level vs all other levels), outcome {}", oc.name);
        println!("feature | level | n | events | rate [Wilson 95%] | rest rate | diff [Newcombe 95%] | Fisher p (row-level, ignores per-prime heterogeneity)");
        let mut nlev_tests = 0;
        let mut lines: Vec<(f64, String)> = vec![];
        for f in &feats {
            if let FKind::Cat { codes, names } = &f.kind {
                for (li, ln) in names.iter().enumerate() {
                    let (mut a, mut b, mut c, mut d) = (0, 0, 0, 0);
                    for (k, &i) in oc.rows.iter().enumerate() {
                        let inl = codes[i] == li;
                        match (inl, oc.y[k]) {
                            (true, 1) => a += 1,
                            (true, _) => b += 1,
                            (false, 1) => c += 1,
                            _ => d += 1,
                        }
                    }
                    if a + b == 0 || c + d == 0 {
                        continue;
                    }
                    let fp = fisher(a, b, c, d, &lf);
                    let (ph, lo, hi) = wilson(a, a + b);
                    let (qh, _, _) = wilson(c, c + d);
                    let (dd, dl, du) = newcombe(a, a + b, c, c + d);
                    if !f.control {
                        nlev_tests += 1;
                    }
                    lines.push((fp, format!("{} | {} | {} | {} | {:.3} [{:.3}, {:.3}] | {:.3} | {:+.3} [{:+.3}, {:+.3}] | {:.4}{}", f.name, ln, a + b, a, ph, lo, hi, qh, dd, dl, du, fp, if f.control { " (control)" } else { "" })));
                }
            }
        }
        lines.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
        for (_, l) in &lines {
            println!("{}", l);
        }
        println!("non-control level-vs-rest tests: {}; Bonferroni threshold {:.5}; smallest Fisher p {:.4}", nlev_tests, ALPHA / nlev_tests as f64, lines.first().map(|x| x.0).unwrap_or(1.0));
    }

    // ---- negative control: random binary / ternary features through the same pipeline
    {
        println!("\n## negative control: 100 random 3-level features (seeded), full stratified omnibus on S1, B=2000");
        let mut rng = stream("negctl");
        let mut below5 = 0;
        let mut below1 = 0;
        for k in 0..100 {
            let codes: Vec<usize> = (0..nrows).map(|_| rng.below(3)).collect();
            let f = Feat { name: format!("rand{}", k), control: true, prime_level: false, kind: FKind::Cat { codes, names: vec!["0".into(), "1".into(), "2".into()] } };
            let mut r2 = stream(&format!("negctl/perm/{}", k));
            let (_, p) = omnibus(&f, &outcomes[0], &rows, &pidx, np, 2000, &mut r2);
            if p < 0.05 {
                below5 += 1;
            }
            if p < 0.01 {
                below1 += 1;
            }
        }
        println!("false-positive rate: p<0.05 in {}/100, p<0.01 in {}/100 (nominal 5 and 1)", below5, below1);
    }
    // ---- positive controls
    {
        println!("\n## positive control A: planted effect, Fisher exact, 500/500 split, base rate 0.264, 1000 replicates per delta");
        let mut rng = stream("posctl/A");
        for delta in [0.03, 0.05, 0.08, 0.10, 0.12, 0.16] {
            let (mut d5, mut db) = (0, 0);
            let reps = 1000;
            for _ in 0..reps {
                let (mut a, mut b, mut c, mut d) = (0, 0, 0, 0);
                for _ in 0..500 {
                    if rng.unif() < 0.264 + delta { a += 1 } else { b += 1 }
                    if rng.unif() < 0.264 { c += 1 } else { d += 1 }
                }
                let p = fisher(a, b, c, d, &lf);
                if p < 0.05 { d5 += 1 }
                if p < 0.05 / 17.0 { db += 1 }
            }
            println!("delta {:.2}: detection at p<0.05 {:.3}; at p<0.05/17 {:.3}", delta, d5 as f64 / reps as f64, db as f64 / reps as f64);
        }
        println!("\n## positive control B: end-to-end, real S1 outcome with the outcome re-drawn Bernoulli(0.264+delta) on rows with e1 mod 3 == 0, full omnibus, 40 seeds, B=2000");
        let f = feats.iter().find(|f| f.name == "e1 mod 3").unwrap();
        for delta in [0.0, 0.10, 0.20] {
            let mut det = 0;
            let mut det_b = 0;
            for s in 0..40 {
                let mut rng = stream(&format!("posctl/B/{}/{}", delta, s));
                let mut y = s1.clone();
                for i in 0..nrows {
                    if e1[i].rem_euclid(3) == 0 {
                        y[i] = (rng.unif() < 0.264 + delta) as u8;
                    }
                }
                let oc = Outcome { name: "planted", rows: allrows.clone(), y };
                let mut r2 = stream(&format!("posctl/B/perm/{}/{}", delta, s));
                let (_, p) = omnibus(f, &oc, &rows, &pidx, np, 2000, &mut r2);
                if p < 0.05 { det += 1 }
                if p < 0.05 / 17.0 { det_b += 1 }
            }
            println!("delta {:.2}: detected at p<0.05 {}/40; at p<0.05/17 {}/40", delta, det, det_b);
        }
    }
}

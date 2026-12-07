//! Read-only review instrument for the genus-3 affine-(2,2,2) lead.
//!
//! Subcommands:
//!   s8                      exact enumeration of S_8: per Frobenius cycle type on the 8
//!                           Weierstrass points, the number of stable perfect matchings
//!                           (Smith pair-type kernels, 105) and stable affine AG(3,2)
//!                           structures (affine-type kernels, 30).
//!   control47               positive control: the lab's published p = 47 odd-model curve
//!                           must give #J = 90523 and cycle type (1,7).
//!   census <arm> <seed> <N> <p...>
//!                           random squarefree binary octics y^2 = f(x), deg f = 8, over F_p;
//!                           per curve: cycle type, N1..N3, #J, primality. One line per curve.
//!
//! No dependencies. SplitMix64 (u64, wrapping increment 0x9E3779B97F4A7C15).

use std::collections::{BTreeMap, BTreeSet};
use std::env;

// ---------------------------------------------------------------- PRNG
struct SplitMix64(u64);
impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        // rejection sampling, unbiased
        let zone = u64::MAX - (u64::MAX % n);
        loop {
            let v = self.next();
            if v < zone {
                return v % n;
            }
        }
    }
}

// ---------------------------------------------------------------- S_8 combinatorics
fn cycle_type(perm: &[usize]) -> Vec<usize> {
    let n = perm.len();
    let mut seen = vec![false; n];
    let mut t = vec![];
    for i in 0..n {
        if !seen[i] {
            let mut j = i;
            let mut l = 0;
            while !seen[j] {
                seen[j] = true;
                j = perm[j];
                l += 1;
            }
            t.push(l);
        }
    }
    t.sort();
    t
}

fn all_perms(n: usize) -> Vec<Vec<usize>> {
    let mut out = vec![];
    let mut a: Vec<usize> = (0..n).collect();
    fn rec(k: usize, a: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if k == a.len() {
            out.push(a.clone());
            return;
        }
        for i in k..a.len() {
            a.swap(k, i);
            rec(k + 1, a, out);
            a.swap(k, i);
        }
    }
    rec(0, &mut a, &mut out);
    out
}

/// perfect matchings of {0..7}, each as a sorted set of 4 bitmask pairs
fn matchings() -> Vec<BTreeSet<u16>> {
    fn rec(rem: u16, cur: &mut Vec<u16>, out: &mut Vec<BTreeSet<u16>>) {
        if rem == 0 {
            out.push(cur.iter().cloned().collect());
            return;
        }
        let i = rem.trailing_zeros();
        for j in (i + 1)..8 {
            if rem & (1 << j) != 0 {
                let pair = (1u16 << i) | (1u16 << j);
                cur.push(pair);
                rec(rem & !pair, cur, out);
                cur.pop();
            }
        }
    }
    let mut out = vec![];
    rec(0xFF, &mut vec![], &mut out);
    out
}

/// affine AG(3,2) structures on {0..7}: the set of 14 planes (4-subsets as bitmasks)
fn affine_structures(perms: &[Vec<usize>]) -> Vec<BTreeSet<u16>> {
    // base structure: label i <-> vector i in F_2^3; planes = {a,b,c,d} with a^b^c^d = 0
    let mut base = BTreeSet::new();
    for m in 0u16..256 {
        if m.count_ones() == 4 {
            let mut x = 0usize;
            for i in 0..8 {
                if m & (1 << i) != 0 {
                    x ^= i;
                }
            }
            if x == 0 {
                base.insert(m);
            }
        }
    }
    assert_eq!(base.len(), 14);
    let mut all: BTreeSet<BTreeSet<u16>> = BTreeSet::new();
    for p in perms {
        all.insert(base.iter().map(|&m| apply_mask(p, m)).collect());
    }
    all.into_iter().collect()
}

fn apply_mask(p: &[usize], m: u16) -> u16 {
    let mut r = 0u16;
    for i in 0..8 {
        if m & (1 << i) != 0 {
            r |= 1 << p[i];
        }
    }
    r
}

fn cmd_s8() {
    let perms = all_perms(8);
    let ms = matchings();
    let afs = affine_structures(&perms);
    println!("# perms {} matchings {} affine_structures {}", perms.len(), ms.len(), afs.len());
    // per type: count, perms with >=1 stable matching, total stable matchings, perms with >=1 stable affine, total stable affine
    let mut agg: BTreeMap<Vec<usize>, [u64; 5]> = BTreeMap::new();
    for p in &perms {
        let t = cycle_type(p);
        let sm = ms
            .iter()
            .filter(|m| m.iter().map(|&x| apply_mask(p, x)).collect::<BTreeSet<u16>>() == **m)
            .count() as u64;
        let sa = afs
            .iter()
            .filter(|a| a.iter().map(|&x| apply_mask(p, x)).collect::<BTreeSet<u16>>() == **a)
            .count() as u64;
        let e = agg.entry(t).or_insert([0; 5]);
        e[0] += 1;
        e[1] += (sm > 0) as u64;
        e[2] += sm;
        e[3] += (sa > 0) as u64;
        e[4] += sa;
    }
    println!("type\tperms\tP(type)\tperms_with_pair\tstable_pairings_per_perm\tperms_with_affine\tstable_affine_per_perm");
    let (mut tot, mut tp, mut ta, mut tb) = (0u64, 0u64, 0u64, 0u64);
    for (t, e) in &agg {
        let ts: Vec<String> = t.iter().map(|x| x.to_string()).collect();
        println!(
            "({})\t{}\t{:.6}\t{}\t{:.4}\t{}\t{:.4}",
            ts.join(","),
            e[0],
            e[0] as f64 / 40320.0,
            e[1],
            e[2] as f64 / e[0] as f64,
            e[3],
            e[4] as f64 / e[0] as f64
        );
        tot += e[0];
        tp += e[1];
        ta += e[3];
        if e[1] > 0 || e[3] > 0 {
            tb += e[0];
        }
    }
    println!(
        "# overall P(>=1 stable pairing) = {}/{} = {:.6}; P(>=1 stable affine) = {}/{} = {:.6}; P(either) = {:.6}",
        tp, tot, tp as f64 / tot as f64, ta, tot, ta as f64 / tot as f64, tb as f64 / tot as f64
    );
}

// ---------------------------------------------------------------- F_p polynomials
fn pw(mut b: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1;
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
fn inv(a: u64, p: u64) -> u64 {
    pw(a, p - 2, p)
}
fn trim(a: &mut Vec<u64>) {
    while a.len() > 0 && *a.last().unwrap() == 0 {
        a.pop();
    }
}
fn pmod(a: &[u64], m: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    trim(&mut r);
    let dm = m.len() - 1;
    let li = inv(m[dm], p);
    while r.len() > dm {
        let d = r.len() - 1;
        let c = r[d] * li % p;
        for i in 0..=dm {
            let idx = d - dm + i;
            r[idx] = (r[idx] + p - c * m[i] % p) % p;
        }
        trim(&mut r);
    }
    r
}
fn pdiv(a: &[u64], m: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    trim(&mut r);
    let dm = m.len() - 1;
    let li = inv(m[dm], p);
    if r.len() <= dm {
        return vec![];
    }
    let mut q = vec![0u64; r.len() - dm];
    while r.len() > dm {
        let d = r.len() - 1;
        let c = r[d] * li % p;
        q[d - dm] = c;
        for i in 0..=dm {
            let idx = d - dm + i;
            r[idx] = (r[idx] + p - c * m[i] % p) % p;
        }
        trim(&mut r);
    }
    q
}
fn pmulmod(a: &[u64], b: &[u64], m: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut r = vec![0u64; a.len() + b.len() - 1];
    for i in 0..a.len() {
        for j in 0..b.len() {
            r[i + j] = (r[i + j] + a[i] * b[j]) % p;
        }
    }
    pmod(&r, m, p)
}
fn pgcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    trim(&mut x);
    trim(&mut y);
    while !y.is_empty() {
        let r = pmod(&x, &y, p);
        x = y;
        y = r;
    }
    if !x.is_empty() {
        let li = inv(*x.last().unwrap(), p);
        for c in x.iter_mut() {
            *c = *c * li % p;
        }
    }
    x
}
fn deriv(a: &[u64], p: u64) -> Vec<u64> {
    let mut d: Vec<u64> = (1..a.len()).map(|i| a[i] * (i as u64 % p) % p).collect();
    trim(&mut d);
    d
}
fn psub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut r = vec![0u64; n];
    for i in 0..n {
        let x = if i < a.len() { a[i] } else { 0 };
        let y = if i < b.len() { b[i] } else { 0 };
        r[i] = (x + p - y) % p;
    }
    trim(&mut r);
    r
}
fn ppow_mod(base: &[u64], mut e: u64, m: &[u64], p: u64) -> Vec<u64> {
    let mut r = vec![1u64];
    let mut b = pmod(base, m, p);
    while e > 0 {
        if e & 1 == 1 {
            r = pmulmod(&r, &b, m, p);
        }
        b = pmulmod(&b, &b, m, p);
        e >>= 1;
    }
    r
}
/// degrees of irreducible factors of squarefree f (distinct-degree factorisation)
fn factor_degrees(f: &[u64], p: u64) -> Vec<usize> {
    let mut g = f.to_vec();
    trim(&mut g);
    let mut out = vec![];
    let x = vec![0u64, 1];
    let mut h = x.clone();
    let mut d = 0;
    while g.len() > 1 {
        d += 1;
        if 2 * d > g.len() - 1 {
            out.push(g.len() - 1);
            break;
        }
        h = ppow_mod(&h, p, &g, p);
        let c = pgcd(&psub(&h, &x, p), &g, p);
        let cd = c.len() - 1;
        for _ in 0..(cd / d) {
            out.push(d);
        }
        if cd > 0 {
            g = pdiv(&g, &c, p);
            h = pmod(&h, &g, p);
        }
    }
    out.sort();
    out
}

// ---------------------------------------------------------------- F_{p^k} point counts
struct Ext {
    p: u64,
    k: usize,
    m: Vec<u64>, // monic modulus, degree k, low-to-high
}
impl Ext {
    fn new(p: u64, k: usize) -> Ext {
        if k == 1 {
            return Ext { p, k, m: vec![0, 1] };
        }
        // search monic irreducible of degree k (k = 2, 3): irreducible iff no roots
        for c in 0..p.pow(k as u32) {
            let mut m = vec![0u64; k + 1];
            let mut cc = c;
            for i in 0..k {
                m[i] = cc % p;
                cc /= p;
            }
            m[k] = 1;
            let has_root = (0..p).any(|x| {
                let mut v = 0u64;
                for i in (0..=k).rev() {
                    v = (v * x + m[i]) % p;
                }
                v == 0
            });
            if !has_root {
                return Ext { p, k, m };
            }
        }
        panic!("no irreducible")
    }
    fn size(&self) -> usize {
        (self.p as usize).pow(self.k as u32)
    }
    fn elem(&self, mut idx: usize) -> [u64; 3] {
        let mut e = [0u64; 3];
        for i in 0..self.k {
            e[i] = (idx % self.p as usize) as u64;
            idx /= self.p as usize;
        }
        e
    }
    fn index(&self, e: &[u64; 3]) -> usize {
        let mut idx = 0usize;
        for i in (0..self.k).rev() {
            idx = idx * self.p as usize + e[i] as usize;
        }
        idx
    }
    fn mul(&self, a: &[u64; 3], b: &[u64; 3]) -> [u64; 3] {
        let p = self.p;
        let k = self.k;
        let mut t = [0u64; 5];
        for i in 0..k {
            for j in 0..k {
                t[i + j] = (t[i + j] + a[i] * b[j]) % p;
            }
        }
        for d in (k..(2 * k - 1)).rev() {
            let c = t[d];
            if c != 0 {
                t[d] = 0;
                for i in 0..k {
                    t[d - k + i] = (t[d - k + i] + p - c * self.m[i] % p) % p;
                }
            }
        }
        [t[0], t[1], t[2]]
    }
    /// chi table: 0 for zero, 1 square, -1 non-square
    fn chi_table(&self) -> Vec<i8> {
        let n = self.size();
        let mut t = vec![-1i8; n];
        t[0] = 0;
        for i in 1..n {
            let e = self.elem(i);
            let s = self.mul(&e, &e);
            t[self.index(&s)] = 1;
        }
        t
    }
}

struct Counter {
    exts: Vec<(Ext, Vec<i8>)>,
}
impl Counter {
    fn new(p: u64) -> Counter {
        let exts = (1..=3)
            .map(|k| {
                let e = Ext::new(p, k);
                let t = e.chi_table();
                (e, t)
            })
            .collect();
        Counter { exts }
    }
    /// N_k for y^2 = f(x), f with coefficients in F_p (low-to-high), deg 7 or 8
    fn counts(&self, f: &[u64]) -> [i64; 3] {
        let deg = f.len() - 1;
        let mut n = [0i64; 3];
        for (ki, (e, chi)) in self.exts.iter().enumerate() {
            let mut s: i64 = 0;
            for idx in 0..e.size() {
                let x = e.elem(idx);
                let mut v = [f[deg], 0, 0];
                for i in (0..deg).rev() {
                    v = e.mul(&v, &x);
                    v[0] = (v[0] + f[i]) % e.p;
                }
                s += 1 + chi[e.index(&v)] as i64;
            }
            let inf = if deg % 2 == 1 {
                1
            } else {
                1 + chi[e.index(&[f[deg], 0, 0])] as i64
            };
            n[ki] = s + inf;
        }
        n
    }
}

fn jac_order(p: i64, n: [i64; 3]) -> (i64, [i64; 3]) {
    let s1 = p + 1 - n[0];
    let s2 = p * p + 1 - n[1];
    let s3 = p * p * p + 1 - n[2];
    let e1 = s1;
    let t2 = s1 * s1 - s2;
    assert!(t2 % 2 == 0, "e2 not integral");
    let e2 = t2 / 2;
    let t3 = s1 * s1 * s1 - 3 * s1 * s2 + 2 * s3;
    assert!(t3 % 6 == 0, "e3 not integral");
    let e3 = t3 / 6;
    let j = 1 - e1 + e2 - e3 + p * e2 - p * p * e1 + p * p * p;
    (j, [e1, e2, e3])
}

fn is_prime(n: i64) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2;
    while d * d <= n {
        if n % d == 0 {
            return false;
        }
        d += 1;
    }
    true
}

fn fmt_type(t: &[usize]) -> String {
    let s: Vec<String> = t.iter().map(|x| x.to_string()).collect();
    format!("({})", s.join(","))
}

fn cmd_control47() {
    let p = 47u64;
    // f = x^7 + 16x^6 + 38x^5 + 29x^4 + 5x^3 + 21x^2 + 20x + 33  (low-to-high below)
    let f = vec![33u64, 20, 21, 5, 29, 38, 16, 1];
    let c = Counter::new(p);
    let n = c.counts(&f);
    let (j, e) = jac_order(p as i64, n);
    let mut t = factor_degrees(&f, p);
    t.push(1); // the rational Weierstrass point at infinity
    t.sort();
    let sqf = pgcd(&f, &deriv(&f, p), p).len() == 1;
    println!(
        "control47 p=47 squarefree={} N=({},{},{}) e=({},{},{}) #J={} prime={} type={} expect #J=90523 type=(1,7) N=(41,2267,103469) => {}",
        sqf, n[0], n[1], n[2], e[0], e[1], e[2], j, is_prime(j), fmt_type(&t),
        if j == 90523 && fmt_type(&t) == "(1,7)" && n == [41, 2267, 103469] { "PASS" } else { "FAIL" }
    );
}

fn cmd_census(arm: &str, seed: u64, ncurves: usize, primes: &[u64]) {
    println!("arm\tp\tidx\tcoeffs_lo_hi\ttype\tN1\tN2\tN3\tJ\tJ_odd\tJ_prime");
    for &p in primes {
        // per-prime stream: seed is supplied per (arm, p) by the manifest; mix p in as a check
        let mut rng = SplitMix64(seed);
        let c = Counter::new(p);
        let mut rejected = 0usize;
        for idx in 0..ncurves {
            let f = loop {
                let mut f: Vec<u64> = (0..9).map(|_| rng.below(p)).collect();
                if f[8] == 0 {
                    f[8] = 1 + rng.below(p - 1);
                }
                let g = pgcd(&f, &deriv(&f, p), p);
                if g.len() == 1 {
                    break f;
                }
                rejected += 1;
            };
            let t = factor_degrees(&f, p);
            let n = c.counts(&f);
            let (j, _) = jac_order(p as i64, n);
            let cs: Vec<String> = f.iter().map(|x| x.to_string()).collect();
            println!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                arm, p, idx, cs.join(","), fmt_type(&t), n[0], n[1], n[2], j,
                (j % 2 != 0) as u8, is_prime(j) as u8
            );
        }
        eprintln!("arm {} p {} done, non-squarefree rejected {}", arm, p, rejected);
    }
}

fn main() {
    let a: Vec<String> = env::args().collect();
    match a.get(1).map(|s| s.as_str()) {
        Some("s8") => cmd_s8(),
        Some("control47") => cmd_control47(),
        Some("analyze") => cmd_analyze(&a[2..]),
        Some("census") => {
            let arm = &a[2];
            let seed = u64::from_str_radix(a[3].trim_start_matches("0x"), 16).unwrap();
            let n: usize = a[4].parse().unwrap();
            let primes: Vec<u64> = a[5..].iter().map(|s| s.parse().unwrap()).collect();
            cmd_census(arm, seed, n, &primes)
        }
        _ => eprintln!("usage: s8 | control47 | census <arm> <hexseed> <N> <p...>"),
    }
}

// ---------------------------------------------------------------- analysis of census TSVs
fn wilson(k: u64, n: u64) -> (f64, f64, f64) {
    if n == 0 {
        return (f64::NAN, f64::NAN, f64::NAN);
    }
    let z = 1.96f64;
    let nf = n as f64;
    let ph = k as f64 / nf;
    let den = 1.0 + z * z / nf;
    let c = (ph + z * z / (2.0 * nf)) / den;
    let h = z * ((ph * (1.0 - ph) + z * z / (4.0 * nf)) / nf).sqrt() / den;
    (ph, c - h, c + h)
}

pub fn cmd_analyze(files: &[String]) {
    // key (arm, p) and (arm, "all"), (ALL, "all")
    #[derive(Default, Clone)]
    struct S { n: u64, t17: u64, t35: u64, t8: u64, odd: u64, odd17: u64, odd35: u64, viol: u64, pr: u64, pr17: u64, pr35: u64 }
    let mut agg: BTreeMap<(String, String), S> = BTreeMap::new();
    for f in files {
        let txt = std::fs::read_to_string(f).unwrap();
        for line in txt.lines().skip(1) {
            let c: Vec<&str> = line.split('\t').collect();
            let (arm, p, ty) = (c[0].to_string(), c[1].to_string(), c[4]);
            let odd = c[9] == "1";
            let pr = c[10] == "1";
            let is17 = ty == "(1,7)";
            let is35 = ty == "(3,5)";
            for key in [(arm.clone(), p.clone()), (arm.clone(), "all".into()), ("pooled".into(), "all".into())] {
                let s = agg.entry(key).or_default();
                s.n += 1;
                s.t17 += is17 as u64;
                s.t35 += is35 as u64;
                s.t8 += (ty == "(8)") as u64;
                if odd { s.odd += 1; s.odd17 += is17 as u64; s.odd35 += is35 as u64; }
                if odd != (is17 || is35) { s.viol += 1; }
                if pr { s.pr += 1; s.pr17 += is17 as u64; s.pr35 += is35 as u64; }
            }
        }
    }
    println!("arm\tp\tcurves\tshare(1,7)\tshare(3,5)\tshare(8)\todd_J\tparity_theorem_violations\todd:(1,7)\todd:(3,5)\tshare(3,5)|odd [95%]\tprime_J\tprime:(1,7)\tprime:(3,5)\tshare(3,5)|prime [95%]");
    for ((arm, p), s) in &agg {
        let (a, lo, hi) = wilson(s.odd35, s.odd);
        let (b, blo, bhi) = wilson(s.pr35, s.pr);
        println!("{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{}\t{}\t{}\t{}\t{:.3} [{:.3},{:.3}]\t{}\t{}\t{}\t{:.3} [{:.3},{:.3}]",
            arm, p, s.n, s.t17 as f64 / s.n as f64, s.t35 as f64 / s.n as f64, s.t8 as f64 / s.n as f64,
            s.odd, s.viol, s.odd17, s.odd35, a, lo, hi, s.pr, s.pr17, s.pr35, b, blo, bhi);
    }
    println!("# Chebotarev (uniform S_8): share(1,7)=1/7=0.1429 share(3,5)=1/15=0.0667 share(8)=1/8=0.125 share(3,5)|2-rank0 = 7/22 = 0.318");
}

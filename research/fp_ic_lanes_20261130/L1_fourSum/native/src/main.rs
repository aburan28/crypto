//! L1 four-sum lane: per-residual cost of finding R in S2 + S2.
//!
//! Two arms on y^2 = x^3 - 3x + 40 over a prime p (prime group order r):
//!   base : materialised signed pair spectrum S2 (D = 2B(B-1) entries), every residual
//!          probes all D entries (the mitm_four_fast.rs cost model, theta = 1).
//!   vow  : van Oorschot-Wiener parallel collision search over the domain
//!          {U_t + a : t in known-log table, a in S2}; every true x-collision is a
//!          weight<=4 relation with a known right-hand side (generic, batched).
//! Both arms: every relation is verified as a group identity; the run ends with a dense
//! mod-r elimination that must return the planted d (end-to-end correctness control),
//! unless --rel-cap stops collection early (per-relation cost only).
//! Counted unit: affine group additions/doublings ("adds"), including scalar
//! multiplications in setup. Hash probes and DP-table operations are counted separately.
//! Single thread. No dependencies.

use std::collections::HashMap;
use std::env;

// ---------------------------------------------------------------- RNG
#[derive(Clone)]
struct Rng(u64);
impl Rng {
    fn new(seed: u64, stream: u64) -> Self {
        Rng(splitmix(seed ^ splitmix(stream.wrapping_add(0x9E37_79B9_7F4A_7C15))))
    }
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        ((self.next() as u128 * n as u128) >> 64) as u64
    }
}
fn splitmix(x: u64) -> u64 {
    let mut z = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

// ---------------------------------------------------------------- modular arithmetic
#[inline]
fn mulm(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}
#[inline]
fn addm(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m { s - m } else { s }
}
#[inline]
fn subm(a: u64, b: u64, m: u64) -> u64 {
    if a >= b { a - b } else { a + m - b }
}
fn powm(mut b: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1u64 % m;
    b %= m;
    while e > 0 {
        if e & 1 == 1 { r = mulm(r, b, m); }
        b = mulm(b, b, m);
        e >>= 1;
    }
    r
}
fn invm(a: u64, m: u64) -> u64 {
    // extended Euclid
    let (mut t, mut nt) = (0i128, 1i128);
    let (mut r, mut nr) = (m as i128, a as i128);
    while nr != 0 {
        let q = r / nr;
        let tmp = t - q * nt; t = nt; nt = tmp;
        let tmp = r - q * nr; r = nr; nr = tmp;
    }
    assert!(r == 1, "not invertible");
    if t < 0 { t += m as i128; }
    t as u64
}
fn is_prime(n: u64) -> bool {
    if n < 2 { return false; }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n % p == 0 { return n == p; }
    }
    let mut d = n - 1;
    let mut s = 0;
    while d % 2 == 0 { d /= 2; s += 1; }
    'outer: for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = powm(a, d, n);
        if x == 1 || x == n - 1 { continue; }
        for _ in 0..s - 1 {
            x = mulm(x, x, n);
            if x == n - 1 { continue 'outer; }
        }
        return false;
    }
    true
}
fn isqrt(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while x * x > n { x -= 1; }
    while (x + 1) * (x + 1) <= n { x += 1; }
    x
}

// ---------------------------------------------------------------- curve
const A: i64 = -3;
const BCOEF: u64 = 40;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct Pt { x: u64, y: u64, inf: bool }
const INF: Pt = Pt { x: 0, y: 0, inf: true };

struct Curve { p: u64, a: u64, b: u64, adds: u64 }
impl Curve {
    fn new(p: u64) -> Self {
        Curve { p, a: ((A % p as i64 + p as i64) as u64) % p, b: BCOEF % p, adds: 0 }
    }
    fn rhs(&self, x: u64) -> u64 {
        let p = self.p;
        addm(addm(mulm(mulm(x, x, p), x, p), mulm(self.a, x, p), p), self.b, p)
    }
    fn neg(&self, q: Pt) -> Pt {
        if q.inf { q } else { Pt { x: q.x, y: if q.y == 0 { 0 } else { self.p - q.y }, inf: false } }
    }
    fn on_curve(&self, q: Pt) -> bool {
        q.inf || mulm(q.y, q.y, self.p) == self.rhs(q.x)
    }
    /// counted addition
    fn add(&mut self, u: Pt, v: Pt) -> Pt {
        self.adds += 1;
        self.add_nc(u, v)
    }
    /// uncounted addition (verification controls only)
    fn add_nc(&self, u: Pt, v: Pt) -> Pt {
        let p = self.p;
        if u.inf { return v; }
        if v.inf { return u; }
        let lam;
        if u.x == v.x {
            if addm(u.y, v.y, p) == 0 { return INF; }
            let num = addm(mulm(3, mulm(u.x, u.x, p), p), self.a, p);
            lam = mulm(num, invm(mulm(2, u.y, p), p), p);
        } else {
            lam = mulm(subm(v.y, u.y, p), invm(subm(v.x, u.x, p), p), p);
        }
        let x3 = subm(subm(mulm(lam, lam, p), u.x, p), v.x, p);
        let y3 = subm(mulm(lam, subm(u.x, x3, p), p), u.y, p);
        Pt { x: x3, y: y3, inf: false }
    }
    fn mul(&mut self, k: u64, q: Pt) -> Pt {
        let mut r = INF;
        let mut b = q;
        let mut k = k;
        while k > 0 {
            if k & 1 == 1 { r = self.add(r, b); }
            k >>= 1;
            if k > 0 { b = self.add(b, b); }
        }
        r
    }
    fn mul_nc(&self, k: u64, q: Pt) -> Pt {
        let mut r = INF;
        let mut b = q;
        let mut k = k;
        while k > 0 {
            if k & 1 == 1 { r = self.add_nc(r, b); }
            k >>= 1;
            if k > 0 { b = self.add_nc(b, b); }
        }
        r
    }
    fn lift(&self, x: u64) -> Option<Pt> {
        let p = self.p;
        let s = self.rhs(x);
        if s == 0 { return Some(Pt { x, y: 0, inf: false }); }
        if powm(s, (p - 1) / 2, p) != 1 { return None; }
        let y = powm(s, (p + 1) / 4, p); // p = 3 mod 4
        let y = if y > p - y { p - y } else { y }; // canonical: smaller root
        Some(Pt { x, y, inf: false })
    }
}

/// group order via BSGS on one point; returns Some(r) iff the order found is prime.
fn prime_order(c: &Curve) -> Option<u64> {
    let p = c.p;
    let mut x = 1u64;
    let g = loop { if let Some(q) = c.lift(x) { if q.y != 0 { break q; } } x += 1; };
    let w = 2 * isqrt(p) + 2;
    let lo = p + 1 - w;
    let span = 2 * w + 1;
    let s = isqrt(span) + 1;
    let mut baby: HashMap<u64, u64> = HashMap::new();
    let mut cur = INF;
    for i in 0..=s {
        if !cur.inf { baby.entry(cur.x).or_insert(i); }
        cur = c.add_nc(cur, g);
    }
    // want j in [0,span] with (lo + j) g = O  <=>  j g = -lo g
    let target = c.neg(c.mul_nc(lo, g));
    let step = c.neg(c.mul_nc(s, g));
    let mut gs = target; // target - k*s*g
    let mut k = 0u64;
    while k * s <= span + s {
        if gs.inf {
            let m = lo + k * s;
            return if is_prime(m) && c.mul_nc(m, g).inf { Some(m) } else { None };
        }
        if let Some(&i) = baby.get(&gs.x) {
            for &sign in &[1i64, -1] {
                let j = k as i64 * s as i64 + sign * i as i64;
                if j < 0 { continue; }
                let m = lo + j as u64;
                if c.mul_nc(m, g).inf {
                    return if is_prime(m) && m > 4 * isqrt(p) + 4 { Some(m) } else { None };
                }
            }
        }
        gs = c.add_nc(gs, step);
        k += 1;
    }
    None
}

fn find_prime(bits: u32) -> (u64, u64) {
    let mut p = (1u64 << bits) + 1;
    loop {
        if p % 4 == 3 && is_prime(p) {
            let c = Curve::new(p);
            // non-singular: 4a^3 + 27b^2 != 0
            let disc = addm(mulm(4, powm(c.a, 3, p), p), mulm(27, mulm(c.b, c.b, p), p), p);
            if disc != 0 {
                if let Some(r) = prime_order(&c) { return (p, r); }
            }
        }
        p += 2;
    }
}

// ---------------------------------------------------------------- relations and LA
/// row: sum_i coef[i] z_i + dcoef * d = rhs   (mod r)
#[derive(Clone)]
struct Row { coef: Vec<(usize, i64)>, dcoef: u64, rhs: u64 }

fn modr(v: i64, r: u64) -> u64 {
    let m = v % r as i64;
    if m < 0 { (m + r as i64) as u64 } else { m as u64 }
}

/// Dense incremental RREF over F_r with column order z_0..z_{B-1}, d.
struct Solver { r: u64, ncol: usize, piv: Vec<Option<Vec<u64>>>, field_mults: u64, rank: usize }
impl Solver {
    fn new(r: u64, b: usize) -> Self {
        Solver { r, ncol: b + 1, piv: vec![None; b + 1], field_mults: 0, rank: 0 }
    }
    /// insert a row; return true when d is determined.
    fn insert(&mut self, row: &Row) -> bool {
        let r = self.r;
        let n = self.ncol;
        let mut v = vec![0u64; n + 1];
        for &(i, c) in &row.coef { v[i] = addm(v[i], modr(c, r), r); }
        v[n - 1] = row.dcoef % r;
        v[n] = row.rhs % r;
        for c in 0..n {
            if v[c] == 0 { continue; }
            if let Some(pr) = &self.piv[c] {
                let f = v[c];
                for k in c..=n {
                    if pr[k] != 0 { v[k] = subm(v[k], mulm(f, pr[k], r), r); self.field_mults += 1; }
                }
            } else {
                let inv = invm(v[c], r);
                for k in c..=n { v[k] = mulm(v[k], inv, r); self.field_mults += 1; }
                self.piv[c] = Some(v);
                self.rank += 1;
                break;
            }
        }
        self.d_value().is_some()
    }
    /// d is determined iff the d pivot row reduces to e_d after back-substitution is
    /// impossible to need: with d the last column, its pivot row has only d and rhs.
    fn d_value(&self) -> Option<u64> {
        self.piv[self.ncol - 1].as_ref().map(|pr| pr[self.ncol])
    }
}

// ---------------------------------------------------------------- setup shared by arms
struct Setup {
    c: Curve,
    r: u64,
    g: Pt,
    t: Pt,
    d: u64,
    base: Vec<Pt>,
    // S2 signed table: entry e -> (i, j, si, sj) with point si*P_i + sj*P_j, i<j
    s2: Vec<(u32, u32, i8, i8)>,
    s2pt: Vec<Pt>,
}

fn build_setup(bits: u32, b: usize, seed: u64) -> Setup {
    let (p, r) = find_prime(bits);
    let mut c = Curve::new(p);
    let mut rng = Rng::new(seed, 1);
    // generator: first point by x (prime order => generator)
    let mut x = 1u64;
    let g = loop { if let Some(q) = c.lift(x) { if q.y != 0 { break q; } } x += 1; };
    let d = 1 + rng.below(r - 1);
    let t = c.mul_nc(d, g); // target (planted, not counted: it is the input)
    // factor base: points with smallest x >= 2 (x-coordinate base), one per x
    let mut base = Vec::with_capacity(b);
    let mut x = 2u64;
    while base.len() < b {
        if let Some(q) = c.lift(x) { if q.y != 0 && q != g { base.push(q); } }
        x += 1;
    }
    let adds0 = c.adds;
    let mut s2 = Vec::new();
    let mut s2pt = Vec::new();
    for i in 0..b {
        for j in (i + 1)..b {
            let plus = c.add(base[i], base[j]);
            let minus = c.add(base[i], c.neg(base[j]));
            for (pt, si, sj) in [(plus, 1i8, 1i8), (minus, 1, -1)] {
                s2.push((i as u32, j as u32, si, sj));
                s2pt.push(pt);
                s2.push((i as u32, j as u32, -si, -sj));
                s2pt.push(c.neg(pt));
            }
        }
    }
    let _ = adds0;
    Setup { c, r, g, t, d, base, s2, s2pt }
}

fn coefs_of(e: &(u32, u32, i8, i8), sign: i64, out: &mut Vec<(usize, i64)>) {
    out.push((e.0 as usize, e.2 as i64 * sign));
    out.push((e.1 as usize, e.3 as i64 * sign));
}
fn normalize(coef: &mut Vec<(usize, i64)>) {
    coef.sort();
    let mut outv: Vec<(usize, i64)> = Vec::new();
    for &(i, c) in coef.iter() {
        if let Some(last) = outv.last_mut() { if last.0 == i { last.1 += c; continue; } }
        outv.push((i, c));
    }
    outv.retain(|&(_, c)| c != 0);
    *coef = outv;
}

/// control: verify sum coef_i P_i == rhs_pt as a group identity (uncounted).
fn verify_identity(s: &Setup, coef: &[(usize, i64)], rhs_pt: Pt) -> bool {
    let c = &s.c;
    let mut acc = INF;
    for &(i, k) in coef {
        let q = c.mul_nc(k.unsigned_abs(), s.base[i]);
        acc = c.add_nc(acc, if k < 0 { c.neg(q) } else { q });
    }
    acc == rhs_pt
}

struct Out {
    setup_adds: u64,
    collect_adds: u64,
    probes: u64,
    queries: u64,
    relations: u64,
    verified: u64,
    failed_verify: u64,
    solved: bool,
    d_ok: bool,
    la_mults: u64,
    rank: usize,
    extra: String,
}

// ---------------------------------------------------------------- baseline arm
fn run_base(s: &mut Setup, seed: u64, rel_cap: u64, max_queries: u64) -> Out {
    let r = s.r;
    let p = s.c.p;
    let bsz = s.base.len();
    let setup_adds = s.c.adds;
    // x-index: x -> list of entries (both signs share x)
    let mut xidx: HashMap<u64, Vec<u32>> = HashMap::with_capacity(s.s2.len());
    for (e, pt) in s.s2pt.iter().enumerate() { xidx.entry(pt.x).or_default().push(e as u32); }
    let mut rng = Rng::new(seed, 2);
    let mut solver = Solver::new(r, bsz);
    let (mut queries, mut probes, mut rels, mut ver, mut bad) = (0u64, 0u64, 0u64, 0u64, 0u64);
    let mut solved = false;
    let dn = s.s2.len();
    let mut tmpx = vec![0u64; dn];
    let mut pref = vec![0u64; dn];
    while queries < max_queries && rels < rel_cap && !solved {
        queries += 1;
        let u = 1 + rng.below(r - 1);
        let v = 1 + rng.below(r - 1);
        let ug = s.c.mul(u, s.g);
        let vt = s.c.mul(v, s.t);
        let rr = s.c.add(ug, vt);
        if rr.inf { continue; }
        // D subtractions R - a, batch-inverted (counted as D additions)
        s.c.adds += dn as u64;
        let mut acc = 1u64;
        for e in 0..dn {
            let a = s.s2pt[e];
            let mut dx = subm(rr.x, a.x, p);
            if dx == 0 { dx = 1; } // R = +-a: handled below (never a relation here)
            tmpx[e] = dx;
            pref[e] = acc;
            acc = mulm(acc, dx, p);
        }
        let mut inv = invm(acc, p);
        let mut seen: Vec<Vec<(usize, i64)>> = Vec::new();
        for e in (0..dn).rev() {
            let a = s.s2pt[e];
            let dinv = mulm(inv, pref[e], p);
            inv = mulm(inv, tmpx[e], p);
            if a.x == rr.x { continue; }
            // R - a = R + (-a)
            let ny = p - a.y;
            let ny = if a.y == 0 { 0 } else { ny };
            let lam = mulm(subm(rr.y, ny, p), dinv, p);
            let x3 = subm(subm(mulm(lam, lam, p), rr.x, p), a.x, p);
            probes += 1;
            if let Some(list) = xidx.get(&x3) {
                let y3 = subm(mulm(lam, subm(rr.x, x3, p), p), rr.y, p);
                for &f in list {
                    if s.s2pt[f as usize].y != y3 { continue; }
                    // R = a + b with b = entry f
                    let mut coef = Vec::new();
                    coefs_of(&s.s2[e], 1, &mut coef);
                    coefs_of(&s.s2[f as usize], 1, &mut coef);
                    normalize(&mut coef);
                    if coef.is_empty() { continue; }
                    if seen.iter().any(|q| *q == coef) { continue; }
                    seen.push(coef.clone());
                    rels += 1;
                    if verify_identity(s, &coef, rr) { ver += 1; } else { bad += 1; continue; }
                    // sum c_i z_i = u + v d  ->  dcoef = -v
                    let row = Row { coef, dcoef: (r - v % r) % r, rhs: u };
                    if solver.insert(&row) { solved = true; }
                }
            }
        }
    }
    let d_ok = solver.d_value() == Some(s.d);
    Out {
        setup_adds,
        collect_adds: s.c.adds - setup_adds,
        probes,
        queries,
        relations: rels,
        verified: ver,
        failed_verify: bad,
        solved,
        d_ok,
        la_mults: solver.field_mults,
        rank: solver.rank,
        extra: String::new(),
    }
}

// ---------------------------------------------------------------- vOW arm
struct Vow<'a> {
    s: &'a mut Setup,
    k1: u64,
    k2: u64,
    v: Vec<(Pt, u64, u64)>, // point, u, w  with point = u G + w T
    w: Vec<(Pt, u64, u64)>,
    salt: u64,
    dmask: u64, // distinguished iff hash % dmask == 0
    nd: u64,
}
impl<'a> Vow<'a> {
    #[inline]
    fn decode(&self, e: u64) -> (u64, u64, u64) {
        let nd = self.nd;
        (e % self.k1, (e / self.k1) % self.k2, e / (self.k1 * self.k2) % nd)
    }
    fn dom_size(&self) -> u64 { self.k1 * self.k2 * self.nd }
    /// counted: 2 additions
    #[inline]
    fn g(&mut self, e: u64) -> Pt {
        let (t1, t2, a) = self.decode(e);
        let u = self.s.c.add(self.v[t1 as usize].0, self.w[t2 as usize].0);
        self.s.c.add(u, self.s.s2pt[a as usize])
    }
    #[inline]
    fn h(&self, q: &Pt) -> u64 {
        let k = if q.inf { 0xFFFF_FFFF } else { q.x };
        let hh = splitmix(k ^ self.salt) as u128 * self.dom_size() as u128;
        (hh >> 64) as u64
    }
    #[inline]
    fn dist(&self, q: &Pt) -> bool {
        let k = if q.inf { 0xFFFF_FFFF } else { q.x };
        splitmix(k ^ self.salt ^ 0x5555_AAAA_1234_5678) % self.dmask == 0
    }
}

fn run_vow(s: &mut Setup, seed: u64, rel_cap: u64, dom_factor: f64, trail: u64) -> Out {
    let r = s.r;
    let bsz = s.base.len();
    let nd = s.s2.len() as u64;
    let mut rng = Rng::new(seed, 3);
    // known-log tables V, W of sizes k1, k2 with k1*k2*nd ~ dom_factor * r
    let kk = ((dom_factor * r as f64) / nd as f64).max(1.0);
    let k1 = (kk.sqrt().ceil() as u64).max(1);
    let k2 = ((kk / k1 as f64).ceil() as u64).max(1);
    let mut mk = |c: &mut Curve, rng: &mut Rng, g: Pt, t: Pt| {
        let u = 1 + rng.below(r - 1);
        let w = rng.below(r);
        let ug = c.mul(u, g);
        let wt = c.mul(w, t);
        let q = c.add(ug, wt);
        (q, u, w)
    };
    let mut v = Vec::new();
    let mut w = Vec::new();
    let (g, t) = (s.g, s.t);
    for _ in 0..k1 { v.push(mk(&mut s.c, &mut rng, g, t)); }
    for _ in 0..k2 { w.push(mk(&mut s.c, &mut rng, g, t)); }
    let setup_adds = s.c.adds; // includes S2 table and V/W tables
    let salt = rng.next();
    let mut st = Vow { s, k1, k2, v, w, salt, dmask: trail.max(1), nd };
    let mut dp: HashMap<u64, (u64, u64)> = HashMap::new(); // dp x -> (start, len)
    let mut solver = Solver::new(r, bsz);
    let mut seen: std::collections::HashSet<(u64, u64)> = std::collections::HashSet::new();
    let (mut rels, mut ver, mut bad, mut fake, mut robin, mut dup, mut trails, mut aborted) =
        (0u64, 0u64, 0u64, 0u64, 0u64, 0u64, 0u64, 0u64);
    let mut dp_ops = 0u64;
    let mut solved = false;
    let maxlen = 30 * st.dmask;
    let dom = st.dom_size();
    while !solved && rels < rel_cap {
        trails += 1;
        let start = rng.below(dom);
        let mut e = start;
        let mut len = 0u64;
        let endpt;
        loop {
            let q = st.g(e);
            len += 1;
            if st.dist(&q) { endpt = q; break; }
            e = st.h(&q);
            if len > maxlen { endpt = INF; break; }
        }
        if endpt.inf { aborted += 1; continue; }
        dp_ops += 1;
        let key = endpt.x;
        let prev = dp.get(&key).copied();
        match prev {
            None => { dp.insert(key, (start, len)); }
            Some((s0, l0)) => {
                if s0 == start { continue; }
                // locate merge: advance longer trail
                let (mut a, mut la, mut b, mut lb) = (s0, l0, start, len);
                if la < lb { std::mem::swap(&mut a, &mut b); std::mem::swap(&mut la, &mut lb); }
                while la > lb { let q = st.g(a); a = st.h(&q); la -= 1; }
                if a == b { robin += 1; continue; }
                // step together until next elements coincide
                let mut found = None;
                loop {
                    let qa = st.g(a);
                    let qb = st.g(b);
                    let na = st.h(&qa);
                    let nb = st.h(&qb);
                    if na == nb {
                        if qa.x == qb.x && qa.inf == qb.inf { found = Some((a, b, qa, qb)); }
                        else { fake += 1; }
                        break;
                    }
                    a = na; b = nb;
                    la -= 1;
                    if la == 0 { break; }
                }
                // keep the shorter trail's record (standard: keep first); nothing else
                if let Some((ea, eb, qa, qb)) = found {
                    let kpair = if ea < eb { (ea, eb) } else { (eb, ea) };
                    if !seen.insert(kpair) { dup += 1; continue; }
                    // qa = eps * qb
                    let eps: i64 = if qa == qb { 1 } else { -1 };
                    let (t1, t2, ia) = st.decode(ea);
                    let (s1, s2i, ib) = st.decode(eb);
                    // U + a = eps (U' + b)  =>  a - eps b = eps U' - U
                    let mut coef = Vec::new();
                    coefs_of(&st.s.s2[ia as usize], 1, &mut coef);
                    coefs_of(&st.s.s2[ib as usize], -eps, &mut coef);
                    normalize(&mut coef);
                    let (uu, uw) = (addm(st.v[t1 as usize].1, st.w[t2 as usize].1, r), addm(st.v[t1 as usize].2, st.w[t2 as usize].2, r));
                    let (pu, pw) = (addm(st.v[s1 as usize].1, st.w[s2i as usize].1, r), addm(st.v[s1 as usize].2, st.w[s2i as usize].2, r));
                    // rhs log = eps*(pu + pw d) - (uu + uw d)
                    let (ru, rw) = if eps == 1 { (subm(pu, uu, r), subm(pw, uw, r)) } else { (subm(r - pu % r, uu, r) % r, subm((r - pw % r) % r, uw, r)) };
                    rels += 1;
                    // control: group identity  sum coef P = ru G + rw T
                    let c = &st.s.c;
                    let rhs_pt = c.add_nc(c.mul_nc(ru, st.s.g), c.mul_nc(rw, st.s.t));
                    if verify_identity(st.s, &coef, rhs_pt) { ver += 1; } else { bad += 1; continue; }
                    let row = Row { coef, dcoef: (r - rw) % r, rhs: ru };
                    if solver.insert(&row) { solved = true; }
                }
            }
        }
    }
    let d_ok = solver.d_value() == Some(st.s.d);
    let extra = format!(
        "\"k1\":{},\"k2\":{},\"dom\":{},\"dom_over_r\":{:.4},\"trail_mean\":{},\"trails\":{},\"fake\":{},\"robin\":{},\"dup\":{},\"aborted\":{},\"dp_stored\":{},\"dp_ops\":{}",
        k1, k2, dom, dom as f64 / r as f64, st.dmask, trails, fake, robin, dup, aborted, dp.len(), dp_ops
    );
    Out {
        setup_adds,
        collect_adds: st.s.c.adds - setup_adds,
        probes: dp_ops,
        queries: trails,
        relations: rels,
        verified: ver,
        failed_verify: bad,
        solved,
        d_ok,
        la_mults: solver.field_mults,
        rank: solver.rank,
        extra,
    }
}

fn arg<T: std::str::FromStr>(args: &[String], k: &str, def: T) -> T {
    for i in 0..args.len() {
        if args[i] == k && i + 1 < args.len() {
            if let Ok(v) = args[i + 1].parse() { return v; }
        }
    }
    def
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let cmd = args.get(1).cloned().unwrap_or_default();
    if cmd == "prime" {
        let bits: u32 = arg(&args, "--bits", 20);
        let (p, r) = find_prime(bits);
        println!("{{\"bits\":{},\"p\":{},\"r\":{}}}", bits, p, r);
        return;
    }
    let bits: u32 = arg(&args, "--bits", 20);
    let beta: f64 = arg(&args, "--beta", 0.2);
    let seed: u64 = arg(&args, "--seed", 1);
    let rel_cap: u64 = arg(&args, "--rel-cap", u64::MAX);
    let bforce: usize = arg(&args, "--B", 0);
    let dom_factor: f64 = arg(&args, "--dom", 4.0);
    let trail_arg: u64 = arg(&args, "--trail", 0);
    let max_q: u64 = arg(&args, "--max-queries", u64::MAX);
    let (p, r) = find_prime(bits);
    let b = if bforce > 0 { bforce } else { ((r as f64).powf(beta)).round() as usize };
    let mut s = build_setup(bits, b, seed);
    let dn = s.s2.len();
    let out = match cmd.as_str() {
        "base" => run_base(&mut s, seed, rel_cap, max_q),
        "vow" => {
            // trail length ~ sqrt(r/B)/4 keeps DP memory ~ O(B)
            let tr = if trail_arg > 0 { trail_arg } else { (((r as f64) / b as f64).sqrt() / 4.0).max(8.0) as u64 };
            run_vow(&mut s, seed, rel_cap, dom_factor, tr)
        }
        _ => { eprintln!("usage: l1foursum prime|base|vow --bits N --beta b --seed s [--rel-cap K]"); return; }
    };
    let extra = if out.extra.is_empty() { String::new() } else { format!(",{}", out.extra) };
    println!(
        "{{\"arm\":\"{}\",\"bits\":{},\"p\":{},\"r\":{},\"beta\":{},\"B\":{},\"D\":{},\"seed\":{},\"rel_cap\":{},\"setup_adds\":{},\"collect_adds\":{},\"probes\":{},\"queries\":{},\"relations\":{},\"verified\":{},\"failed_verify\":{},\"rank\":{},\"solved\":{},\"d_ok\":{},\"la_field_mults\":{}{}}}",
        cmd, bits, p, r, beta, b, dn, seed, if rel_cap == u64::MAX { 0 } else { rel_cap },
        out.setup_adds, out.collect_adds, out.probes, out.queries, out.relations, out.verified,
        out.failed_verify, out.rank, out.solved, out.d_ok, out.la_mults, extra
    );
}

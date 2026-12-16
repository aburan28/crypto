// B3: CDCL scaling on the direct double-and-add CNF of prime-field ECDLP.
//
// Std-only research tool (repo rule: no Python for cryptographic research work).
// Builds the MSB-first double-and-add chain [k]P = Q over F_p in Jacobian
// coordinates as a Tseitin CNF, runs CDCL solvers across the scalar bit count
// b, and fits the exponent s in solver work ~ 2^(s*b).
//
// Fields: Fermat2p1 (p = 2^16 + 1 = 65537, reduction lo - hi) and Mersenne
// (p = 2^m - 1, fold reduction). Panel field: Mersenne p = 127.
//
// Build:  rustc -O research/b3_cdcl_scaling_20261213/b3cdcl.rs -o /tmp/opencode/b3cdcl
// Test:   rustc --test -O research/b3_cdcl_scaling_20261213/b3cdcl.rs -o /tmp/opencode/b3cdcl-test && /tmp/opencode/b3cdcl-test
// Use:    b3cdcl pin-test | b3cdcl free --b B --seed S | b3cdcl panel --dir DIR
//
// Conductor T-678. Protocol: PROTOCOL.md (p = 127 design revision, decision
// rule s < 0.45 -> science arm, s > 0.55 -> engineering baseline).

use std::io::Write;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

// ------------------------------------------------------------------ CNF core

pub type Lit = i32;
pub type Sig = u32;

pub struct Cnf {
    pub clauses: Vec<Vec<Lit>>,
    pub nv: u32,
    false_v: Option<Sig>,
    true_v: Option<Sig>,
}

impl Cnf {
    pub fn new() -> Self {
        Cnf { clauses: Vec::new(), nv: 0, false_v: None, true_v: None }
    }
    pub fn var(&mut self) -> Sig {
        self.nv += 1;
        self.nv
    }
    pub fn clause(&mut self, lits: &[Lit]) {
        self.clauses.push(lits.to_vec());
    }
    pub fn false_v(&mut self) -> Sig {
        if self.false_v.is_none() {
            let f = self.var();
            self.clause(&[-(f as Lit)]);
            self.false_v = Some(f);
        }
        self.false_v.unwrap()
    }
    pub fn true_v(&mut self) -> Sig {
        if self.true_v.is_none() {
            let f = self.var();
            self.clause(&[(f as Lit)]);
            self.true_v = Some(f);
        }
        self.true_v.unwrap()
    }
    pub fn not(&mut self, a: Sig) -> Sig {
        let c = self.var();
        self.clause(&[-(a as Lit), -(c as Lit)]);
        self.clause(&[(a as Lit), (c as Lit)]);
        c
    }
    pub fn and(&mut self, a: Sig, b: Sig) -> Sig {
        let c = self.var();
        self.clause(&[-(a as Lit), -(b as Lit), (c as Lit)]);
        self.clause(&[(a as Lit), -(c as Lit)]);
        self.clause(&[(b as Lit), -(c as Lit)]);
        c
    }
    pub fn or(&mut self, a: Sig, b: Sig) -> Sig {
        let c = self.var();
        self.clause(&[-(c as Lit), (a as Lit), (b as Lit)]);
        self.clause(&[-(a as Lit), (c as Lit)]);
        self.clause(&[-(b as Lit), (c as Lit)]);
        c
    }
    pub fn xor(&mut self, a: Sig, b: Sig) -> Sig {
        if a == b {
            // a XOR a = 0: return the shared FALSE instead of a fresh variable
            // whose defining clauses would be tautologies.
            return self.false_v();
        }
        let c = self.var();
        self.clause(&[-(c as Lit), (a as Lit), (b as Lit)]);
        self.clause(&[-(c as Lit), -(a as Lit), -(b as Lit)]);
        self.clause(&[-(a as Lit), (b as Lit), (c as Lit)]);
        self.clause(&[(a as Lit), -(b as Lit), (c as Lit)]);
        c
    }
    /// Full adder: returns (sum, carry-out).
    pub fn fa(&mut self, a: Sig, b: Sig, cin: Sig) -> (Sig, Sig) {
        let t = self.xor(a, b);
        let s = self.xor(t, cin);
        let u = self.and(a, b);
        let v = self.and(t, cin);
        let cout = self.or(u, v);
        (s, cout)
    }
    /// Ripple add of two equal-length LSB-first signal lists.
    pub fn add_bits(&mut self, xs: &[Sig], ys: &[Sig]) -> (Vec<Sig>, Sig) {
        let n = xs.len();
        assert_eq!(n, ys.len());
        let mut out = Vec::with_capacity(n);
        let s = self.xor(xs[0], ys[0]);
        let mut carry = self.and(xs[0], ys[0]);
        out.push(s);
        for i in 1..n {
            let (si, ci) = self.fa(xs[i], ys[i], carry);
            out.push(si);
            carry = ci;
        }
        (out, carry)
    }
    /// mux(s, a, b) = s ? a : b
    pub fn mux(&mut self, s: Sig, a: Sig, b: Sig) -> Sig {
        let na = self.and(s, a);
        let ns = self.not(s);
        let nb = self.and(ns, b);
        self.or(na, nb)
    }
    pub fn eq(&mut self, a: Sig, b: Sig) {
        self.clause(&[-(a as Lit), (b as Lit)]);
        self.clause(&[(a as Lit), -(b as Lit)]);
    }
    /// Constant as a signal list, LSB first.
    pub fn konst(&mut self, val: u64, bits: usize) -> Vec<Sig> {
        (0..bits)
            .map(|i| if (val >> i) & 1 == 1 { self.true_v() } else { self.false_v() })
            .collect()
    }
    pub fn write(&self, path: &str, extra: &[Vec<Lit>], name: &str) -> std::io::Result<()> {
        let mut f = std::fs::File::create(path)?;
        writeln!(f, "p cnf {} {}", self.nv, self.clauses.len() + extra.len())?;
        writeln!(f, "c {}", name)?;
        for cl in &self.clauses {
            let s: Vec<String> = cl.iter().map(|l| l.to_string()).collect();
            writeln!(f, "{} 0", s.join(" "))?;
        }
        for cl in extra {
            let s: Vec<String> = cl.iter().map(|l| l.to_string()).collect();
            writeln!(f, "{} 0", s.join(" "))?;
        }
        Ok(())
    }
}

// ------------------------------------------------------------------ arithmetic

pub type FE = Vec<Sig>; // field element: BP-bit signal list, LSB first

pub trait Arith {
    fn bp(&self) -> usize;
    fn add(&mut self, x: &FE, y: &FE) -> FE;
    fn neg(&mut self, y: &FE) -> FE;
    fn sub(&mut self, x: &FE, y: &FE) -> FE {
        let ny = self.neg(y);
        self.add(x, &ny)
    }
    fn mul(&mut self, x: &FE, y: &FE) -> FE;
    fn const_mul(&mut self, k: u64, x: &FE) -> FE {
        if k == 0 {
            return vec![self.cnf().false_v(); self.bp()];
        }
        if k == 1 {
            return x.clone();
        }
        let mut acc = vec![self.cnf().false_v(); self.bp()];
        let mut base = x.clone();
        for i in 0..self.bp() {
            if (k >> i) & 1 == 1 {
                acc = self.add(&acc, &base);
            }
            base = self.add(&base, &base);
        }
        acc
    }
    fn cnf(&mut self) -> &mut Cnf;
}

/// Fermat field p = 2^m + 1 (m = 16, p = 65537): reduction x = hi*2^16 + lo
/// == lo - hi (mod p), one conditional correction (operands <= p-1 give
/// hi <= p-1, so lo - hi >= -(p-1) and one += p suffices).
pub struct Fermat2p1 {
    pub c: Cnf,
    pub p: u64,
    pub m: usize, // bp = m + 1
}

impl Fermat2p1 {
    pub fn new() -> Self {
        Fermat2p1 { c: Cnf::new(), p: 65537, m: 17 }
    }
    fn lowors(&mut self, s: &[Sig]) -> Sig {
        let mut r = s[0];
        for i in 1..16 {
            r = self.c.or(r, s[i]);
        }
        r
    }
}

impl Arith for Fermat2p1 {
    fn bp(&self) -> usize {
        self.m
    }
    fn cnf(&mut self) -> &mut Cnf {
        &mut self.c
    }
    fn add(&mut self, x: &FE, y: &FE) -> FE {
        let (s, carry) = self.c.add_bits(x, y);
        // ge = carry OR (s >= p): s[16] and any low bit set (p = 2^16 + 1)
        let ge = {
            let low = self.lowors(&s);
            let hi_and = self.c.and(s[16], low);
            self.c.or(carry, hi_and)
        };
        // s - p = s + (2^17 - p) = s + 65535 (mod 2^17)
        let k1 = self.c.konst(65535, self.m);
        let (t, _) = self.c.add_bits(&s, &k1);
        (0..self.m)
            .map(|i| self.c.mux(ge, t[i], s[i]))
            .collect()
    }
    fn neg(&mut self, y: &FE) -> FE {
        let yors = {
            let mut r = y[0];
            for i in 1..self.m {
                r = self.c.or(r, y[i]);
            }
            r
        };
        let zero = self.c.not(yors);
        let ny: Vec<Sig> = y.iter().map(|b| self.c.not(*b)).collect();
        let k2 = self.c.konst(1, self.m);
        let (nyc, _) = self.c.add_bits(&ny, &k2);
        let k1b = self.c.konst(self.p, self.m);
        let (t, _) = self.c.add_bits(&k1b, &nyc);
        { let fv = self.c.false_v(); (0..self.m).map(|i| self.c.mux(zero, fv, t[i])).collect() }
    }
    fn mul(&mut self, x: &FE, y: &FE) -> FE {
        let width = 2 * self.m;
        let mut acc = vec![self.c.false_v(); width];
        for j in 0..self.m {
            let bj = y[j];
            let row: Vec<Sig> = x.iter().map(|xi| self.c.and(*xi, bj)).collect();
            let mut shifted = vec![self.c.false_v(); j];
            shifted.extend(row);
            shifted.resize(width, self.c.false_v());
            let (a2, _) = self.c.add_bits(&acc, &shifted);
            acc = a2;
        }
        let lo: FE = acc[..16].iter().copied().chain(std::iter::once(self.c.false_v())).collect();
        let hi: FE = acc[16..16 + self.m].to_vec();
        // borrow = (lo < hi): for hi >= 1, carry(lo + (-hi mod 2^17)) = (lo >= hi);
        // for hi = 0 the two's complement wraps, so AND with hi != 0.
        let hinonzero = {
            let mut r = hi[0];
            for i in 1..self.m {
                r = self.c.or(r, hi[i]);
            }
            r
        };
        let nhi: Vec<Sig> = hi.iter().map(|b| self.c.not(*b)).collect();
        let k3 = self.c.konst(1, self.m);
        let (hi_c, _) = self.c.add_bits(&nhi, &k3);
        let (t, carry) = self.c.add_bits(&lo, &hi_c);
        let neg = {
            let nc = self.c.not(carry);
            self.c.and(hinonzero, nc)
        };
        let k4 = self.c.konst(self.p, self.m);
        let (t_p, _) = self.c.add_bits(&t, &k4);
        (0..self.m).map(|i| self.c.mux(neg, t_p[i], t[i])).collect()
    }
}

/// Mersenne field p = 2^m - 1 (m = 7, p = 127): fold reduction
/// x = hi*2^m + lo == hi + lo (mod p); products of reduced operands are < 2p,
/// so at most two conditional subtractions.
pub struct Mersenne {
    pub c: Cnf,
    pub p: u64,
    pub m: usize, // bp = m
}

impl Mersenne {
    pub fn new() -> Self {
        Mersenne { c: Cnf::new(), p: 127, m: 7 }
    }
}

impl Arith for Mersenne {
    fn bp(&self) -> usize {
        self.m
    }
    fn cnf(&mut self) -> &mut Cnf {
        &mut self.c
    }
    fn add(&mut self, x: &FE, y: &FE) -> FE {
        let (s, carry) = self.c.add_bits(x, y);
        // true sum v = s + carry*2^m < 2p; v == s + carry (mod p).
        // t = s + carry <= 2^m fits in m+1 bits; one correction suffices.
        let mut sext: FE = s.clone();
        sext.push(self.c.false_v());
        let mut cext: FE = vec![carry];
        cext.resize(self.m + 1, self.c.false_v());
        let (t, _) = self.c.add_bits(&sext, &cext);
        // t >= p  <=>  t + (2^m + 1) >= 2^{m+1}
        let k1c = self.c.konst((1u64 << self.m) + 1, self.m + 1);
        let (t2, ge) = self.c.add_bits(&t, &k1c);
        (0..self.m).map(|i| self.c.mux(ge, t2[i], t[i])).collect()
    }
    fn neg(&mut self, y: &FE) -> FE {
        let yors = {
            let mut r = y[0];
            for i in 1..self.m {
                r = self.c.or(r, y[i]);
            }
            r
        };
        let zero = self.c.not(yors);
        let comp: Vec<Sig> = y.iter().map(|b| self.c.not(*b)).collect();
        { let fv = self.c.false_v(); (0..self.m).map(|i| self.c.mux(zero, fv, comp[i])).collect() }
    }
    fn mul(&mut self, x: &FE, y: &FE) -> FE {
        let m = self.m;
        let width = 2 * m;
        let mut acc = vec![self.c.false_v(); width];
        for j in 0..m {
            let bj = y[j];
            let row: Vec<Sig> = x.iter().map(|xi| self.c.and(*xi, bj)).collect();
            let mut shifted = vec![self.c.false_v(); j];
            shifted.extend(row);
            shifted.resize(width, self.c.false_v());
            let (a2, _) = self.c.add_bits(&acc, &shifted);
            acc = a2;
        }
        let lo: FE = acc[..m].to_vec();
        let hi: FE = acc[m..2 * m].to_vec();
        // t = hi + lo < 2^{m+1}
        let mut hi_ext: FE = hi.clone();
        hi_ext.push(self.c.false_v());
        let mut lo_ext: FE = lo.clone();
        lo_ext.push(self.c.false_v());
        let (t, _) = self.c.add_bits(&hi_ext, &lo_ext);
        // first correction: t >= p -> t - p (t - p <= 2^m)
        let k2c = self.c.konst((1u64 << m) + 1, m + 1);
        let (t2, ge1) = self.c.add_bits(&t, &k2c);
        let r1: FE = (0..m + 1).map(|i| self.c.mux(ge1, t2[i], t[i])).collect();
        // second correction: r1 == p or r1 == 2^m -> r1 - p (in {0, 1})
        let mut allones = r1[0];
        for i in 1..m {
            allones = self.c.and(allones, r1[i]);
        }
        let ge2 = self.c.or(r1[m], allones);
        let k3c = self.c.konst((1u64 << m) + 1, m + 1);
        let (t2b, _) = self.c.add_bits(&r1, &k3c);
        (0..m).map(|i| self.c.mux(ge2, t2b[i], r1[i])).collect()
    }
}

// ------------------------------------------------------------------ ground truth
// Plain u64 Jacobian arithmetic, independent of the circuit. a = -3.

const A_FIELD: i64 = -3;

fn modp(x: i64, p: u64) -> i64 {
    let p = p as i64;
    let mut r = x % p;
    if r < 0 {
        r += p;
    }
    r
}

fn inv_mod(x: i64, p: u64) -> i64 {
    // p prime: Fermat
    power_mod(x, p - 2, p)
}

fn power_mod(mut b: i64, mut e: u64, p: u64) -> i64 {
    b = modp(b, p);
    let mut r = 1i64;
    while e > 0 {
        if e & 1 == 1 {
            r = modp(r * b, p);
        }
        b = modp(b * b, p);
        e >>= 1;
    }
    r
}

pub type JPoint = (i64, i64, i64); // Jacobian (X, Y, Z); Z = 0 is O

pub fn jdouble(pt: JPoint, p: u64) -> JPoint {
    let (x, y, z) = pt;
    let aa = modp(x * x, p);
    let bb = modp(y * y, p);
    let cc = modp(bb * bb, p);
    let xb = modp(x + bb, p);
    let d1 = modp(xb * xb, p);
    let dt = modp(modp(d1 - aa, p) - cc, p);
    let d = modp(2 * dt, p);
    let z2 = modp(z * z, p);
    let z4 = modp(z2 * z2, p);
    let e = modp(modp(3 * aa, p) + modp(A_FIELD * z4, p), p);
    let f = modp(e * e, p);
    let x3 = modp(f - modp(2 * d, p), p);
    let y3 = modp(modp(e * modp(d - x3, p), p) - modp(8 * cc, p), p);
    let z3 = modp(2 * modp(y * z, p), p);
    (x3, y3, z3)
}

pub fn jadd(p1: JPoint, p2: JPoint, p: u64) -> JPoint {
    let (x1, y1, z1) = p1;
    let (x2, y2, z2) = p2;
    if z1 == 0 {
        return p2;
    }
    if z2 == 0 {
        return p1;
    }
    let z1s = modp(z1 * z1, p);
    let z1c = modp(z1s * z1, p);
    let z2s = modp(z2 * z2, p);
    let z2c = modp(z2s * z2, p);
    let u1 = modp(x1 * z2s, p);
    let u2 = modp(x2 * z1s, p);
    let s1 = modp(y1 * z2c, p);
    let s2 = modp(y2 * z1c, p);
    if u1 == u2 {
        if s1 == s2 {
            return jdouble(p1, p);
        }
        return (0, 0, 0);
    }
    let h = modp(u2 - u1, p);
    let r = modp(s2 - s1, p);
    let h2 = modp(h * h, p);
    let x3 = modp(modp(r * r, p) - modp(h * h2, p) - modp(2 * modp(u1 * h2, p), p), p);
    let y3 = modp(modp(r * modp(u1 * h2 - x3, p), p) - modp(s1 * h * h2, p), p);
    let z3 = modp(h * modp(z1 * z2, p), p);
    (x3, y3, z3)
}

pub fn affine_mul(k: u64, pt: (i64, i64), p: u64) -> JPoint {
    let base = (pt.0, pt.1, 1);
    let mut acc: JPoint = (0, 0, 0);
    if k == 0 {
        return acc;
    }
    let nb = 64 - k.leading_zeros();
    for j in (0..nb).rev() {
        acc = jdouble(acc, p);
        if (k >> j) & 1 == 1 {
            acc = jadd(acc, base, p);
        }
    }
    acc
}

pub fn j2a(pt: JPoint, p: u64) -> Option<(i64, i64)> {
    let (x, y, z) = pt;
    if z == 0 {
        return None;
    }
    let z2 = modp(z * z, p);
    let z3 = modp(z2 * z, p);
    Some((modp(x * inv_mod(z2, p), p), modp(y * inv_mod(z3, p), p)))
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n % 2 == 0 {
        return n == 2;
    }
    let mut d = 3u64;
    while d * d <= n {
        if n % d == 0 {
            return false;
        }
        d += 2;
    }
    true
}

/// Count E(F_p) points for y^2 = x^3 - 3x + bc (mod p); returns (N, points).
pub fn curve_points(bc: u64, p: u64) -> (u64, Vec<(i64, i64)>) {
    let pf = p as i64;
    let mut sq: Vec<Option<i64>> = vec![None; p as usize];
    for i in 0..p {
        let v = modp((i as i64) * (i as i64), p) as usize;
        if sq[v].is_none() {
            sq[v] = Some(i as i64);
        }
    }
    let mut pts = Vec::new();
    let mut n = 1u64; // point at infinity
    for x in 0..p {
        let xf = x as i64;
        let y2 = modp(modp(xf * xf * xf + A_FIELD * xf + bc as i64, p), p);
        if y2 == 0 {
            pts.push((xf, 0));
            n += 1;
        } else if let Some(y) = sq[y2 as usize] {
            pts.push((xf, y));
            pts.push((xf, modp(pf - y, p)));
            n += 2;
        }
    }
    (n, pts)
}

/// Find bc with prime curve order N >= need_n.
pub fn find_curve(seed: u64, need_n: u64, p: u64) -> Option<(u64, u64, Vec<(i64, i64)>)> {
    let mut state = seed | 1;
    for _ in 0..100000u64 {
        // xorshift64*
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        let bc = (state.wrapping_mul(0x2545F4914F6CDD1D) >> 32) % p;
        let (n, pts) = curve_points(bc, p);
        if n >= need_n && is_prime(n) {
            return Some((bc, n, pts));
        }
    }
    None
}

// ------------------------------------------------------------------ CNF chain

fn cnf_double(ar: &mut dyn Arith, x: &FE, y: &FE, z: &FE) -> (FE, FE, FE) {
    let aa = ar.mul(x, x);
    let bb = ar.mul(y, y);
    let cc = ar.mul(&bb, &bb);
    let xb = ar.add(x, &bb);
    let d1 = ar.mul(&xb, &xb);
    let dt = ar.sub(&d1, &aa);
    let dt = ar.sub(&dt, &cc);
    let d = ar.const_mul(2, &dt);
    let z2 = ar.mul(z, z);
    let z4 = ar.mul(&z2, &z2);
    let e3aa = ar.const_mul(3, &aa);
    let e3z4 = ar.const_mul(3, &z4);
    let e = ar.sub(&e3aa, &e3z4);
    let f = ar.mul(&e, &e);
    let two_d = ar.const_mul(2, &d);
    let x3 = ar.sub(&f, &two_d);
    let d_x3 = ar.sub(&d, &x3);
    let y3a = ar.mul(&e, &d_x3);
    let eight_cc = ar.const_mul(8, &cc);
    let y3 = ar.sub(&y3a, &eight_cc);
    let yz = ar.mul(y, z);
    let z3 = ar.const_mul(2, &yz);
    (x3, y3, z3)
}

fn cnf_add_p(ar: &mut dyn Arith, x1: &FE, y1: &FE, z1: &FE, x_p: u64, y_p: u64) -> (FE, FE, FE) {
    let bp = ar.bp();
    let zors = {
        let mut r = z1[0];
        for i in 1..bp {
            r = ar.cnf().or(r, z1[i]);
        }
        r
    };
    let isnz = ar.cnf().not(zors);
    let z2_ = ar.mul(z1, z1);
    let u2 = ar.const_mul(x_p, &z2_);
    let h = ar.sub(&u2, x1);
    let z1_3 = ar.mul(&z2_, z1);
    let s2 = ar.const_mul(y_p, &z1_3);
    let r = ar.sub(&s2, y1);
    let h2 = ar.mul(&h, &h);
    let r2 = ar.mul(&r, &r);
    let h3 = ar.mul(&h2, &h);
    let u1h2 = ar.mul(x1, &h2);
    let r2h3 = ar.sub(&r2, &h3);
    let two_u1h2 = ar.const_mul(2, &u1h2);
    let x3 = ar.sub(&r2h3, &two_u1h2);
    let u1h2_x3 = ar.sub(&u1h2, &x3);
    let r_u1h2_x3 = ar.mul(&r, &u1h2_x3);
    let y1_h3 = ar.mul(y1, &h3);
    let y3 = ar.sub(&r_u1h2_x3, &y1_h3);
    let z3 = ar.mul(&h, z1);
    // O-mux: Z1 == 0 -> result = (x_p, y_p, 1)
    let px = ar.cnf().konst(x_p, bp);
    let py = ar.cnf().konst(y_p, bp);
    let pz = ar.cnf().konst(1, bp);
    let x3: FE = (0..bp).map(|i| ar.cnf().mux(isnz, px[i], x3[i])).collect();
    let y3: FE = (0..bp).map(|i| ar.cnf().mux(isnz, py[i], y3[i])).collect();
    let z3: FE = (0..bp).map(|i| ar.cnf().mux(isnz, pz[i], z3[i])).collect();
    (x3, y3, z3)
}

pub enum ArithBox {
    Fermat(Fermat2p1),
    Mersenne(Mersenne),
}

impl Arith for ArithBox {
    fn bp(&self) -> usize {
        match self {
            ArithBox::Fermat(a) => a.bp(),
            ArithBox::Mersenne(a) => a.bp(),
        }
    }
    fn cnf(&mut self) -> &mut Cnf {
        match self {
            ArithBox::Fermat(a) => &mut a.c,
            ArithBox::Mersenne(a) => &mut a.c,
        }
    }
    fn add(&mut self, x: &FE, y: &FE) -> FE {
        match self {
            ArithBox::Fermat(a) => a.add(x, y),
            ArithBox::Mersenne(a) => a.add(x, y),
        }
    }
    fn neg(&mut self, y: &FE) -> FE {
        match self {
            ArithBox::Fermat(a) => a.neg(y),
            ArithBox::Mersenne(a) => a.neg(y),
        }
    }
    fn mul(&mut self, x: &FE, y: &FE) -> FE {
        match self {
            ArithBox::Fermat(a) => a.mul(x, y),
            ArithBox::Mersenne(a) => a.mul(x, y),
        }
    }
}

pub struct Template2 {
    pub cnf: Cnf,
    pub kvars: Vec<Sig>,
    pub xq: Vec<Sig>,
    pub yq: Vec<Sig>,
}

pub fn build_template(b: usize, x_p: u64, y_p: u64, mersenne_m: Option<usize>) -> Template2 {
    let mut ar = match mersenne_m {
        Some(m) => ArithBox::Mersenne(Mersenne { c: Cnf::new(), p: (1u64 << m) - 1, m }),
        None => ArithBox::Fermat(Fermat2p1::new()),
    };
    let bp = ar.bp();
    let kvars: Vec<Sig> = (0..b).map(|_| ar.cnf().var()).collect();
    let f = ar.cnf().false_v();
    let mut x: FE = vec![f; bp];
    let mut y: FE = vec![f; bp];
    let mut z: FE = vec![f; bp];
    for j in (0..b).rev() {
        let kj = kvars[j];
        let (tx, ty, tz) = cnf_double(&mut ar, &x, &y, &z);
        let (ax, ay, az) = cnf_add_p(&mut ar, &tx, &ty, &tz, x_p, y_p);
        x = (0..bp).map(|i| ar.cnf().mux(kj, ax[i], tx[i])).collect();
        y = (0..bp).map(|i| ar.cnf().mux(kj, ay[i], ty[i])).collect();
        z = (0..bp).map(|i| ar.cnf().mux(kj, az[i], tz[i])).collect();
    }
    let xq: Vec<Sig> = (0..bp).map(|_| ar.cnf().var()).collect();
    let yq: Vec<Sig> = (0..bp).map(|_| ar.cnf().var()).collect();
    let z2 = ar.mul(&z, &z);
    let z3 = ar.mul(&z2, &z);
    let xqz2 = ar.mul(&xq, &z2);
    let yqz3 = ar.mul(&yq, &z3);
    for i in 0..bp {
        ar.cnf().eq(x[i], xqz2[i]);
        ar.cnf().eq(y[i], yqz3[i]);
    }
    let zors = {
        let mut r = z[0];
        for i in 1..bp {
            r = ar.cnf().or(r, z[i]);
        }
        r
    };
    ar.cnf().clause(&[(zors as Lit)]);
    let cnf = match ar {
        ArithBox::Fermat(a) => a.c,
        ArithBox::Mersenne(a) => a.c,
    };
    Template2 { cnf, kvars, xq, yq }
}

// ------------------------------------------------------------------ solver run

pub struct RunOutcome {
    pub solved: bool,
    pub censored: bool,
    pub conflicts: Option<u64>,
    pub wall_s: f64,
    pub k_found: Option<u64>,
    pub k_verified: bool,
}

fn run_solver(binary: &str, args: &[&str], path: &str, timeout_s: f64) -> RunOutcome {
    let (outcome, _out) = run_solver_full(binary, args, path, timeout_s);
    outcome
}

fn run_solver_full(binary: &str, args: &[&str], path: &str, timeout_s: f64) -> (RunOutcome, String) {
    let t0 = Instant::now();
    let mut child = match Command::new(binary)
        .args(args)
        .arg(path)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
    {
        Ok(c) => c,
        Err(e) => {
            eprintln!("spawn {binary} failed: {e}");
            return (RunOutcome { solved: false, censored: true, conflicts: None, wall_s: 0.0, k_found: None, k_verified: false }, String::new());
        }
    };
    // Drain stdout/stderr on threads to avoid pipe-buffer deadlock.
    let so = child.stdout.take().unwrap();
    let se = child.stderr.take().unwrap();
    let h1 = std::thread::spawn(move || {
        let mut s = String::new();
        let _ = std::io::Read::read_to_string(&mut std::io::BufReader::new(so), &mut s);
        s
    });
    let h2 = std::thread::spawn(move || {
        let mut s = String::new();
        let _ = std::io::Read::read_to_string(&mut std::io::BufReader::new(se), &mut s);
        s
    });
    let timeout = Duration::from_secs_f64(timeout_s);
    let mut timed_out = false;
    loop {
        match child.try_wait() {
            Ok(Some(_)) => break,
            Ok(None) => {
                if t0.elapsed() > timeout {
                    let _ = child.kill();
                    timed_out = true;
                    break;
                }
                std::thread::sleep(Duration::from_millis(50));
            }
            Err(_) => break,
        }
    }
    let output = format!("{}\n{}", h1.join().unwrap_or_default(), h2.join().unwrap_or_default());
    let wall = t0.elapsed().as_secs_f64();
    let censored = timed_out && !output.contains("SATISFIABLE") && !output.contains("UNSATISFIABLE");
    let solved = output.contains("SATISFIABLE") && !output.contains("UNSATISFIABLE");
    // conflicts parsing: cadical "c conflicts:  N  <rate> per second"; CMS "c conflicts :  N"
    let mut conflicts = None;
    for line in output.lines() {
        let l = line.trim();
        if l.starts_with("c conflicts") {
            if let Some(colon) = l.find(':') {
                let rest = &l[colon + 1..];
                if let Some(num) = rest.split_whitespace().next() {
                    if let Ok(v) = num.parse::<u64>() {
                        conflicts = Some(v);
                        break;
                    }
                }
            }
        }
    }
    (RunOutcome { solved, censored, conflicts, wall_s: wall, k_found: None, k_verified: false }, output)
}

/// Verify every panel cell: re-run cadical, extract the found k from the
/// witness, and check [k]P = Q against the ground-truth chain.
fn verify(dir: &str) {
    let p = 127u64;
    let m = 7usize;
    let timeout = 120.0f64;
    let mut out = String::from("{\n  \"verified\": [\n");
    let mut all_ok = true;
    for &b in &[4usize, 5, 6, 7] {
        for j in 0..3u64 {
            let seed = (b as u64) * 1000 + j;
            let (bc, n, pt, k_true, q) = cell_instance(b, seed, p);
            let tpl = build_template(b, pt.0 as u64, pt.1 as u64, Some(m));
            let mut extra: Vec<Vec<Lit>> = Vec::new();
            for i in 0..m {
                extra.push(vec![if (q.0 >> i) & 1 == 1 { tpl.xq[i] as Lit } else { -(tpl.xq[i] as Lit) }]);
                extra.push(vec![if (q.1 >> i) & 1 == 1 { tpl.yq[i] as Lit } else { -(tpl.yq[i] as Lit) }]);
            }
            let path = format!("{dir}/verify-b{b}s{j}.cnf");
            tpl.cnf.write(&path, &extra, "verify").unwrap();
            let (outcome, output) = run_solver_full("cadical", &[], &path, timeout);
            // extract k from the witness: kvars are the first b variables
            let mut k_found: Option<u64> = None;
            if outcome.solved {
                let mut assign = std::collections::HashMap::new();
                for line in output.lines() {
                    if line.starts_with("v ") {
                        for tok in line.split_whitespace().skip(1) {
                            if let Ok(v) = tok.parse::<i32>() {
                                assign.insert(v.abs() as u32, v > 0);
                            }
                        }
                    }
                }
                let mut k = 0u64;
                let mut complete = true;
                for i in 0..b {
                    let var = (i + 1) as u32;
                    match assign.get(&var) {
                        Some(true) => k |= 1 << i,
                        Some(false) => {}
                        None => { complete = false; break; }
                    }
                }
                if complete {
                    k_found = Some(k);
                }
            }
            // verify [k]P = Q projectively
            let verified = match k_found {
                Some(kf) => {
                    let (x, y, z) = affine_mul(kf, pt, p);
                    let z2 = modp(z * z, p);
                    let z3 = modp(z2 * z, p);
                    modp(x - modp(q.0 * z2, p), p) == 0 && modp(y - modp(q.1 * z3, p), p) == 0
                }
                None => false,
            };
            all_ok &= verified;
            let same = k_found == Some(k_true);
            println!("verify b={b} s={j}: solved={} k_found={:?} k_true={k_true} verified={} same={}",
                outcome.solved, k_found, verified, same);
            out.push_str(&format!("    {{\"b\": {b}, \"seed\": {seed}, \"bc\": {bc}, \"N\": {n}, \"k_true\": {k_true}, \"k_found\": {}, \"verified\": {}, \"same_as_true\": {}, \"conflicts\": {}}}",
                k_found.map(|v| v.to_string()).unwrap_or("null".into()),
                verified, same,
                outcome.conflicts.map(|v| v.to_string()).unwrap_or("null".into())));
            if !(b == 7 && j == 2) {
                out.push_str(",\n");
            }
        }
    }
    out.push_str("  ],\n  \"all_verified\": ");
    out.push_str(if all_ok { "true" } else { "false" });
    out.push_str("\n}\n");
    std::fs::write(format!("{dir}/VERIFY.json"), out).unwrap();
    eprintln!("wrote {dir}/VERIFY.json; all_verified={all_ok}");
}

// ------------------------------------------------------------------ panel

struct Cell {
    b: usize,
    seed: u64,
    bc: u64,
    n: u64,
    px: i64,
    py: i64,
    k: u64,
    qx: i64,
    qy: i64,
    clauses: usize,
    cadical: RunOutcome,
    cms: RunOutcome,
    hint_ok: bool,
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: b3cdcl <pin-test|free|panel> [options]");
        std::process::exit(2);
    }
    match args[1].as_str() {
        "pin-test" => pin_test(),
        "free" => {
            let mut b = 6usize;
            let mut seed = 123u64;
            let mut i = 2;
            while i < args.len() {
                match args[i].as_str() {
                    "--b" => { b = args[i + 1].parse().unwrap(); i += 2; }
                    "--seed" => { seed = args[i + 1].parse().unwrap(); i += 2; }
                    _ => i += 1,
                }
            }
            free_run(b, seed);
        }
        "panel" => {
            let mut dir = "/tmp/opencode/b3-panel".to_string();
            let mut i = 2;
            while i < args.len() {
                match args[i].as_str() {
                    "--dir" => { dir = args[i + 1].to_string(); i += 2; }
                    _ => i += 1,
                }
            }
            panel(&dir);
        }
        "verify" => {
            let mut dir = "/tmp/opencode/b3-panel".to_string();
            let mut i = 2;
            while i < args.len() {
                match args[i].as_str() {
                    "--dir" => { dir = args[i + 1].to_string(); i += 2; }
                    _ => i += 1,
                }
            }
            verify(&dir);
        }
        _ => {
            eprintln!("unknown subcommand {}", args[1]);
            std::process::exit(2);
        }
    }
}

fn pin_test() {
    // Panel field p = 127, curve seed 42, point pts[3].
    let p = 127u64;
    let m = 7usize;
    let (_bc, n, pts) = find_curve(42, 128, p).expect("curve");
    eprintln!("curve N = {n}");
    let pt = pts[3];
    for &(b, kpin) in &[(4usize, 9u64), (4, 0), (5, 13), (5, 0), (6, 21), (6, 0), (7, 65), (7, 0)] {
        let q = if kpin != 0 {
            j2a(affine_mul(kpin, pt, p), p).expect("q")
        } else {
            pt // Q irrelevant for k = 0 (must be UNSAT via Z != 0)
        };
        let tpl = build_template(b, pt.0 as u64, pt.1 as u64, Some(m));
        let mut extra: Vec<Vec<Lit>> = Vec::new();
        if kpin != 0 {
            for i in 0..m {
                extra.push(vec![if (q.0 >> i) & 1 == 1 { tpl.xq[i] as Lit } else { -(tpl.xq[i] as Lit) }]);
                extra.push(vec![if (q.1 >> i) & 1 == 1 { tpl.yq[i] as Lit } else { -(tpl.yq[i] as Lit) }]);
            }
        }
        for i in 0..b {
            extra.push(vec![if (kpin >> i) & 1 == 1 { tpl.kvars[i] as Lit } else { -(tpl.kvars[i] as Lit) }]);
        }
        let path = format!("/tmp/opencode/b3-rust-pin-b{b}k{kpin}.cnf");
        tpl.cnf.write(&path, &extra, &format!("pin b={b} k={kpin}")).unwrap();
        let out = run_solver("cadical", &[], &path, 60.0);
        let expect_sat = kpin != 0;
        let ok = out.solved == expect_sat;
        println!("b={b} k={kpin}: {} (expect {}) {}",
            if out.solved { "SAT" } else { "UNSAT/timeout" },
            if expect_sat { "SAT" } else { "UNSAT" },
            if ok { "OK" } else { "FAIL" });
    }
}

fn free_run(b: usize, seed: u64) {
    let p = 127u64;
    let m = 7usize;
    let (bc, n, pts) = find_curve(seed, 1u64 << b, p).expect("curve");
    let pt = pts[3];
    let k = (seed.wrapping_mul(6364136223846793005) >> 33) % (1u64 << b);
    let k = if k == 0 { 1 } else { k };
    let q = j2a(affine_mul(k, pt, p), p).expect("q");
    let tpl = build_template(b, pt.0 as u64, pt.1 as u64, Some(m));
    let mut extra: Vec<Vec<Lit>> = Vec::new();
    for i in 0..m {
        extra.push(vec![if (q.0 >> i) & 1 == 1 { tpl.xq[i] as Lit } else { -(tpl.xq[i] as Lit) }]);
        extra.push(vec![if (q.1 >> i) & 1 == 1 { tpl.yq[i] as Lit } else { -(tpl.yq[i] as Lit) }]);
    }
    let path = format!("/tmp/opencode/b3-rust-free-b{b}s{seed}.cnf");
    tpl.cnf.write(&path, &extra, "free").unwrap();
    eprintln!("b={b} seed={seed} bc={bc} N={n} k={k} clauses={}", tpl.cnf.clauses.len() + extra.len());
    let out = run_solver("cadical", &["-t", "45"], &path, 60.0);
    println!("cadical: solved={} censored={} conflicts={:?} wall={:.2}s", out.solved, out.censored, out.conflicts, out.wall_s);
}

/// Deterministic panel cell instance: (bc, N, base point, secret k, target Q).
fn cell_instance(b: usize, seed: u64, p: u64) -> (u64, u64, (i64, i64), u64, (i64, i64)) {
    let (bc, n, pts) = find_curve(seed, 1u64 << b, p).unwrap_or_else(|| panic!("curve b={b} seed={seed}"));
    let pt = pts[3];
    // deterministic k in [1, 2^b)
    let mut h = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    h ^= h >> 33;
    h = h.wrapping_mul(0xff51afd7ed558ccd);
    h ^= h >> 33;
    let k = 1 + h % ((1u64 << b) - 1);
    let q = j2a(affine_mul(k, pt, p), p).expect("q");
    (bc, n, pt, k, q)
}

fn panel(dir: &str) {
    std::fs::create_dir_all(dir).unwrap();
    let p = 127u64;
    let m = 7usize;
    let timeout = 120.0f64;
    let mut cells: Vec<Cell> = Vec::new();
    for &b in &[4usize, 5, 6, 7] {
        for j in 0..3u64 {
            let seed = (b as u64) * 1000 + j;
            let (bc, n, pt, k, q) = cell_instance(b, seed, p);
            let tpl = build_template(b, pt.0 as u64, pt.1 as u64, Some(m));
            let mut extra: Vec<Vec<Lit>> = Vec::new();
            for i in 0..m {
                extra.push(vec![if (q.0 >> i) & 1 == 1 { tpl.xq[i] as Lit } else { -(tpl.xq[i] as Lit) }]);
                extra.push(vec![if (q.1 >> i) & 1 == 1 { tpl.yq[i] as Lit } else { -(tpl.yq[i] as Lit) }]);
            }
            let stem = format!("{dir}/b{b}s{j}");
            let path = format!("{stem}.cnf");
            tpl.cnf.write(&path, &extra, &format!("b{b}s{j}")).unwrap();
            let nclauses = tpl.cnf.clauses.len() + extra.len();
            eprintln!("cell b={b} seed={seed} bc={bc} N={n} k={k} clauses={nclauses}");

            // hint control: pin true k, must solve fast
            let mut hint_extra = extra.clone();
            for i in 0..b {
                hint_extra.push(vec![if (k >> i) & 1 == 1 { tpl.kvars[i] as Lit } else { -(tpl.kvars[i] as Lit) }]);
            }
            let hint_path = format!("{stem}-hint.cnf");
            tpl.cnf.write(&hint_path, &hint_extra, "hint").unwrap();
            let hint = run_solver("cadical", &[], &hint_path, 10.0);
            let hint_ok = hint.solved && hint.wall_s < 10.0;

            let cad = run_solver("cadical", &[], &path, timeout);
            let cms = run_solver("cryptominisat", &["-t", "1", "--verbstat", "1"], &path, timeout);
            eprintln!("  cadical: solved={} conf={:?} wall={:.2} | cms: solved={} conf={:?} wall={:.2} | hint={}",
                cad.solved, cad.conflicts, cad.wall_s, cms.solved, cms.conflicts, cms.wall_s, hint_ok);
            cells.push(Cell { b, seed, bc, n, px: pt.0, py: pt.1, k, qx: q.0, qy: q.1, clauses: nclauses, cadical: cad, cms, hint_ok });
        }
    }
    // write RESULT.json (hand-rolled JSON, built by explicit pushes)
    let conf_str = |o: &RunOutcome| -> String {
        match o.conflicts {
            Some(v) => v.to_string(),
            None => "null".to_string(),
        }
    };
    let mut out = String::from("{\n  \"field\": \"p=127 Mersenne\",\n  \"cells\": [\n");
    for (i, c) in cells.iter().enumerate() {
        let mut s = String::from("    {");
        s.push_str(&format!("\"b\": {}, ", c.b));
        s.push_str(&format!("\"seed\": {}, ", c.seed));
        s.push_str(&format!("\"bc\": {}, ", c.bc));
        s.push_str(&format!("\"N\": {}, ", c.n));
        s.push_str(&format!("\"P\": [{}, {}], ", c.px, c.py));
        s.push_str(&format!("\"k\": {}, ", c.k));
        s.push_str(&format!("\"Q\": [{}, {}], ", c.qx, c.qy));
        s.push_str(&format!("\"clauses\": {}, ", c.clauses));
        s.push_str("\"cadical\": {");
        s.push_str(&format!("\"solved\": {}, \"censored\": {}, \"conflicts\": {}, \"wall_s\": {:.3}",
            c.cadical.solved, c.cadical.censored, conf_str(&c.cadical), c.cadical.wall_s));
        s.push_str("}, \"cms\": {");
        s.push_str(&format!("\"solved\": {}, \"censored\": {}, \"conflicts\": {}, \"wall_s\": {:.3}",
            c.cms.solved, c.cms.censored, conf_str(&c.cms), c.cms.wall_s));
        s.push_str("}");
        s.push_str(&format!(", \"hint_ok\": {}", c.hint_ok));
        s.push('}');
        out.push_str(&s);
        if i + 1 < cells.len() {
            out.push_str(",\n");
        } else {
            out.push('\n');
        }
    }
    out.push_str("  ]\n}\n");
    std::fs::write(format!("{dir}/RESULT.json"), out).unwrap();
    eprintln!("wrote {dir}/RESULT.json");

    // least-squares fit of log2(conflicts) vs b, per solver
    let fit = |name: &str, pts: &[(f64, f64)]| {
        if pts.len() >= 2 {
            let n = pts.len() as f64;
            let sx: f64 = pts.iter().map(|p| p.0).sum();
            let sy: f64 = pts.iter().map(|p| p.1).sum();
            let sxx: f64 = pts.iter().map(|p| p.0 * p.0).sum();
            let sxy: f64 = pts.iter().map(|p| p.0 * p.1).sum();
            let slope = (n * sxy - sx * sy) / (n * sxx - sx * sx);
            let intercept = (sy - slope * sx) / n;
            let ssr: f64 = pts.iter().map(|p| (p.1 - (slope * p.0 + intercept)).powi(2)).sum();
            let se = if pts.len() > 2 {
                (ssr / (pts.len() as f64 - 2.0)).sqrt() / ((n * sxx - sx * sx) / n).sqrt()
            } else {
                f64::NAN
            };
            println!("FIT {name}: s = {slope:.3} (SE {se:.3}) over {} points", pts.len());
        }
    };
    let cad_pts: Vec<(f64, f64)> = cells.iter()
        .filter_map(|c| c.cadical.conflicts.map(|conf| (c.b as f64, (conf as f64).log2())))
        .collect();
    let cms_pts: Vec<(f64, f64)> = cells.iter()
        .filter_map(|c| c.cms.conflicts.map(|conf| (c.b as f64, (conf as f64).log2())))
        .collect();
    fit("cadical", &cad_pts);
    fit("cms", &cms_pts);
}

// ------------------------------------------------------------------ tests

#[cfg(test)]
mod tests {
    use super::*;

    // naive affine scalar multiplication for cross-checks (a = -3)
    fn adouble(pt: Option<(i64, i64)>, p: u64) -> Option<(i64, i64)> {
        let (x, y) = pt?;
        let lam = modp(modp(3 * modp(x * x, p) + A_FIELD, p) * inv_mod(modp(2 * y, p), p), p);
        let x3 = modp(lam * lam - 2 * x, p);
        Some((x3, modp(lam * (x - x3) - y, p)))
    }
    fn aadd(p1: Option<(i64, i64)>, p2: (i64, i64), p: u64) -> Option<(i64, i64)> {
        let (x1, y1) = match p1 {
            None => return Some(p2),
            Some(v) => v,
        };
        let (x2, y2) = p2;
        let lam = if x1 == x2 {
            if modp(y1 + y2, p) == 0 {
                return None;
            }
            modp(modp(3 * modp(x1 * x1, p) + A_FIELD, p) * inv_mod(modp(2 * y1, p), p), p)
        } else {
            modp(modp(y2 - y1, p) * inv_mod(modp(x2 - x1, p), p), p)
        };
        let x3 = modp(lam * lam - x1 - x2, p);
        Some((x3, modp(lam * (x1 - x3) - y1, p)))
    }
    fn naive(k: u64, pt: (i64, i64), p: u64) -> Option<(i64, i64)> {
        let mut r = None;
        let nb = 64 - k.leading_zeros();
        for j in (0..nb).rev() {
            r = adouble(r, p);
            if (k >> j) & 1 == 1 {
                r = aadd(r, pt, p);
            }
        }
        r
    }

    #[test]
    fn jacobian_matches_naive_p127() {
        let p = 127u64;
        let (bc, n, pts) = find_curve(42, 128, p).unwrap();
        assert!(is_prime(n) && n >= 128);
        let mut state = 7u64;
        for trial in 0..20 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let pt = pts[(state >> 33) as usize % pts.len()];
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            let k = 1 + (state >> 33) % 16;
            let ja = j2a(affine_mul(k, pt, p), p).unwrap();
            let na = naive(k, pt, p).unwrap();
            assert_eq!(ja, na, "trial {trial} k={k} pt={pt:?}");
            // on-curve check
            let (x, y) = ja;
            assert_eq!(modp(y * y - x * x * x - A_FIELD * x - bc as i64, p), 0);
        }
    }

    #[test]
    fn jacobian_matches_naive_p65537() {
        let p = 65537u64;
        let (bc, n, pts) = find_curve(42, 65537, p).unwrap();
        assert!(is_prime(n));
        let mut state = 7u64;
        for trial in 0..10 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let pt = pts[(state >> 33) as usize % pts.len()];
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            let k = 1 + (state >> 33) % (1u64 << 12);
            let ja = j2a(affine_mul(k, pt, p), p).unwrap();
            let na = naive(k, pt, p).unwrap();
            assert_eq!(ja, na, "trial {trial}");
        }
    }

    #[test]
    fn cnf_no_tautologies() {
        // The real invariant: no clause contains both v and -v (always-true
        // clause = a gate that constrains nothing). Duplicate literals within
        // a clause (e.g. [-4, -4, 5] from AND(a, a) in a doubling step) are
        // harmless to solvers and allowed.
        let tpl = build_template(3, 5, 87, Some(7));
        for cl in &tpl.cnf.clauses {
            let mut pos = std::collections::HashSet::new();
            let mut neg = std::collections::HashSet::new();
            for l in cl {
                if *l > 0 {
                    pos.insert(*l);
                } else {
                    neg.insert(-*l);
                }
            }
            for v in &pos {
                assert!(!neg.contains(v), "true tautological clause: {cl:?}");
            }
        }
        assert!(tpl.cnf.clauses.len() > 1000);
    }

    #[test]
    fn unit_clauses_present() {
        // the Z != 0 clause and the shared FALSE variable are unit clauses
        let tpl = build_template(2, 5, 87, Some(7));
        let units: Vec<&Vec<Lit>> = tpl.cnf.clauses.iter().filter(|c| c.len() == 1).collect();
        assert!(!units.is_empty(), "no unit clauses (FALSE/TRUE/Z!=0 missing)");
    }
}
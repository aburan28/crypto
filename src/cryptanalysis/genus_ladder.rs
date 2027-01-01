//! # Genus ladder: the hyperelliptic DLP at genus 2, 3, 4, 5 over one field.
//!
//! Protocol: `research/genus_ladder_20261114/PROTOCOL.md`.  Every figure this
//! module produces is `[pcc:unverified]` until an independent replay.
//!
//! The genus-3 positive control (`chained_transfer::ic_control`) measures
//! index calculus against rho on one genus.  This module is the same
//! instrument with the genus as a variable: random imaginary hyperelliptic
//! curves `y² = f(x)`, `deg f = 2g + 1`, `g ∈ {2, 3, 4, 5}`, all over the
//! same `F_p`, solved by
//!
//! * [`Arm::Full`]: index calculus over every degree-1 place;
//! * [`Arm::DoubleLp`]: a reduced base with at most two large primes;
//! * [`run_rho`]: the lab's negation-map rho (`rho_reference_walk`).
//!
//! The relation graph, peeling, Wiedemann and the certificate are the code of
//! `ic_control` (`build_rows`, `peel`, `wiedemann`), not a copy.
//!
//! ## What is counted
//!
//! * **Group operations**: every Cantor addition or doubling (`GroupOps`).
//! * **Field operations behind them**: [`JCurve`] tallies the `F_p`
//!   multiplications and inversions of every Cantor step (`fmul`, `finv`).
//!   One group operation costs more at genus 5 than at genus 2, so a
//!   comparison across genera needs this tally; a comparison inside one genus
//!   can use group operations as before.
//! * **Native operations** of the relation phase (factor base, smoothness,
//!   roots) and of the linear algebra, as in `ic_control` ([`Nat`]).
//!
//! ## The parity prefilter
//!
//! A squarefree `u` of degree `d` over `F_p` with `k` irreducible factors has
//! `χ(disc u) = (−1)^{d−k}` (Pellet 1878, Stickelberger 1897).  A `u` that
//! splits completely has `k = d`, so its discriminant is a non-zero square.
//! [`IcParams::prefilter`] computes `χ(disc u)` by a pseudo-remainder chain
//! (no inversion) and one table look-up, and runs the `x^p mod u` test only
//! when it is `+1`.  The filter is exact: it rejects no `u` that the
//! unfiltered test accepts, so the relations, the trial count and the answer
//! are identical and only the native multiplications change.  At degree 2 it
//! decides smoothness outright.
//!
//! ## Scope
//!
//! Odd prime `p < 2^31` with `(√p + 1)^{2g} < 2^63`; `#J = h·r` with `r`
//! prime.  Synthetic random curves only.  No claim about any deployed curve.

use std::cell::Cell;
use std::collections::HashMap;

use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

use super::chained_transfer::ic_control::{
    addm, build_rows, combine, mulmod, pa, peel, pm, ppow, ps, split_order, subm, CubicOracle, Dsu,
    Nat, Rel, Row, REL_FB,
};
use super::ic_boundary::{
    invmod, pivot_inversion_steps, rho_walk_with_policy, CountedGroup, GroupOps, NegationClasses,
    PointClasses, RhoWalk, WalkPolicy,
};
use super::genus_ladder_fastgroup::FastJ;
use super::genus_ladder_nagao::NagaoJ;
use super::residual_walk::{is_prime_u64, mix64};

/// Largest genus the fixed arrays hold.
pub const MAX_GENUS: usize = 5;
/// Polynomial capacity: the largest Cantor intermediate at `g = 5` is
/// `v²` with `deg v ≤ 2g − 1`, 19 coefficients.
const CAP: usize = 24;

// ── polynomials over F_p on the stack ───────────────────────────────────

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Poly {
    c: [u64; CAP],
    n: usize,
}

impl Poly {
    const ZERO: Poly = Poly { c: [0; CAP], n: 0 };

    fn constant(a: u64) -> Poly {
        let mut q = Poly::ZERO;
        if a != 0 {
            q.c[0] = a;
            q.n = 1;
        }
        q
    }
    fn from_slice(s: &[u64]) -> Poly {
        assert!(s.len() <= CAP, "polynomial past capacity");
        let mut q = Poly::ZERO;
        q.c[..s.len()].copy_from_slice(s);
        q.n = s.len();
        q.trim();
        q
    }
    fn trim(&mut self) {
        while self.n > 0 && self.c[self.n - 1] == 0 {
            self.n -= 1;
        }
    }
    fn is_zero(&self) -> bool {
        self.n == 0
    }
    fn deg(&self) -> usize {
        self.n.saturating_sub(1)
    }
    fn lead(&self) -> u64 {
        if self.n == 0 {
            0
        } else {
            self.c[self.n - 1]
        }
    }
}

/// `F_p` with a tally of the multiplications and inversions spent in the
/// group law.
#[derive(Clone, Debug)]
struct Fk {
    p: u64,
    mul: Cell<u64>,
    inv: Cell<u64>,
}

impl Fk {
    #[inline]
    fn tick(&self, n: usize) {
        self.mul.set(self.mul.get() + n as u64);
    }
    fn inv(&self, a: u64) -> u64 {
        debug_assert!(a != 0 && a < self.p);
        self.inv.set(self.inv.get() + 1);
        let (mut r0, mut r1) = (self.p as i64, a as i64);
        let (mut t0, mut t1) = (0i64, 1i64);
        while r1 != 0 {
            let q = r0 / r1;
            (r0, r1) = (r1, r0 - q * r1);
            (t0, t1) = (t1, t0 - q * t1);
        }
        t0.rem_euclid(self.p as i64) as u64
    }
    fn add(&self, a: &Poly, b: &Poly) -> Poly {
        let p = self.p;
        let mut q = Poly::ZERO;
        let n = a.n.max(b.n);
        for i in 0..n {
            let s = a.c[i] + b.c[i];
            q.c[i] = if s >= p { s - p } else { s };
        }
        q.n = n;
        q.trim();
        q
    }
    fn sub(&self, a: &Poly, b: &Poly) -> Poly {
        let p = self.p;
        let mut q = Poly::ZERO;
        let n = a.n.max(b.n);
        for i in 0..n {
            q.c[i] = if a.c[i] >= b.c[i] {
                a.c[i] - b.c[i]
            } else {
                a.c[i] + p - b.c[i]
            };
        }
        q.n = n;
        q.trim();
        q
    }
    fn neg(&self, a: &Poly) -> Poly {
        let mut q = *a;
        for i in 0..a.n {
            q.c[i] = (self.p - a.c[i]) % self.p;
        }
        q
    }
    fn scale(&self, a: &Poly, s: u64) -> Poly {
        let mut q = Poly::ZERO;
        for i in 0..a.n {
            q.c[i] = a.c[i] * s % self.p;
        }
        self.tick(a.n);
        q.n = a.n;
        q.trim();
        q
    }
    /// Schoolbook product, `a.n · b.n` multiplications.
    fn mul(&self, a: &Poly, b: &Poly) -> Poly {
        if a.is_zero() || b.is_zero() {
            return Poly::ZERO;
        }
        let n = a.n + b.n - 1;
        assert!(n <= CAP, "polynomial product past capacity");
        let mut acc = [0u128; CAP];
        for i in 0..a.n {
            let ai = a.c[i] as u128;
            for j in 0..b.n {
                acc[i + j] += ai * b.c[j] as u128;
            }
        }
        self.tick(a.n * b.n);
        let mut q = Poly::ZERO;
        let p = self.p as u128;
        for i in 0..n {
            q.c[i] = (acc[i] % p) as u64;
        }
        q.n = n;
        q.trim();
        q
    }
    /// `(a div b, a mod b)`, `b ≠ 0`.
    fn divrem(&self, a: &Poly, b: &Poly) -> (Poly, Poly) {
        assert!(!b.is_zero(), "division by the zero polynomial");
        let p = self.p;
        let mut r = *a;
        let mut q = Poly::ZERO;
        if a.n < b.n {
            return (q, r);
        }
        let monic = b.lead() == 1;
        let li = if monic { 1 } else { self.inv(b.lead()) };
        let db = b.deg();
        while r.n >= b.n && !r.is_zero() {
            let shift = r.deg() - db;
            let coef = if monic {
                r.lead()
            } else {
                self.tick(1);
                r.lead() * li % p
            };
            q.c[shift] = coef;
            for j in 0..db {
                let t = coef * b.c[j] % p;
                let x = r.c[shift + j];
                r.c[shift + j] = if x >= t { x - t } else { x + p - t };
            }
            self.tick(db);
            r.c[shift + db] = 0;
            r.trim();
        }
        q.n = a.n - b.n + 1;
        q.trim();
        (q, r)
    }
    fn rem(&self, a: &Poly, b: &Poly) -> Poly {
        self.divrem(a, b).1
    }
    fn monic(&self, a: &Poly) -> Poly {
        if a.is_zero() || a.lead() == 1 {
            return *a;
        }
        self.scale(a, self.inv(a.lead()))
    }
    /// `(g, s, t)` with `s·a + t·b = g`, `g` monic.
    fn xgcd(&self, a: &Poly, b: &Poly) -> (Poly, Poly, Poly) {
        let (mut r0, mut r1) = (*a, *b);
        let (mut s0, mut s1) = (Poly::constant(1), Poly::ZERO);
        let (mut t0, mut t1) = (Poly::ZERO, Poly::constant(1));
        while !r1.is_zero() {
            let (q, r) = self.divrem(&r0, &r1);
            r0 = r1;
            r1 = r;
            let s = self.sub(&s0, &self.mul(&q, &s1));
            s0 = s1;
            s1 = s;
            let t = self.sub(&t0, &self.mul(&q, &t1));
            t0 = t1;
            t1 = t;
        }
        if r0.is_zero() || r0.lead() == 1 {
            return (r0, s0, t0);
        }
        let li = self.inv(r0.lead());
        (
            self.scale(&r0, li),
            self.scale(&s0, li),
            self.scale(&t0, li),
        )
    }
    fn eval(&self, a: &Poly, x: u64) -> u64 {
        let mut acc = 0;
        for i in (0..a.n).rev() {
            acc = (acc * x + a.c[i]) % self.p;
        }
        acc
    }
}

fn pow_mod(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = r * a % p;
        }
        a = a * a % p;
        e >>= 1;
    }
    r
}

/// A square root of `a` modulo the odd prime `p` (Tonelli–Shanks), uncounted
/// (instance set-up only).
fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return Some(0);
    }
    if pow_mod(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, p.div_ceil(4), p));
    }
    let (mut q, mut s) = (p - 1, 0u32);
    while q % 2 == 0 {
        q /= 2;
        s += 1;
    }
    let mut z = 2;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let (mut m, mut c, mut t, mut r) = (
        s,
        pow_mod(z, q, p),
        pow_mod(a, q, p),
        pow_mod(a, q.div_ceil(2), p),
    );
    while t != 1 {
        let mut i = 0;
        let mut tt = t;
        while tt != 1 {
            tt = tt * tt % p;
            i += 1;
        }
        let b = pow_mod(c, 1 << (m - i - 1), p);
        m = i;
        c = b * b % p;
        t = t * c % p;
        r = r * b % p;
    }
    Some(r)
}

// ── the Jacobian ────────────────────────────────────────────────────────

/// A reduced Mumford divisor `(u, v)`, `u` monic of degree `deg ≤ g` (its
/// non-leading coefficients stored), `deg v < deg u`; unused slots are zero.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default)]
pub struct JDiv {
    pub deg: u8,
    pub u: [u32; MAX_GENUS],
    pub v: [u32; MAX_GENUS],
}

impl JDiv {
    pub const IDENTITY: JDiv = JDiv {
        deg: 0,
        u: [0; MAX_GENUS],
        v: [0; MAX_GENUS],
    };
    pub fn is_identity(&self) -> bool {
        self.deg == 0
    }
}

/// `y² = f(x)` of genus `g ≤ 5` over `F_p`, `deg f = 2g + 1`, `f`
/// squarefree, with Cantor's arithmetic and a tally of its field work.
#[derive(Clone, Debug)]
pub struct JCurve {
    k: Fk,
    genus: u8,
    f: Poly,
}

impl JCurve {
    pub fn new(p: u64, genus: u32, f: &[u64]) -> Result<JCurve, String> {
        if !(3..(1 << 31)).contains(&p) || !is_prime_u64(p) {
            return Err(format!("p must be an odd prime below 2^31, not {p}"));
        }
        if !(1..=MAX_GENUS as u32).contains(&genus) {
            return Err(format!("genus must be 1 to {MAX_GENUS}, not {genus}"));
        }
        if ((p as f64).sqrt() + 1.0).powi(2 * genus as i32) >= 9.0e18 {
            return Err(format!("#J does not fit 63 bits at p = {p}, g = {genus}"));
        }
        if f.iter().any(|&c| c >= p) {
            return Err("coefficient not reduced".into());
        }
        if f.len() != 2 * genus as usize + 2 || f[f.len() - 1] == 0 {
            return Err(format!("deg f must be 2g + 1 = {}", 2 * genus + 1));
        }
        let k = Fk {
            p,
            mul: Cell::new(0),
            inv: Cell::new(0),
        };
        let fp = Poly::from_slice(f);
        let mut d = Poly::ZERO;
        for i in 1..fp.n {
            d.c[i - 1] = fp.c[i] * (i as u64 % p) % p;
        }
        d.n = fp.n - 1;
        d.trim();
        if d.is_zero() || k.xgcd(&fp, &d).0.n != 1 {
            return Err("f is not squarefree".into());
        }
        k.mul.set(0);
        k.inv.set(0);
        Ok(JCurve {
            k,
            genus: genus as u8,
            f: fp,
        })
    }

    pub fn p(&self) -> u64 {
        self.k.p
    }
    pub fn genus(&self) -> u32 {
        u32::from(self.genus)
    }
    pub fn f_coeffs(&self) -> Vec<u64> {
        self.f.c[..self.f.n].to_vec()
    }
    /// `F_p` multiplications spent in the group law since construction.
    pub fn fmul(&self) -> u64 {
        self.k.mul.get()
    }
    /// `F_p` inversions spent in the group law since construction.
    pub fn finv(&self) -> u64 {
        self.k.inv.get()
    }

    fn polys(&self, d: &JDiv) -> (Poly, Poly) {
        let n = d.deg as usize;
        let mut u = Poly::ZERO;
        let mut v = Poly::ZERO;
        for i in 0..n {
            u.c[i] = u64::from(d.u[i]);
            v.c[i] = u64::from(d.v[i]);
        }
        u.c[n] = 1;
        u.n = n + 1;
        v.n = n;
        v.trim();
        (u, v)
    }

    fn pack(&self, u: &Poly, v: &Poly) -> JDiv {
        debug_assert!(u.lead() == 1 && u.deg() <= self.genus as usize);
        debug_assert!(v.is_zero() || v.deg() < u.deg());
        let mut d = JDiv {
            deg: u.deg() as u8,
            ..JDiv::IDENTITY
        };
        for i in 0..u.deg() {
            d.u[i] = u.c[i] as u32;
        }
        for i in 0..v.n {
            d.v[i] = v.c[i] as u32;
        }
        d
    }

    /// `u`, lowest degree first, with its leading 1.
    pub fn u_coeffs(&self, d: &JDiv) -> Vec<u64> {
        let mut out: Vec<u64> = d.u[..d.deg as usize]
            .iter()
            .map(|&c| u64::from(c))
            .collect();
        out.push(1);
        out
    }
    /// `v`, lowest degree first, `deg` entries.
    pub fn v_coeffs(&self, d: &JDiv) -> Vec<u64> {
        d.v[..d.deg as usize]
            .iter()
            .map(|&c| u64::from(c))
            .collect()
    }

    /// `D` is a reduced divisor on this curve.
    pub fn is_valid(&self, d: &JDiv) -> bool {
        let n = d.deg as usize;
        if n > self.genus as usize {
            return false;
        }
        let p = self.k.p;
        if d.u.iter().chain(d.v.iter()).any(|&c| u64::from(c) >= p) {
            return false;
        }
        if d.u[n..].iter().chain(d.v[n..].iter()).any(|&c| c != 0) {
            return false;
        }
        let (u, v) = self.polys(d);
        let t = self.k.sub(&self.f, &self.k.mul(&v, &v));
        self.k.rem(&t, &u).is_zero()
    }

    /// `[P] − [∞]` for an affine point.
    pub fn point(&self, x: u64, y: u64) -> Option<JDiv> {
        let p = self.k.p;
        if x >= p || y >= p || y * y % p != self.k.eval(&self.f, x) {
            return None;
        }
        let mut d = JDiv {
            deg: 1,
            ..JDiv::IDENTITY
        };
        d.u[0] = ((p - x) % p) as u32;
        d.v[0] = y as u32;
        Some(d)
    }

    /// The sum of `g` random affine points, from a SplitMix64 stream.
    pub fn random_divisor(&self, state: &mut u64) -> JDiv {
        let p = self.k.p;
        let mut d = JDiv::IDENTITY;
        let mut placed = 0;
        while placed < self.genus {
            *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let h = mix64(*state);
            let x = h % p;
            let Some(s) = sqrt_mod(self.k.eval(&self.f, x), p) else {
                continue;
            };
            let y = if (h >> 63) & 1 == 1 { (p - s) % p } else { s };
            let pt = self.point(x, y).expect("a lifted point lies on the curve");
            d = self.cantor(d, pt);
            placed += 1;
        }
        d
    }

    /// Cantor's composition and reduction.
    pub fn cantor(&self, a: JDiv, b: JDiv) -> JDiv {
        if a.is_identity() {
            return b;
        }
        if b.is_identity() {
            return a;
        }
        let k = &self.k;
        let (u1, v1) = self.polys(&a);
        let (u2, v2) = self.polys(&b);
        let (d1, e1, e2) = k.xgcd(&u1, &u2);
        let (u, v) = if d1.n == 1 {
            let u = k.mul(&u1, &u2);
            let t = k.mul(&k.mul(&e1, &u1), &k.sub(&v2, &v1));
            (u, k.rem(&k.add(&v1, &t), &u))
        } else {
            let (d, c1, c2) = k.xgcd(&d1, &k.add(&v1, &v2));
            let s1 = k.mul(&c1, &e1);
            let s2 = k.mul(&c1, &e2);
            let (u, ur) = k.divrem(&k.mul(&u1, &u2), &k.mul(&d, &d));
            debug_assert!(ur.is_zero(), "u₁u₂/d² is exact");
            // (s₁u₁v₂ + s₂u₂v₁ + c₂(v₁v₂ + f)) / d; degree at most 4g − 3.
            let t1 = k.mul(&k.mul(&s1, &u1), &v2);
            let t2 = k.mul(&k.mul(&s2, &u2), &v1);
            let t3 = k.mul(&c2, &k.add(&k.mul(&v1, &v2), &self.f));
            let (vq, vr) = k.divrem(&k.add(&k.add(&t1, &t2), &t3), &d);
            debug_assert!(vr.is_zero(), "the v numerator divides by d");
            (u, k.rem(&vq, &u))
        };
        self.reduce(u, v)
    }

    fn reduce(&self, mut u: Poly, mut v: Poly) -> JDiv {
        let k = &self.k;
        let g = self.genus as usize;
        while u.deg() > g {
            let t = k.sub(&self.f, &k.mul(&v, &v));
            let (q, r) = k.divrem(&t, &u);
            debug_assert!(r.is_zero(), "(f − v²)/u is exact");
            let un = k.monic(&q);
            v = k.rem(&k.neg(&v), &un);
            u = un;
        }
        let u = k.monic(&u);
        self.pack(&u, &v)
    }

    pub fn negate(&self, d: JDiv) -> JDiv {
        let p = self.k.p;
        let mut n = d;
        for i in 0..d.deg as usize {
            n.v[i] = ((p - u64::from(d.v[i])) % p) as u32;
        }
        n
    }

    /// `[k]D`, left-to-right.
    pub fn mul_ltr(&self, d: JDiv, k: u64) -> JDiv {
        let mut acc = JDiv::IDENTITY;
        for i in (0..64 - k.leading_zeros()).rev() {
            acc = self.cantor(acc, acc);
            if (k >> i) & 1 == 1 {
                acc = self.cantor(acc, d);
            }
        }
        acc
    }

    /// `[k]D`, right-to-left: the independent path of the certificates.
    pub fn mul_rtl(&self, d: JDiv, mut k: u64) -> JDiv {
        let mut acc = JDiv::IDENTITY;
        let mut base = d;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.cantor(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.cantor(base, base);
            }
        }
        acc
    }

    /// A 64-bit fingerprint of the divisor (not an injection).
    pub fn key_of(&self, d: &JDiv) -> u64 {
        let mut h = 0x243F_6A88_85A3_08D3u64 ^ u64::from(d.deg);
        for i in 0..d.deg as usize {
            h = mix64(h ^ (u64::from(d.u[i]) << 32 | u64::from(d.v[i])));
        }
        h
    }

    // ── point counts and the group order ────────────────────────────

    /// `#C(F_{p^k})` with the point at infinity, `k ∈ {1, 2}`, by enumeration.
    pub fn count_points(&self, k: u32) -> u64 {
        assert!((1..=2).contains(&k));
        let p = self.k.p;
        let mut sq = vec![false; p as usize];
        for y in 1..p {
            sq[(y * y % p) as usize] = true;
        }
        if k == 1 {
            let mut n = 1u64;
            for x in 0..p {
                let y2 = self.k.eval(&self.f, x);
                n += if y2 == 0 {
                    1
                } else if sq[y2 as usize] {
                    2
                } else {
                    0
                };
            }
            return n;
        }
        let nu = (2..p).find(|&a| !sq[a as usize]).expect("a non-residue");
        let f = &self.f;
        assert!(p < (1 << 31), "count_points(2) wants p < 2^31");
        // Horner over F_p[√ν] with one Barrett reduction per coordinate and
        // step (the reference is `count_points2_reference` in the tests).
        let m = u64::MAX / p;
        let red = |x: u64| -> u64 {
            let q = ((u128::from(x) * u128::from(m)) >> 64) as u64;
            let r = x - q * p;
            if r >= p {
                r - p
            } else {
                r
            }
        };
        let nub: Vec<u64> = (0..=(p - 1) / 2).map(|b| nu * b % p).collect();
        let mut n = 1u64;
        for a in 0..p {
            for b in 0..=(p - 1) / 2 {
                let (mut ra, mut rb) = (0u64, 0u64);
                let nb_ = nub[b as usize];
                for i in (0..f.n).rev() {
                    let na = red(ra * a + rb * nb_ + f.c[i]);
                    let nb = red(ra * b + rb * a);
                    ra = na;
                    rb = nb;
                }
                let w = if b == 0 { 1 } else { 2 };
                if ra == 0 && rb == 0 {
                    n += w;
                } else {
                    let norm = red(ra * ra + p * p - nu * red(rb * rb));
                    if sq[norm as usize] {
                        n += 2 * w;
                    }
                }
            }
        }
        n
    }

    /// `#J(F_p)` by the enumeration route: [`OrderMethod::Enumerate`].
    pub fn jacobian_order(&self, seed: u64) -> Result<u64, String> {
        self.jacobian_order_with(OrderMethod::Enumerate, seed)
    }

    /// `#J(F_p)`: the first `known` coefficients of `L(T)` from point counts
    /// (`known = min(g − 1, 2)` for `Enumerate` and `Bsgs2`, `min(g − 1, 1)`
    /// for `Bsgs1`), then baby-step giant-step over the window the Weil
    /// bounds leave for the remaining ones; every candidate is checked on 32
    /// random divisors and exactly one must survive.
    pub fn jacobian_order_with(&self, method: OrderMethod, seed: u64) -> Result<u64, String> {
        let g = self.genus as usize;
        let p = i128::from(self.k.p);
        let known = known_coefficients(g, method);
        let s: Vec<i128> = (1..=known as u32)
            .map(|k| self.count_points(k) as i128 - p.pow(k) - 1)
            .collect();
        let mut c = vec![0i128; known + 1];
        c[0] = 1;
        for k in 1..=known {
            let num: i128 = (1..=k).map(|i| s[i - 1] * c[k - i]).sum();
            if num % k as i128 != 0 {
                return Err("Newton integrality".into());
            }
            c[k] = num / k as i128;
        }
        let coef = |i: usize| -> i128 {
            if i < g {
                1 + p.pow((g - i) as u32)
            } else {
                1
            }
        };
        let base: i128 = (0..=known).map(|i| c[i] * coef(i)).sum();
        let (bound, lo, hi) = weil_window(self.k.p, g, known);
        let from = (base - bound).max(lo).max(1);
        let to = (base + bound).min(hi);
        if to < from {
            return Err("empty window".into());
        }
        let width = (to - from) as u64;
        let m = (((width + 1) as f64).sqrt().ceil() as u64).max(1);
        if m > MAX_BSGS_TABLE {
            return Err(format!(
                "order window too wide for baby-step giant-step (m = {m})"
            ));
        }
        let mut st = seed ^ 0xA5A5_5A5A;
        let mut cands = Vec::new();
        let mut complete = false;
        for _ in 0..8 {
            let d0 = self.random_divisor(&mut st);
            // Baby steps j·D0, j = 0..=m.  They are pairwise distinct exactly
            // when ord(D0) > m, and only then does the giant-step scan below
            // find every n in the window with n·D0 = 0.  A probe of smaller
            // order is discarded.
            let mut baby: HashMap<u64, u32> = HashMap::with_capacity(m as usize + 1);
            let mut cur = JDiv::IDENTITY;
            let mut small = false;
            for j in 0..=m {
                if j > 0 && cur.is_identity() {
                    small = true;
                    break;
                }
                if baby.insert(self.key_of(&cur), j as u32).is_some() {
                    small = true; // a fingerprint collision: treat alike
                    break;
                }
                cur = self.cantor(cur, d0);
            }
            if small {
                continue;
            }
            let w = self.negate(self.mul_ltr(d0, from as u64));
            let nmd0 = self.negate(self.mul_ltr(d0, m));
            let mut q = w;
            for i in 0..=(width / m + 1) {
                if let Some(&j) = baby.get(&self.key_of(&q)) {
                    let sidx = i * m + u64::from(j);
                    if sidx <= width {
                        let n = from as u64 + sidx;
                        if self.mul_ltr(d0, n).is_identity() {
                            cands.push(n);
                        }
                    }
                }
                q = self.cantor(q, nmd0);
            }
            complete = true;
            break;
        }
        if !complete {
            return Err("no candidate: every probe divisor had small order".into());
        }
        cands.sort_unstable();
        cands.dedup();
        let tests: Vec<JDiv> = (0..32).map(|_| self.random_divisor(&mut st)).collect();
        let surv: Vec<u64> = cands
            .into_iter()
            .filter(|&n| tests.iter().all(|t| self.mul_ltr(*t, n).is_identity()))
            .collect();
        match surv.as_slice() {
            [one] => Ok(*one),
            [] => Err("no candidate".into()),
            many => Err(format!("ambiguous: {} candidates", many.len())),
        }
    }
}

/// How `#J(F_p)` is obtained: which point counts are enumerated before the
/// baby-step giant-step over the window the Weil bounds leave.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OrderMethod {
    /// `N_1`, and `N_2` for `g ≥ 3` (O(p²) enumeration over `F_{p²}`).
    Enumerate,
    /// `N_1` only; the window covers every remaining coefficient.
    Bsgs1,
    /// `N_1` and `N_2` (the `Enumerate` window; the same counts).
    Bsgs2,
}

impl OrderMethod {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s {
            "enumerate" => Ok(Self::Enumerate),
            "bsgs1" => Ok(Self::Bsgs1),
            "bsgs2" => Ok(Self::Bsgs2),
            _ => Err(format!(
                "--order-method wants enumerate, bsgs1 or bsgs2, not {s}"
            )),
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Self::Enumerate => "enumerate",
            Self::Bsgs1 => "bsgs1",
            Self::Bsgs2 => "bsgs2",
        }
    }
}

/// The most baby steps held in the table (`2^26` entries).
pub const MAX_BSGS_TABLE: u64 = 1 << 26;

fn known_coefficients(g: usize, method: OrderMethod) -> usize {
    let enumerated = match g {
        1 => 0,
        2 => 1,
        _ => 2,
    };
    match method {
        OrderMethod::Enumerate | OrderMethod::Bsgs2 => enumerated,
        OrderMethod::Bsgs1 => enumerated.min(1),
    }
}

/// `(bound, lo, hi)`: the half-width the Weil bounds leave for `#J` once the
/// first `known` coefficients are fixed, and the absolute range of `#J`.
fn weil_window(p: u64, g: usize, known: usize) -> (i128, i128, i128) {
    let p = i128::from(p);
    let coef = |i: usize| -> i128 {
        if i < g {
            1 + p.pow((g - i) as u32)
        } else {
            1
        }
    };
    let mut bound = 1i128;
    for i in known + 1..=g {
        let binom = (0..i as i128).fold(1i128, |acc, j| acc * (2 * g as i128 - j) / (j + 1));
        let w = (binom as f64 * (p as f64).powf(i as f64 / 2.0)).ceil() as i128 + 1;
        bound += w * coef(i);
    }
    let sp = (p as f64).sqrt();
    let lo = ((sp - 1.0).powi(2 * g as i32) * (1.0 - 1e-9))
        .floor()
        .max(1.0) as i128;
    let hi = ((sp + 1.0).powi(2 * g as i32) * (1.0 + 1e-9)).ceil() as i128;
    (bound, lo, hi)
}

/// The baby-step table size `m` of the widest window (centre ignored, Weil
/// range not binding) for `(p, g, method)`: the memory bound of the route.
pub fn bsgs_table_size(p: u64, g: usize, method: OrderMethod) -> u64 {
    let (bound, lo, hi) = weil_window(p, g, known_coefficients(g, method));
    let width = (2 * bound).min(hi - lo) as f64;
    (width + 1.0).sqrt().ceil() as u64
}

impl CountedGroup for JCurve {
    type Elt = JDiv;
    fn identity(&self) -> JDiv {
        JDiv::IDENTITY
    }
    fn is_identity(&self, d: &JDiv) -> bool {
        d.is_identity()
    }
    fn add(&self, ops: &mut GroupOps, a: JDiv, b: JDiv) -> JDiv {
        if a == b {
            ops.doubles += 1;
        } else {
            ops.adds += 1;
        }
        self.cantor(a, b)
    }
    fn double(&self, ops: &mut GroupOps, a: JDiv) -> JDiv {
        ops.doubles += 1;
        self.cantor(a, a)
    }
    fn neg(&self, a: JDiv) -> JDiv {
        self.negate(a)
    }
    fn key(&self, d: &JDiv) -> u64 {
        self.key_of(d)
    }
}

// ── the group law in use ────────────────────────────────────────────────

/// Which group law the rho walk and the index-calculus relation walk use.
///
/// [`GroupLaw::Cantor`] is the frozen instrument, count for count, and the
/// default: no other law is ever reached unless a caller names it.
///
/// Every other value names **one** law explicitly, except [`GroupLaw::Auto`],
/// which is itself an explicit request for "the faster of the two at this
/// genus".
///
/// | value | law | genera it covers | measured factor over Cantor |
/// |:--|:--|:--|:--|
/// | `cantor` | [`JCurve::cantor`] | every genus | 1 (the reference) |
/// | `fast` | [`FastJ`] | 3 and 4 only | 2.31x at g = 4, 2.51x at g = 3 |
/// | `nagao` | [`NagaoJ`] | every genus `JCurve` accepts | 2.10x at g = 4, 2.30x at g = 3; 1.06x-1.87x at g = 6-10 |
/// | `auto` | `FastJ` at genus 3 and 4, `NagaoJ` at every other genus | every genus | the better of the two, per genus |
///
/// The factors are `research/rho_audit_row8_20261231` §5 and §11
/// [pcc:unverified]; the genus 6-10 ones were taken on a worktree that raised
/// [`MAX_GENUS`] to 16, which this crate does not.  The genus 6-10 span is
/// that study's §11 table read over **all** of its g = 6-10 cells (1.060 at
/// g10 p11 to 1.866 at g6 p211) and its §13 summary, "1.06x-1.87x".  The
/// narrower "1.28x-1.87x" that circulated while this law was being promoted
/// is the span over the *at-risk* cells of audit row 8 only (§5: 1.283 at
/// g8 p17 up to 1.866), which drops g7 p17, g8 p11 and g10 p11-p13; it is
/// not the law's measured range and is not used here.
///
/// **Why `auto` is a value and not a default.**  `FastJ`'s hand-written
/// explicit formulas beat the genus-generic law at the two genera where both
/// exist (2.51x against 2.30x at genus 3, 2.31x against 2.10x at genus 4), so
/// routing everything through `NagaoJ` would make genus 3 and 4 *slower* than
/// `fast` already makes them.  `auto` never does that.  `nagao` deliberately
/// may — it is the value that says "this law, at this genus, whatever it
/// costs", which is what a measurement of the law itself needs — and that is
/// why it is its own value rather than something `fast` silently becomes.
///
/// Whichever law runs, its results are identical to [`JCurve::cantor`]'s by
/// construction: degenerate inputs fall back to `cantor` and are tallied
/// separately.  Only the field-work tally changes, never the walk, its steps
/// or its answer — which is what the identity controls of
/// `research/rho_audit_rerun_B_20261229` and of
/// `research/rho_audit_row8_20261231` (control C1) check.  At a genus the
/// requested law does not support the request is a silent, recorded no-op:
/// the Cantor path runs and the result records `cantor`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum GroupLaw {
    #[default]
    Cantor,
    Fast,
    Nagao,
    Auto,
}

impl GroupLaw {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s {
            "cantor" => Ok(GroupLaw::Cantor),
            "fast" => Ok(GroupLaw::Fast),
            "nagao" => Ok(GroupLaw::Nagao),
            "auto" => Ok(GroupLaw::Auto),
            _ => Err(format!(
                "--group-law wants cantor, fast, nagao or auto, not {s}"
            )),
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            GroupLaw::Cantor => "cantor",
            GroupLaw::Fast => "fast",
            GroupLaw::Nagao => "nagao",
            GroupLaw::Auto => "auto",
        }
    }
    /// The law to run on this curve, or `None` to keep the Cantor path (so an
    /// unsupported genus is a silent, recorded no-op rather than an error).
    ///
    /// `Auto` prefers [`FastJ`] wherever `FastJ` is written and falls back to
    /// [`NagaoJ`] elsewhere, so it is never slower than `Fast` at genus 3 or 4.
    pub fn law_for(self, curve: &JCurve) -> Option<LawJ> {
        let (p, g, f) = (curve.p(), curve.genus(), curve.f_coeffs());
        match self {
            GroupLaw::Cantor => None,
            GroupLaw::Fast => FastJ::new(p, g, &f).ok().map(LawJ::Fast),
            GroupLaw::Nagao => NagaoJ::new(p, g, &f).ok().map(LawJ::Nagao),
            GroupLaw::Auto => {
                if FastJ::supports_genus(g) {
                    if let Ok(fj) = FastJ::new(p, g, &f) {
                        return Some(LawJ::Fast(fj));
                    }
                }
                NagaoJ::new(p, g, &f).ok().map(LawJ::Nagao)
            }
        }
    }
}

/// The field work and per-path operation counts of a [`LawJ`], in the shape
/// [`FastTally`] and [`NagaoTally`] share.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct LawTally {
    pub fast_ops: u64,
    pub fast_mul: u64,
    pub fast_inv: u64,
    pub fallback_ops: u64,
    pub fallback_mul: u64,
    pub fallback_inv: u64,
    pub trivial_ops: u64,
    /// Reduction-loop iterations after the folded one; `NagaoJ` only, 0 for
    /// [`FastJ`], which has no such loop.
    pub reduce_iters: u64,
}

/// One of the faster group laws, chosen by a [`GroupLaw`].  Both return
/// [`JCurve::cantor`]'s result on every input.
pub enum LawJ {
    /// Genus 3 and 4, hand-written explicit formulas.
    Fast(FastJ),
    /// Every genus, Nagao-style polynomial remainder sequences.
    Nagao(NagaoJ),
}

impl LawJ {
    /// Which law this is, for the record — never `Cantor` or `Auto`.
    pub fn law(&self) -> GroupLaw {
        match self {
            LawJ::Fast(_) => GroupLaw::Fast,
            LawJ::Nagao(_) => GroupLaw::Nagao,
        }
    }
    pub fn curve(&self) -> &JCurve {
        match self {
            LawJ::Fast(f) => f.curve(),
            LawJ::Nagao(n) => n.curve(),
        }
    }
    pub fn add(&self, a: JDiv, b: JDiv) -> JDiv {
        match self {
            LawJ::Fast(f) => f.add(a, b),
            LawJ::Nagao(n) => n.add(a, b),
        }
    }
    pub fn tally(&self) -> LawTally {
        match self {
            LawJ::Fast(f) => {
                let t = f.tally();
                LawTally {
                    fast_ops: t.fast_ops,
                    fast_mul: t.fast_mul,
                    fast_inv: t.fast_inv,
                    fallback_ops: t.fallback_ops,
                    fallback_mul: t.fallback_mul,
                    fallback_inv: t.fallback_inv,
                    trivial_ops: t.trivial_ops,
                    reduce_iters: 0,
                }
            }
            LawJ::Nagao(n) => {
                let t = n.tally();
                LawTally {
                    fast_ops: t.fast_ops,
                    fast_mul: t.fast_mul,
                    fast_inv: t.fast_inv,
                    fallback_ops: t.fallback_ops,
                    fallback_mul: t.fallback_mul,
                    fallback_inv: t.fallback_inv,
                    trivial_ops: t.trivial_ops,
                    reduce_iters: t.reduce_iters,
                }
            }
        }
    }
    pub fn reset_tally(&self) {
        match self {
            LawJ::Fast(f) => f.reset_tally(),
            LawJ::Nagao(n) => n.reset_tally(),
        }
    }
}

/// `F_p` multiplications and inversions a [`FastJ`] has executed, the fast
/// path and the Cantor fallback together (counts tallied as executed).
pub fn fast_field_work(fj: &FastJ) -> (u64, u64) {
    let t = fj.tally();
    (t.fast_mul + t.fallback_mul, t.fast_inv + t.fallback_inv)
}

/// [`fast_field_work`] for whichever law a [`GroupLaw`] selected.
pub fn law_field_work(law: &LawJ) -> (u64, u64) {
    let t = law.tally();
    (t.fast_mul + t.fallback_mul, t.fast_inv + t.fallback_inv)
}

impl CountedGroup for FastJ {
    type Elt = JDiv;
    fn identity(&self) -> JDiv {
        JDiv::IDENTITY
    }
    fn is_identity(&self, d: &JDiv) -> bool {
        d.is_identity()
    }
    fn add(&self, ops: &mut GroupOps, a: JDiv, b: JDiv) -> JDiv {
        if a == b {
            ops.doubles += 1;
        } else {
            ops.adds += 1;
        }
        FastJ::add(self, a, b)
    }
    fn double(&self, ops: &mut GroupOps, a: JDiv) -> JDiv {
        ops.doubles += 1;
        FastJ::add(self, a, a)
    }
    fn neg(&self, a: JDiv) -> JDiv {
        self.curve().negate(a)
    }
    fn key(&self, d: &JDiv) -> u64 {
        self.curve().key_of(d)
    }
}

impl CountedGroup for NagaoJ {
    type Elt = JDiv;
    fn identity(&self) -> JDiv {
        JDiv::IDENTITY
    }
    fn is_identity(&self, d: &JDiv) -> bool {
        d.is_identity()
    }
    fn add(&self, ops: &mut GroupOps, a: JDiv, b: JDiv) -> JDiv {
        if a == b {
            ops.doubles += 1;
        } else {
            ops.adds += 1;
        }
        NagaoJ::add(self, a, b)
    }
    fn double(&self, ops: &mut GroupOps, a: JDiv) -> JDiv {
        ops.doubles += 1;
        NagaoJ::add(self, a, a)
    }
    fn neg(&self, a: JDiv) -> JDiv {
        self.curve().negate(a)
    }
    fn key(&self, d: &JDiv) -> u64 {
        self.curve().key_of(d)
    }
}

impl CountedGroup for LawJ {
    type Elt = JDiv;
    fn identity(&self) -> JDiv {
        JDiv::IDENTITY
    }
    fn is_identity(&self, d: &JDiv) -> bool {
        d.is_identity()
    }
    fn add(&self, ops: &mut GroupOps, a: JDiv, b: JDiv) -> JDiv {
        match self {
            LawJ::Fast(f) => CountedGroup::add(f, ops, a, b),
            LawJ::Nagao(n) => CountedGroup::add(n, ops, a, b),
        }
    }
    fn double(&self, ops: &mut GroupOps, a: JDiv) -> JDiv {
        match self {
            LawJ::Fast(f) => CountedGroup::double(f, ops, a),
            LawJ::Nagao(n) => CountedGroup::double(n, ops, a),
        }
    }
    fn neg(&self, a: JDiv) -> JDiv {
        self.curve().negate(a)
    }
    fn key(&self, d: &JDiv) -> u64 {
        self.curve().key_of(d)
    }
}

// ── instances ───────────────────────────────────────────────────────────

/// A Jacobian with `#J = h·r`, `r` prime, a generator `G` of the order-`r`
/// subgroup and a target `T = [t]G`.
#[derive(Clone, Debug)]
pub struct Instance {
    pub curve: JCurve,
    pub p: u64,
    pub genus: u32,
    pub order: u64,
    pub h: u64,
    pub r: u64,
    pub g: JDiv,
    pub t_secret: u64,
    pub target: JDiv,
}

/// Rabin's irreducibility test for a monic `f` over `F_p` (coefficients lowest
/// degree first, `f.len() - 1 = n ≥ 1`): `f` is irreducible iff
/// `x^(p^n) ≡ x (mod f)` and `gcd(x^(p^(n/q)) − x, f) = 1` for every prime `q | n`.
///
/// Used to skip seeds in a prime-order search: for `y² = f(x)` with `deg f`
/// odd, `#J(F_p)[2] = 2^(m−1)` where `m` is the number of irreducible factors
/// of `f` over `F_p`, so a reducible `f` gives an even `#J` and cannot pass
/// `--max-h 1`.  Not counted (search bookkeeping, not part of any measured arm).
pub fn f_irreducible(p: u64, f: &[u64]) -> bool {
    let n = f.len() - 1;
    if n <= 1 {
        return n == 1;
    }
    let mut nat = Nat::default();
    let mulmod = |a: &[u64], b: &[u64], nat: &mut Nat| -> Vec<u64> {
        let mut c = vec![0u64; a.len() + b.len()];
        for (i, &x) in a.iter().enumerate() {
            if x == 0 {
                continue;
            }
            for (j, &y) in b.iter().enumerate() {
                c[i + j] = (c[i + j] + x * y % p) % p;
            }
        }
        vrem(p, &c, f, nat)
    };
    let powp = |a: &[u64], nat: &mut Nat| -> Vec<u64> {
        // a^p mod f by square-and-multiply
        let mut res = vec![1u64];
        let mut base = a.to_vec();
        let mut e = p;
        while e > 0 {
            if e & 1 == 1 {
                res = mulmod(&res, &base, nat);
            }
            base = mulmod(&base, &base, nat);
            e >>= 1;
        }
        res
    };
    let x = vec![0u64, 1];
    let minus_x = |a: &[u64]| -> Vec<u64> {
        let mut d = a.to_vec();
        if d.len() < 2 {
            d.resize(2, 0);
        }
        d[1] = (d[1] + p - 1) % p;
        vtrim(&mut d);
        d
    };
    let primes: Vec<usize> = (2..=n)
        .filter(|&q| n.is_multiple_of(q) && (2..q).all(|d| !q.is_multiple_of(d)))
        .collect();
    // frob[k] = x^(p^k) mod f, k = 0..=n
    let mut frob = vec![x.clone()];
    for k in 1..=n {
        let next = powp(&frob[k - 1], &mut nat);
        frob.push(next);
    }
    let fx = minus_x(&frob[n]);
    if !fx.is_empty() {
        return false;
    }
    for q in primes {
        let d = minus_x(&frob[n / q]);
        if d.is_empty() {
            return false;
        }
        let g = vgcd_monic(p, f, &d, &mut nat);
        if g.len() > 1 {
            return false;
        }
    }
    true
}

/// A random monic `f` of degree `2g + 1` from `(curve_seed, p, g)`.
pub fn random_f(p: u64, genus: u32, curve_seed: u64) -> Vec<u64> {
    let mut st = curve_seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ p ^ (u64::from(genus) << 48);
    let mut f = Vec::with_capacity(2 * genus as usize + 2);
    for _ in 0..2 * genus + 1 {
        st = st.wrapping_add(0x9E37_79B9_7F4A_7C15);
        f.push(mix64(st) % p);
    }
    f.push(1);
    f
}

/// Why a curve seed was not admitted, or the instance.
pub fn make_instance(
    p: u64,
    genus: u32,
    curve_seed: u64,
    target_seed: u64,
    max_h: u64,
) -> Result<Instance, String> {
    make_instance_with(
        p,
        genus,
        curve_seed,
        target_seed,
        max_h,
        OrderMethod::Enumerate,
    )
}

/// [`make_instance`] with the group order found by `method`.
pub fn make_instance_with(
    p: u64,
    genus: u32,
    curve_seed: u64,
    target_seed: u64,
    max_h: u64,
    method: OrderMethod,
) -> Result<Instance, String> {
    let curve = JCurve::new(p, genus, &random_f(p, genus, curve_seed))?;
    let order = curve.jacobian_order_with(method, curve_seed)?;
    let (h, r) = split_order(order, max_h).ok_or_else(|| format!("#J = {order} is not h*r"))?;
    instance_from(curve, order, h, r, target_seed)
}

pub fn instance_from(
    curve: JCurve,
    order: u64,
    h: u64,
    r: u64,
    target_seed: u64,
) -> Result<Instance, String> {
    let mut st = target_seed ^ 0x1234_5678_9ABC_DEF0;
    let mut g = JDiv::IDENTITY;
    for _ in 0..64 {
        let d = curve.random_divisor(&mut st);
        let cand = curve.mul_ltr(d, h);
        if !cand.is_identity() && curve.mul_ltr(cand, r).is_identity() {
            g = cand;
            break;
        }
    }
    if g.is_identity() {
        return Err("no generator of order r".into());
    }
    st = mix64(st);
    let t_secret = 1 + mix64(st) % (r - 1);
    let target = curve.mul_rtl(g, t_secret);
    Ok(Instance {
        p: curve.p(),
        genus: curve.genus(),
        curve,
        order,
        h,
        r,
        g,
        t_secret,
        target,
    })
}

// ── counted arithmetic of the relation phase ────────────────────────────

/// Residues modulo a monic `u` of degree `d ≤ 5`.
struct ModU {
    p: u64,
    d: usize,
    u: [u64; MAX_GENUS],
}

type Res = [u64; MAX_GENUS];

impl ModU {
    fn mul(&self, a: &Res, b: &Res, n: &mut Nat) -> Res {
        let (p, d) = (self.p, self.d);
        let mut t = [0u64; 2 * MAX_GENUS];
        for i in 0..d {
            for j in 0..d {
                t[i + j] = (t[i + j] + a[i] * b[j]) % p;
            }
        }
        n.mul += (d * d) as u64;
        n.add += (d * d) as u64;
        for k in (d..(2 * d).saturating_sub(1)).rev() {
            let c = t[k];
            for j in 0..d {
                t[k - d + j] = (t[k - d + j] + (p - self.u[j]) * c) % p;
            }
            n.mul += d as u64;
            n.add += d as u64;
        }
        let mut out = [0u64; MAX_GENUS];
        out[..d].copy_from_slice(&t[..d]);
        out
    }
    /// `a · (x + aa)`.
    fn mul_xpa(&self, a: &Res, aa: u64, n: &mut Nat) -> Res {
        let (p, d) = (self.p, self.d);
        let top = a[d - 1];
        let mut out = [0u64; MAX_GENUS];
        out[1..d].copy_from_slice(&a[..d - 1]);
        for j in 0..d {
            out[j] = (out[j] + (p - self.u[j]) * top + aa * a[j]) % p;
        }
        let work = if aa == 0 { d } else { 2 * d } as u64;
        n.mul += work;
        n.add += work;
        out
    }
    fn base(&self, aa: u64) -> Res {
        let mut b = [0u64; MAX_GENUS];
        if self.d == 1 {
            b[0] = (aa + self.p - self.u[0]) % self.p;
        } else {
            b[0] = aa;
            b[1] = 1;
        }
        b
    }
    /// `(x + aa)^e mod u`, `e ≥ 1`.
    fn pow_xpa(&self, aa: u64, e: u64, n: &mut Nat) -> Res {
        let mut res = self.base(aa);
        let bits = 64 - e.leading_zeros();
        for i in (0..bits - 1).rev() {
            res = self.mul(&res, &res, n);
            if (e >> i) & 1 == 1 {
                res = self.mul_xpa(&res, aa, n);
            }
        }
        res
    }
}

fn mod_u(p: u64, u: &[u64]) -> ModU {
    let d = u.len() - 1;
    let mut uu = [0u64; MAX_GENUS];
    uu[..d].copy_from_slice(&u[..d]);
    ModU { p, d, u: uu }
}

/// `u | x^p − x` for monic `u` of degree `1..=5`.
pub fn splits_completely(p: u64, u: &[u64], n: &mut Nat) -> bool {
    let ctx = mod_u(p, u);
    let xp = ctx.pow_xpa(0, p, n);
    xp[..ctx.d] == ctx.base(0)[..ctx.d]
}

fn vtrim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

fn cinv(p: u64, a: u64, n: &mut Nat) -> u64 {
    // Fermat inverse, counted as its multiplications.
    let e = p - 2;
    n.mul += u64::from(64 - e.leading_zeros()) + u64::from(e.count_ones()) - 2;
    pow_mod(a, e, p)
}

fn vrem(p: u64, a: &[u64], m: &[u64], n: &mut Nat) -> Vec<u64> {
    let mut r = a.to_vec();
    vtrim(&mut r);
    let dm = m.len() - 1;
    let lead = m[dm];
    let li = if lead == 1 { 1 } else { cinv(p, lead, n) };
    while r.len() > dm {
        let top = r.len() - 1;
        let mut c = r[top];
        if li != 1 {
            c = c * li % p;
            n.mul += 1;
        }
        for j in 0..dm {
            let t = c * m[j] % p;
            let x = r[top - dm + j];
            r[top - dm + j] = if x >= t { x - t } else { x + p - t };
        }
        n.mul += dm as u64;
        n.add += dm as u64;
        r.pop();
        vtrim(&mut r);
    }
    r
}

fn vgcd_monic(p: u64, a: &[u64], b: &[u64], n: &mut Nat) -> Vec<u64> {
    let (mut a, mut b) = (a.to_vec(), b.to_vec());
    vtrim(&mut a);
    vtrim(&mut b);
    while !b.is_empty() {
        let r = vrem(p, &a, &b, n);
        a = b;
        b = r;
    }
    if let Some(&lead) = a.last() {
        if lead != 1 {
            let il = cinv(p, lead, n);
            for c in a.iter_mut() {
                *c = *c * il % p;
            }
            n.mul += a.len() as u64;
        }
    }
    a
}

/// `a / m` for monic `m` dividing `a`.
fn vdiv_monic(p: u64, a: &[u64], m: &[u64], n: &mut Nat) -> Vec<u64> {
    let dm = m.len() - 1;
    let mut r = a.to_vec();
    let mut q = vec![0u64; a.len() - dm];
    for top in (dm..a.len()).rev() {
        let c = r[top];
        q[top - dm] = c;
        for j in 0..dm {
            let t = c * m[j] % p;
            let x = r[top - dm + j];
            r[top - dm + j] = if x >= t { x - t } else { x + p - t };
        }
        n.mul += dm as u64;
        n.add += dm as u64;
    }
    q
}

/// The roots of a monic `u` known to split completely (Cantor–Zassenhaus).
pub fn roots_of(p: u64, u: &[u64], rng: &mut StdRng, n: &mut Nat) -> Option<Vec<u64>> {
    let d = u.len() - 1;
    if d == 0 {
        return Some(Vec::new());
    }
    if d == 1 {
        return Some(vec![(p - u[0]) % p]);
    }
    for _ in 0..64 {
        let aa = rng.gen_range(0..p);
        let ctx = mod_u(p, u);
        let h = ctx.pow_xpa(aa, (p - 1) / 2, n);
        let mut hm1: Vec<u64> = h[..d].to_vec();
        hm1[0] = (hm1[0] + p - 1) % p;
        vtrim(&mut hm1);
        if hm1.is_empty() {
            continue;
        }
        let g = vgcd_monic(p, u, &hm1, n);
        let dg = g.len() - 1;
        if dg == 0 || dg == d {
            continue;
        }
        let q = vdiv_monic(p, u, &g, n);
        let mut out = roots_of(p, &g, rng, n)?;
        out.extend(roots_of(p, &q, rng, n)?);
        return Some(out);
    }
    None
}

/// `χ(disc u)` for monic `u` of degree `d ≥ 2`: `0` if `u` has a repeated
/// root, else `(−1)^{d−k}` with `k` the number of irreducible factors.
/// `chi[a]` is the quadratic character of `a`.  A pseudo-remainder chain on
/// `(u, u′)`: no inversion, the scalar factors enter through their characters.
pub fn disc_character(p: u64, u: &[u64], chi: &[i8], n: &mut Nat) -> i8 {
    let d = u.len() - 1;
    debug_assert!(d >= 2 && u[d] == 1);
    let mut a: Vec<u64> = u.to_vec();
    let mut b: Vec<u64> = (1..=d).map(|i| u[i] * (i as u64 % p) % p).collect();
    n.mul += d as u64;
    vtrim(&mut b);
    // disc(u) = (−1)^{d(d−1)/2} Res(u, u′)
    let mut sign: i8 = if (d * (d - 1) / 2) % 2 == 1 {
        chi[(p - 1) as usize]
    } else {
        1
    };
    loop {
        if b.is_empty() {
            return 0;
        }
        let m = a.len() - 1;
        let nn = b.len() - 1;
        if nn == 0 {
            return if m % 2 == 1 {
                sign * chi[b[0] as usize]
            } else {
                sign
            };
        }
        // pseudo-remainder: lc(b)^δ a = q b + r, δ = m − n + 1 steps.
        let lb = b[nn];
        let delta = m - nn + 1;
        let mut r = a.clone();
        for step in 0..delta {
            let top = m - step;
            let c = r[top];
            for x in r.iter_mut().take(top) {
                *x = *x * lb % p;
            }
            for j in 0..nn {
                let t = c * b[j] % p;
                let x = r[top - nn + j];
                r[top - nn + j] = if x >= t { x - t } else { x + p - t };
            }
            n.mul += (top + nn) as u64;
            n.add += nn as u64;
            r.truncate(top);
        }
        vtrim(&mut r);
        if r.is_empty() {
            return 0;
        }
        let dr = r.len() - 1;
        // Res(a, b) = (−1)^{mn} lc(b)^{m − dr − δn} Res(b, r)
        if (m + dr + delta * nn) % 2 == 1 {
            sign *= chi[lb as usize];
        }
        if (m * nn) % 2 == 1 {
            sign *= chi[(p - 1) as usize];
        }
        a = b;
        b = r;
    }
}

// ── the index-calculus arms ─────────────────────────────────────────────

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Arm {
    Full,
    DoubleLp,
}

impl Arm {
    pub fn name(self) -> &'static str {
        match self {
            Arm::Full => "A_full",
            Arm::DoubleLp => "C_double_lp",
        }
    }
    pub fn max_lp(self) -> usize {
        match self {
            Arm::Full => 0,
            Arm::DoubleLp => 2,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct IcParams {
    pub arm: Arm,
    /// Factor-base columns (ignored for [`Arm::Full`]).
    pub nb: usize,
    pub seed: u64,
    pub max_trials: u64,
    /// Walk steps between fresh random starts ([`RESTART`] in the frozen
    /// grid).  A walk in a group of order `r` meets itself after about
    /// `sqrt(pi r / 2)` steps and then repeats; [`restart_sqrt`] stays below.
    pub restart: u64,
    /// The discriminant-parity prefilter (module notes).
    pub prefilter: bool,
    /// Check every accepted relation by group arithmetic (tests only).
    pub verify_relations: bool,
    /// Structured Gaussian elimination between the peel and Wiedemann
    /// ([`SgeParams`]); `None` is the frozen instrument, count for count.
    pub sge: Option<SgeParams>,
}

/// Double-large-prime base size `ceil(c · p^{1 − 1/g})` (Gaudry, Thomé,
/// Thériault, Diem), capped at `p`.
pub fn fb_size_2lp(p: u64, genus: u32, c: f64) -> usize {
    let nb = (c * (p as f64).powf(1.0 - 1.0 / f64::from(genus))).ceil() as usize;
    nb.min(p as usize)
}

#[derive(Clone, Debug, Default)]
pub struct IcResult {
    pub arm: &'static str,
    pub prefilter: bool,
    pub p: u64,
    pub genus: u32,
    pub recovered: Option<u64>,
    pub certified: bool,
    pub exhausted: bool,
    pub group: GroupOps,
    pub setup_ops: u64,
    pub walk_ops: u64,
    pub verify_ops: u64,
    /// `F_p` multiplications and inversions inside the group operations.
    pub cantor_mul: u64,
    pub cantor_inv: u64,
    pub rel: Nat,
    pub la: Nat,
    pub la_graph: Nat,
    pub la_peel: Nat,
    pub la_wied: Nat,
    /// The merge stage ([`SgeParams`]); zero without it.  Included in `la`.
    pub la_sge: Nat,
    /// What the merge did to the core of the last attempt (zero without it).
    pub sge: SgeStats,
    pub fb_cols: usize,
    pub trials: u64,
    /// Trials of full degree that reached the smoothness decision.
    pub candidates: u64,
    /// Candidates the prefilter settled without the `x^p` test.
    pub prefilter_rejects: u64,
    pub splits: u64,
    pub relations: u64,
    pub rels_by_lp: [u64; 3],
    pub bad_relations: u64,
    pub cycles: i64,
    pub core_rows: usize,
    pub core_cols: usize,
    /// Relations held when the last attempt started (diagnostic).
    pub excess_rows_collected: usize,
    /// Rows and columns of the peeled core of the last attempt before the
    /// row selection of [`ExcessParams`] (equal to `core_rows`/`core_cols`
    /// without it), and the mean row weight before and after it.
    pub core_rows_pre: usize,
    pub core_cols_pre: usize,
    pub mean_weight_before: f64,
    pub mean_weight_after: f64,
    /// Rows handed to the merge stage (= `core_rows`).
    pub rows_kept: usize,
    /// Non-zeros of the core before and after the merge stage.
    pub core_nnz_before_sge: usize,
    pub core_nnz_after_sge: usize,
    /// The lightest-row selection ([`ExcessParams`]); zero without it.
    /// Included in `la`.
    pub la_sel: Nat,
    /// Attempts whose selection left too short a core and was undone.
    pub ex_fallback: u32,
    /// [`BoundedParams`]: relations held when the stopping rule first
    /// stopped, probes (attempts abandoned for a heavier core than the
    /// target; their graph, peel and selection work is in `la`), the realised
    /// excess of the solving attempt, and whether it ran above the target
    /// weight because the excess cap was reached.  Zero without it.
    pub bd_n0: u64,
    pub bd_probes: u32,
    pub bd_extra: f64,
    pub bd_capped: bool,
    pub attempts: u32,
    /// [`IcExt::coord_square`] solves that returned nothing and fell back.
    pub la_fallbacks: u32,
    /// Candidates the Ferrari test left undecided (baseline test run).
    pub ferrari_undecided: u64,
    pub wall_ns: u64,
    /// The group law the relation walk ran under (`GroupLaw::Cantor` by
    /// default, and whenever `FastJ` does not support the genus).
    pub group_law: GroupLaw,
    /// Relation-walk group operations on `FastJ`'s fast path.
    pub fast_ops: u64,
    /// Relation-walk group operations delegated to `JCurve::cantor`
    /// (degenerate inputs); their field work is inside `cantor_mul`.
    pub fallback_ops: u64,
}

impl IcResult {
    pub fn group_ops(&self) -> u64 {
        self.group.adds + self.group.doubles
    }
    pub fn native_mul(&self) -> u64 {
        self.rel.mul + self.la.mul
    }
}

/// Walk length between fresh random starts.
pub const RESTART: u64 = 4096;

/// The amendment rule: `min(4096, max(16, floor(sqrt(r) / 2)))`.
pub fn restart_sqrt(r: u64) -> u64 {
    (((r as f64).sqrt() / 2.0) as u64).clamp(16, RESTART)
}

/// Ferrari splitting test for a monic quartic `u = x⁴ + c₃x³ + c₂x² + c₁x + c₀`
/// whose discriminant is already known to be a non-zero square (the parity
/// prefilter passed).  For such a squarefree quartic Frobenius is the
/// identity, a (2,2) or a (3,1) permutation of the roots.
///
/// * The resolvent cubic `R(z) = z³ − c₂z² + (c₁c₃ − 4c₀)z − (c₁² + c₀c₃² − 4c₀c₂)`
///   has the roots `x₁x₂ + x₃x₄`, `x₁x₃ + x₂x₄`, `x₁x₄ + x₂x₃`; (3,1) permutes
///   them cyclically, the identity and (2,2) fix them.  `disc R = disc u`, so
///   the Cardano–Lucas cubic test decides (3,1) (not split) without any
///   polynomial exponentiation.
/// * Otherwise one root `θ` of `R` gives `b₁, b₂` (roots of `z² − θz + c₀`) and
///   `a₁ = (c₁ − c₃b₁)/(b₂ − b₁)`, `a₂ = c₃ − a₁` with
///   `u = (x² + a₁x + b₁)(x² + a₂x + b₂)` when the pairing is rational.  For
///   the identity every `θ` gives a square `θ² − 4c₀`; for (2,2) a non-square
///   proves "not split", and a square leaves the two quadratic discriminants
///   to decide.
///
/// Returns `Some(None)` (not split), `Some(Some(roots))` (split, the four
/// roots) or `None` (undecided: the caller runs the baseline test).  Every
/// native operation is counted in `n`.
pub(crate) fn ferrari_split(
    co: &CubicOracle,
    p: u64,
    u: &[u64],
    n: &mut Nat,
) -> Option<Option<Vec<u64>>> {
    if u.len() != 5 || u[4] != 1 {
        return None;
    }
    let (c0, c1, c2, c3) = (u[0], u[1], u[2], u[3]);
    let four_c0 = pm(p, 4, c0, n);
    let r2 = ps(p, 0, c2, n);
    let r1 = ps(p, pm(p, c1, c3, n), four_c0, n);
    let t = pa(
        p,
        pm(p, c1, c1, n),
        ps(p, pm(p, c0, pm(p, c3, c3, n), n), pm(p, four_c0, c2, n), n),
        n,
    );
    let r0 = ps(p, 0, t, n);
    let res: Vec<u64> = vec![r0, r1, r2, 1];
    let (splits, info) = co.split_cubic(&res, n)?;
    if !splits {
        return Some(None); // (3,1)
    }
    let roots = match info {
        Some((tt, pp)) => co.cubic_roots(&res, tt, pp, n),
        None => None,
    }
    .or_else(|| co.split_cubic_roots_det(&res, n))?;
    let theta = roots[0];
    let d = ps(p, pm(p, theta, theta, n), four_c0, n);
    if d == 0 {
        return None;
    }
    if ppow(p, d, (p - 1) / 2, n) != 1 {
        return Some(None); // (2,2): this pairing is not rational
    }
    let s = co.sqrt(d, n);
    let inv2 = p.div_ceil(2);
    let b1 = pm(p, pa(p, theta, s, n), inv2, n);
    let b2 = pm(p, ps(p, theta, s, n), inv2, n);
    if b1 == b2 {
        return None;
    }
    let den = ps(p, b2, b1, n);
    let a1 = pm(p, ps(p, c1, pm(p, c3, b1, n), n), ppow(p, den, p - 2, n), n);
    let a2 = ps(p, c3, a1, n);
    if pa(p, pm(p, a1, a2, n), pa(p, b1, b2, n), n) != c2 {
        return None;
    }
    let mut out = Vec::with_capacity(4);
    for (a, b) in [(a1, b1), (a2, b2)] {
        let dq = ps(p, pm(p, a, a, n), pm(p, 4, b, n), n);
        if dq == 0 {
            return None;
        }
        if ppow(p, dq, (p - 1) / 2, n) != 1 {
            return Some(None); // an irreducible quadratic factor
        }
        let sq = co.sqrt(dq, n);
        let na = ps(p, 0, a, n);
        out.push(pm(p, pa(p, na, sq, n), inv2, n));
        out.push(pm(p, ps(p, na, sq, n), inv2, n));
    }
    out.sort_unstable();
    Some(Some(out))
}

/// Optional speed-ups ported from the genus-3 positive control
/// (`research/ic_positive_control_{la,capped}_20261116`).  The default is
/// the frozen instrument, count for count.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct IcExt {
    /// Coordinate Wiedemann on a random square row subset
    /// (`ic_control::wiedemann_coord`): only the target's coordinate, no
    /// `AᵀDA`, no reconstruction.  A failed certificate falls back, in the
    /// same attempt and counted, to the baseline [`wiedemann`].  Ignored
    /// when [`IcParams::sge`] is set.
    pub coord_square: bool,
    /// Unit-T walk: starts `a G + T`, jumps `α G`; the unknown is
    /// `h · log T` (column −1) and the segment between restarts is capped at
    /// `max(64, ⌊√r / 16⌋)` so a segment never runs into its rho cycle.
    pub unit_t: bool,
    /// Ferrari splitting test for quartics ([`ferrari_split`]) after the
    /// parity prefilter, at genus 4; undecided cases fall back to the
    /// baseline test.  Needs [`IcParams::prefilter`].
    pub ferrari: bool,
    /// Structured Gaussian elimination ([`sge_reduce`], with the
    /// [`SgeParams`] of [`IcParams::sge`]) on the peeled core, then the
    /// coordinate Wiedemann on a random square row subset of the *reduced*
    /// matrix, the target column mapped through the renumbering.  A failed
    /// certificate falls back, in the same attempt and counted, to the
    /// baseline [`wiedemann`] on the same reduced matrix (the merge is not
    /// repeated).  Needs [`IcParams::sge`]; without it this flag does nothing.
    /// Merged rows carry non-unit entries, which [`ic_control`]'s `mat_vec`
    /// charges one multiplication each per product (a `±1` entry is free).
    pub sge_coord: bool,
}

/// Run one index-calculus arm on an instance.  The structure is
/// `ic_control::run_ic_with`, with the genus a variable.
pub fn run_ic(inst: &Instance, prm: IcParams) -> IcResult {
    run_ic_ext(inst, prm, IcExt::default())
}

/// Relation excess with lightest-row selection (research/genus_ladder_light_rows_20261121).
/// Offered through [`run_ic_ext_excess`], not as a field of [`IcParams`] (which
/// other modules build by struct literal); `None` there is [`run_ic_ext`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExcessParams {
    /// Collect `(1 + extra) ×` the relations at which the stopping rule first
    /// stops, continuing the same random stream.
    pub extra: f64,
    /// Fraction of the peeled core's rows kept: the lightest by weight, but at
    /// least `cols + margin`; a row that is the only live holder of a column
    /// is never dropped.  See [`select_light_rows`].
    pub keep: f64,
}

/// Keep the lightest rows of a peeled core.  Rows are sorted by weight (ties
/// by index) and dropped from the heaviest while more than
/// `max(ceil(keep · rows), cols + margin(cols))` are alive, except a row
/// holding a column (the target's included) of live weight one.  The
/// survivors are peeled again.  `Err(false)` when nothing was dropped and
/// `Err(true)` when the re-peeled core is shorter than `cols' + margin(cols')`
/// or no longer holds the target column (the caller keeps the original
/// core).  Counted: one addition per entry for the column weights, one per
/// entry of a dropped row, and the re-peel as [`peel`] counts it; the sort's
/// comparisons are free, as in `peel`/`sge_reduce`.
pub(crate) fn select_light_rows(
    rows: &[Row],
    ncols: usize,
    tcol: u32,
    keep: f64,
    margin: &dyn Fn(usize) -> usize,
    nat: &mut Nat,
) -> Result<(Vec<Row>, usize, u32), bool> {
    let alive = light_survivors(rows, ncols, keep, margin, nat);
    if alive.iter().all(|&a| a) {
        return Err(false);
    }
    let surv: Vec<Row> = rows
        .iter()
        .zip(&alive)
        .filter(|(_, &a)| a)
        .map(|(r, _)| r.clone())
        .collect();
    let (core, cc, ct) = peel(&surv, ncols, tcol, nat);
    // The re-peel may remove a row holding the target column through another
    // column of weight one; a core that no longer holds the target is undone.
    let holds_t = core.iter().any(|(t, _)| t.iter().any(|&(c, _)| c == ct));
    if holds_t && core.len() >= cc + margin(cc) {
        Ok((core, cc, ct))
    } else {
        Err(true)
    }
}

/// The drop step of [`select_light_rows`]: which rows stay.  Every column
/// held by some row keeps at least one holder.
fn light_survivors(
    rows: &[Row],
    ncols: usize,
    keep: f64,
    margin: &dyn Fn(usize) -> usize,
    nat: &mut Nat,
) -> Vec<bool> {
    let target = ((keep * rows.len() as f64).ceil() as usize).max(ncols + margin(ncols));
    if target >= rows.len() {
        return vec![true; rows.len()]; // nothing can be dropped: no work
    }
    let mut w = vec![0u32; ncols];
    for (t, _) in rows {
        for &(c, _) in t {
            w[c as usize] += 1;
            nat.add += 1;
        }
    }
    let mut order: Vec<usize> = (0..rows.len()).collect();
    order.sort_by_key(|&i| (rows[i].0.len(), i));
    let mut alive = vec![true; rows.len()];
    let mut n_alive = rows.len();
    for &i in order.iter().rev() {
        if n_alive <= target {
            break;
        }
        if rows[i].0.iter().any(|&(c, _)| w[c as usize] < 2) {
            continue;
        }
        for &(c, _) in &rows[i].0 {
            w[c as usize] -= 1;
            nat.add += 1;
        }
        alive[i] = false;
        n_alive -= 1;
    }
    alive
}

/// Weight-bounded core (research/genus_ladder_bounded_core_20261122).  Offered
/// through [`run_ic_ext_bounded`]; excludes [`ExcessParams`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BoundedParams {
    /// Target mean row weight of the selected core (before the merge).
    pub target: f64,
    /// Relations are collected in steps of `step ·` (the relations at the
    /// rule's first stop); the first attempt is at excess `step`.
    pub step: f64,
    /// No further excess beyond this (relative to the first stop); the
    /// attempt then runs above the target and is flagged.
    pub extra_max: f64,
    /// A row is dropped only if every column it holds keeps at least this
    /// many live rows (1: as [`select_light_rows`], re-peeled; 2: no column
    /// can fall to weight one, so no re-peel is needed).
    pub cover: u32,
}

/// Greedy minimum-weight selection: drop the heaviest row (ties: higher
/// index) whose removal leaves each of its columns, the target column
/// included, held by at least `cover` live rows, until `cols + margin(cols)`
/// rows are left.  Equivalent to repeatedly taking the heaviest eligible row:
/// a row's weight is fixed and eligibility only ever turns off.  `cover = 1`
/// re-peels the survivors and, as [`select_light_rows`], undoes a result that
/// is too short or lost the target (`Err(true)`); `Err(false)`: nothing to
/// drop.  Counted: one addition per entry for the column weights and one per
/// entry of a dropped row; the sort's comparisons are free.
pub(crate) fn select_bounded_rows(
    rows: &[Row],
    ncols: usize,
    tcol: u32,
    cover: u32,
    margin: &dyn Fn(usize) -> usize,
    nat: &mut Nat,
) -> Result<(Vec<Row>, usize, u32), bool> {
    let floor = ncols + margin(ncols);
    if floor >= rows.len() {
        return Err(false);
    }
    let mut w = vec![0u32; ncols];
    for (t, _) in rows {
        for &(c, _) in t {
            w[c as usize] += 1;
            nat.add += 1;
        }
    }
    let mut order: Vec<usize> = (0..rows.len()).collect();
    order.sort_by_key(|&i| (rows[i].0.len(), i));
    let mut alive = vec![true; rows.len()];
    let mut n_alive = rows.len();
    for &i in order.iter().rev() {
        if n_alive <= floor {
            break;
        }
        if rows[i].0.iter().any(|&(c, _)| w[c as usize] < cover + 1) {
            continue;
        }
        for &(c, _) in &rows[i].0 {
            w[c as usize] -= 1;
            nat.add += 1;
        }
        alive[i] = false;
        n_alive -= 1;
    }
    if n_alive == rows.len() {
        return Err(false);
    }
    let surv: Vec<Row> = rows
        .iter()
        .zip(&alive)
        .filter(|(_, &a)| a)
        .map(|(r, _)| r.clone())
        .collect();
    if cover >= 2 {
        // Every column keeps at least two rows: the survivors are peeled
        // already, with the same columns.
        return Ok((surv, ncols, tcol));
    }
    let (core, cc, ct) = peel(&surv, ncols, tcol, nat);
    let holds_t = core.iter().any(|(t, _)| t.iter().any(|&(c, _)| c == ct));
    if holds_t && core.len() >= cc + margin(cc) {
        Ok((core, cc, ct))
    } else {
        Err(true)
    }
}

/// [`run_ic`] with the speed-ups of [`IcExt`].
pub fn run_ic_ext(inst: &Instance, prm: IcParams, ext: IcExt) -> IcResult {
    run_ic_ext_excess(inst, prm, ext, None)
}

/// [`run_ic_ext`] with the optional relation excess ([`ExcessParams`]); `None`
/// is [`run_ic_ext`], count for count.  Ignored for [`Arm::Full`].
pub fn run_ic_ext_excess(
    inst: &Instance,
    prm: IcParams,
    ext: IcExt,
    excess: Option<ExcessParams>,
) -> IcResult {
    run_ic_ext_bounded(inst, prm, ext, excess, None)
}

/// [`run_ic_ext_excess`] with the optional weight-bounded core
/// ([`BoundedParams`], not together with `excess`); `None` is
/// [`run_ic_ext_excess`], count for count.  Ignored for [`Arm::Full`].
pub fn run_ic_ext_bounded(
    inst: &Instance,
    prm: IcParams,
    ext: IcExt,
    excess: Option<ExcessParams>,
    bounded: Option<BoundedParams>,
) -> IcResult {
    run_ic_ext_law(inst, prm, ext, excess, bounded, GroupLaw::Cantor)
}

/// [`run_ic_ext_bounded`] under a chosen [`GroupLaw`].  `GroupLaw::Cantor` is
/// [`run_ic_ext_bounded`], count for count — `GroupLaw::law_for` returns
/// `None` and not one line of this function's Cantor path is reached.  Under
/// any other law the relation walk's group operations (the jump table, the
/// restarts and the walk step) go through [`FastJ`] or [`NagaoJ`]; both return
/// `JCurve::cantor`'s result, so the trials, the relations, the linear algebra
/// and the answer are identical and only `cantor_mul` / `cantor_inv` change.
/// `res.group_law` records the law that actually ran, so `Auto` is recorded as
/// the `fast` or `nagao` it resolved to, and an unsupported genus as `cantor`.
#[allow(clippy::too_many_arguments)]
pub fn run_ic_ext_law(
    inst: &Instance,
    prm: IcParams,
    ext: IcExt,
    excess: Option<ExcessParams>,
    bounded: Option<BoundedParams>,
    law: GroupLaw,
) -> IcResult {
    assert!(
        excess.is_none() || bounded.is_none(),
        "excess and bounded exclude each other"
    );
    let start = std::time::Instant::now();
    let curve = &inst.curve;
    let fast = law.law_for(curve);
    // The relation walk's group law.  `gadd` / `gmul` are `curve.add` /
    // `curve.mul` when the law is Cantor, count for count.
    let gadd = |ops: &mut GroupOps, a: JDiv, b: JDiv| match fast.as_ref() {
        Some(lj) => CountedGroup::add(lj, ops, a, b),
        None => curve.add(ops, a, b),
    };
    let gmul = |ops: &mut GroupOps, d: JDiv, k: u64| match fast.as_ref() {
        Some(lj) => CountedGroup::mul(lj, ops, d, k),
        None => curve.mul(ops, d, k),
    };
    let (p, r, h) = (inst.p, inst.r, inst.h);
    let g = inst.genus as usize;
    assert!(g <= REL_FB);
    let (fm0, fi0) = (curve.fmul(), curve.finv());
    let mut rng = StdRng::seed_from_u64(prm.seed);
    let mut res = IcResult {
        arm: prm.arm.name(),
        prefilter: prm.prefilter,
        p,
        genus: inst.genus,
        ..Default::default()
    };
    let mut ops = GroupOps::default();
    let f = curve.f_coeffs();

    // ── factor base: abscissae with f(x) a non-zero square ──
    // The character table costs one squaring per y in 1..=(p−1)/2.
    let mut chi = vec![-1i8; p as usize];
    chi[0] = 0;
    for y in 1..=(p - 1) / 2 {
        chi[(y * y % p) as usize] = 1;
    }
    res.rel.mul += (p - 1) / 2;
    let want = if prm.arm == Arm::Full {
        usize::MAX
    } else {
        prm.nb
    };
    let mut col = vec![u32::MAX; p as usize];
    let mut ncols = 0usize;
    for x in 0..p {
        if ncols >= want {
            break;
        }
        let mut fx = 0u64;
        for &cf in f.iter().rev() {
            fx = (fx * x + cf) % p;
        }
        res.rel.mul += f.len() as u64;
        res.rel.add += f.len() as u64;
        if chi[fx as usize] == 1 {
            col[x as usize] = ncols as u32;
            ncols += 1;
        }
    }
    res.fb_cols = ncols;
    let tcol = ncols as u32;
    let nunk = ncols + 1;

    // ── walk set-up: 16 jumps α G + β T, short coefficients ──
    let short = r.min(1 << 12);
    let mut jumps: Vec<(JDiv, u64, u64)> = Vec::new();
    for _ in 0..16 {
        let a = rng.gen_range(1..short);
        if ext.unit_t {
            jumps.push((gmul(&mut ops, inst.g, a), a, 0));
            continue;
        }
        let b = rng.gen_range(1..short);
        let ag = gmul(&mut ops, inst.g, a);
        let bt = gmul(&mut ops, inst.target, b);
        jumps.push((gadd(&mut ops, ag, bt), a, b));
    }
    res.setup_ops = ops.adds + ops.doubles;
    // Cardano–Lucas constants for the Ferrari test, charged to the relation phase.
    let cubic = (ext.ferrari && g == 4 && p > 3).then(|| CubicOracle::new(p, &mut res.rel));
    let restart = if ext.unit_t {
        prm.restart.min((((r as f64).sqrt() / 16.0) as u64).max(64))
    } else {
        prm.restart
    };

    let mut rels: Vec<Rel> = Vec::new();
    let mut vid: HashMap<u32, u32> = HashMap::new();
    let mut dsu = Dsu::new();
    let margin = |n: usize| 8 + n / 100;
    let mut cur = JDiv::IDENTITY;
    let (mut ca, mut cb) = (0u64, 0u64);
    let mut since_restart = u64::MAX;
    let mut next_check = nunk as u64;
    let mut solved = false;
    let mut excess_done = excess.is_none() || prm.arm == Arm::Full;
    let mut bd_n0: Option<u64> = None;
    let mut bd_level = 0u32;

    'outer: while !solved {
        while (rels.len() as u64) < next_check {
            if res.trials >= prm.max_trials {
                res.exhausted = true;
                break 'outer;
            }
            if since_restart >= restart.max(1) && ext.unit_t {
                let a = rng.gen_range(1..r);
                let ag = gmul(&mut ops, inst.g, a);
                cur = gadd(&mut ops, ag, inst.target);
                ca = a;
                cb = 1;
                since_restart = 0;
            } else if since_restart >= restart.max(1) {
                let a = rng.gen_range(1..r);
                let b = rng.gen_range(1..r);
                let ag = gmul(&mut ops, inst.g, a);
                let bt = gmul(&mut ops, inst.target, b);
                cur = gadd(&mut ops, ag, bt);
                ca = a;
                cb = b;
                since_restart = 0;
            } else {
                let j = (mix64(curve.key_of(&cur)) >> 24) as usize % 16;
                let (m, aj, bj) = jumps[j];
                cur = gadd(&mut ops, cur, m);
                ca = addm(ca, aj, r);
                cb = addm(cb, bj, r);
                since_restart += 1;
            }
            res.trials += 1;
            if cur.deg as usize != g {
                continue;
            }
            res.candidates += 1;
            let u = curve.u_coeffs(&cur);
            let mut decided = false;
            if prm.prefilter && g >= 2 {
                let ch = disc_character(p, &u, &chi, &mut res.rel);
                if ch != 1 {
                    res.prefilter_rejects += 1;
                    continue;
                }
                // Two factors of a quadratic with square discriminant.
                decided = g == 2;
            }
            let mut fer_roots = None;
            if let (Some(co), true) = (cubic.as_ref(), prm.prefilter && g == 4) {
                match ferrari_split(co, p, &u, &mut res.rel) {
                    Some(None) => continue,
                    Some(Some(r)) => fer_roots = Some(r),
                    None => res.ferrari_undecided += 1,
                }
            }
            if fer_roots.is_none() && !decided && !splits_completely(p, &u, &mut res.rel) {
                continue;
            }
            res.splits += 1;
            let roots = match fer_roots {
                Some(r) => r,
                None => {
                    let Some(r) = roots_of(p, &u, &mut rng, &mut res.rel) else {
                        continue;
                    };
                    r
                }
            };
            let vc = curve.v_coeffs(&cur);
            let mut rel = Rel {
                fb: [(0, 0); REL_FB],
                nfb: 0,
                lp: [(0, 0); 2],
                nlp: 0,
                tcoef: 0,
                rhs: 0,
            };
            let mut lps: Vec<(u32, i8)> = Vec::new();
            let mut places: Vec<(u64, u64)> = Vec::new();
            for &x in &roots {
                let mut y = 0u64;
                for &cf in vc.iter().rev() {
                    y = (y * x + cf) % p;
                }
                res.rel.mul += vc.len() as u64;
                res.rel.add += vc.len() as u64;
                places.push((x, y));
                if y == 0 {
                    continue; // a 2-torsion place: its log is 0 in the r-part
                }
                let eps: i8 = if y > (p - 1) / 2 { -1 } else { 1 };
                if col[x as usize] != u32::MAX {
                    rel.fb[rel.nfb as usize] = (col[x as usize], eps);
                    rel.nfb += 1;
                } else {
                    lps.push((x as u32, eps));
                }
            }
            if lps.len() > prm.arm.max_lp() {
                continue;
            }
            if rel.nfb == 0 && lps.is_empty() {
                continue;
            }
            rel.rhs = mulmod(h % r, ca, r);
            if ext.unit_t {
                debug_assert_eq!(cb, 1);
                res.rel.mul += 1;
                rel.tcoef = r - 1; // unknown h·log T
            } else {
                res.rel.mul += 2;
                rel.tcoef = subm(0, mulmod(h % r, cb, r), r);
            }
            if prm.verify_relations {
                let mut sum = JDiv::IDENTITY;
                for &(x, y) in &places {
                    let pt = curve.point(x, y).expect("a root of u lies on the curve");
                    sum = curve.cantor(sum, pt);
                }
                if sum != cur {
                    res.bad_relations += 1;
                }
            }
            for (x, e) in lps {
                let id = *vid.entry(x).or_insert_with(|| dsu.add_vertex());
                rel.lp[rel.nlp as usize] = (id, e);
                rel.nlp += 1;
            }
            let (a, _, b, _) = rel.endpoints();
            dsu.edge(a, b);
            res.rels_by_lp[rel.nlp as usize] += 1;
            res.relations += 1;
            rels.push(rel);
        }

        res.cycles = dsu.cycles0();
        let nver = dsu.parent.len();
        if prm.arm != Arm::Full {
            let need = (nunk + margin(nunk)) as i64;
            if res.cycles < need {
                next_check = rels.len() as u64 + (need - res.cycles).max(1) as u64;
                continue;
            }
            if let (Some(b), None) = (bounded, bd_n0) {
                // First stop of the rule: the first attempt is at excess `step`.
                bd_n0 = Some(rels.len() as u64);
                bd_level = 1;
                res.bd_n0 = rels.len() as u64;
                let target = (rels.len() as f64 * (1.0 + b.step)).ceil() as u64;
                if target > rels.len() as u64 {
                    next_check = target;
                    continue;
                }
            }
            if let (Some(ex), false) = (excess, excess_done) {
                // First stop of the rule: go on to (1 + extra) times as many
                // relations from the same stream, then attempt.
                excess_done = true;
                let target = (rels.len() as f64 * (1.0 + ex.extra)).ceil() as u64;
                if target > rels.len() as u64 {
                    next_check = target;
                    continue;
                }
            }
        } else {
            let mut scratch = Nat::default();
            let rows = build_rows(&rels, nver, tcol, r, &mut scratch);
            let (core, cc, _) = peel(&rows, nunk, tcol, &mut scratch);
            if core.len() < cc + margin(cc) {
                next_check = rels.len() as u64 + (nunk as u64 / 32).max(8);
                continue;
            }
        }

        res.attempts += 1;
        let mut g_nat = Nat::default();
        let rows = build_rows(&rels, nver, tcol, r, &mut g_nat);
        let mut p_nat = Nat::default();
        let (core, cc, ct) = peel(&rows, nunk, tcol, &mut p_nat);
        res.la_graph.merge(g_nat);
        res.la_peel.merge(p_nat);
        res.la.merge(g_nat);
        res.la.merge(p_nat);
        res.core_rows = core.len();
        res.core_cols = cc;
        if core.len() < cc + margin(cc) {
            next_check = rels.len() as u64 + (nunk as u64 / 20).max(8);
            continue;
        }
        res.excess_rows_collected = rels.len();
        res.core_rows_pre = core.len();
        res.core_cols_pre = cc;
        let nnz_of = |rows: &[Row]| rows.iter().map(|(t, _)| t.len()).sum::<usize>();
        let mean_w = |rows: &[Row]| nnz_of(rows) as f64 / rows.len().max(1) as f64;
        res.mean_weight_before = mean_w(&core);
        let (core, cc, ct) = match excess {
            Some(ex) if prm.arm != Arm::Full => {
                let mut sel = Nat::default();
                let picked = select_light_rows(&core, cc, ct, ex.keep, &margin, &mut sel);
                res.la_sel.merge(sel);
                res.la.merge(sel);
                match picked {
                    Ok(c) => {
                        res.core_rows = c.0.len();
                        res.core_cols = c.1;
                        c
                    }
                    Err(undone) => {
                        res.ex_fallback += u32::from(undone);
                        (core, cc, ct)
                    }
                }
            }
            None if prm.arm != Arm::Full && bounded.is_some() => {
                let b = bounded.expect("checked");
                let n0 = bd_n0.expect("set at the first stop");
                let mut sel = Nat::default();
                let picked = select_bounded_rows(&core, cc, ct, b.cover, &margin, &mut sel);
                res.la_sel.merge(sel);
                res.la.merge(sel);
                let c = match picked {
                    Ok(c) => {
                        res.core_rows = c.0.len();
                        res.core_cols = c.1;
                        c
                    }
                    Err(undone) => {
                        res.ex_fallback += u32::from(undone);
                        (core, cc, ct)
                    }
                };
                let w = mean_w(&c.0);
                let next = bd_level + 1;
                if w > b.target && f64::from(next) * b.step <= b.extra_max + 1e-9 {
                    // Heavier than the target: abandon this attempt (its work
                    // stays counted) and collect another step of relations.
                    res.attempts -= 1;
                    res.bd_probes += 1;
                    bd_level = next;
                    next_check = (n0 as f64 * (1.0 + f64::from(next) * b.step)).ceil() as u64;
                    next_check = next_check.max(rels.len() as u64 + 1);
                    continue;
                }
                res.bd_capped = w > b.target;
                res.bd_extra = rels.len() as f64 / n0 as f64 - 1.0;
                c
            }
            _ => (core, cc, ct),
        };
        res.rows_kept = core.len();
        res.mean_weight_after = mean_w(&core);
        let mut w_nat = Nat::default();
        let dense = res.attempts > 1;
        // UnitT solves for h·log T: one inversion of h and one product.
        let h_inv = if ext.unit_t {
            w_nat.mul += pivot_inversion_steps(r) + 1;
            invmod(h % r, r).expect("h is a unit modulo the prime r")
        } else {
            1
        };
        let to_log = |t: u64| if ext.unit_t { mulmod(t, h_inv, r) } else { t };
        // The certificate: [t]G = T by the counted multiplication (its group
        // operations are verify_ops) and by an independent one whose field
        // work is taken back out of the tally.
        // (Assigned, not accumulated, exactly as the frozen instrument does.)
        let certify = |t: u64, ops: &mut GroupOps, verify_ops: &mut u64| -> bool {
            let v0 = ops.adds + ops.doubles;
            let chk = curve.mul(ops, inst.g, t);
            *verify_ops = ops.adds + ops.doubles - v0;
            let (cm, ci) = (curve.fmul(), curve.finv());
            let ok = chk == inst.target && curve.mul_rtl(inst.g, t) == inst.target;
            curve.k.mul.set(cm);
            curve.k.inv.set(ci);
            ok
        };
        let mut answer = None;
        // The reduced core of `sge_coord`, kept for the certified fallback.
        let mut reduced: Option<(Vec<Row>, usize, u32)> = None;
        if let (true, Some(sp)) = (ext.sge_coord, prm.sge) {
            let mut s_nat = Nat::default();
            let (red, rcc, rct, st) = sge_reduce(&core, cc, ct, r, sp, &mut s_nat);
            res.la_sge.merge(s_nat);
            res.la.merge(s_nat);
            res.sge = st;
            // Opt-in dump of the reduced core for offline solver studies
            // (research/block_lanczos_pretest_20261120); off unless the env var is set.
            let dump = std::env::var("GENUS_LADDER_EXPORT_CORE").ok();
            let (rng0, nat0) = (rng.clone(), w_nat);
            let t = wiedemann_coord(&red, rcc, rct as usize, r, &mut rng, true, &mut w_nat);
            if let Some(path) = dump {
                export_core(
                    &path, &red, rcc, rct, r, rng0, w_nat, nat0, t, ext.unit_t, h_inv, inst,
                );
            }
            match t.map(to_log) {
                Some(t) if certify(t, &mut ops, &mut res.verify_ops) => answer = Some(t),
                _ => res.la_fallbacks += 1,
            }
            reduced = Some((red, rcc, rct));
        } else if ext.coord_square && prm.sge.is_none() {
            let t = wiedemann_coord(&core, cc, ct as usize, r, &mut rng, true, &mut w_nat);
            match t.map(to_log) {
                Some(t) if certify(t, &mut ops, &mut res.verify_ops) => answer = Some(t),
                _ => res.la_fallbacks += 1,
            }
        }
        if answer.is_none() {
            let sol = match prm.sge {
                _ if reduced.is_some() => {
                    let (red, rcc, rct) = reduced.as_ref().expect("checked");
                    wiedemann(red, *rcc, r, &mut rng, true, &mut w_nat).map(|x| x[*rct as usize])
                }
                None => wiedemann(
                    &core,
                    cc,
                    r,
                    &mut rng,
                    dense || ext.coord_square,
                    &mut w_nat,
                )
                .map(|x| x[ct as usize]),
                Some(sp) => {
                    let mut s_nat = Nat::default();
                    let (red, rcc, rct, st) = sge_reduce(&core, cc, ct, r, sp, &mut s_nat);
                    res.la_sge.merge(s_nat);
                    res.la.merge(s_nat);
                    res.sge = st;
                    // The merged system is solved with a copy of the stream; the
                    // stream itself advances as the unmerged solve would, so a
                    // failed attempt resumes the relation phase identically.
                    let mut wrng = rng.clone();
                    skip_wiedemann_draws(&mut rng, core.len(), cc, r, dense);
                    wiedemann(&red, rcc, r, &mut wrng, dense, &mut w_nat).map(|x| x[rct as usize])
                }
            };
            if let Some(t) = sol.map(to_log) {
                if certify(t, &mut ops, &mut res.verify_ops) {
                    answer = Some(t);
                }
            }
        }
        res.la_wied.merge(w_nat);
        res.la.merge(w_nat);
        if let Some(t) = answer {
            res.recovered = Some(t);
            res.certified = true;
            solved = true;
            continue;
        }
        next_check = rels.len() as u64 + (nunk as u64 / 20).max(16);
    }
    res.la.add += dsu.ops;
    (res.core_nnz_before_sge, res.core_nnz_after_sge) = match prm.sge {
        Some(_) => (res.sge.nnz_in, res.sge.nnz_out),
        None => {
            let n = (res.mean_weight_after * res.rows_kept as f64).round() as usize;
            (n, n)
        }
    };
    res.group = ops;
    res.walk_ops = (ops.adds + ops.doubles) - res.setup_ops - res.verify_ops;
    (res.cantor_mul, res.cantor_inv) = match fast.as_ref() {
        Some(lj) => law_field_work(lj),
        None => (curve.fmul() - fm0, curve.finv() - fi0),
    };
    res.group_law = match fast.as_ref() {
        Some(lj) => lj.law(),
        None => GroupLaw::Cantor,
    };
    if let Some(lj) = fast.as_ref() {
        let t = lj.tally();
        (res.fast_ops, res.fallback_ops) = (t.fast_ops, t.fallback_ops);
    }
    if prm.verify_relations {
        // relation re-checks are not solver work either; they only run in tests.
        res.cantor_mul = 0;
        res.cantor_inv = 0;
    }
    res.wall_ns = start.elapsed().as_nanos() as u64;
    res
}

/// Append one JSON line with the reduced core, the square row subset
/// `wiedemann_coord` draws from `rng0`, its counted work and the planted log.
#[allow(clippy::too_many_arguments)]
fn export_core(
    path: &str,
    red: &[Row],
    ncols: usize,
    ct: u32,
    r: u64,
    mut rng0: StdRng,
    after: Nat,
    before: Nat,
    t: Option<u64>,
    unit_t: bool,
    h_inv: u64,
    inst: &Instance,
) {
    use std::io::Write;
    let mut idx: Vec<usize> = (0..red.len()).collect();
    if red.len() >= ncols {
        for i in 0..ncols {
            let j = rng0.gen_range(i..idx.len());
            idx.swap(i, j);
        }
    }
    let rows: Vec<serde_json::Value> = red.iter().map(|(e, c)| serde_json::json!([e, c])).collect();
    let line = serde_json::json!({
        "p": inst.p, "g": inst.genus, "r": r, "h": inst.h, "t_secret": inst.t_secret,
        "ncols": ncols, "ct": ct, "unit_t": unit_t, "h_inv": h_inv,
        "subset": &idx[..ncols.min(idx.len())], "rows": rows,
        "wied_mul": after.mul - before.mul, "wied_add": after.add - before.add,
        "coord_out": t,
    });
    let mut f = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(path)
        .expect("export");
    writeln!(f, "{line}").expect("export write");
}

// ── structured Gaussian elimination before Wiedemann ────────────────────

/// Structured Gaussian elimination (filtering, as in NFS linear algebra)
/// between the peel and Wiedemann: columns of weight `2, 3, …, w_max` are
/// merged away while the non-zeros stay within `fill_max` times the peeled
/// core's.  See [`sge_reduce`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SgeParams {
    pub w_max: usize,
    pub fill_max: f64,
}

/// What the merge did to the last core it reduced.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SgeStats {
    pub rows_in: usize,
    pub cols_in: usize,
    pub nnz_in: usize,
    /// Entries that are not `±1` (each costs a multiplication per matrix
    /// product in Wiedemann; a `±1` entry costs an addition).
    pub generic_in: usize,
    pub rows_out: usize,
    pub cols_out: usize,
    pub nnz_out: usize,
    pub generic_out: usize,
    /// Columns eliminated by a merge (one pivot row each).
    pub merged: usize,
    /// Columns of weight one removed with their row (no arithmetic).
    pub peeled: usize,
    /// Rows that became empty, and duplicate rows, removed.
    pub empty: usize,
    pub duplicates: usize,
    /// Merges refused because the fill bound would have been passed.
    pub refused: usize,
}

#[inline]
fn is_unit(v: u64, r: u64) -> bool {
    v == 1 || v == r - 1
}

fn coef_at(t: &[(u32, u64)], c: u32) -> Option<u64> {
    t.binary_search_by_key(&c, |x| x.0).ok().map(|i| t[i].1)
}

/// Column state of [`sge_reduce`]: weights, the rows that may hold each
/// column (stale ids are filtered on use), and the queue by weight.
struct SgeCols {
    w: Vec<usize>,
    rows: Vec<Vec<u32>>,
    heap: std::collections::BinaryHeap<std::cmp::Reverse<(usize, u32)>>,
    tcol: u32,
    w_max: usize,
}

impl SgeCols {
    /// Row `i` changes from `old` to `new`: weights out and in, holders and
    /// queue updated; one addition of bookkeeping per entry visited.
    fn reweigh(&mut self, old: &[(u32, u64)], new: &[(u32, u64)], i: u32, nat: &mut Nat) {
        let (mut a, mut b) = (0, 0);
        while a < old.len() || b < new.len() {
            nat.add += 1;
            let c = if b == new.len() || (a < old.len() && old[a].0 < new[b].0) {
                let c = old[a].0;
                self.w[c as usize] -= 1;
                a += 1;
                c
            } else if a == old.len() || new[b].0 < old[a].0 {
                let c = new[b].0;
                self.w[c as usize] += 1;
                self.rows[c as usize].push(i);
                b += 1;
                c
            } else {
                a += 1;
                b += 1;
                continue;
            };
            if c != self.tcol && self.w[c as usize] <= self.w_max {
                self.heap.push(std::cmp::Reverse((self.w[c as usize], c)));
            }
        }
    }
}

/// Structured Gaussian elimination of `rows` (columns `0..ncols`, the
/// unknown `t` in column `tcol`, never eliminated).
///
/// Repeatedly takes the live column of least weight `w ≤ w_max` (ties: the
/// lower index).  Weight 0: dropped.  Weight 1: the column and its row are
/// removed (a peel; no arithmetic).  Weight `w ≥ 2`: the shortest row holding
/// the column (ties: a `±1` coefficient first) is the pivot; every other row
/// holding the column becomes `row − (a_i / a_p)·pivot`, and the pivot row
/// and the column leave the system.  A merge is refused when its worst-case
/// fill (no cancellation: `(w − 1)(len_p − 2) − len_p` new non-zeros) would
/// take the non-zeros past `fill_max` times the start.  Afterwards empty and
/// duplicate rows are dropped and the columns renumbered densely, `t` last.
///
/// Every eliminated variable is determined by its pivot row from variables
/// that stay or were eliminated later, so a full-column-rank system stays of
/// full column rank and `t` keeps its value; the pivot rows are not needed
/// because the solver wants `t` only (no back substitution).
///
/// Counting, in the convention of `ic_control` (`combine`, `mat_vec`): a
/// product with a `±1` factor is free, any other modular product is one
/// multiplication; an inversion of a pivot coefficient other than `±1` costs
/// `pivot_inversion_steps(r)` multiplications; `combine` charges one
/// addition per entry of both operands; the right-hand side one
/// multiplication (unless the multiplier is `±1`) and one addition per
/// merged row; the index bookkeeping one addition per entry touched, as
/// `peel` does.
pub(crate) fn sge_reduce(
    rows: &[Row],
    ncols: usize,
    tcol: u32,
    r: u64,
    prm: SgeParams,
    nat: &mut Nat,
) -> (Vec<Row>, usize, u32, SgeStats) {
    use std::cmp::Reverse;
    use std::collections::BinaryHeap;

    let mut st = SgeStats {
        rows_in: rows.len(),
        cols_in: ncols,
        ..Default::default()
    };
    let mut rws: Vec<Row> = rows.to_vec();
    let mut alive = vec![true; rws.len()];
    let mut cs = SgeCols {
        w: vec![0usize; ncols],
        rows: vec![Vec::new(); ncols],
        heap: BinaryHeap::new(),
        tcol,
        w_max: prm.w_max,
    };
    let mut nnz = 0usize;
    for (i, (t, _)) in rws.iter().enumerate() {
        for &(c, v) in t {
            cs.rows[c as usize].push(i as u32);
            cs.w[c as usize] += 1;
            st.generic_in += usize::from(!is_unit(v, r));
            nat.add += 1;
        }
        nnz += t.len();
    }
    st.nnz_in = nnz;
    let limit = (prm.fill_max * nnz as f64).floor() as usize;
    let mut dead = vec![false; ncols];
    for c in 0..ncols as u32 {
        if c != tcol && cs.w[c as usize] <= prm.w_max {
            cs.heap.push(Reverse((cs.w[c as usize], c)));
        }
    }

    while let Some(Reverse((wc, c))) = cs.heap.pop() {
        let cu = c as usize;
        if dead[cu] || cs.w[cu] != wc {
            continue;
        }
        if wc == 0 {
            dead[cu] = true;
            continue;
        }
        // live rows holding c
        let mut holders: Vec<u32> = Vec::with_capacity(wc);
        cs.rows[cu].retain(|&i| alive[i as usize] && coef_at(&rws[i as usize].0, c).is_some());
        cs.rows[cu].sort_unstable();
        cs.rows[cu].dedup();
        holders.extend_from_slice(&cs.rows[cu]);
        nat.add += holders.len() as u64;
        debug_assert_eq!(holders.len(), wc, "column weight bookkeeping");
        if wc == 1 {
            let i = holders[0];
            let old = std::mem::take(&mut rws[i as usize].0);
            alive[i as usize] = false;
            nnz -= old.len();
            cs.reweigh(&old, &[], i, nat);
            dead[cu] = true;
            st.peeled += 1;
            continue;
        }
        let &piv = holders
            .iter()
            .min_by_key(|&&i| {
                let t = &rws[i as usize].0;
                let a = coef_at(t, c).expect("holder");
                (t.len(), !is_unit(a, r), i)
            })
            .expect("weight at least 2");
        let lp = rws[piv as usize].0.len();
        let grow = (wc - 1) as isize * (lp as isize - 2) - lp as isize;
        if nnz as isize + grow > limit as isize {
            st.refused += 1;
            continue;
        }
        let (pt, prhs) = {
            let (t, b) = &rws[piv as usize];
            (t.clone(), *b)
        };
        let ap = coef_at(&pt, c).expect("pivot holds c");
        // ip = 1 / a_p
        let ip = if is_unit(ap, r) {
            ap
        } else {
            nat.mul += pivot_inversion_steps(r);
            invmod(ap, r).expect("r is prime")
        };
        for &i in &holders {
            if i == piv {
                continue;
            }
            let (old, rhs) = {
                let (t, b) = &rws[i as usize];
                (t.clone(), *b)
            };
            let ai = coef_at(&old, c).expect("holder");
            // m = a_i / a_p
            let m = if ap == 1 {
                ai
            } else if ap == r - 1 {
                subm(0, ai, r)
            } else if is_unit(ai, r) {
                if ai == 1 {
                    ip
                } else {
                    subm(0, ip, r)
                }
            } else {
                nat.mul += 1;
                mulmod(ai, ip, r)
            };
            let (new, nrhs) = if m == 1 {
                nat.add += 1;
                (combine(&old, false, &pt, true, r, nat), subm(rhs, prhs, r))
            } else if m == r - 1 {
                nat.add += 1;
                (combine(&old, false, &pt, false, r, nat), addm(rhs, prhs, r))
            } else {
                let scaled: Vec<(u32, u64)> = pt
                    .iter()
                    .map(|&(cc, v)| {
                        let s = if v == 1 {
                            m
                        } else if v == r - 1 {
                            subm(0, m, r)
                        } else {
                            nat.mul += 1;
                            mulmod(v, m, r)
                        };
                        (cc, s)
                    })
                    .collect();
                nat.mul += 1;
                nat.add += 1;
                (
                    combine(&old, false, &scaled, true, r, nat),
                    subm(rhs, mulmod(m, prhs, r), r),
                )
            };
            debug_assert!(coef_at(&new, c).is_none(), "the pivot column cancels");
            nnz = nnz + new.len() - old.len();
            cs.reweigh(&old, &new, i, nat);
            if new.is_empty() {
                alive[i as usize] = false;
                st.empty += 1;
            }
            rws[i as usize] = (new, nrhs);
        }
        alive[piv as usize] = false;
        nnz -= lp;
        let old = std::mem::take(&mut rws[piv as usize].0);
        cs.reweigh(&old, &[], piv, nat);
        dead[cu] = true;
        st.merged += 1;
    }

    // duplicates (same entries and right-hand side), first occurrence kept
    let mut seen: std::collections::HashSet<Row> = std::collections::HashSet::new();
    let mut kept: Vec<Row> = Vec::new();
    for (i, row) in rws.into_iter().enumerate() {
        if !alive[i] {
            continue;
        }
        nat.add += row.0.len() as u64;
        if !seen.insert(row.clone()) {
            st.duplicates += 1;
            continue;
        }
        kept.push(row);
    }
    // dense renumbering, t last
    let mut wt = vec![0usize; ncols];
    for (t, _) in &kept {
        for &(c, _) in t {
            wt[c as usize] += 1;
        }
    }
    let mut map = vec![u32::MAX; ncols];
    let mut n = 0u32;
    for c in 0..ncols {
        if c as u32 != tcol && wt[c] > 0 {
            map[c] = n;
            n += 1;
        }
    }
    map[tcol as usize] = n;
    let out: Vec<Row> = kept
        .into_iter()
        .map(|(t, b)| {
            let mut nt: Vec<(u32, u64)> = t.iter().map(|&(c, v)| (map[c as usize], v)).collect();
            nt.sort_unstable_by_key(|x| x.0);
            (nt, b)
        })
        .collect();
    st.rows_out = out.len();
    st.cols_out = n as usize + 1;
    st.nnz_out = out.iter().map(|(t, _)| t.len()).sum();
    st.generic_out = out
        .iter()
        .flat_map(|(t, _)| t.iter())
        .filter(|&&(_, v)| !is_unit(v, r))
        .count();
    (out, n as usize + 1, n, st)
}

/// Advance `rng` exactly as `wiedemann` on an `nr × ncols` system would, so
/// that the relation phase after a failed attempt draws the same stream with
/// and without the merge (the merged system is solved with a copy).
fn skip_wiedemann_draws(rng: &mut StdRng, nr: usize, ncols: usize, r: u64, dense_u: bool) {
    for _ in 0..nr {
        let _: u64 = rng.gen_range(1..r);
    }
    if dense_u || ncols <= 16 {
        for _ in 0..ncols {
            let _: u64 = rng.gen_range(1..r);
        }
    } else {
        for _ in 0..16 {
            let _: usize = rng.gen_range(0..ncols);
            let _: u64 = rng.gen_range(1..r);
        }
    }
}

// ── Wiedemann with the same counts, a faster inner loop ─────────────────
//
// `wiedemann` and `wiedemann_coord` below replace the imports of the same
// names from `ic_control` (kept there unchanged as the reference; the test
// `fast_wiedemann_equals_reference` compares them).  Same signatures, same
// random draws, same value of every `Nat` increment, same outputs: only the
// way the residues are computed differs (research/genus_ladder_wied_speed_20261122).
//
// * rows are held in CSR split by entry kind: `+1`, `−1` and generic entries
//   (generic ones carry a Shoup quotient, so `v·x mod r` is two multiplies);
// * a row sum is accumulated unreduced in `u64` and reduced once (Barrett,
//   `⌊(2^64−1)/r⌋`), when `(2·len+1)·r < 2^64`, else term by term as before;
// * `Aᵀy` is a gather over the transposed CSR, the diagonal `D` is fused into `A x`;
// * Berlekamp–Massey dot products accumulate in `u128`.

#[inline(always)]
fn mulhi(a: u64, b: u64) -> u64 {
    ((a as u128 * b as u128) >> 64) as u64
}

/// `⌊v·2^64 / r⌋` for `v < r`.
#[inline]
fn shoup_pre(v: u64, r: u64) -> u64 {
    (((v as u128) << 64) / r as u128) as u64
}

/// `v·x mod r` up to one multiple of `r`: the value is in `[0, 2r)`
/// (`vs = shoup_pre(v, r)`, `v < r`, any `x`).
#[inline(always)]
fn shoup_mul(v: u64, vs: u64, x: u64, r: u64) -> u64 {
    v.wrapping_mul(x).wrapping_sub(mulhi(vs, x).wrapping_mul(r))
}

/// `t mod r` for `t < 2r`, `r < 2^63`.
#[inline(always)]
fn fold(t: u64, r: u64) -> u64 {
    t.min(t.wrapping_sub(r))
}

/// `Σ a·b mod r` over a list of pairs, accumulated in `u128` and reduced
/// every `kmax - 1` terms (`kmax` terms of `(r-1)^2` fit 128 bits).
fn dot_mod(init: u64, pairs: impl Iterator<Item = (u64, u64)>, r: u64) -> u64 {
    let rm = (r - 1) as u128;
    let kmax = (u128::MAX / (rm * rm).max(1)).clamp(2, 1 << 20) as usize;
    let mut acc = init as u128;
    let mut cnt = 0usize;
    for (a, b) in pairs {
        acc += a as u128 * b as u128;
        cnt += 1;
        if cnt == kmax - 1 {
            acc %= r as u128;
            cnt = 0;
        }
    }
    (acc % r as u128) as u64
}

fn invm_fast(a: u64, r: u64) -> u64 {
    let (mut res, mut b, mut e) = (1u64, a, r - 2);
    while e > 0 {
        if e & 1 == 1 {
            res = mulmod(res, b, r);
        }
        b = mulmod(b, b, r);
        e >>= 1;
    }
    res
}

/// Sparse lines (rows of `A`, or rows of `Aᵀ`) split by entry kind.
struct Lines {
    n: usize,
    pp: Vec<u32>,
    mp: Vec<u32>,
    gp: Vec<u32>,
    pc: Vec<u32>,
    mc: Vec<u32>,
    gc: Vec<u32>,
    gv: Vec<u64>,
    gs: Vec<u64>,
    /// Entries and generic entries per line (for the counters).
    len: Vec<u32>,
    nonu: Vec<u32>,
    tot_len: u64,
    tot_nonu: u64,
    /// The unreduced `u64` row sum cannot overflow.
    fast: bool,
}

impl Lines {
    fn build<'a>(lines: impl Iterator<Item = &'a [(u32, u64)]>, r: u64) -> Lines {
        let mut s = Lines {
            n: 0,
            pp: vec![0],
            mp: vec![0],
            gp: vec![0],
            pc: vec![],
            mc: vec![],
            gc: vec![],
            gv: vec![],
            gs: vec![],
            len: vec![],
            nonu: vec![],
            tot_len: 0,
            tot_nonu: 0,
            fast: true,
        };
        let mut worst = 0u128;
        for t in lines {
            let g0 = s.gc.len();
            for &(c, v) in t {
                if v == 1 {
                    s.pc.push(c);
                } else if v == r - 1 {
                    s.mc.push(c);
                } else {
                    let v = if v >= r { v % r } else { v };
                    s.gc.push(c);
                    s.gv.push(v);
                    s.gs.push(shoup_pre(v, r));
                }
            }
            s.pp.push(s.pc.len() as u32);
            s.mp.push(s.mc.len() as u32);
            s.gp.push(s.gc.len() as u32);
            let ng = (s.gc.len() - g0) as u32;
            s.len.push(t.len() as u32);
            s.nonu.push(ng);
            s.tot_len += t.len() as u64;
            s.tot_nonu += ng as u64;
            worst = worst.max(t.len() as u128 + ng as u128);
            s.n += 1;
        }
        s.fast = (2 * worst + 2) * r as u128 <= u64::MAX as u128 && r < (1u64 << 63);
        s
    }

    /// `out[i] = (Σ_k val_ik x[col_ik]) · diag[i] mod r` (no diagonal: just the sum).
    fn apply(&self, x: &[u64], out: &mut [u64], r: u64, bar: u64, diag: Option<(&[u64], &[u64])>) {
        for i in 0..self.n {
            let (p0, p1) = (self.pp[i] as usize, self.pp[i + 1] as usize);
            let (m0, m1) = (self.mp[i] as usize, self.mp[i + 1] as usize);
            let (g0, g1) = (self.gp[i] as usize, self.gp[i + 1] as usize);
            let mut y = if self.fast {
                let mut sp = 0u64;
                for &c in &self.pc[p0..p1] {
                    sp += x[c as usize];
                }
                let mut sm = 0u64;
                for &c in &self.mc[m0..m1] {
                    sm += x[c as usize];
                }
                let mut sg = 0u64;
                for k in g0..g1 {
                    sg += shoup_mul(self.gv[k], self.gs[k], x[self.gc[k] as usize], r);
                }
                let tot = sp + sg + (m1 - m0) as u64 * r - sm;
                let t = tot.wrapping_sub(mulhi(tot, bar).wrapping_mul(r));
                fold(t, r)
            } else {
                let mut acc = 0u64;
                for &c in &self.pc[p0..p1] {
                    acc = addm(acc, x[c as usize], r);
                }
                for &c in &self.mc[m0..m1] {
                    acc = subm(acc, x[c as usize], r);
                }
                for k in g0..g1 {
                    acc = addm(acc, mulmod(self.gv[k], x[self.gc[k] as usize], r), r);
                }
                acc
            };
            if let Some((d, ds)) = diag {
                y = fold(shoup_mul(d[i], ds[i], y, r), r);
            }
            out[i] = y;
        }
    }
}

/// `A`, `Aᵀ` and the modulus data of one system.
pub(super) struct Sys {
    r: u64,
    bar: u64,
    a: Lines,
    at: Option<Lines>,
    nr: usize,
}

impl Sys {
    pub(super) fn new(rows: &[Row], ncols: usize, r: u64, transpose: bool) -> Sys {
        let a = Lines::build(rows.iter().map(|x| x.0.as_slice()), r);
        let at = transpose.then(|| {
            let mut cols: Vec<Vec<(u32, u64)>> = vec![Vec::new(); ncols];
            for (i, (t, _)) in rows.iter().enumerate() {
                for &(c, v) in t {
                    cols[c as usize].push((i as u32, v));
                }
            }
            Lines::build(cols.iter().map(|x| x.as_slice()), r)
        });
        Sys {
            r,
            bar: u64::MAX / r,
            a,
            at,
            nr: rows.len(),
        }
    }

    /// `y = A x`, counted as `mat_vec`.
    pub(super) fn mat_vec(&self, x: &[u64], y: &mut [u64], nat: &mut Nat) {
        self.a.apply(x, y, self.r, self.bar, None);
        nat.add += self.a.tot_len;
        nat.mul += self.a.tot_nonu;
    }

    /// `z = Aᵀ y`, counted as `mat_t_vec` (rows with `y = 0` are not charged).
    pub(super) fn mat_t_vec(&self, y: &[u64], z: &mut [u64], nat: &mut Nat) {
        let at = self.at.as_ref().expect("transpose built");
        at.apply(y, z, self.r, self.bar, None);
        let (mut add, mut mul) = (0u64, 0u64);
        for (i, &yv) in y.iter().enumerate() {
            if yv != 0 {
                add += self.a.len[i] as u64;
                mul += self.a.nonu[i] as u64;
            }
        }
        nat.add += add;
        nat.mul += mul;
    }

    /// `out = AᵀDA v`, counted as `m_apply`.
    pub(super) fn m_apply(
        &self,
        d: (&[u64], &[u64]),
        v: &[u64],
        tmp: &mut [u64],
        out: &mut [u64],
        nat: &mut Nat,
    ) {
        self.a.apply(v, tmp, self.r, self.bar, Some(d));
        nat.add += self.a.tot_len;
        nat.mul += self.a.tot_nonu + self.nr as u64;
        self.mat_t_vec(tmp, out, nat);
    }
}

pub(super) fn diag_shoup(d: &[u64], r: u64) -> Vec<u64> {
    d.iter().map(|&x| shoup_pre(x, r)).collect()
}

/// Berlekamp–Massey, as `ic_control`'s, with `u128` dot products.
pub(super) fn berlekamp_massey(s: &[u64], r: u64, nat: &mut Nat) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut binv = 1u64;
    for n in 0..s.len() {
        let terms = l.min(c.len() - 1);
        nat.mul += terms as u64;
        nat.add += terms as u64;
        let d = dot_mod(
            s[n],
            c[1..=terms]
                .iter()
                .zip(s[n - terms..n].iter().rev())
                .map(|(&a, &b)| (a, b)),
            r,
        );
        if d == 0 {
            m += 1;
            continue;
        }
        let coef = {
            nat.mul += 1;
            mulmod(d, binv, r)
        };
        let t = c.clone();
        if c.len() < b.len() + m {
            c.resize(b.len() + m, 0);
        }
        let cs = shoup_pre(coef, r);
        nat.mul += b.len() as u64;
        nat.add += b.len() as u64;
        for (i, &bv) in b.iter().enumerate() {
            let prod = fold(shoup_mul(coef, cs, bv, r), r);
            c[i + m] = subm(c[i + m], prod, r);
        }
        if 2 * l <= n {
            l = n + 1 - l;
            b = t;
            nat.mul += pivot_inversion_steps(r);
            binv = invm_fast(d, r);
            m = 1;
        } else {
            m += 1;
        }
    }
    c.truncate(l + 1);
    c.resize(l + 1, 0);
    c
}

/// Solve `A x = c` by Wiedemann on `AᵀDA x = AᵀD c`; as `ic_control::wiedemann`.
fn wiedemann(
    rows: &[Row],
    ncols: usize,
    r: u64,
    rng: &mut StdRng,
    dense_u: bool,
    nat: &mut Nat,
) -> Option<Vec<u64>> {
    let n0 = *nat;
    let out = wiedemann_solve(rows, ncols, r, rng, dense_u, nat);
    la_hook(n0, *nat, out)
}

/// The identity outside tests; under `cfg(test)`, [`la_test_hook`] records
/// each solve's work and can drop its answer to force the fallback path.
#[cfg(not(test))]
#[inline(always)]
fn la_hook<T>(_n0: Nat, _n1: Nat, out: Option<T>) -> Option<T> {
    out
}

#[cfg(test)]
fn la_hook<T>(n0: Nat, n1: Nat, out: Option<T>) -> Option<T> {
    la_test_hook::after(n0, n1, out)
}

/// Test hook on the solves of [`run_ic_ext`] (per thread, off by default):
/// every solve's native work is summed as it is performed, and the first
/// `FAIL` solves have their answer dropped after doing (and counting) the
/// work, as a solve that found no solution would.
#[cfg(test)]
mod la_test_hook {
    use super::Nat;
    use std::cell::Cell;

    thread_local! {
        pub static FAIL: Cell<u32> = const { Cell::new(0) };
        pub static CALLS: Cell<u32> = const { Cell::new(0) };
        pub static WORK: Cell<Nat> = const { Cell::new(Nat { mul: 0, add: 0 }) };
    }

    /// Arm the hook: the next `fail` solves fail; counters reset.
    pub fn arm(fail: u32) {
        FAIL.with(|f| f.set(fail));
        CALLS.with(|c| c.set(0));
        WORK.with(|w| w.set(Nat::default()));
    }

    pub fn after<T>(n0: Nat, n1: Nat, out: Option<T>) -> Option<T> {
        CALLS.with(|c| c.set(c.get() + 1));
        WORK.with(|w| {
            let mut x = w.get();
            x.mul += n1.mul - n0.mul;
            x.add += n1.add - n0.add;
            w.set(x);
        });
        FAIL.with(|f| match f.get() {
            0 => out,
            k => {
                f.set(k - 1);
                None
            }
        })
    }
}

fn wiedemann_solve(
    rows: &[Row],
    ncols: usize,
    r: u64,
    rng: &mut StdRng,
    dense_u: bool,
    nat: &mut Nat,
) -> Option<Vec<u64>> {
    let nr = rows.len();
    let d: Vec<u64> = (0..nr).map(|_| rng.gen_range(1..r)).collect();
    let ds = diag_shoup(&d, r);
    let sys = Sys::new(rows, ncols, r, true);
    let mut tmp = vec![0u64; nr];
    for ((t, row), &di) in tmp.iter_mut().zip(rows.iter()).zip(d.iter()) {
        nat.mul += 1;
        *t = mulmod(row.1, di, r);
    }
    let mut bp = vec![0u64; ncols];
    sys.mat_t_vec(&tmp, &mut bp, nat);
    let mut proj: Vec<(usize, u64)> = Vec::new();
    if dense_u || ncols <= 16 {
        proj.extend((0..ncols).map(|i| (i, rng.gen_range(1..r))));
    } else {
        for _ in 0..16 {
            proj.push((rng.gen_range(0..ncols), rng.gen_range(1..r)));
        }
    }
    let len = 2 * ncols + 2;
    let mut seq = Vec::with_capacity(len);
    let mut v = bp.clone();
    let mut w = vec![0u64; ncols];
    for _ in 0..len {
        nat.mul += proj.len() as u64;
        nat.add += proj.len() as u64;
        seq.push(dot_mod(0, proj.iter().map(|&(i, uv)| (uv, v[i])), r));
        sys.m_apply((&d, &ds), &v, &mut tmp, &mut w, nat);
        std::mem::swap(&mut v, &mut w);
    }
    let c = berlekamp_massey(&seq, r, nat);
    let l = c.len() - 1;
    if l == 0 || c[l] == 0 {
        return None;
    }
    let mut acc = vec![0u64; ncols];
    let mut v = bp.clone();
    for j in 0..l {
        let coef = c[l - 1 - j];
        let cs = shoup_pre(coef, r);
        nat.mul += ncols as u64;
        nat.add += ncols as u64;
        for (a, &vi) in acc.iter_mut().zip(v.iter()) {
            *a = addm(*a, fold(shoup_mul(coef, cs, vi, r), r), r);
        }
        if j + 1 < l {
            sys.m_apply((&d, &ds), &v, &mut tmp, &mut w, nat);
            std::mem::swap(&mut v, &mut w);
        }
    }
    nat.mul += pivot_inversion_steps(r);
    let sc = subm(0, invm_fast(c[l], r), r);
    let ss = shoup_pre(sc, r);
    nat.mul += ncols as u64;
    for a in acc.iter_mut() {
        *a = fold(shoup_mul(sc, ss, *a, r), r);
    }
    let mut ax = vec![0u64; nr];
    sys.mat_vec(&acc, &mut ax, nat);
    if ax.iter().zip(rows.iter()).all(|(a, row)| *a == row.1) {
        Some(acc)
    } else {
        None
    }
}

/// `x[ct]` for `A x = c`; as `ic_control::wiedemann_coord`.
fn wiedemann_coord(
    rows: &[Row],
    ncols: usize,
    ct: usize,
    r: u64,
    rng: &mut StdRng,
    square: bool,
    nat: &mut Nat,
) -> Option<u64> {
    let n0 = *nat;
    let out = wiedemann_coord_solve(rows, ncols, ct, r, rng, square, nat);
    la_hook(n0, *nat, out)
}

fn wiedemann_coord_solve(
    rows: &[Row],
    ncols: usize,
    ct: usize,
    r: u64,
    rng: &mut StdRng,
    square: bool,
    nat: &mut Nat,
) -> Option<u64> {
    let len = 2 * ncols + 2;
    let mut seq = Vec::with_capacity(len);
    if square {
        if rows.len() < ncols {
            return None;
        }
        let mut idx: Vec<usize> = (0..rows.len()).collect();
        for i in 0..ncols {
            let j = rng.gen_range(i..idx.len());
            idx.swap(i, j);
        }
        let sub: Vec<Row> = idx[..ncols].iter().map(|&i| rows[i].clone()).collect();
        let sys = Sys::new(&sub, ncols, r, false);
        let mut v: Vec<u64> = sub.iter().map(|row| row.1).collect();
        let mut w = vec![0u64; ncols];
        for _ in 0..len {
            seq.push(v[ct]);
            sys.mat_vec(&v, &mut w, nat);
            std::mem::swap(&mut v, &mut w);
        }
    } else {
        let nr = rows.len();
        let d: Vec<u64> = (0..nr).map(|_| rng.gen_range(1..r)).collect();
        let ds = diag_shoup(&d, r);
        let sys = Sys::new(rows, ncols, r, true);
        let mut tmp = vec![0u64; nr];
        for ((t, row), &di) in tmp.iter_mut().zip(rows.iter()).zip(d.iter()) {
            nat.mul += 1;
            *t = mulmod(row.1, di, r);
        }
        let mut v = vec![0u64; ncols];
        sys.mat_t_vec(&tmp, &mut v, nat);
        let mut w = vec![0u64; ncols];
        for _ in 0..len {
            seq.push(v[ct]);
            sys.m_apply((&d, &ds), &v, &mut tmp, &mut w, nat);
            std::mem::swap(&mut v, &mut w);
        }
    }
    let c = berlekamp_massey(&seq, r, nat);
    let l = c.len() - 1;
    if l == 0 || c[l] == 0 {
        return None;
    }
    nat.mul += l as u64;
    nat.add += l as u64;
    let acc = dot_mod(0, (0..l).map(|j| (c[l - 1 - j], seq[j])), r);
    nat.mul += pivot_inversion_steps(r) + 1;
    Some(mulmod(acc, subm(0, invm_fast(c[l], r), r), r))
}

// ── rho ─────────────────────────────────────────────────────────────────

#[derive(Clone, Debug, Default)]
pub struct RhoOut {
    pub p: u64,
    pub genus: u32,
    pub recovered: Option<u64>,
    pub certified: bool,
    pub group: GroupOps,
    pub walk_ops: u64,
    pub cantor_mul: u64,
    pub cantor_inv: u64,
    /// Canonicalisations (the walk's per-step native work).
    pub native: u64,
    /// The walk's other counted native work (`RhoResult::work_native`: the
    /// short-cycle window's and Brent's compares), summed.  Not in `native`.
    pub compares: u64,
    pub steps: u64,
    pub wall_ns: u64,
    /// The group law the walk ran under.
    pub law: GroupLaw,
    /// Group operations taken on the selected law's fast path (any
    /// `GroupLaw` but `Cantor`).
    pub fast_ops: u64,
    /// Group operations delegated to `JCurve::cantor` because the input was
    /// degenerate.  Their field work is inside `cantor_mul` / `cantor_inv`.
    pub fallback_ops: u64,
    /// Group operations with an identity operand (no field work).
    pub trivial_ops: u64,
}

impl RhoOut {
    pub fn group_ops(&self) -> u64 {
        self.group.adds + self.group.doubles
    }
}

/// Negation-map rho on the order-`r` subgroup (`rho_reference_walk`,
/// `RhoWalk::negation()`), certified by an independent `[k]G`.
pub fn run_rho(inst: &Instance, seed: u64) -> RhoOut {
    run_rho_walk(inst, seed, RhoWalk::negation())
}

/// [`run_rho`] with the walk chosen (`RhoWalk::plain()` for the walk on
/// points).  `native` is the walk's canonicalisations, floored at one per
/// step, as in [`run_rho`].
pub fn run_rho_walk(inst: &Instance, seed: u64, walk: RhoWalk) -> RhoOut {
    run_rho_policy(inst, seed, walk, WalkPolicy::legacy())
}

/// [`run_rho_walk`] under a [`WalkPolicy`]. `WalkPolicy::legacy()` is
/// `run_rho_walk` exactly (`rho_reference_walk` is that policy). Used for the
/// leaner references: negation with `cycle_window = 0` and Brent detection
/// (arm B), and the plain walk with `cycle_window = 0` (arm Q).
pub fn run_rho_policy(inst: &Instance, seed: u64, walk: RhoWalk, policy: WalkPolicy) -> RhoOut {
    run_rho_policy_law(inst, seed, walk, policy, GroupLaw::Cantor)
}

/// [`run_rho_policy`] under a chosen [`GroupLaw`].  `GroupLaw::Cantor` is
/// [`run_rho_policy`], count for count — `GroupLaw::law_for` returns `None`
/// and the walk runs on `inst.curve` exactly as before.  Under any other law
/// the walk is the same walk on the same divisors ([`FastJ`] and [`NagaoJ`]
/// both return `JCurve::cantor`'s result), so `steps`, `group_ops`,
/// `walk_ops` and the recovered log are identical; only `cantor_mul` /
/// `cantor_inv` change, to the fast path's and the fallback's executed `F_p`
/// work.  `RhoOut::law` records the law that actually ran.
pub fn run_rho_policy_law(
    inst: &Instance,
    seed: u64,
    walk: RhoWalk,
    policy: WalkPolicy,
    law: GroupLaw,
) -> RhoOut {
    let fast = law.law_for(&inst.curve);
    let (fm0, fi0) = (inst.curve.fmul(), inst.curve.finv());
    let max_steps = (60.0 * (inst.r as f64).sqrt()) as u64 + 10_000;
    macro_rules! walk_on {
        ($grp:expr) => {
            if walk.negation {
                rho_walk_with_policy(
                    $grp,
                    &NegationClasses { r: inst.r },
                    inst.g,
                    inst.target,
                    inst.r,
                    seed,
                    max_steps,
                    walk,
                    policy,
                )
            } else {
                rho_walk_with_policy(
                    $grp,
                    &PointClasses,
                    inst.g,
                    inst.target,
                    inst.r,
                    seed,
                    max_steps,
                    walk,
                    policy,
                )
            }
        };
    }
    let rr = match fast.as_ref() {
        Some(lj) => walk_on!(lj),
        None => walk_on!(&inst.curve),
    };
    let (cm, ci) = match fast.as_ref() {
        Some(lj) => law_field_work(lj),
        None => (inst.curve.fmul() - fm0, inst.curve.finv() - fi0),
    };
    let ft = fast.as_ref().map(LawJ::tally).unwrap_or_default();
    let certified = rr
        .recovered
        .map(|d| inst.curve.mul_rtl(inst.g, d) == inst.target)
        .unwrap_or(false);
    RhoOut {
        p: inst.p,
        genus: inst.genus,
        recovered: rr.recovered,
        certified,
        group: rr.group_ops,
        walk_ops: rr.counters.get("walk_operations").copied().unwrap_or(0),
        cantor_mul: cm,
        cantor_inv: ci,
        native: rr
            .counters
            .get("canonicalisations_uncharged")
            .copied()
            .unwrap_or(0)
            .max(rr.steps),
        // Only the window's and Brent's compares: `work_native` also holds
        // the jump-selection tallies (and a `counted:` marker) since ic_boundary
        // 3783ff5346f, which this field never meant to sum.
        compares: [super::ic_boundary::WINDOW_WORD_OPS, super::ic_boundary::BRENT_WORD_OPS]
            .iter()
            .filter_map(|k| rr.work_native.get(*k))
            .sum(),
        steps: rr.steps,
        wall_ns: rr.wall_ns,
        law: match fast.as_ref() {
            Some(lj) => lj.law(),
            None => GroupLaw::Cantor,
        },
        fast_ops: ft.fast_ops,
        fallback_ops: ft.fallback_ops,
        trivial_ops: ft.trivial_ops,
    }
}

#[cfg(test)]
mod tests {

    /// A failed solve falls back once per attempt, and the Wiedemann work of
    /// the attempt is counted once (research/block_lanczos_pretest_20261120:
    /// a duplicated fallback block re-ran the solve and merged the cumulative
    /// `w_nat` twice).  The hook fails the first solves of the run, so each
    /// path below fails its first attempt outright and certifies later.
    #[test]
    fn failed_solve_counts_wiedemann_work_once() {
        let inst = first_instance(131, 3);
        let sge = Some(SgeParams {
            w_max: 4,
            fill_max: 1.5,
        });
        let coord = IcExt {
            coord_square: true,
            ..IcExt::default()
        };
        let sge_coord = IcExt {
            sge_coord: true,
            ..coord
        };
        // (label, sge, ext, solves per attempt: coordinate + fallback, or one)
        for (label, sge, ext, per_attempt) in [
            ("plain", None, IcExt::default(), 1u32),
            ("sge", sge, IcExt::default(), 1),
            ("coord", None, coord, 2),
            ("sge_coord", sge, sge_coord, 2),
        ] {
            let prm = IcParams {
                arm: Arm::DoubleLp,
                nb: fb_size_2lp(131, 3, 2.0),
                seed: 5,
                max_trials: 5_000_000,
                restart: restart_sqrt(inst.r),
                prefilter: true,
                verify_relations: false,
                sge,
            };
            la_test_hook::arm(per_attempt);
            let x = run_ic_ext(&inst, prm, ext);
            la_test_hook::FAIL.with(|f| f.set(0));
            let calls = la_test_hook::CALLS.with(|c| c.get());
            let work = la_test_hook::WORK.with(|w| w.get());
            assert!(x.certified, "{label}");
            assert_eq!(
                x.recovered.unwrap() % inst.r,
                inst.t_secret % inst.r,
                "{label}"
            );
            assert!(x.attempts >= 2, "{label}: the first attempt must fail");
            if per_attempt == 2 {
                assert!(x.la_fallbacks >= 1, "{label}");
            }
            // One fallback per failed attempt, no second solve: a certifying
            // run has per_attempt solves for every failed attempt, then one
            // or two in the attempt that certified.
            let failed = x.attempts - 1;
            assert!(
                calls > per_attempt * failed && calls <= per_attempt * x.attempts,
                "{label}: {calls} solves over {} attempts",
                x.attempts
            );
            // The tally is the work performed, counted once.
            assert_eq!(x.la_wied, work, "{label}");
            let parts = [x.la_graph, x.la_peel, x.la_sel, x.la_sge, x.la_wied];
            assert_eq!(
                x.la.mul,
                parts.iter().map(|n| n.mul).sum::<u64>(),
                "{label}"
            );
        }
    }

    /// The default extension is the frozen instrument: every count equal.
    #[test]
    fn ext_default_is_run_ic_count_for_count() {
        for (p, g) in [(131u64, 3u32), (131, 4), (257, 3)] {
            let inst = first_instance(p, g);
            let prm = IcParams {
                arm: Arm::DoubleLp,
                nb: fb_size_2lp(p, g, 2.0),
                seed: 5,
                max_trials: 5_000_000,
                restart: restart_sqrt(inst.r),
                prefilter: true,
                verify_relations: false,
                sge: None,
            };
            let a = run_ic(&inst, prm);
            let b = run_ic_ext(&inst, prm, IcExt::default());
            assert_eq!(
                (
                    a.trials,
                    a.relations,
                    a.group_ops(),
                    a.rel,
                    a.la,
                    a.verify_ops,
                    a.recovered
                ),
                (
                    b.trials,
                    b.relations,
                    b.group_ops(),
                    b.rel,
                    b.la,
                    b.verify_ops,
                    b.recovered
                )
            );
        }
    }

    /// Coordinate Wiedemann and the unit-T walk certify at genus 3 and 4, alone
    /// and together, and the coordinate solve spends fewer LA multiplications.
    #[test]
    fn ext_arms_certify_at_genus_3_and_4() {
        for (p, g) in [(131u64, 3u32), (131, 4), (257, 4)] {
            let inst = first_instance(p, g);
            let prm = IcParams {
                arm: Arm::DoubleLp,
                nb: fb_size_2lp(p, g, 2.0),
                seed: 9,
                max_trials: 5_000_000,
                restart: restart_sqrt(inst.r),
                prefilter: true,
                verify_relations: true,
                sge: None,
            };
            let base = run_ic(&inst, prm);
            for ext in [
                IcExt {
                    coord_square: true,
                    unit_t: false,
                    ferrari: false,
                    sge_coord: false,
                },
                IcExt {
                    coord_square: false,
                    unit_t: true,
                    ferrari: false,
                    sge_coord: false,
                },
                IcExt {
                    coord_square: true,
                    unit_t: true,
                    ferrari: false,
                    sge_coord: false,
                },
            ] {
                let x = run_ic_ext(&inst, prm, ext);
                assert!(x.certified, "p={p} g={g} {ext:?}");
                assert_eq!(x.bad_relations, 0);
                assert_eq!(x.recovered.unwrap() % inst.r, inst.t_secret % inst.r);
                if ext
                    == (IcExt {
                        coord_square: true,
                        unit_t: false,
                        ferrari: false,
                        sge_coord: false,
                    })
                {
                    assert_eq!(x.relations, base.relations);
                    if x.la_fallbacks == 0 {
                        assert!(x.la_wied.mul < base.la_wied.mul, "p={p} g={g}");
                    }
                }
            }
        }
    }
    use super::*;
    use crate::cryptanalysis::chained_transfer::hyper64::H64Curve;

    /// For odd-degree `f`, a reducible `f` gives an even `#J` (2-torsion), so a
    /// prime-order search may skip it; an irreducible `f` gives an odd `#J`.
    #[test]
    fn reducible_f_gives_even_jacobian_order() {
        let (mut red, mut irr) = (0, 0);
        for &(p, g) in &[(131u64, 3u32), (131, 4), (257, 4)] {
            for cs in 1..120u64 {
                let f = random_f(p, g, cs);
                let Ok(curve) = JCurve::new(p, g, &f) else {
                    continue;
                };
                let Ok(order) = curve.jacobian_order(cs) else {
                    continue;
                };
                if f_irreducible(p, &f) {
                    irr += 1;
                    assert_eq!(order % 2, 1, "p={p} g={g} cs={cs}: irreducible f, even #J");
                } else {
                    red += 1;
                    assert_eq!(order % 2, 0, "p={p} g={g} cs={cs}: reducible f, odd #J");
                }
            }
        }
        assert!(red > 50 && irr > 10, "red {red} irr {irr}");
    }

    /// Every monic quartic with a non-zero square discriminant over small
    /// primes (both residue classes of p mod 3, with and without a
    /// single-exponent cube root): a decided Ferrari answer equals brute
    /// force, roots included, and most candidates are decided.
    #[test]
    fn ferrari_matches_brute_force_on_every_square_disc_quartic() {
        let mut rates = Vec::new();
        for p in [5u64, 7, 11, 13, 17, 19, 23] {
            let mut chi = vec![-1i8; p as usize];
            chi[0] = 0;
            for y in 1..=(p - 1) / 2 {
                chi[(y * y % p) as usize] = 1;
            }
            let mut n = Nat::default();
            let co = CubicOracle::new(p, &mut n);
            let (mut decided, mut total) = (0u64, 0u64);
            for c0 in 0..p {
                for c1 in 0..p {
                    for c2 in 0..p {
                        for c3 in 0..p {
                            let u = vec![c0, c1, c2, c3, 1];
                            if disc_character(p, &u, &chi, &mut n) != 1 {
                                continue;
                            }
                            total += 1;
                            let truth: Vec<u64> = (0..p)
                                .filter(|&x| {
                                    (((((x + c3) % p * x + c2) % p) * x + c1) % p * x + c0) % p == 0
                                })
                                .collect();
                            match ferrari_split(&co, p, &u, &mut n) {
                                None => {}
                                Some(None) => {
                                    decided += 1;
                                    assert_ne!(truth.len(), 4, "p={p} u={u:?} split but rejected");
                                }
                                Some(Some(r)) => {
                                    decided += 1;
                                    assert_eq!(r, truth, "p={p} u={u:?}");
                                }
                            }
                        }
                    }
                }
            }
            eprintln!("ferrari p={p}: decided {decided} of {total}");
            rates.push((p, decided, total));
        }
        // Correctness is asserted above for every prime; the fast path must
        // decide most candidates once p is not tiny (degenerate quartics, with
        // P' = 0 or b1 = b2, fall back to the exact baseline by design).
        for (p, decided, total) in rates {
            assert!(
                p < 11 || decided * 2 >= total,
                "p={p}: decided only {decided} of {total}"
            );
        }
    }

    /// `sge_coord` (merge, then the coordinate solve on a square subset of the
    /// reduced matrix) certifies at genus 3 and 4, reproduces the relation
    /// phase of arm w, and where the merge shrank the matrix and neither run
    /// fell back it spends fewer LA multiplications than arm w.
    #[test]
    fn sge_coord_certifies_and_cuts_la() {
        let w = IcExt {
            coord_square: true,
            unit_t: true,
            ferrari: false,
            sge_coord: false,
        };
        let s = IcExt {
            sge_coord: true,
            ..w
        };
        let mut shrank = 0;
        for (p, g) in [(131u64, 3u32), (257, 3), (131, 4), (257, 4)] {
            let inst = first_instance(p, g);
            for sp in [
                SgeParams {
                    w_max: 4,
                    fill_max: 1.5,
                },
                SgeParams {
                    w_max: 8,
                    fill_max: 3.0,
                },
            ] {
                let mut prm = prm(p, g, Arm::DoubleLp, true, None);
                prm.verify_relations = true;
                prm.restart = restart_sqrt(inst.r);
                let a = run_ic_ext(&inst, prm, w);
                prm.sge = Some(sp);
                let b = run_ic_ext(&inst, prm, s);
                let tag = format!("p={p} g={g} {sp:?}");
                assert!(b.certified && b.bad_relations == 0, "{tag}");
                assert_eq!(b.recovered.unwrap() % inst.r, inst.t_secret % inst.r);
                assert_eq!(
                    b.la.mul,
                    b.la_graph.mul + b.la_peel.mul + b.la_sge.mul + b.la_wied.mul
                );
                if b.attempts == a.attempts && b.relations == a.relations {
                    assert_eq!((b.sge.rows_in, b.sge.cols_in), (b.core_rows, b.core_cols));
                    eprintln!(
                        "sge_coord {tag}: cols {}->{} nnz {}->{} generic {}->{} fb {}/{} \
                         la_wied mul {} add {} (w: {} {}) la mul {} (w {})",
                        b.sge.cols_in,
                        b.sge.cols_out,
                        b.sge.nnz_in,
                        b.sge.nnz_out,
                        b.sge.generic_in,
                        b.sge.generic_out,
                        b.la_fallbacks,
                        a.la_fallbacks,
                        b.la_wied.mul,
                        b.la_wied.add,
                        a.la_wied.mul,
                        a.la_wied.add,
                        b.la.mul,
                        a.la.mul
                    );
                    if b.sge.cols_out * 10 <= b.sge.cols_in * 8
                        && b.la_fallbacks == 0
                        && a.la_fallbacks == 0
                    {
                        shrank += 1;
                        assert!(b.la_wied.mul < a.la_wied.mul, "{tag}");
                    }
                }
            }
        }
        eprintln!("sge_coord: matrices shrunk by 20% or more in {shrank} runs");
    }

    /// The Ferrari arm certifies at genus 4 and spends fewer relation-phase
    /// multiplications per trial than the same arm without it.
    #[test]
    fn ferrari_arm_certifies_and_cuts_relation_work() {
        for p in [131u64, 257] {
            let inst = first_instance(p, 4);
            let prm = IcParams {
                arm: Arm::DoubleLp,
                nb: fb_size_2lp(p, 4, 2.0),
                seed: 9,
                max_trials: 5_000_000,
                restart: restart_sqrt(inst.r),
                prefilter: true,
                verify_relations: true,
                sge: None,
            };
            let base = IcExt {
                coord_square: true,
                unit_t: true,
                ferrari: false,
                sge_coord: false,
            };
            let fer = IcExt {
                ferrari: true,
                ..base
            };
            let a = run_ic_ext(&inst, prm, base);
            let b = run_ic_ext(&inst, prm, fer);
            assert!(b.certified && b.bad_relations == 0, "p={p}");
            assert_eq!(b.recovered.unwrap() % inst.r, inst.t_secret % inst.r);
            let per = |x: &IcResult| x.rel.mul as f64 / x.trials as f64;
            assert!(per(&b) < per(&a), "p={p}: {} vs {}", per(&b), per(&a));
        }
    }

    fn first_instance(p: u64, g: u32) -> Instance {
        for cs in 1..400u64 {
            if let Ok(i) = make_instance(p, g, cs, 7, 64) {
                return i;
            }
        }
        panic!("no instance at p = {p}, g = {g}");
    }

    /// The group law agrees with `H64Curve` divisor for divisor (g ≤ 3).
    #[test]
    fn cantor_matches_hyper64() {
        for (p, g) in [(131u64, 2u32), (131, 3), (1031, 3)] {
            let f = (1..50)
                .map(|s| random_f(p, g, s))
                .find(|f| JCurve::new(p, g, f).is_ok())
                .unwrap();
            let c = JCurve::new(p, g, &f).unwrap();
            let h = H64Curve::new(p, g, &f).unwrap();
            let mut st = 11u64;
            let mut pair = || {
                let (mut a, mut ha) = (
                    JDiv::IDENTITY,
                    h.cantor(Default::default(), Default::default()),
                );
                let mut placed = 0;
                while placed < g {
                    st = st.wrapping_add(0x9E37_79B9_7F4A_7C15);
                    let x = mix64(st) % p;
                    let Some(y) = sqrt_mod(c.k.eval(&c.f, x), p) else {
                        continue;
                    };
                    a = c.cantor(a, c.point(x, y).unwrap());
                    ha = h.cantor(ha, h.point(x, y).unwrap());
                    placed += 1;
                }
                (a, ha)
            };
            let (mut a, mut ha) = pair();
            for i in 0..200 {
                assert_eq!(c.u_coeffs(&a), ha.u_coeffs(), "u at step {i}");
                let mut hv = ha.v_coeffs();
                hv.resize(a.deg as usize, 0);
                assert_eq!(c.v_coeffs(&a), hv, "v at step {i}");
                assert!(c.is_valid(&a));
                let (b, hb) = pair();
                a = if i % 3 == 0 {
                    c.cantor(a, a)
                } else {
                    c.cantor(a, b)
                };
                ha = if i % 3 == 0 {
                    h.cantor(ha, ha)
                } else {
                    h.cantor(ha, hb)
                };
            }
        }
    }

    /// Group axioms at every genus, including sums with common support.
    #[test]
    fn group_axioms_all_genera() {
        for g in 2..=5u32 {
            let p = 67;
            let f = (1..50)
                .map(|s| random_f(p, g, s))
                .find(|f| JCurve::new(p, g, f).is_ok())
                .unwrap();
            let c = JCurve::new(p, g, &f).unwrap();
            let mut st = 5u64;
            for _ in 0..60 {
                let a = c.random_divisor(&mut st);
                let b = c.random_divisor(&mut st);
                let d = c.random_divisor(&mut st);
                let ab = c.cantor(a, b);
                assert!(c.is_valid(&ab));
                assert_eq!(ab, c.cantor(b, a));
                assert_eq!(c.cantor(ab, d), c.cantor(a, c.cantor(b, d)));
                assert!(c.cantor(a, c.negate(a)).is_identity());
                let a2 = c.cantor(a, a);
                assert_eq!(c.cantor(a2, a), c.mul_ltr(a, 3));
                assert_eq!(c.mul_ltr(a, 1000), c.mul_rtl(a, 1000));
                // common support: (a + b) + (a − b) = 2a
                assert_eq!(c.cantor(ab, c.cantor(a, c.negate(b))), a2);
            }
        }
    }

    // An independent `#J`: `N_1 … N_g` by brute force over `F_{p^k}` and the
    // Newton identities.  Test support only.
    fn ext_mul(a: &[u64], b: &[u64], m: &[u64], p: u64) -> Vec<u64> {
        let k = m.len() - 1;
        let mut t = vec![0u64; 2 * k - 1];
        for i in 0..k {
            for j in 0..k {
                t[i + j] = (t[i + j] + a[i] * b[j]) % p;
            }
        }
        for i in (k..2 * k - 1).rev() {
            let c = t[i];
            for j in 0..k {
                t[i - k + j] = (t[i - k + j] + (p - m[j]) * c) % p;
            }
        }
        t.truncate(k);
        t
    }
    fn ext_pow(a: &[u64], mut e: u64, m: &[u64], p: u64) -> Vec<u64> {
        let k = m.len() - 1;
        let mut r = vec![0u64; k];
        r[0] = 1;
        let mut b = a.to_vec();
        while e > 0 {
            if e & 1 == 1 {
                r = ext_mul(&r, &b, m, p);
            }
            b = ext_mul(&b, &b, m, p);
            e >>= 1;
        }
        r
    }
    fn irreducible(p: u64, k: usize) -> Vec<u64> {
        // Trial division by every monic polynomial of degree 1..=k/2.
        let mut nat = Nat::default();
        let mut st = 99u64;
        loop {
            st = st.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut m: Vec<u64> = (0..k).map(|i| mix64(st ^ (i as u64 * 77)) % p).collect();
            m.push(1);
            let mut reducible = false;
            for dd in 1..=k / 2 {
                for idx in 0..p.pow(dd as u32) {
                    let mut d: Vec<u64> = Vec::new();
                    let mut t = idx;
                    for _ in 0..dd {
                        d.push(t % p);
                        t /= p;
                    }
                    d.push(1);
                    if vrem(p, &m, &d, &mut nat).is_empty() {
                        reducible = true;
                    }
                }
            }
            if !reducible {
                return m;
            }
        }
    }
    fn brute_order(p: u64, g: usize, f: &[u64]) -> i128 {
        let mut s = Vec::new();
        for k in 1..=g {
            let m = irreducible(p, k);
            let q = (0..k).fold(1u64, |a, _| a * p);
            let mut n = 1i128;
            for idx in 0..q {
                let mut x = vec![0u64; k];
                let mut t = idx;
                for c in x.iter_mut() {
                    *c = t % p;
                    t /= p;
                }
                let mut acc = vec![0u64; k];
                for &cf in f.iter().rev() {
                    acc = ext_mul(&acc, &x, &m, p);
                    acc[0] = (acc[0] + cf) % p;
                }
                if acc.iter().all(|&c| c == 0) {
                    n += 1;
                } else {
                    let e = ext_pow(&acc, (q - 1) / 2, &m, p);
                    if e[0] == 1 && e[1..].iter().all(|&c| c == 0) {
                        n += 2;
                    }
                }
            }
            s.push(n - q as i128 - 1);
        }
        let pp = p as i128;
        let mut c = vec![0i128; g + 1];
        c[0] = 1;
        for k in 1..=g {
            let num: i128 = (1..=k).map(|i| s[i - 1] * c[k - i]).sum();
            assert_eq!(num % k as i128, 0);
            c[k] = num / k as i128;
        }
        (0..=g)
            .map(|i| c[i] * if i < g { 1 + pp.pow((g - i) as u32) } else { 1 })
            .sum()
    }

    /// `jacobian_order` against the brute-force zeta function (genus 2, 3,
    /// 4, at primes where the Weil window holds one multiple of the
    /// exponent), and the brute-force order annihilating random divisors at
    /// genus 4 and 5.
    #[test]
    fn order_matches_brute_force_zeta() {
        for (p, g) in [(31u64, 2usize), (37, 2), (17, 3), (19, 3), (29, 4)] {
            let want = if g == 4 { 1 } else { 3 };
            let mut done = 0;
            for cs in 1..400u64 {
                let f = random_f(p, g as u32, cs);
                let Ok(c) = JCurve::new(p, g as u32, &f) else {
                    continue;
                };
                let Ok(n) = c.jacobian_order(cs) else {
                    continue;
                };
                assert_eq!(
                    i128::from(n),
                    brute_order(p, g, &f),
                    "p = {p}, g = {g}, seed {cs}"
                );
                done += 1;
                if done == want {
                    break;
                }
            }
            assert_eq!(done, want, "too few determined orders at p = {p}, g = {g}");
        }
        for (p, g) in [(5u64, 4usize), (7, 4), (5, 5), (7, 5)] {
            let f = (1..200)
                .map(|s| random_f(p, g as u32, s))
                .find(|f| JCurve::new(p, g as u32, f).is_ok())
                .unwrap();
            let c = JCurve::new(p, g as u32, &f).unwrap();
            let n = brute_order(p, g, &f);
            assert!(n > 0);
            let mut st = 3u64;
            for _ in 0..40 {
                let d = c.random_divisor(&mut st);
                assert!(
                    c.mul_ltr(d, n as u64).is_identity(),
                    "p = {p}, g = {g}: #J = {n} does not kill a divisor"
                );
            }
        }
    }

    /// The parity prefilter: `+1` on split polynomials, `−1` with one
    /// irreducible quadratic factor, `0` on a repeated root.
    #[test]
    fn disc_character_parity() {
        let p = 103u64;
        let mut chi = vec![-1i8; p as usize];
        chi[0] = 0;
        for y in 1..p {
            chi[(y * y % p) as usize] = 1;
        }
        let nr = (2..p).find(|&a| chi[a as usize] == -1).unwrap();
        let mulp = |a: &[u64], b: &[u64]| -> Vec<u64> {
            let mut c = vec![0u64; a.len() + b.len() - 1];
            for i in 0..a.len() {
                for j in 0..b.len() {
                    c[i + j] = (c[i + j] + a[i] * b[j]) % p;
                }
            }
            c
        };
        let mut st = 1u64;
        let mut nat = Nat::default();
        for d in 2..=5usize {
            for _ in 0..300 {
                let mut roots: Vec<u64> = Vec::new();
                while roots.len() < d {
                    st = st.wrapping_add(0x9E37_79B9_7F4A_7C15);
                    let x = mix64(st) % p;
                    if !roots.contains(&x) {
                        roots.push(x);
                    }
                }
                let lin = |x: u64| vec![(p - x) % p, 1];
                let split = roots.iter().fold(vec![1u64], |acc, &x| mulp(&acc, &lin(x)));
                assert_eq!(disc_character(p, &split, &chi, &mut nat), 1);
                assert!(splits_completely(p, &split, &mut nat));
                // (x − a)² − nr is irreducible; with d − 2 distinct linear factors.
                let a = roots[0];
                let quad = vec![(a * a + p - nr) % p, (2 * (p - a)) % p, 1];
                let mixed = roots[2..].iter().fold(quad, |acc, &x| mulp(&acc, &lin(x)));
                assert_eq!(disc_character(p, &mixed, &chi, &mut nat), -1);
                // a repeated root
                let rep = roots[1..]
                    .iter()
                    .fold(lin(roots[1]), |acc, &x| mulp(&acc, &lin(x)));
                assert_eq!(disc_character(p, &rep, &chi, &mut nat), 0);
            }
        }
    }

    fn prm(p: u64, g: u32, arm: Arm, prefilter: bool, sge: Option<SgeParams>) -> IcParams {
        IcParams {
            arm,
            nb: fb_size_2lp(p, g, 2.0),
            seed: 5,
            max_trials: 5_000_000,
            restart: RESTART,
            prefilter,
            verify_relations: false,
            sge,
        }
    }

    /// `sge: None` is the frozen instrument: these counts were recorded from
    /// the source before the merge stage existed (2026-11-15) and must not
    /// move.  Fields: trials, relations, rel.mul, rel.add, cantor_mul,
    /// la.mul, la.add, la_wied.mul, core_rows, core_cols, recovered.
    #[test]
    fn sge_none_reproduces_frozen_counts() {
        #[rustfmt::skip]
        let gold: [(u64, u32, Arm, bool, u64, u64, u64, u64, u64, u64, u64, u64, usize, usize, u64); 16] = [
            (131, 2, Arm::Full, false, 145, 75, 17029, 14414, 59514, 19741, 36136, 19741, 72, 28, 2418),
            (131, 2, Arm::Full, true, 145, 75, 11374, 8034, 59514, 19741, 36136, 19741, 72, 28, 2418),
            (131, 2, Arm::DoubleLp, false, 99, 53, 11419, 9628, 55474, 2645, 3352, 2645, 32, 8, 2418),
            (131, 2, Arm::DoubleLp, true, 99, 53, 7558, 5272, 55474, 2645, 3352, 2645, 32, 8, 2418),
            (67, 3, Arm::Full, false, 4272, 39, 419722, 417673, 945740, 11597, 25023, 11597, 36, 27, 5447),
            (67, 3, Arm::Full, true, 4272, 39, 323304, 275525, 945740, 11597, 25023, 11597, 36, 27, 5447),
            (67, 3, Arm::DoubleLp, false, 4272, 39, 419722, 417673, 945740, 11597, 25023, 11597, 36, 27, 5447),
            (67, 3, Arm::DoubleLp, true, 4272, 39, 323304, 275525, 945740, 11597, 25023, 11597, 36, 27, 5447),
            (67, 4, Arm::Full, false, 1945, 39, 357024, 353828, 992336, 15695, 38397, 15695, 38, 30, 380849),
            (67, 4, Arm::Full, true, 1945, 39, 241824, 202296, 992336, 15695, 38397, 15695, 38, 30, 380849),
            (67, 4, Arm::DoubleLp, false, 1945, 39, 357024, 353828, 992336, 15695, 38397, 15695, 38, 30, 380849),
            (67, 4, Arm::DoubleLp, true, 1945, 39, 241824, 202296, 992336, 15695, 38397, 15695, 38, 30, 380849),
            (43, 5, Arm::Full, false, 2597, 35, 632387, 628324, 2205323, 13390, 37575, 13390, 35, 27, 15903666),
            (43, 5, Arm::Full, true, 2597, 35, 448821, 371486, 2205323, 13390, 37575, 13390, 35, 27, 15903666),
            (43, 5, Arm::DoubleLp, false, 2597, 35, 632387, 628324, 2205323, 13390, 37575, 13390, 35, 27, 15903666),
            (43, 5, Arm::DoubleLp, true, 2597, 35, 448821, 371486, 2205323, 13390, 37575, 13390, 35, 27, 15903666),
        ];
        let mut insts: HashMap<(u64, u32), Instance> = HashMap::new();
        for &(p, g, arm, pre, tr, rl, rm, ra, cm, lm, la, lw, cr, cc, t) in &gold {
            let inst = insts.entry((p, g)).or_insert_with(|| first_instance(p, g));
            let o = run_ic(inst, prm(p, g, arm, pre, None));
            let got = (
                o.trials,
                o.relations,
                o.rel.mul,
                o.rel.add,
                o.cantor_mul,
                o.la.mul,
                o.la.add,
                o.la_wied.mul,
                o.core_rows,
                o.core_cols,
                o.recovered,
            );
            assert_eq!(
                got,
                (tr, rl, rm, ra, cm, lm, la, lw, cr, cc, Some(t)),
                "p = {p} g = {g} {arm:?} pre = {pre}"
            );
            assert!(o.certified);
            assert_eq!(o.la_sge, Nat::default());
            assert_eq!(o.sge, SgeStats::default());
        }
    }

    /// With the merge the relation phase is identical, only the linear
    /// algebra changes, and the run certifies with the same `t`.
    #[test]
    fn sge_keeps_relation_phase_and_t() {
        let settings = [
            SgeParams {
                w_max: 2,
                fill_max: 3.0,
            },
            SgeParams {
                w_max: 4,
                fill_max: 3.0,
            },
            SgeParams {
                w_max: 8,
                fill_max: 3.0,
            },
            SgeParams {
                w_max: 8,
                fill_max: 1.0,
            },
        ];
        let mut reduced_some = false;
        for (p, g) in [
            (131u64, 2u32),
            (67, 3),
            (67, 4),
            (43, 5),
            (257, 3),
            (131, 4),
        ] {
            let inst = first_instance(p, g);
            for arm in [Arm::Full, Arm::DoubleLp] {
                let off = run_ic(&inst, prm(p, g, arm, true, None));
                assert!(off.certified);
                for sp in settings {
                    let on = run_ic(&inst, prm(p, g, arm, true, Some(sp)));
                    let tag = format!("p = {p} g = {g} {arm:?} {sp:?}");
                    assert!(on.certified, "{tag}");
                    assert_eq!(on.recovered, off.recovered, "{tag}");
                    assert_eq!(on.recovered, Some(inst.t_secret), "{tag}");
                    assert_eq!(on.trials, off.trials, "{tag}");
                    assert_eq!(on.candidates, off.candidates, "{tag}");
                    assert_eq!(on.splits, off.splits, "{tag}");
                    assert_eq!(on.relations, off.relations, "{tag}");
                    assert_eq!(on.rels_by_lp, off.rels_by_lp, "{tag}");
                    assert_eq!(on.rel, off.rel, "{tag}");
                    assert_eq!(on.group_ops(), off.group_ops(), "{tag}");
                    assert_eq!(on.cantor_mul, off.cantor_mul, "{tag}");
                    assert_eq!(on.cantor_inv, off.cantor_inv, "{tag}");
                    assert_eq!(on.attempts, off.attempts, "{tag}");
                    assert_eq!(on.la_graph, off.la_graph, "{tag}");
                    assert_eq!(on.la_peel, off.la_peel, "{tag}");
                    assert_eq!((on.core_rows, on.core_cols), (off.core_rows, off.core_cols));
                    assert_eq!(on.sge.rows_in, on.core_rows, "{tag}");
                    assert_eq!(on.sge.cols_in, on.core_cols, "{tag}");
                    assert!(on.sge.nnz_out as f64 <= sp.fill_max * on.sge.nnz_in as f64 + 1e-9);
                    assert_eq!(
                        on.la,
                        Nat {
                            mul: on.la_graph.mul + on.la_peel.mul + on.la_sge.mul + on.la_wied.mul,
                            add: on.la_graph.add
                                + on.la_peel.add
                                + on.la_sge.add
                                + on.la_wied.add
                                + (off.la.add
                                    - off.la_graph.add
                                    - off.la_peel.add
                                    - off.la_wied.add),
                        },
                        "{tag}"
                    );
                    if on.sge.cols_out < on.sge.cols_in {
                        reduced_some = true;
                    }
                }
            }
        }
        assert!(reduced_some, "the merge never removed a column");
    }

    /// The stream skip advances the generator exactly as `wiedemann` does.
    #[test]
    fn skip_draws_match_wiedemann() {
        let r = 1_000_003u64;
        for (nrow, ncol, dense) in [(30usize, 20usize, false), (30, 20, true), (12, 10, false)] {
            let mut st = 77u64;
            let rows: Vec<Row> = (0..nrow)
                .map(|_| {
                    let mut t: Vec<(u32, u64)> = (0..3)
                        .map(|_| {
                            st = st.wrapping_add(0x9E37_79B9_7F4A_7C15);
                            (
                                (mix64(st) % ncol as u64) as u32,
                                1 + mix64(st ^ 9) % (r - 1),
                            )
                        })
                        .collect();
                    t.sort_unstable_by_key(|x| x.0);
                    t.dedup_by_key(|x| x.0);
                    (t, 1)
                })
                .collect();
            let mut a = StdRng::seed_from_u64(3);
            let mut b = a.clone();
            let mut nat = Nat::default();
            let _ = wiedemann(&rows, ncol, r, &mut a, dense, &mut nat);
            skip_wiedemann_draws(&mut b, nrow, ncol, r, dense);
            assert_eq!(a.gen::<u64>(), b.gen::<u64>());
        }
    }

    /// On a random sparse system with general coefficients, the merged
    /// system has the same `t`, and its counts are charged.
    #[test]
    fn sge_preserves_t_on_random_systems() {
        let r = 1_000_000_007u64;
        // Sparse enough that columns of weight 2 and 3 exist.
        let (nrow, ncol) = (60usize, 41usize);
        let tcol = (ncol - 1) as u32;
        let mut st = 5u64;
        let mut next = || {
            st = st.wrapping_add(0x9E37_79B9_7F4A_7C15);
            mix64(st)
        };
        for trial in 0..6 {
            let x: Vec<u64> = (0..ncol).map(|_| next() % r).collect();
            let rows: Vec<Row> = (0..nrow)
                .map(|_| {
                    let k = 2 + next() % 2;
                    let mut t: Vec<(u32, u64)> = (0..k)
                        .map(|_| {
                            let c = (next() % (ncol as u64 - 1)) as u32;
                            let v = match next() % 4 {
                                0 => r - 1,
                                1 | 2 => 1,
                                _ => 1 + next() % (r - 1),
                            };
                            (c, v)
                        })
                        .collect();
                    t.push((tcol, 1 + next() % (r - 1)));
                    t.sort_unstable_by_key(|e| e.0);
                    t.dedup_by_key(|e| e.0);
                    let rhs = t
                        .iter()
                        .fold(0, |acc, &(c, v)| addm(acc, mulmod(v, x[c as usize], r), r));
                    (t, rhs)
                })
                .collect();
            for sp in [
                SgeParams {
                    w_max: 3,
                    fill_max: 2.0,
                },
                SgeParams {
                    w_max: 10,
                    fill_max: 4.0,
                },
            ] {
                let mut nat = Nat::default();
                let (red, rc, rt, s) = sge_reduce(&rows, ncol, tcol, r, sp, &mut nat);
                assert!(s.merged > 0 && nat.add > 0, "trial {trial} {s:?}");
                assert_eq!(s.rows_out, red.len());
                assert!(s.cols_out < ncol);
                assert_eq!(
                    s.rows_in - s.rows_out,
                    s.merged + s.peeled + s.empty + s.duplicates
                );
                let mut rng = StdRng::seed_from_u64(trial);
                let mut wn = Nat::default();
                let sol = wiedemann(&red, rc, r, &mut rng, false, &mut wn);
                assert_eq!(
                    sol.map(|v| v[rt as usize]),
                    Some(x[tcol as usize]),
                    "trial {trial} {sp:?}"
                );
            }
        }
    }

    /// Every arm recovers the planted logarithm at every genus; the prefilter
    /// changes the native count and nothing else.
    #[test]
    fn arms_certify_and_prefilter_is_exact() {
        for (p, g) in [(131u64, 2u32), (67, 3), (67, 4), (43, 5)] {
            let inst = first_instance(p, g);
            assert!(inst.curve.mul_ltr(inst.g, inst.r).is_identity());
            for arm in [Arm::Full, Arm::DoubleLp] {
                let mk = |prefilter: bool, verify: bool| IcParams {
                    arm,
                    nb: fb_size_2lp(p, g, 2.0),
                    seed: 5,
                    max_trials: 5_000_000,
                    restart: RESTART,
                    prefilter,
                    verify_relations: verify,
                    sge: None,
                };
                let chk = run_ic(&inst, mk(false, true));
                assert!(chk.certified, "{arm:?} p = {p} g = {g}");
                assert_eq!(chk.bad_relations, 0);
                assert_eq!(chk.recovered, Some(inst.t_secret));
                let off = run_ic(&inst, mk(false, false));
                let on = run_ic(&inst, mk(true, false));
                assert!(off.certified && on.certified);
                assert_eq!(off.recovered, on.recovered);
                assert_eq!(off.trials, on.trials);
                assert_eq!(off.relations, on.relations);
                assert_eq!(off.splits, on.splits);
                assert_eq!(off.group_ops(), on.group_ops());
                assert_eq!(off.cantor_mul, on.cantor_mul);
                assert_eq!(off.la.mul, on.la.mul);
                assert!(
                    on.rel.mul < off.rel.mul,
                    "prefilter saved nothing at g = {g}"
                );
            }
            let rho = run_rho(&inst, 3);
            assert!(rho.certified);
            assert_eq!(rho.recovered, Some(inst.t_secret));
            assert!(rho.cantor_mul > 0);
        }
    }

    // ── order methods (fast order study, 2026-11-21) ────────────────────

    /// The enumeration of `count_points(2)` as it was before the Barrett
    /// reduction: the reference every new count is compared with.
    fn count_points2_reference(c: &JCurve) -> u64 {
        let p = c.k.p;
        let mut sq = vec![false; p as usize];
        for y in 1..p {
            sq[(y * y % p) as usize] = true;
        }
        let nu = (2..p).find(|&a| !sq[a as usize]).expect("a non-residue");
        let f = &c.f;
        let mut n = 1u64;
        for a in 0..p {
            for b in 0..=(p - 1) / 2 {
                let (mut ra, mut rb) = (0u64, 0u64);
                for i in (0..f.n).rev() {
                    let na = (ra * a + nu * (rb * b % p)) % p;
                    let nb = (ra * b + rb * a) % p;
                    ra = (na + f.c[i]) % p;
                    rb = nb;
                }
                let w = if b == 0 { 1 } else { 2 };
                if ra == 0 && rb == 0 {
                    n += w;
                } else {
                    let norm = (ra * ra % p + p - nu * (rb * rb % p) % p) % p;
                    if sq[norm as usize] {
                        n += 2 * w;
                    }
                }
            }
        }
        n
    }

    #[test]
    fn count_points2_matches_reference() {
        for (p, g, cs) in [
            (67u64, 3u32, 1u64),
            (257, 3, 2),
            (1031, 3, 3),
            (1031, 4, 4),
            (2053, 2, 5),
        ] {
            let c = JCurve::new(p, g, &random_f(p, g, cs)).unwrap();
            assert_eq!(
                c.count_points(2),
                count_points2_reference(&c),
                "p={p} g={g}"
            );
        }
    }

    /// `Ok(order)` or the class of the error, for comparing routes.
    fn order_outcome(c: &JCurve, m: OrderMethod, seed: u64) -> String {
        match c.jacobian_order_with(m, seed) {
            Ok(n) => format!("ok {n}"),
            Err(e) => format!("err {}", e.split(':').next().unwrap_or("")),
        }
    }

    fn json_instances(src: &str) -> Vec<(u64, Vec<u64>, u64, u64)> {
        let v: serde_json::Value = serde_json::from_str(src).unwrap();
        v["instances"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|i| i["g"] == 3 && i["family"] == "hyperelliptic")
            .map(|i| {
                (
                    i["p"].as_u64().unwrap(),
                    i["f"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .map(|x| x.as_u64().unwrap())
                        .collect(),
                    i["order"].as_u64().unwrap(),
                    i["curve_seed"].as_u64().unwrap(),
                )
            })
            .collect()
    }

    fn check_recorded(src: &str, p_max: u64, p_min: u64) -> usize {
        let mut n = 0;
        for (p, f, order, cs) in json_instances(src) {
            if p > p_max || p < p_min {
                continue;
            }
            let c = JCurve::new(p, 3, &f).unwrap();
            assert_eq!(
                c.jacobian_order_with(OrderMethod::Bsgs1, cs),
                Ok(order),
                "bsgs1 p={p} cs={cs}"
            );
            assert_eq!(
                c.jacobian_order_with(OrderMethod::Enumerate, cs),
                Ok(order),
                "enum p={p} cs={cs}"
            );
            if p <= 1031 {
                assert_eq!(c.jacobian_order_with(OrderMethod::Bsgs2, cs), Ok(order));
            }
            n += 1;
        }
        n
    }

    #[test]
    fn bsgs1_matches_enumerate_on_recorded_instances() {
        let a = check_recorded(
            include_str!("../../research/genus_ladder_20261114/analysis.json"),
            4099,
            0,
        );
        assert_eq!(a, 28);
    }

    #[test]
    #[ignore = "minutes: enumerates p = 8209, 16411 and 32771"]
    fn bsgs1_matches_enumerate_on_scale_instances() {
        let b = check_recorded(
            include_str!("../../research/genus_ladder_scale_20261115/g3_analysis.json"),
            32771,
            0,
        );
        assert_eq!(b, 9);
    }

    /// The `--group-law fast` switch is an identity on the measurement, not
    /// on the cost: at genus 3 the rho walk and the index-calculus relation
    /// walk take exactly the same steps and return exactly the same answer
    /// under `GroupLaw::Fast` as under `GroupLaw::Cantor`, while the tallied
    /// `F_p` work falls.  Degenerate inputs fall back to `JCurve::cantor` and
    /// are counted (`fallback_ops`).
    /// research/rho_audit_rerun_B_20261229 (audit Plan B, identity control).
    #[test]
    fn group_law_fast_is_an_identity_on_steps_and_answers_g3() {
        let mut checked = 0;
        for cs in 3000..3200u64 {
            let Ok(inst) = make_instance(1031, 3, cs, 7, 8) else {
                continue;
            };
            if inst.r < 1000 {
                continue;
            }
            let c = run_rho_policy_law(
                &inst,
                11,
                RhoWalk::negation(),
                WalkPolicy::legacy(),
                GroupLaw::Cantor,
            );
            let f = run_rho_policy_law(
                &inst,
                11,
                RhoWalk::negation(),
                WalkPolicy::legacy(),
                GroupLaw::Fast,
            );
            assert_eq!(c.law, GroupLaw::Cantor);
            assert_eq!(f.law, GroupLaw::Fast, "cs={cs}");
            assert_eq!(c.steps, f.steps, "steps cs={cs}");
            assert_eq!(c.recovered, f.recovered, "recovered cs={cs}");
            assert_eq!(c.certified, f.certified, "certified cs={cs}");
            assert_eq!(c.group_ops(), f.group_ops(), "group_ops cs={cs}");
            assert_eq!(c.walk_ops, f.walk_ops, "walk_ops cs={cs}");
            assert_eq!(c.native, f.native, "native cs={cs}");
            assert_eq!(
                f.fast_ops + f.fallback_ops + f.trivial_ops,
                f.group_ops(),
                "every group operation is tallied, cs={cs}"
            );
            assert!(f.cantor_mul < c.cantor_mul, "cheaper in mults cs={cs}");
            assert!(f.cantor_inv < c.cantor_inv, "cheaper in inversions cs={cs}");

            let prm = IcParams {
                arm: Arm::DoubleLp,
                nb: fb_size_2lp(inst.p, inst.genus, 2.0),
                seed: 5,
                max_trials: 2_000_000,
                restart: RESTART,
                prefilter: true,
                verify_relations: false,
                sge: None,
            };
            let ic_c = run_ic_ext_law(&inst, prm, IcExt::default(), None, None, GroupLaw::Cantor);
            let ic_f = run_ic_ext_law(&inst, prm, IcExt::default(), None, None, GroupLaw::Fast);
            assert_eq!(ic_c.trials, ic_f.trials, "ic trials cs={cs}");
            assert_eq!(ic_c.relations, ic_f.relations, "ic relations cs={cs}");
            assert_eq!(ic_c.recovered, ic_f.recovered, "ic recovered cs={cs}");
            assert_eq!(ic_c.la.mul, ic_f.la.mul, "ic la cs={cs}");
            assert_eq!(ic_c.rel.mul, ic_f.rel.mul, "ic rel cs={cs}");
            assert_eq!(ic_c.group_ops(), ic_f.group_ops(), "ic group_ops cs={cs}");
            assert_eq!(ic_f.group_law, GroupLaw::Fast);
            assert!(ic_f.cantor_mul < ic_c.cantor_mul, "ic cheaper cs={cs}");
            checked += 1;
            if checked == 3 {
                break;
            }
        }
        assert_eq!(checked, 3, "three genus-3 instances were compared");
    }

    /// `GroupLaw::Fast` is a no-op at a genus `FastJ` does not support: the
    /// run is the Cantor run, count for count, and says so.
    #[test]
    fn group_law_fast_is_a_no_op_at_genus_2() {
        let inst = (3000..3100u64)
            .find_map(|cs| make_instance(1031, 2, cs, 7, 8).ok())
            .expect("a genus-2 instance");
        let c = run_rho_policy_law(
            &inst,
            11,
            RhoWalk::negation(),
            WalkPolicy::legacy(),
            GroupLaw::Cantor,
        );
        let f = run_rho_policy_law(
            &inst,
            11,
            RhoWalk::negation(),
            WalkPolicy::legacy(),
            GroupLaw::Fast,
        );
        assert_eq!(f.law, GroupLaw::Cantor);
        assert_eq!(c.steps, f.steps);
        assert_eq!(c.cantor_mul, f.cantor_mul);
        assert_eq!(c.cantor_inv, f.cantor_inv);
    }

    /// `GroupLaw::Nagao` is the same identity control as the test above, at
    /// the genera the genus-generic law is the only one written for: the rho
    /// walk and the index-calculus relation walk take exactly the same steps
    /// and return exactly the same answer as under `GroupLaw::Cantor`, while
    /// the tallied `F_p` work falls.  research/rho_audit_row8_20261231,
    /// control C1 and C2.
    #[test]
    fn group_law_nagao_is_an_identity_on_steps_and_answers() {
        let mut checked = 0;
        for g in [3u32, 5] {
            for cs in 3000..3200u64 {
                let Ok(inst) = make_instance(1031, g, cs, 7, 8) else {
                    continue;
                };
                if inst.r < 1000 {
                    continue;
                }
                let c = run_rho_policy_law(
                    &inst,
                    11,
                    RhoWalk::negation(),
                    WalkPolicy::legacy(),
                    GroupLaw::Cantor,
                );
                let n = run_rho_policy_law(
                    &inst,
                    11,
                    RhoWalk::negation(),
                    WalkPolicy::legacy(),
                    GroupLaw::Nagao,
                );
                assert_eq!(c.law, GroupLaw::Cantor);
                assert_eq!(n.law, GroupLaw::Nagao, "g={g} cs={cs}");
                assert_eq!(c.steps, n.steps, "steps g={g} cs={cs}");
                assert_eq!(c.recovered, n.recovered, "recovered g={g} cs={cs}");
                assert_eq!(c.certified, n.certified, "certified g={g} cs={cs}");
                assert_eq!(c.group_ops(), n.group_ops(), "group_ops g={g} cs={cs}");
                assert_eq!(c.walk_ops, n.walk_ops, "walk_ops g={g} cs={cs}");
                assert_eq!(c.native, n.native, "native g={g} cs={cs}");
                assert_eq!(
                    n.fast_ops + n.fallback_ops + n.trivial_ops,
                    n.group_ops(),
                    "every group operation is tallied, g={g} cs={cs}"
                );
                assert!(n.cantor_mul < c.cantor_mul, "cheaper in mults g={g} cs={cs}");

                let prm = IcParams {
                    arm: Arm::DoubleLp,
                    nb: fb_size_2lp(inst.p, inst.genus, 2.0),
                    seed: 5,
                    max_trials: 2_000_000,
                    restart: RESTART,
                    prefilter: true,
                    verify_relations: false,
                    sge: None,
                };
                let ic_c =
                    run_ic_ext_law(&inst, prm, IcExt::default(), None, None, GroupLaw::Cantor);
                let ic_n =
                    run_ic_ext_law(&inst, prm, IcExt::default(), None, None, GroupLaw::Nagao);
                assert_eq!(ic_c.trials, ic_n.trials, "ic trials g={g} cs={cs}");
                assert_eq!(ic_c.relations, ic_n.relations, "ic relations g={g} cs={cs}");
                assert_eq!(ic_c.recovered, ic_n.recovered, "ic recovered g={g} cs={cs}");
                assert_eq!(ic_c.la.mul, ic_n.la.mul, "ic la g={g} cs={cs}");
                assert_eq!(ic_c.rel.mul, ic_n.rel.mul, "ic rel g={g} cs={cs}");
                assert_eq!(ic_c.group_ops(), ic_n.group_ops(), "ic group_ops g={g}");
                assert_eq!(ic_n.group_law, GroupLaw::Nagao);
                checked += 1;
                break;
            }
        }
        assert_eq!(checked, 2, "one instance at genus 3 and one at genus 5");
    }

    /// The selection rule of `GroupLaw::Auto`, stated as a test: `FastJ` at
    /// genus 3 and 4, where its explicit formulas are the faster of the two,
    /// and `NagaoJ` at every other genus.  In particular `auto` is never
    /// slower than `fast` at genus 3 and 4 — it *is* `fast` there — and it is
    /// not a no-op at genus 2 and 5, where `fast` is.
    #[test]
    fn group_law_auto_selects_fastj_at_genus_3_and_4_and_nagao_elsewhere() {
        for g in 1..=MAX_GENUS as u32 {
            let Some(cs) = (3000..3100u64).find(|&cs| {
                JCurve::new(1031, g, &random_f(1031, g, cs)).is_ok()
            }) else {
                panic!("no curve at genus {g}");
            };
            let curve = JCurve::new(1031, g, &random_f(1031, g, cs)).unwrap();
            let picked = GroupLaw::Auto
                .law_for(&curve)
                .map(|l| l.law())
                .unwrap_or(GroupLaw::Cantor);
            let expected = if g == 3 || g == 4 {
                GroupLaw::Fast
            } else {
                GroupLaw::Nagao
            };
            assert_eq!(picked, expected, "genus {g}");
            // and `fast` stays what it was: genus 3 and 4 or nothing.
            let fast = GroupLaw::Fast
                .law_for(&curve)
                .map(|l| l.law())
                .unwrap_or(GroupLaw::Cantor);
            assert_eq!(
                fast,
                if g == 3 || g == 4 {
                    GroupLaw::Fast
                } else {
                    GroupLaw::Cantor
                },
                "genus {g}: --group-law fast is unchanged"
            );
        }
    }

    /// `GroupLaw::parse` round-trips every value, and rejects the rest.
    #[test]
    fn group_law_parse_round_trips() {
        for l in [
            GroupLaw::Cantor,
            GroupLaw::Fast,
            GroupLaw::Nagao,
            GroupLaw::Auto,
        ] {
            assert_eq!(GroupLaw::parse(l.name()), Ok(l));
        }
        assert!(GroupLaw::parse("Nagao").is_err());
        assert!(GroupLaw::parse("").is_err());
        assert_eq!(GroupLaw::default(), GroupLaw::Cantor);
    }

    /// The default path is untouched: with no `--group-law`, every counted
    /// field of a rho run and of an index-calculus run is bit-equal to the
    /// same run through the explicit `GroupLaw::Cantor` entry point, and the
    /// selected law is `None`, so not one line of either law executes.
    /// (The binary-level demonstration is a byte-diff of the emitted JSONL
    /// against a build of the unmodified crate.)
    #[test]
    fn default_path_is_the_cantor_path() {
        for g in [2u32, 3, 5] {
            let Some(inst) = (3000..3200u64)
                .filter_map(|cs| make_instance(1031, g, cs, 7, 8).ok())
                .find(|i| i.r >= 1000)
            else {
                continue;
            };
            assert!(GroupLaw::Cantor.law_for(&inst.curve).is_none());
            let a = run_rho_policy(&inst, 11, RhoWalk::negation(), WalkPolicy::legacy());
            let b = run_rho_policy_law(
                &inst,
                11,
                RhoWalk::negation(),
                WalkPolicy::legacy(),
                GroupLaw::Cantor,
            );
            assert_eq!(a.law, GroupLaw::Cantor);
            assert_eq!(
                (
                    a.steps,
                    a.group_ops(),
                    a.walk_ops,
                    a.cantor_mul,
                    a.cantor_inv,
                    a.native,
                    a.compares,
                    a.recovered,
                    a.certified,
                    a.fast_ops,
                    a.fallback_ops,
                    a.trivial_ops
                ),
                (
                    b.steps,
                    b.group_ops(),
                    b.walk_ops,
                    b.cantor_mul,
                    b.cantor_inv,
                    b.native,
                    b.compares,
                    b.recovered,
                    b.certified,
                    b.fast_ops,
                    b.fallback_ops,
                    b.trivial_ops
                ),
                "genus {g}: rho default path"
            );
            let prm = IcParams {
                arm: Arm::DoubleLp,
                nb: fb_size_2lp(inst.p, inst.genus, 2.0),
                seed: 5,
                max_trials: 2_000_000,
                restart: RESTART,
                prefilter: true,
                verify_relations: false,
                sge: None,
            };
            let x = run_ic_ext_bounded(&inst, prm, IcExt::default(), None, None);
            let y = run_ic_ext_law(&inst, prm, IcExt::default(), None, None, GroupLaw::Cantor);
            assert_eq!(x.group_law, GroupLaw::Cantor);
            assert_eq!(
                (
                    x.trials,
                    x.relations,
                    x.recovered,
                    x.cantor_mul,
                    x.cantor_inv,
                    x.rel.mul,
                    x.la.mul,
                    x.group_ops(),
                    x.fast_ops,
                    x.fallback_ops
                ),
                (
                    y.trials,
                    y.relations,
                    y.recovered,
                    y.cantor_mul,
                    y.cantor_inv,
                    y.rel.mul,
                    y.la.mul,
                    y.group_ops(),
                    y.fast_ops,
                    y.fallback_ops
                ),
                "genus {g}: ic default path"
            );
        }
    }

    #[test]
    fn bsgs1_matches_enumerate_on_random_curves() {
        let p = 1031u64;
        let (mut ok, mut err, mut tested) = (0, 0, 0);
        for cs in 9000..9050u64 {
            let Ok(c) = JCurve::new(p, 3, &random_f(p, 3, cs)) else {
                continue;
            };
            tested += 1;
            let e = order_outcome(&c, OrderMethod::Enumerate, cs);
            let b = order_outcome(&c, OrderMethod::Bsgs1, cs);
            let b2 = order_outcome(&c, OrderMethod::Bsgs2, cs);
            println!("RANDOM cs={cs} enumerate={e} bsgs1={b} bsgs2={b2}");
            assert_eq!(e, b, "cs={cs}");
            assert_eq!(e, b2, "cs={cs}");
            if e.starts_with("ok") {
                ok += 1;
            } else {
                err += 1;
            }
        }
        println!("RANDOM tested={tested} ok={ok} err={err}");
        assert!(tested >= 45);
    }

    #[test]
    fn bsgs_table_size_is_monotone_and_bounded() {
        assert!(bsgs_table_size(131101, 3, OrderMethod::Bsgs1) < MAX_BSGS_TABLE);
        assert!(
            bsgs_table_size(131101, 3, OrderMethod::Bsgs1)
                < bsgs_table_size(262147, 3, OrderMethod::Bsgs1)
        );
    }

    /// Timing probe: `PROBE_ORDER=p,g,method,cs cargo test --release --lib
    /// order_probe -- --ignored --nocapture`.
    #[test]
    #[ignore = "manual timing probe"]
    fn order_probe() {
        let v = std::env::var("PROBE_ORDER").expect("PROBE_ORDER=p,g,method,cs");
        let a: Vec<&str> = v.split(',').collect();
        let (p, g, cs): (u64, u32, u64) = (
            a[0].parse().unwrap(),
            a[1].parse().unwrap(),
            a[3].parse().unwrap(),
        );
        let c = JCurve::new(p, g, &random_f(p, g, cs)).unwrap();
        if a[2] == "count2" {
            let t = std::time::Instant::now();
            let n = c.count_points(2);
            println!(
                "PROBE p={p} g={g} count_points(2)={n} wall_s={:.3}",
                t.elapsed().as_secs_f64()
            );
            if a.len() > 4 {
                let t = std::time::Instant::now();
                let r = count_points2_reference(&c);
                println!(
                    "PROBE reference={r} wall_s={:.3}",
                    t.elapsed().as_secs_f64()
                );
            }
            return;
        }
        let m = OrderMethod::parse(a[2]).unwrap();
        let t = std::time::Instant::now();
        let r = c.jacobian_order_with(m, cs);
        println!(
            "PROBE p={p} g={g} method={} cs={cs} result={r:?} table_bound={} wall_s={:.3}",
            m.name(),
            bsgs_table_size(p, g as usize, m),
            t.elapsed().as_secs_f64()
        );
    }

    /// The legacy policy is `run_rho_walk` count for count; the window-free
    /// walks (arms B and Q) certify, and the plain walk without its window is
    /// the same walk with zero compares (validator finding B13).
    #[test]
    fn lean_rho_walks_certify_and_drop_window_compares() {
        for (p, g) in [(131u64, 3u32), (131, 4), (257, 3), (1031, 3)] {
            let inst = first_instance(p, g);
            for seed in 1..=3u64 {
                let a = run_rho_walk(&inst, seed, RhoWalk::negation());
                let b = run_rho_policy(&inst, seed, RhoWalk::negation(), WalkPolicy::legacy());
                assert_eq!(
                    (a.recovered, a.steps, a.cantor_mul, a.compares, a.native),
                    (b.recovered, b.steps, b.cantor_mul, b.compares, b.native)
                );
                let mut nw = RhoWalk::negation();
                nw.cycle_window = 0;
                let br = run_rho_policy(&inst, seed, nw, WalkPolicy::v2());
                assert!(br.certified, "B p={p} g={g} seed={seed}");
                assert_eq!(br.recovered, Some(inst.t_secret));
                let pl = run_rho_walk(&inst, seed, RhoWalk::plain());
                let mut pw = RhoWalk::plain();
                pw.cycle_window = 0;
                let q = run_rho_policy(&inst, seed, pw, WalkPolicy::legacy());
                assert!(q.certified);
                assert_eq!(q.compares, 0);
                if pl.compares > 0 {
                    // same walk when the window never fired
                    assert_eq!((pl.recovered, pl.steps), (q.recovered, q.steps));
                }
            }
        }
    }

    /// `excess: None` is the frozen instrument through the new entry point,
    /// and a selection that drops nothing (`extra = 0`, `keep = 1`) changes
    /// no count of the run.
    #[test]
    fn excess_none_and_noop_reproduce_baseline_counts() {
        let key = |o: &IcResult| {
            (
                o.trials,
                o.relations,
                o.rel,
                o.cantor_mul,
                o.la,
                o.la_wied,
                o.la_sge,
                o.core_rows,
                o.core_cols,
                o.recovered,
            )
        };
        // The frozen row of `sge_none_reproduces_frozen_counts` for (67, 3, DoubleLp, pre).
        let inst = first_instance(67, 3);
        let o = run_ic_ext_excess(
            &inst,
            prm(67, 3, Arm::DoubleLp, true, None),
            IcExt::default(),
            None,
        );
        assert_eq!(
            (
                o.trials,
                o.relations,
                o.rel.mul,
                o.rel.add,
                o.cantor_mul,
                o.la.mul,
                o.la.add
            ),
            (4272, 39, 323304, 275525, 945740, 11597, 25023)
        );
        assert_eq!(o.la_sel, Nat::default());
        let noop = Some(ExcessParams {
            extra: 0.0,
            keep: 1.0,
        });
        for (p, g, sge) in [
            (67u64, 3u32, None),
            (131, 2, None),
            (
                257,
                3,
                Some(SgeParams {
                    w_max: 8,
                    fill_max: 3.0,
                }),
            ),
            (
                131,
                4,
                Some(SgeParams {
                    w_max: 8,
                    fill_max: 3.0,
                }),
            ),
        ] {
            let inst = first_instance(p, g);
            let a = run_ic_ext(&inst, prm(p, g, Arm::DoubleLp, true, sge), IcExt::default());
            let b = run_ic_ext_excess(
                &inst,
                prm(p, g, Arm::DoubleLp, true, sge),
                IcExt::default(),
                noop,
            );
            assert_eq!(key(&a), key(&b), "p = {p} g = {g}");
            assert_eq!(b.la_sel.mul, 0);
        }
    }

    /// With the excess the logarithm is still certified: 20 instances at
    /// p in {1031, 2053}, genus 3 and 4.
    #[test]
    fn excess_certifies_on_twenty_instances() {
        let mut n = 0;
        let mut selected = 0;
        for (p, g) in [(1031u64, 3u32), (2053, 3), (1031, 4), (2053, 4)] {
            let mut got = 0;
            let mut cs = 1u64;
            while got < 5 {
                let c = cs;
                cs += 1;
                let Ok(inst) = make_instance(p, g, c, 7 + c, 64) else {
                    continue;
                };
                got += 1;
                n += 1;
                let ex = ExcessParams {
                    extra: 0.5,
                    keep: 0.7,
                };
                let sge = Some(SgeParams {
                    w_max: 8,
                    fill_max: 3.0,
                });
                let base = run_ic_ext(&inst, prm(p, g, Arm::DoubleLp, true, sge), IcExt::default());
                let o = run_ic_ext_excess(
                    &inst,
                    prm(p, g, Arm::DoubleLp, true, sge),
                    IcExt::default(),
                    Some(ex),
                );
                let tag = format!("p = {p} g = {g} curve {c}");
                assert!(base.certified && o.certified, "{tag}");
                assert_eq!(o.recovered, Some(inst.t_secret), "{tag}");
                assert!(o.relations >= base.relations, "{tag}");
                assert_eq!(o.sge.rows_in, o.core_rows, "{tag}");
                assert_eq!(o.rows_kept, o.core_rows, "{tag}");
                assert!(o.rows_kept <= o.core_rows_pre, "{tag}");
                assert!(o.core_rows >= o.core_cols, "{tag}");
                assert_eq!(
                    o.la.mul,
                    o.la_graph.mul + o.la_peel.mul + o.la_sel.mul + o.la_sge.mul + o.la_wied.mul,
                    "{tag}"
                );
                if o.core_rows < o.core_rows_pre {
                    selected += 1;
                }
            }
        }
        assert_eq!(n, 20);
        assert!(selected > 0, "the selection never dropped a row");
    }

    /// The bounded selection keeps `cover` live rows on every column it held
    /// (the target column included), never goes below `cols + margin` rows,
    /// and its minimum-weight greedy leaves a total weight no larger than the
    /// lightest-first selection's under the same cover.
    #[test]
    fn bounded_rows_keep_cover_and_t_and_are_lighter() {
        let r = 1_000_000_007u64;
        let (nrow, ncol) = (120usize, 30usize);
        let tcol = (ncol - 1) as u32;
        let mut st = 5u64;
        let mut next = || {
            st = st.wrapping_add(0x9E37_79B9_7F4A_7C15);
            mix64(st)
        };
        let margin = |_: usize| 2usize;
        let mut dropped_any = false;
        for _ in 0..8 {
            let rows: Vec<Row> = (0..nrow)
                .map(|_| {
                    let k = 2 + next() % 9;
                    let mut t: Vec<(u32, u64)> = (0..k)
                        .map(|_| ((next() % ncol as u64) as u32, 1 + next() % (r - 1)))
                        .collect();
                    t.push((tcol, 1 + next() % (r - 1)));
                    t.sort_unstable_by_key(|e| e.0);
                    t.dedup_by_key(|e| e.0);
                    (t, next() % r)
                })
                .collect();
            let mut before = vec![0u32; ncol];
            for row in &rows {
                for &(c, _) in &row.0 {
                    before[c as usize] += 1;
                }
            }
            for cover in [1u32, 2, 3] {
                let mut nat = Nat::default();
                let Ok((core, cc, ct)) =
                    select_bounded_rows(&rows, ncol, tcol, cover, &margin, &mut nat)
                else {
                    continue;
                };
                dropped_any = true;
                assert!(core.len() < rows.len() && core.len() >= cc + margin(cc));
                assert!(core.iter().all(|(_, b)| rows.iter().any(|(_, b0)| b0 == b)));
                assert!(core.iter().any(|(t, _)| t.iter().any(|&(c, _)| c == ct)));
                if cover >= 2 {
                    // no re-peel: the columns are the input's, each still held
                    // by at least `cover` rows where it was before.
                    assert_eq!(cc, ncol);
                    let mut after = vec![0u32; ncol];
                    for row in &core {
                        for &(c, _) in &row.0 {
                            after[c as usize] += 1;
                        }
                    }
                    for c in 0..ncol {
                        assert!(
                            before[c] < cover || after[c] >= cover.min(before[c]),
                            "column {c} cover {cover}"
                        );
                    }
                    let w = |v: &[Row]| v.iter().map(|x| x.0.len()).sum::<usize>();
                    assert!(w(&core) < w(&rows));
                }
                assert!(nat.add > 0 && nat.mul == 0);
            }
        }
        assert!(dropped_any);
    }

    /// The weight-bounded core certifies on 24 instances (genus 3 and 4,
    /// p in {1031, 2053, 8209}), keeps the relation stream (at least the
    /// plain arm's relations, the same first stop), charges every step to
    /// `la`, and `None` is the excess path count for count.
    #[test]
    fn bounded_certifies_and_none_is_the_baseline() {
        let sge = Some(SgeParams {
            w_max: 8,
            fill_max: 3.0,
        });
        let mut n = 0;
        let (mut probed, mut selected) = (0, 0);
        for (p, g) in [
            (1031u64, 3u32),
            (2053, 3),
            (8209, 3),
            (1031, 4),
            (2053, 4),
            (8209, 4),
        ] {
            let mut got = 0;
            let mut cs = 1u64;
            while got < 4 {
                let c = cs;
                cs += 1;
                let Ok(inst) = make_instance(p, g, c, 7 + c, 64) else {
                    continue;
                };
                got += 1;
                n += 1;
                let tag = format!("p = {p} g = {g} curve {c}");
                let a = run_ic_ext_excess(
                    &inst,
                    prm(p, g, Arm::DoubleLp, true, sge),
                    IcExt::default(),
                    None,
                );
                let z = run_ic_ext_bounded(
                    &inst,
                    prm(p, g, Arm::DoubleLp, true, sge),
                    IcExt::default(),
                    None,
                    None,
                );
                assert_eq!(
                    (a.la, a.rel, a.trials, a.recovered),
                    (z.la, z.rel, z.trials, z.recovered),
                    "{tag}"
                );
                assert_eq!((z.bd_probes, z.bd_n0), (0, 0), "{tag}");
                for cover in [2u32, 1] {
                    let bd = BoundedParams {
                        target: 6.0,
                        step: 0.2,
                        extra_max: 1.0,
                        cover,
                    };
                    let o = run_ic_ext_bounded(
                        &inst,
                        prm(p, g, Arm::DoubleLp, true, sge),
                        IcExt::default(),
                        None,
                        Some(bd),
                    );
                    let tag = format!("{tag} cover {cover}");
                    assert!(a.certified && o.certified, "{tag}");
                    assert_eq!(o.recovered, Some(inst.t_secret), "{tag}");
                    assert!(o.relations >= a.relations, "{tag}");
                    assert_eq!(o.bd_n0, a.relations, "{tag}");
                    assert!(o.bd_extra <= bd.extra_max + 0.2, "{tag}");
                    assert_eq!(o.sge.rows_in, o.core_rows, "{tag}");
                    assert_eq!(o.rows_kept, o.core_rows, "{tag}");
                    assert!(o.rows_kept <= o.core_rows_pre, "{tag}");
                    assert!(o.core_rows >= o.core_cols, "{tag}");
                    assert_eq!(
                        o.la.mul,
                        o.la_graph.mul
                            + o.la_peel.mul
                            + o.la_sel.mul
                            + o.la_sge.mul
                            + o.la_wied.mul,
                        "{tag}"
                    );
                    assert!(o.attempts >= 1, "{tag}");
                    probed += u32::from(o.bd_probes > 0);
                    selected += u32::from(o.core_rows < o.core_rows_pre);
                }
            }
        }
        assert_eq!(n, 24);
        assert!(probed > 0, "the target never asked for more relations");
        assert!(selected > 0, "the selection never dropped a row");
    }

    /// The drop step keeps a holder of every column the rows hold (the target
    /// column included), and the selected system keeps `t`.
    #[test]
    fn light_rows_never_uncover_a_column_and_keep_t() {
        let r = 1_000_000_007u64;
        let (nrow, ncol) = (90usize, 30usize);
        let tcol = (ncol - 1) as u32;
        let mut st = 11u64;
        let mut next = || {
            st = st.wrapping_add(0x9E37_79B9_7F4A_7C15);
            mix64(st)
        };
        let margin = |_: usize| 2usize;
        let mut dropped_any = false;
        for _ in 0..8 {
            let x: Vec<u64> = (0..ncol).map(|_| next() % r).collect();
            let rows: Vec<Row> = (0..nrow)
                .map(|_| {
                    let k = 1 + next() % 6;
                    let mut t: Vec<(u32, u64)> = (0..k)
                        .map(|_| ((next() % ncol as u64) as u32, 1 + next() % (r - 1)))
                        .collect();
                    t.sort_unstable_by_key(|e| e.0);
                    t.dedup_by_key(|e| e.0);
                    let rhs = t
                        .iter()
                        .fold(0, |acc, &(c, v)| addm(acc, mulmod(v, x[c as usize], r), r));
                    (t, rhs)
                })
                .collect();
            let mut nat = Nat::default();
            let alive = light_survivors(&rows, ncol, 0.0, &margin, &mut nat);
            let mut before = vec![0u32; ncol];
            let mut after = vec![0u32; ncol];
            for (row, &a) in rows.iter().zip(&alive) {
                for &(c, _) in &row.0 {
                    before[c as usize] += 1;
                    after[c as usize] += u32::from(a);
                }
            }
            for c in 0..ncol {
                assert!(before[c] == 0 || after[c] >= 1, "column {c} uncovered");
            }
            dropped_any |= alive.iter().any(|&a| !a);
            assert!(nat.add > 0);
            let mut sel = Nat::default();
            if let Ok((core, cc, ct)) = select_light_rows(&rows, ncol, tcol, 0.0, &margin, &mut sel)
            {
                // original rows only, the target column still covered
                assert!(core.len() < rows.len());
                assert!(core.iter().all(|(_, b)| rows.iter().any(|(_, b0)| b0 == b)));
                assert!(
                    before[tcol as usize] == 0
                        || core.iter().any(|(t, _)| t.iter().any(|&(c, _)| c == ct))
                );
                assert!(cc <= ncol && core.len() >= cc + margin(cc));
                assert!(sel.add > nat.add);
            }
        }
        assert!(dropped_any);
    }
}

/// Phase split of the linear-algebra wall time (`research/genus_ladder_kappa_20261122`):
/// times `sge_reduce` and `wiedemann` separately on a synthetic core of the
/// real shape and prints wall time per counted operation.  Measurement
/// only; `cargo test --release --lib kappa_phase_split -- --ignored --nocapture`.
#[cfg(test)]
mod kappa_phase_split {
    use super::*;
    use std::time::Instant;

    #[test]
    #[ignore]
    fn sge_and_wiedemann_wall_per_counted_op() {
        for r in [
            35_204_231_349_877u64,
            562_757_240_242_147,
            4_511_942_408_507_159,
        ] {
            let (nrow, ncol) = (4_100usize, 4_000usize);
            let tcol = (ncol - 1) as u32;
            let mut st = 11u64;
            let mut next = || {
                st = st.wrapping_add(0x9E37_79B9_7F4A_7C15);
                mix64(st)
            };
            let mut reps: Vec<[f64; 6]> = Vec::new();
            for rep in 0..7u64 {
                let x: Vec<u64> = (0..ncol).map(|_| next() % r).collect();
                let rows: Vec<Row> = (0..nrow)
                    .map(|i| {
                        let k = 2 + next() % 5;
                        let mut t: Vec<(u32, u64)> = vec![((i % (ncol - 1)) as u32, 1)];
                        for _ in 0..k {
                            let c = (next() % (ncol as u64 - 1)) as u32;
                            let v = match next() % 20 {
                                0..=1 => r - 1,
                                2..=16 => 1,
                                _ => 1 + next() % (r - 1),
                            };
                            t.push((c, v));
                        }
                        t.push((tcol, 1 + next() % (r - 1)));
                        t.sort_unstable_by_key(|e| e.0);
                        t.dedup_by_key(|e| e.0);
                        let rhs = t
                            .iter()
                            .fold(0, |a, &(c, v)| addm(a, mulmod(v, x[c as usize], r), r));
                        (t, rhs)
                    })
                    .collect();
                let mut sn = Nat::default();
                let t0 = Instant::now();
                let (red, rc, rt, _) = sge_reduce(
                    &rows,
                    ncol,
                    tcol,
                    r,
                    SgeParams {
                        w_max: 8,
                        fill_max: 3.0,
                    },
                    &mut sn,
                );
                let t_sge = t0.elapsed().as_nanos() as f64;
                let mut rng = StdRng::seed_from_u64(rep);
                let mut wn = Nat::default();
                let t0 = Instant::now();
                let sol = wiedemann(&red, rc, r, &mut rng, true, &mut wn);
                let t_w = t0.elapsed().as_nanos() as f64;
                if sol.map(|v| v[rt as usize]) != Some(x[tcol as usize]) {
                    println!("r={r} rep {rep}: wiedemann returned a wrong value or None, skipped");
                    continue;
                }
                reps.push([
                    t_sge,
                    sn.mul as f64,
                    sn.add as f64,
                    t_w,
                    wn.mul as f64,
                    wn.add as f64,
                ]);
            }
            let med = |i: usize| {
                let mut v: Vec<f64> = reps.iter().map(|x| x[i]).collect();
                v.sort_by(|a, b| a.partial_cmp(b).unwrap());
                v[v.len() / 2]
            };
            println!(
                "kappa_phase r={r} reps={} sge_ns={:.0} sge_mul={:.0} sge_add={:.0} wied_ns={:.0} wied_mul={:.0} wied_add={:.0} wied_ns_per_mul={:.2} wied_ns_per_add={:.2}",
                reps.len(), med(0), med(1), med(2), med(3), med(4), med(5),
                med(3) / med(4), med(3) / med(5)
            );
        }
    }
}

/// Count identity for the Wiedemann speed study
/// (`research/genus_ladder_wied_speed_20261122`): every counted field and the
/// recovered `t` of 24 runs equal a reference recorded from the unmodified
/// solver.  `PROBE_WIED_GEN=<path>` writes the reference instead of checking it.
#[cfg(test)]
mod wied_speed {
    use super::*;
    use serde_json::{json, Value};

    const FIXTURE: &str = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/research/genus_ladder_wied_speed_20261122/count_reference.json"
    );

    fn first_instance(p: u64, g: u32) -> Instance {
        for cs in 1..400u64 {
            if let Ok(i) = make_instance(p, g, cs, 7, 64) {
                return i;
            }
        }
        panic!("no instance at p = {p}, g = {g}");
    }

    fn nat(n: Nat) -> Value {
        json!([n.mul, n.add])
    }

    fn record(o: &IcResult) -> Value {
        json!({
            "recovered": o.recovered, "certified": o.certified, "exhausted": o.exhausted,
            "trials": o.trials, "relations": o.relations, "attempts": o.attempts,
            "la_fallbacks": o.la_fallbacks, "cycles": o.cycles,
            "cantor_mul": o.cantor_mul, "cantor_inv": o.cantor_inv,
            "group_adds": o.group.adds, "group_doubles": o.group.doubles,
            "rel": nat(o.rel), "la": nat(o.la), "la_graph": nat(o.la_graph),
            "la_peel": nat(o.la_peel), "la_wied": nat(o.la_wied), "la_sge": nat(o.la_sge),
            "la_sel": nat(o.la_sel),
            "core_rows": o.core_rows, "core_cols": o.core_cols,
            "core_nnz_before_sge": o.core_nnz_before_sge,
            "core_nnz_after_sge": o.core_nnz_after_sge,
            "sge_rows_in": o.sge.rows_in,
        })
    }

    #[test]
    fn wiedemann_speedup_keeps_counts_and_outputs() {
        let mut out = serde_json::Map::new();
        let sge = Some(SgeParams {
            w_max: 8,
            fill_max: 3.0,
        });
        for g in [3u32, 4] {
            for p in [1031u64, 2053, 8209] {
                let inst = first_instance(p, g);
                for arm in [Arm::Full, Arm::DoubleLp] {
                    for s in [None, sge] {
                        let prm = IcParams {
                            arm,
                            nb: fb_size_2lp(p, g, 2.0),
                            seed: 5,
                            max_trials: 50_000_000,
                            restart: RESTART,
                            prefilter: true,
                            verify_relations: false,
                            sge: s,
                        };
                        let o = run_ic(&inst, prm);
                        assert!(o.certified, "p={p} g={g} {arm:?}");
                        let key = format!(
                            "g{g}_p{p}_{arm:?}_{}",
                            if s.is_some() { "sge" } else { "nosge" }
                        );
                        eprintln!(
                            "{key} trials {} la.mul {} wall {:.1}s",
                            o.trials,
                            o.la.mul,
                            o.wall_ns as f64 / 1e9
                        );
                        out.insert(key, record(&o));
                    }
                }
            }
        }
        assert!(out.len() >= 20);
        if let Ok(path) = std::env::var("PROBE_WIED_GEN") {
            let s = serde_json::to_string_pretty(&Value::Object(out)).unwrap();
            std::fs::write(path, s + "\n").unwrap();
            return;
        }
        let want: Value =
            serde_json::from_str(&std::fs::read_to_string(FIXTURE).expect("fixture")).unwrap();
        let got = Value::Object(out);
        assert_eq!(got, want);
    }
}

/// The local Wiedemann equals `ic_control`'s (the reference) on synthetic
/// systems: solution, counters and the random stream afterwards.
#[cfg(test)]
mod fast_wiedemann_oracle {
    use super::*;
    use crate::cryptanalysis::chained_transfer::ic_control as reference;

    fn prime_below(mut x: u64) -> u64 {
        while !is_prime_u64(x) {
            x -= 1;
        }
        x
    }

    fn system(r: u64, ncol: usize, extra: usize, seed: u64) -> (Vec<Row>, usize) {
        let mut st = seed;
        let mut next = move || {
            st = mix64(st.wrapping_add(0x9E37_79B9_7F4A_7C15));
            st
        };
        let tcol = (ncol - 1) as u32;
        let x: Vec<u64> = (0..ncol).map(|_| next() % r).collect();
        let rows = (0..ncol + extra)
            .map(|_| {
                let k = 2 + (next() % 5) as usize;
                let mut t: Vec<(u32, u64)> = (0..k)
                    .map(|_| {
                        let c = (next() % (ncol as u64 - 1)) as u32;
                        let v = match next() % 5 {
                            0 => r - 1,
                            1 | 2 => 1,
                            3 => 0,
                            _ => 1 + next() % (r - 1),
                        };
                        (c, v)
                    })
                    .collect();
                t.push((tcol, 1 + next() % (r - 1)));
                t.sort_unstable_by_key(|e| e.0);
                t.dedup_by_key(|e| e.0);
                let rhs = t
                    .iter()
                    .fold(0, |acc, &(c, v)| addm(acc, mulmod(v, x[c as usize], r), r));
                (t, rhs)
            })
            .collect();
        (rows, ncol)
    }

    #[test]
    fn fast_wiedemann_equals_reference() {
        let primes = [
            65_537,
            prime_below(1 << 40),
            prime_below(1 << 50),
            prime_below((1 << 50) + 1_000_000),
            prime_below(1 << 52),
            prime_below(1 << 58),
            prime_below(1 << 62),
            prime_below((1 << 63) - 1),
        ];
        let mut solved = 0;
        for (k, &r) in primes.iter().enumerate() {
            for (ncol, extra) in [(12usize, 5usize), (40, 12), (90, 30)] {
                let (rows, nc) = system(r, ncol, extra, 1000 + k as u64 * 7 + ncol as u64);
                for dense in [false, true] {
                    let (mut ra, mut rb) = (StdRng::seed_from_u64(9), StdRng::seed_from_u64(9));
                    let (mut na, mut nb) = (Nat::default(), Nat::default());
                    let a = reference::wiedemann(&rows, nc, r, &mut ra, dense, &mut na);
                    let b = wiedemann(&rows, nc, r, &mut rb, dense, &mut nb);
                    assert_eq!(a, b, "solution r={r} nc={nc} dense={dense}");
                    assert_eq!(na, nb, "counts r={r} nc={nc} dense={dense}");
                    assert_eq!(ra.gen::<u64>(), rb.gen::<u64>(), "stream r={r}");
                    solved += a.is_some() as u32;
                }
                for square in [false, true] {
                    let (mut ra, mut rb) = (StdRng::seed_from_u64(4), StdRng::seed_from_u64(4));
                    let (mut na, mut nb) = (Nat::default(), Nat::default());
                    let ct = nc - 1;
                    let a = reference::wiedemann_coord(&rows, nc, ct, r, &mut ra, square, &mut na);
                    let b = wiedemann_coord(&rows, nc, ct, r, &mut rb, square, &mut nb);
                    assert_eq!(a, b, "coord r={r} nc={nc} square={square}");
                    assert_eq!(na, nb, "coord counts r={r} nc={nc} square={square}");
                    assert_eq!(ra.gen::<u64>(), rb.gen::<u64>());
                }
            }
        }
        assert!(
            solved > 0,
            "no system solved: the comparison would be vacuous"
        );
    }
}

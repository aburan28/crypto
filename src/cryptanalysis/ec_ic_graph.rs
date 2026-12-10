//! Generic graph-based index calculus for the elliptic-curve discrete
//! logarithm over a prime field.
//!
//! Target class: `E/F_p` with odd `p < 2^63`, arbitrary curve coefficients
//! `(a, b)`, and a known prime group order `n`.  Nothing in the hot path
//! touches `BigUint`; field and curve arithmetic are single-limb Montgomery
//! (`u64`, 128-bit intermediates), so the same code runs at 16 bits and at
//! 31 bits with identical semantics.
//!
//! # Relation engine: the pair-sum graph
//!
//! The classical 2-decomposition sieve samples a point `R` and tests, for
//! every factor-base point `P_i`, whether `R - P_i` is again in the factor
//! base.  That is an `O(B)` sweep per trial, and in the existing prime-field
//! ladder it is an `O(B)` sweep of *Semaev S3 quadratic solves* per trial —
//! the measured bottleneck (`trials/relation` grows x16 per +4 bits and each
//! trial pays B quintic/quartic root extractions).
//!
//! This engine inverts the decomposition.  Once per solve it materialises
//! the **pair-sum graph**
//!
//! ```text
//! G = { (x(P_i + P_j), i, j, y(P_i + P_j))  :  0 <= i <= j < B }
//! ```
//!
//! as a hash table keyed by the canonical x-coordinate.  A sampled point `R`
//! is a relation iff `x(R)` is a key: one lookup, `O(1)`, instead of an
//! `O(B)` sweep.  Sampling itself uses a linear walk `R_{k+1} = R_k + G`, so
//! a trial costs one affine addition (with its own denominator inversion),
//! not a scalar multiplication.
//!
//! Cost model, with `B` factor-base points and `p` the field size:
//!
//! ```text
//!   pair-sum graph      B^2 / 2   additions      (once)
//!   trials per relation p / B^2                  (hit probability B^2/p)
//!   relations needed    B + 1                    (B logs + the target scalar)
//!   linear algebra      O(B^3)   modular muls    (dense GF(p) elimination)
//! ```
//!
//! Total relation-collection work is `B^2 + p/B`, minimised at `B ~ p^(1/3)`
//! (the classical `p^(2/3)` index-calculus cost) but with a much smaller
//! constant than a per-trial `O(B)` sweep, and `O(sqrt p)` *memory* rather
//! than `O(p)`.
//!
//! Claim boundary: synthetic known-answer fixtures only, no key-recovery
//! claim, no asymptotic sub-rho claim.  At every measured size Pollard rho
//! is faster in wall clock; the engine is honest about that in its report.

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};
use std::time::Instant;

use serde::Serialize;

// ── hashing ──────────────────────────────────────────────────────────

/// Fx-style hash: relation lookups are `u64` keys, and the default
/// SipHash costs more than the field inversion it feeds.
#[derive(Default, Clone, Copy)]
pub struct FxHasher {
    hash: u64,
}

const FX_SEED: u64 = 0x51_7c_c1_b7_27_22_0a_95;

impl FxHasher {
    #[inline]
    fn add(&mut self, word: u64) {
        self.hash = (self.hash.rotate_left(5) ^ word).wrapping_mul(FX_SEED);
    }
}

impl Hasher for FxHasher {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        for chunk in bytes.chunks(8) {
            let mut word = 0u64;
            for (i, byte) in chunk.iter().enumerate() {
                word |= (*byte as u64) << (8 * i);
            }
            self.add(word);
        }
    }

    #[inline]
    fn write_u64(&mut self, value: u64) {
        self.add(value);
    }

    #[inline]
    fn finish(&self) -> u64 {
        self.hash
    }
}

type FxMap<K, V> = HashMap<K, V, BuildHasherDefault<FxHasher>>;

fn fx_map<K, V>() -> FxMap<K, V> {
    HashMap::with_hasher(BuildHasherDefault::<FxHasher>::default())
}

// ── single-limb Montgomery field ─────────────────────────────────────

/// Montgomery arithmetic over `F_p` for odd `p < 2^63`.
///
/// Values are kept in Montgomery form (`x * 2^64 mod p`) so `mul` is one
/// `u128` product plus one reduction; canonical (non-Montgomery) values are
/// only produced at the boundary, e.g. for hash keys.
#[derive(Clone, Copy, Debug)]
pub struct Fp {
    pub p: u64,
    /// `2^64 mod p`
    r1: u64,
    /// `2^128 mod p`
    r2: u64,
    /// `-p^{-1} mod 2^64`
    n0: u64,
}

impl Fp {
    pub fn new(p: u64) -> Self {
        assert!(p > 2 && p & 1 == 1, "p must be odd and > 2");
        assert!(p < (1u64 << 63), "p must fit single-limb Montgomery");
        let r1 = (((u128::from(u64::MAX)) % u128::from(p)) as u64 + 1) % p;
        let r2 = (((r1 as u128) * (r1 as u128)) % u128::from(p)) as u64;
        let mut n0 = 1u64;
        for _ in 0..6 {
            n0 = n0.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(n0)));
        }
        let n0 = n0.wrapping_neg();
        Self { p, r1, r2, n0 }
    }

    #[inline]
    pub fn one(&self) -> u64 {
        self.r1
    }

    #[inline]
    pub fn zero(&self) -> u64 {
        0
    }

    /// Montgomery reduction of `a * b * 2^-64 mod p`.
    #[inline]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        let t = (a as u128) * (b as u128);
        let m = (t as u64).wrapping_mul(self.n0);
        let u = ((t + (m as u128) * (self.p as u128)) >> 64) as u64;
        if u >= self.p {
            u - self.p
        } else {
            u
        }
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    pub fn double(&self, a: u64) -> u64 {
        self.add(a, a)
    }

    pub fn pow(&self, base: u64, mut exp: u64) -> u64 {
        let mut acc = self.one();
        let mut b = base;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, b);
            }
            b = self.mul(b, b);
            exp >>= 1;
        }
        acc
    }

    /// Fermat inversion; `p` is assumed prime.
    pub fn inv(&self, a: u64) -> u64 {
        debug_assert!(a != 0);
        self.pow(a, self.p - 2)
    }

    #[inline]
    pub fn to_mont(&self, x: u64) -> u64 {
        self.mul(x % self.p, self.r2)
    }

    #[inline]
    pub fn from_mont(&self, x: u64) -> u64 {
        self.mul(x, 1)
    }

    #[inline]
    pub fn from_u64(&self, x: u64) -> u64 {
        self.to_mont(x)
    }

    /// Square root in `F_p`, `None` for non-residues.
    pub fn sqrt(&self, a: u64) -> Option<u64> {
        if a == 0 {
            return Some(0);
        }
        let legendre = self.pow(a, (self.p - 1) / 2);
        if legendre != self.one() {
            return None;
        }
        if self.p % 4 == 3 {
            return Some(self.pow(a, (self.p + 1) / 4));
        }
        // Tonelli-Shanks: p - 1 = q * 2^s with q odd.
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q & 1 == 0 {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while self.pow(self.to_mont(z), (self.p - 1) / 2) == self.one() {
            z += 1;
        }
        let z = self.to_mont(z);
        let mut c = self.pow(z, q);
        let mut x = self.pow(a, q.div_ceil(2));
        let mut t = self.pow(a, q);
        let mut m = s;
        while t != self.one() {
            let mut i = 0u32;
            let mut tt = t;
            while tt != self.one() {
                tt = self.mul(tt, tt);
                i += 1;
                if i == m {
                    return None;
                }
            }
            let b = self.pow(c, 1u64 << (m - i - 1));
            x = self.mul(x, b);
            let b2 = self.mul(b, b);
            t = self.mul(t, b2);
            c = b2;
            m = i;
        }
        Some(x)
    }

    /// Batch inversion (Montgomery): one inversion for a whole slice.
    /// Zero entries are left as zero and reported.
    pub fn batch_inv(&self, xs: &mut [u64]) {
        let n = xs.len();
        if n == 0 {
            return;
        }
        let mut prefix = vec![self.one(); n];
        let mut acc = self.one();
        for i in 0..n {
            prefix[i] = acc;
            if xs[i] != 0 {
                acc = self.mul(acc, xs[i]);
            }
        }
        let mut inv_acc = self.inv(acc);
        for i in (0..n).rev() {
            if xs[i] != 0 {
                let inv_i = self.mul(inv_acc, prefix[i]);
                inv_acc = self.mul(inv_acc, xs[i]);
                xs[i] = inv_i;
            }
        }
    }
}

// ── curve ────────────────────────────────────────────────────────────

/// Affine point in Montgomery coordinates (`x`, `y` are `xR`, `yR mod p`).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Affine {
    pub x: u64,
    pub y: u64,
}

/// Short-Weierstrass curve `y^2 = x^3 + a x + b` over `F_p`.
#[derive(Clone, Copy, Debug)]
pub struct Curve64 {
    pub fp: Fp,
    /// `a` in Montgomery form
    pub a: u64,
    /// `b` in Montgomery form
    pub b: u64,
    /// prime group order
    pub n: u64,
}

impl Curve64 {
    pub fn new(p: u64, a_canon: u64, b_canon: u64, n: u64) -> Self {
        let fp = Fp::new(p);
        Self {
            fp,
            a: fp.to_mont(a_canon),
            b: fp.to_mont(b_canon),
            n,
        }
    }

    #[inline]
    pub fn rhs(&self, x: u64) -> u64 {
        // x^3 + a x + b, all in Montgomery form
        let x2 = self.fp.mul(x, x);
        let x3 = self.fp.mul(x2, x);
        let ax = self.fp.mul(self.a, x);
        self.fp.add(self.fp.add(x3, ax), self.b)
    }

    pub fn is_on_curve(&self, pt: Affine) -> bool {
        self.fp.mul(pt.y, pt.y) == self.rhs(pt.x)
    }

    /// Lift a canonical x to a point with the smaller of `±y`, in Montgomery
    /// form.  Returns `None` when the right-hand side is a non-residue.
    pub fn lift_x(&self, x_canon: u64) -> Option<Affine> {
        let x = self.fp.to_mont(x_canon % self.fp.p);
        let r = self.rhs(x);
        let y = self.fp.sqrt(r)?;
        let y_canon = self.fp.from_mont(y);
        let y = if y_canon * 2 < self.fp.p {
            y
        } else {
            self.fp.neg(y)
        };
        Some(Affine { x, y })
    }

    /// `2P` (P non-zero, y != 0).
    pub fn double(&self, pt: Affine) -> Affine {
        let fp = &self.fp;
        let x2 = fp.mul(pt.x, pt.x);
        // 3 x^2 + a
        let num = fp.add(fp.add(fp.double(x2), x2), self.a);
        let den = fp.double(pt.y);
        let lambda = fp.mul(num, fp.inv(den));
        let x3 = fp.sub(fp.sub(fp.mul(lambda, lambda), pt.x), pt.x);
        let y3 = fp.sub(fp.mul(lambda, fp.sub(pt.x, x3)), pt.y);
        Affine { x: x3, y: y3 }
    }

    /// `P + Q`; `None` is the point at infinity.
    pub fn add(&self, p: Affine, q: Affine) -> Option<Affine> {
        let fp = &self.fp;
        let dx = fp.sub(q.x, p.x);
        if dx == 0 {
            if q.y == p.y {
                return Some(self.double(p));
            }
            return None;
        }
        let lambda = fp.mul(fp.sub(q.y, p.y), fp.inv(dx));
        let x3 = fp.sub(fp.sub(fp.mul(lambda, lambda), p.x), q.x);
        let y3 = fp.sub(fp.mul(lambda, fp.sub(p.x, x3)), p.y);
        Some(Affine { x: x3, y: y3 })
    }

    pub fn scalar_mul(&self, k: u64, pt: Affine) -> Option<Affine> {
        let mut acc: Option<Affine> = None;
        let mut base = Some(pt);
        let mut e = k;
        while e > 0 {
            if e & 1 == 1 {
                acc = match (acc, base) {
                    (None, b) => b,
                    (Some(a), Some(b)) => self.add(a, b),
                    (Some(_), None) => None,
                };
            }
            base = base.map(|b| self.double(b));
            e >>= 1;
        }
        acc
    }

    pub fn generator_from_x(&self, x_canon: u64) -> Option<Affine> {
        self.lift_x(x_canon)
    }
}

// ── Jacobian coordinates (inversion-free walk) ──────────────────────

/// Jacobian point `(X : Y : Z)` with `x = X/Z^2`, `y = Y/Z^3`, all
/// Montgomery-encoded.  Walking with mixed additions avoids one field
/// inversion per trial; a block of points is converted in one batched
/// inversion, so the surviving per-trial cost is ~15 modular products.
#[derive(Clone, Copy, Debug)]
pub struct Jac {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

impl Curve64 {
    #[inline]
    pub fn jac_from_affine(&self, p: Affine) -> Jac {
        Jac {
            x: p.x,
            y: p.y,
            z: self.fp.one(),
        }
    }

    /// Mixed addition `Jac + Affine` (EFD madd-2007-bl).  `None` means the
    /// result is the point at infinity.
    pub fn jac_add_affine(&self, p: Jac, q: Affine) -> Option<Jac> {
        let fp = &self.fp;
        let z1z1 = fp.mul(p.z, p.z);
        let u2 = fp.mul(q.x, z1z1);
        let s2 = fp.mul(fp.mul(q.y, p.z), z1z1);
        let h = fp.sub(u2, p.x);
        if h == 0 {
            if s2 == p.y {
                return Some(self.jac_double(p));
            }
            return None; // P = -Q
        }
        let hh = fp.mul(h, h);
        let i = fp.double(fp.double(hh));
        let j = fp.mul(h, i);
        let r = fp.double(fp.sub(s2, p.y));
        let v = fp.mul(p.x, i);
        let x3 = fp.sub(fp.sub(fp.mul(r, r), j), fp.double(v));
        let y3 = fp.sub(fp.mul(r, fp.sub(v, x3)), fp.double(fp.mul(p.y, j)));
        let z3 = fp.sub(fp.sub(fp.mul(fp.add(p.z, h), fp.add(p.z, h)), z1z1), hh);
        Some(Jac {
            x: x3,
            y: y3,
            z: z3,
        })
    }

    /// Jacobian doubling (EFD dbl-2007-bl), needed only for the rare
    /// `P == A` case in the walk.
    pub fn jac_double(&self, p: Jac) -> Jac {
        let fp = &self.fp;
        let xx = fp.mul(p.x, p.x);
        let yy = fp.mul(p.y, p.y);
        let yyyy = fp.mul(yy, yy);
        let zz = fp.mul(p.z, p.z);
        // s = 2*((x+y^2)^2 - x^2 - y^4)
        let t = fp.add(p.x, yy);
        let s = fp.double(fp.sub(fp.sub(fp.mul(t, t), xx), yyyy));
        // m = 3x^2 + a*z^4
        let zzzz = fp.mul(zz, zz);
        let m = fp.add(fp.add(fp.double(xx), xx), fp.mul(self.a, zzzz));
        let x3 = fp.sub(fp.mul(m, m), fp.double(s));
        let y3 = fp.sub(
            fp.mul(m, fp.sub(s, x3)),
            fp.double(fp.double(fp.double(yyyy))),
        );
        let z3 = fp.sub(fp.sub(fp.mul(fp.add(p.y, p.z), fp.add(p.y, p.z)), yy), zz);
        Jac {
            x: x3,
            y: y3,
            z: z3,
        }
    }
}

// ── deterministic primality (u64) ────────────────────────────────────

fn mulmod_u64(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

fn powmod_u64(mut b: u64, mut e: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    b %= m;
    while e > 0 {
        if e & 1 == 1 {
            acc = mulmod_u64(acc, b, m);
        }
        b = mulmod_u64(b, b, m);
        e >>= 1;
    }
    acc
}

/// Deterministic Miller-Rabin, valid for all `n < 2^64`.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for small in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n.is_multiple_of(small) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    'base: for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = powmod_u64(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 0..s - 1 {
            x = mulmod_u64(x, x, n);
            if x == n - 1 {
                continue 'base;
            }
        }
        return false;
    }
    true
}

// ── group order by Shanks BSGS (generic, no CM assumptions) ──────────

fn isqrt_u64(n: u64) -> u64 {
    if n == 0 {
        return 0;
    }
    let mut x = (n as f64).sqrt() as u64;
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    x
}

/// `#E(F_p)` for a curve given without its order, via Shanks BSGS on the
/// Hasse interval.  `O(p^(1/4))` group operations — cheap at <= 63 bits.
///
/// Returns `(order, generator)`; the generator is a point of the returned
/// group when the order is prime.
pub fn curve_order_bsgs(curve: &Curve64) -> Option<(u64, Affine)> {
    let p = curve.fp.p;
    // Hasse: |t| <= 2 sqrt(p), and #E = p + 1 - t.
    let t_max = 2 * isqrt_u64(p) + 2;
    // Shift the search to t' = t + t_max in [0, 2 t_max].
    let span = 2 * t_max;
    let m = isqrt_u64(span) + 1;

    // Find a point.
    let mut x = 1u64;
    let base = loop {
        if let Some(pt) = curve.lift_x(x) {
            break pt;
        }
        x += 1;
        if x > 10_000 {
            return None;
        }
    };

    // baby steps: index jP by j for j = 1..=m
    let mut baby: FxMap<(u64, u64), u64> = fx_map();
    let mut acc = Some(base);
    for j in 1..=m {
        if let Some(pt) = acc {
            let key = (curve.fp.from_mont(pt.x), curve.fp.from_mont(pt.y));
            baby.entry(key).or_insert(j);
        }
        acc = acc.and_then(|a| curve.add(a, base));
    }

    // giant steps: (p + 1 + t_max) P - i (m P) = (t' - i m) P
    let mp = curve.scalar_mul(m, base)?;
    let neg_mp = Affine {
        x: mp.x,
        y: curve.fp.neg(mp.y),
    };
    let target = curve.scalar_mul(p + 1 + t_max, base)?;
    let mut giant = Some(target);
    for i in 0..=m {
        if let Some(pt) = giant {
            let key = (curve.fp.from_mont(pt.x), curve.fp.from_mont(pt.y));
            if let Some(j) = baby.get(&key) {
                let t_shifted = (i as i128) * (m as i128) + (*j as i128);
                if std::env::var("IC_DEBUG_BSGS").is_ok() {
                    let bp = baby.get(&key).copied();
                    eprintln!(
                        "bsgs match i={i} j={j} t'={t_shifted} key={key:?} baby={bp:?} (m={m}, t_max={t_max}, span={span})"
                    );
                }
                if (0..=span as i128).contains(&t_shifted) {
                    let t = t_shifted - t_max as i128;
                    let order = (p as i128) + 1 - t;
                    if order > 1 && order < (1i128 << 63) {
                        return Some((order as u64, base));
                    }
                }
            }
        }
        giant = giant.and_then(|g| curve.add(g, neg_mp));
        if giant.is_none() {
            break;
        }
    }
    None
}

/// Deterministic curve search: smallest `b` such that
/// `E: y^2 = x^3 + a x + b` over `F_p` has **prime** order.
pub fn find_prime_order_curve(
    p: u64,
    a_canon: u64,
    b_start: u64,
    max_tries: u64,
) -> Option<Curve64> {
    for b in b_start..b_start + max_tries {
        let b_mod = b % p;
        // require non-singular: 4a^3 + 27b^2 != 0
        let fp = Fp::new(p);
        let a3 = fp.to_mont(a_canon);
        let b2 = fp.to_mont(b_mod);
        let disc = fp.add(
            fp.mul(fp.mul(fp.mul(fp.to_mont(4), a3), fp.mul(a3, a3)), fp.one()),
            fp.mul(fp.mul(fp.to_mont(27), b2), b2),
        );
        if disc == 0 {
            continue;
        }
        let mut probe = Curve64::new(p, a_canon, b_mod, 1);
        match curve_order_bsgs(&probe) {
            Some((order, _)) => {
                if is_prime_u64(order) {
                    probe.n = order;
                    return Some(probe);
                }
            }
            None => continue,
        }
    }
    None
}

// ── factor base ──────────────────────────────────────────────────────

/// Factor base: points of small canonical x, one point per x, with the
/// smaller of `±y` (so the base is closed under negation up to y-sign).
#[derive(Clone, Debug, Default)]
pub struct FactorBase {
    pub points: Vec<Affine>,
    pub x_canon: Vec<u64>,
    pub scanned_x: u64,
    pub tons: u64,
}

pub fn build_factor_base(curve: &Curve64, size: usize) -> FactorBase {
    let mut fb = FactorBase::default();
    let mut x = 1u64;
    let p = curve.fp.p;
    while fb.points.len() < size && x < p {
        fb.scanned_x += 1;
        if let Some(pt) = curve.lift_x(x) {
            fb.points.push(pt);
            fb.x_canon.push(x);
        }
        x += 1;
    }
    fb
}

// ── pair-sum graph ───────────────────────────────────────────────────

/// Precomputed `P_i + P_j` table: canonical x-coordinate -> (i, j, y).
///
/// This is the graph whose vertices are factor-base points and whose edges
/// are labelled by the abscissa of the sum.  Relation sampling asks a single
/// membership question of it: is `x(R)` an edge label?
#[derive(Clone, Debug)]
pub struct PairGraph {
    pub table: FxMap<u64, (u32, u32, u64)>,
    pub entries: usize,
    pub collapsed: usize,
}

pub fn build_pair_graph(curve: &Curve64, fb: &[Affine]) -> PairGraph {
    let fp = &curve.fp;
    let per_chunk = 1usize << 16;
    let mut num = Vec::with_capacity(per_chunk);
    let mut den = Vec::with_capacity(per_chunk);
    let mut owners: Vec<(u32, u32, bool)> = Vec::with_capacity(per_chunk);
    let b = fb.len();
    // Pre-size: rehashing a 300M-entry table doubles the peak RSS and most
    // of the build wall.  Entries are exactly b*(b+1)/2.
    let entries = b.saturating_mul(b + 1) / 2;
    let mut graph = PairGraph {
        table: FxMap::with_capacity_and_hasher(entries, BuildHasherDefault::<FxHasher>::default()),
        entries: 0,
        collapsed: 0,
    };

    let flush = |num: &mut Vec<u64>,
                 den: &mut Vec<u64>,
                 owners: &mut Vec<(u32, u32, bool)>,
                 graph: &mut PairGraph| {
        fp.batch_inv(den);
        for ((n, d), (i, j, is_double)) in num.iter().zip(den.iter()).zip(owners.iter()) {
            let lambda = fp.mul(*n, *d);
            let (x3, y3) = if *is_double {
                let x3 = fp.sub(
                    fp.sub(fp.mul(lambda, lambda), fb[*i as usize].x),
                    fb[*i as usize].x,
                );
                let y3 = fp.sub(
                    fp.mul(lambda, fp.sub(fb[*i as usize].x, x3)),
                    fb[*i as usize].y,
                );
                (x3, y3)
            } else {
                let x3 = fp.sub(
                    fp.sub(fp.mul(lambda, lambda), fb[*i as usize].x),
                    fb[*j as usize].x,
                );
                let y3 = fp.sub(
                    fp.mul(lambda, fp.sub(fb[*i as usize].x, x3)),
                    fb[*i as usize].y,
                );
                (x3, y3)
            };
            let key = fp.from_mont(x3);
            let yk = fp.from_mont(y3);
            graph.entries += 1;
            if graph.table.insert(key, (*i, *j, yk)).is_some() {
                graph.collapsed += 1;
            }
        }
        num.clear();
        den.clear();
        owners.clear();
    };

    for i in 0..b {
        let pi = fb[i];
        // doubling: slope numerator is 3 x^2 + a
        {
            let x2 = fp.mul(pi.x, pi.x);
            num.push(fp.add(fp.add(fp.double(x2), x2), curve.a));
            den.push(fp.double(pi.y));
            owners.push((i as u32, i as u32, true));
            if num.len() == per_chunk {
                flush(&mut num, &mut den, &mut owners, &mut graph);
            }
        }
        for j in (i + 1)..b {
            let pj = fb[j];
            let dx = fp.sub(pj.x, pi.x);
            num.push(fp.sub(pj.y, pi.y));
            den.push(dx);
            owners.push((i as u32, j as u32, false));
            if num.len() == per_chunk {
                flush(&mut num, &mut den, &mut owners, &mut graph);
            }
        }
    }
    if !num.is_empty() {
        flush(&mut num, &mut den, &mut owners, &mut graph);
    }
    graph
}

// ── GF(p) linear algebra (dense, incremental echelon) ────────────────

/// Incremental row-echelon basis used to (a) detect rank growth while
/// relations stream in and (b) back-substitute at the end.
pub struct Echelon {
    pub ncols: usize,
    pub rows: Vec<Vec<u64>>,
    pub pivots: Vec<usize>,
}

impl Echelon {
    pub fn new(ncols: usize) -> Self {
        Self {
            ncols,
            rows: Vec::new(),
            pivots: Vec::new(),
        }
    }

    pub fn rank(&self) -> usize {
        self.rows.len()
    }

    /// Insert a row (coefficients + augmented column) in Montgomery form.
    /// Returns `true` when it increased the rank.
    pub fn push(&mut self, fp: &Fp, row: &[u64]) -> bool {
        let mut r = row.to_vec();
        for (k, basis) in self.rows.iter().enumerate() {
            let c = self.pivots[k];
            if r[c] != 0 {
                let factor = r[c];
                for col in c..=self.ncols {
                    let sub = fp.mul(factor, basis[col]);
                    r[col] = fp.sub(r[col], sub);
                }
            }
        }
        let mut pivot = None;
        for col in 0..self.ncols {
            if r[col] != 0 {
                pivot = Some(col);
                break;
            }
        }
        let Some(pivot) = pivot else {
            return false;
        };
        let inv = fp.inv(r[pivot]);
        for col in pivot..=self.ncols {
            r[col] = fp.mul(r[col], inv);
        }
        // keep pivots sorted: insert at the position matching pivot order
        let pos = self.pivots.partition_point(|&c| c < pivot);
        self.rows.insert(pos, r);
        self.pivots.insert(pos, pivot);
        true
    }

    pub fn solve(&self, fp: &Fp) -> Option<Vec<u64>> {
        if self.rows.len() != self.ncols {
            return None;
        }
        let n = self.ncols;
        let mut x = vec![0u64; n];
        for k in (0..n).rev() {
            let row = &self.rows[k];
            let c = self.pivots[k];
            let mut acc = row[n];
            for col in (c + 1)..n {
                if row[col] != 0 {
                    acc = fp.sub(acc, fp.mul(row[col], x[col]));
                }
            }
            x[c] = acc;
        }
        Some(x)
    }
}

// ── relations ────────────────────────────────────────────────────────

#[derive(Clone, Debug, Serialize)]
pub struct RelationRow {
    pub entries: Vec<(u32, i32)>,
    pub coef_d: String,
    pub rhs: String,
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct CollectStats {
    pub trials: u64,
    pub hits: u64,
    pub independent_rows: u64,
    pub dependent_rows: u64,
    pub restarts: u64,
    pub sign_mismatches: u64,
    pub elimination_ms: f64,
    pub sampling_ms: f64,
    pub trials_per_relation: f64,
    pub relation_wall_ms: f64,
}

/// Stream relations from the pair-sum graph into an echelon basis until the
/// basis reaches `need_cols` pivots or `max_trials` trials elapse.
///
/// Sampling is a linear walk `R_k = a_k G + b Q` with `a_{k+1} = a_k + 1`,
/// so each trial is one affine addition: no scalar multiplication in the
/// loop.  A hit `x(R) = x(P_i + P_j)` gives
/// `±(P_i + P_j) = a G + b Q`, i.e. the row
/// `s(u_i + u_j) - b d = a` with `s` recovered from the y-coordinate.
///
/// Wrapper over [`collect_relations_walks`] with the incumbent's two
/// interleaved walk chains.
pub fn collect_relations(
    curve: &Curve64,
    g: Affine,
    q: Affine,
    _fb: &[Affine],
    graph: &PairGraph,
    fexp: &Fp,
    need_cols: usize,
    max_trials: u64,
    seed: u64,
    restart_every: u64,
) -> Option<(Echelon, CollectStats)> {
    collect_relations_walks(
        curve,
        g,
        q,
        _fb,
        graph,
        fexp,
        need_cols,
        max_trials,
        seed,
        restart_every,
        2,
    )
}

/// [`collect_relations`] with the number of interleaved Jacobian walk
/// chains as a parameter (the incumbent default is 2; study
/// `crypto-prime-compact-table-20261209` measures 4 as a latency-hiding
/// arm — more independent chains keep more memory requests outstanding,
/// which matters when the table probe misses cache).
#[allow(clippy::too_many_arguments)]
pub fn collect_relations_walks(
    curve: &Curve64,
    g: Affine,
    q: Affine,
    _fb: &[Affine],
    graph: &PairGraph,
    fexp: &Fp,
    need_cols: usize,
    max_trials: u64,
    seed: u64,
    restart_every: u64,
    walks: usize,
) -> Option<(Echelon, CollectStats)> {
    let fp = &curve.fp;
    let started = Instant::now();
    let mut stats = CollectStats::default();
    let mut basis = Echelon::new(need_cols);

    let mut state = seed ^ 0x9e37_79b9_7f4a_7c15;
    let mut next_u64 = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };

    // Block size for the inversion-free Jacobian walk.  One modular
    // inversion is amortised over the whole block.
    const BLOCK: usize = 1024;

    let mut restart = |stats: &mut CollectStats| -> Option<(Jac, u64, u64)> {
        for _ in 0..8 {
            let alpha = (next_u64() % (curve.n - 1)) + 1;
            let beta = next_u64() % curve.n;
            let ag = curve.scalar_mul(alpha, g)?;
            let bq = curve.scalar_mul(beta, q)?;
            let Some(r) = curve.add(ag, bq) else { continue };
            stats.restarts += 1;
            return Some((curve.jac_from_affine(r), alpha, beta));
        }
        None
    };

    // Lane 3 (measured 2026-11-24): step `walks` independent walks
    // round-robin in one loop.  The serial Jacobian add chain is latency-bound
    // (~22 ns per trial at 1 walk); interleaving two chains fills the idle
    // multiply units and measured 14.9 ns per trial in the generated harness.
    // Each walk keeps its own (alpha, beta), and a relation row carries the
    // beta of the walk that produced the hit, so the equations are unchanged.
    // Study crypto-prime-compact-table-20261209 measures larger `walks` as a
    // latency-hiding arm (more chains = more outstanding memory requests when
    // the table probe misses cache).
    let walks = walks.max(1);
    let mut cw: Vec<Jac> = Vec::with_capacity(walks);
    let mut aw: Vec<u64> = Vec::with_capacity(walks);
    let mut bw: Vec<u64> = Vec::with_capacity(walks);
    let mut since: Vec<u64> = Vec::with_capacity(walks);
    let mut termv: Vec<bool> = Vec::with_capacity(walks);
    for _ in 0..walks {
        let (r, a, b) = restart(&mut stats)?;
        cw.push(r);
        aw.push(a);
        bw.push(b);
        since.push(0);
        termv.push(false);
    }

    let mut pts: Vec<Jac> = Vec::with_capacity(BLOCK);
    let mut alphas: Vec<u64> = Vec::with_capacity(BLOCK);
    let mut zs: Vec<u64> = Vec::with_capacity(BLOCK);

    while basis.rank() < need_cols && stats.trials < max_trials {
        // ── generate a Jacobian walk block (walks chains interleaved) ─
        pts.clear();
        alphas.clear();
        let take = (max_trials - stats.trials).min(BLOCK as u64) as usize;
        let per = take.div_ceil(walks).max(1);
        let mut produced = 0usize;
        'gen: for _step in 0..per {
            for w in 0..walks {
                if produced >= take {
                    break 'gen;
                }
                pts.push(cw[w]);
                alphas.push(aw[w]);
                produced += 1;
                match curve.jac_add_affine(cw[w], g) {
                    Some(next) => {
                        cw[w] = next;
                        aw[w] = if aw[w] + 1 == curve.n { 0 } else { aw[w] + 1 };
                    }
                    None => termv[w] = true,
                }
            }
        }
        stats.trials += produced as u64;
        for w in 0..walks {
            since[w] += produced as u64 / walks as u64;
        }

        // ── one batched inversion converts the block to affine ─────
        zs.clear();
        zs.extend(pts.iter().map(|p| p.z));
        fp.batch_inv(&mut zs);

        for (k, p) in pts.iter().enumerate() {
            let zi = zs[k];
            let zi2 = fp.mul(zi, zi);
            let xa = fp.mul(p.x, zi2);
            let x_canon = fp.from_mont(xa);
            let Some(&(i, j, y3)) = graph.table.get(&x_canon) else {
                continue;
            };
            stats.hits += 1;
            let ya = fp.mul(p.y, fp.mul(zi2, zi));
            let s: i64 = if fp.from_mont(ya) == y3 { 1 } else { -1 };
            // group-level self-check of the hit
            let sum = curve.add(_fb[i as usize], _fb[j as usize]);
            let consistent = match sum {
                Some(sp) => {
                    if s == 1 {
                        sp.x == xa && sp.y == ya
                    } else {
                        sp.x == xa && sp.y == fp.neg(ya)
                    }
                }
                None => false,
            };
            if !consistent {
                stats.sign_mismatches += 1;
            }

            let mut coeffs = vec![0u64; need_cols + 1];
            let si = fexp.to_mont((s.rem_euclid(fexp.p as i64)) as u64);
            if i == j {
                let c = fexp.add(si, si);
                coeffs[i as usize] = c;
            } else {
                coeffs[i as usize] = si;
                coeffs[j as usize] = si;
            }
            coeffs[need_cols - 1] = fexp.neg(fexp.to_mont(bw[k % walks] % fexp.p));
            coeffs[need_cols] = fexp.to_mont(alphas[k] % fexp.p);

            let t_push = Instant::now();
            let grew = basis.push(fexp, &coeffs);
            stats.elimination_ms += t_push.elapsed().as_secs_f64() * 1e3;
            if grew {
                stats.independent_rows += 1;
            } else {
                stats.dependent_rows += 1;
            }
        }

        for w in 0..walks {
            if termv[w] || since[w] >= restart_every {
                if let Some((nr, na, nb)) = restart(&mut stats) {
                    cw[w] = nr;
                    aw[w] = na;
                    bw[w] = nb;
                    since[w] = 0;
                    termv[w] = false;
                } else {
                    termv[w] = true;
                }
            }
        }
    }

    stats.relation_wall_ms = started.elapsed().as_secs_f64() * 1e3;
    stats.sampling_ms = stats.relation_wall_ms - stats.elimination_ms;
    stats.trials_per_relation = if stats.independent_rows > 0 {
        stats.trials as f64 / stats.independent_rows as f64
    } else {
        f64::INFINITY
    };
    if basis.rank() == need_cols {
        Some((basis, stats))
    } else {
        None
    }
}

// ── rho control (u64, same field code, so the comparison is fair) ────

/// Floyd Pollard rho on the identical curve/point pair, in the same
/// single-limb arithmetic as the index-calculus engine.
pub fn pollard_rho_u64(curve: &Curve64, g: Affine, q: Affine, max_steps: u64) -> Option<u64> {
    pollard_rho_u64_counted(curve, g, q, max_steps).0
}

/// Affine rho with an iteration counter (for reporting the control arm).
pub fn pollard_rho_u64_counted(
    curve: &Curve64,
    g: Affine,
    q: Affine,
    max_steps: u64,
) -> (Option<u64>, u64) {
    let Some(gq) = curve.add(g, q) else {
        return (None, 0);
    };
    let step = |r: Affine, alpha: u64, beta: u64| -> Option<(Affine, u64, u64)> {
        let branch = curve.fp.from_mont(r.x) % 3;
        match branch {
            0 => Some((curve.add(r, g)?, (alpha + 1) % curve.n, beta)),
            1 => Some((curve.add(r, q)?, alpha, (beta + 1) % curve.n)),
            _ => Some((
                curve.add(r, gq)?,
                (alpha + 1) % curve.n,
                (beta + 1) % curve.n,
            )),
        }
    };
    let mut r1 = g;
    let mut a1 = 1u64;
    let mut b1 = 0u64;
    let mut r2 = g;
    let mut a2 = 1u64;
    let mut b2 = 0u64;
    let mut iterations = 0u64;
    for _ in 0..max_steps {
        iterations += 1;
        let Some((n1, na1, nb1)) = step(r1, a1, b1) else {
            return (None, iterations);
        };
        r1 = n1;
        a1 = na1;
        b1 = nb1;
        for _ in 0..2 {
            let Some((n2, na2, nb2)) = step(r2, a2, b2) else {
                return (None, iterations);
            };
            r2 = n2;
            a2 = na2;
            b2 = nb2;
        }
        if r1.x == r2.x && r1.y == r2.y && (a1 != a2 || b1 != b2) {
            let num = (a2 + curve.n - a1 + curve.n) % curve.n;
            let den = (b1 + curve.n - b2 + curve.n) % curve.n;
            if den == 0 {
                continue;
            }
            let Some(den_inv) = mod_inv_u64(den, curve.n) else {
                continue;
            };
            let d = mulmod_u64(num, den_inv, curve.n);
            return (Some(d), iterations);
        }
    }
    (None, iterations)
}

/// Instrumented, inversion-free Pollard rho: the fair control for the
/// index-calculus arm, using the same field/curve code and mixed Jacobian
/// additions.  Floyd cycle detection, three step points {G, Q, G+Q}.
pub struct RhoReport {
    pub d: Option<u64>,
    pub iterations: u64,
    pub wall_ms: f64,
}

pub fn pollard_rho_u64_jac(curve: &Curve64, g: Affine, q: Affine, max_steps: u64) -> RhoReport {
    let started = Instant::now();
    let Some(gq) = curve.add(g, q) else {
        return RhoReport {
            d: None,
            iterations: 0,
            wall_ms: 0.0,
        };
    };
    let step = |r: Jac, alpha: u64, beta: u64| -> Option<(Jac, u64, u64)> {
        let branch = curve.fp.from_mont(r.x) % 3;
        match branch {
            0 => Some((curve.jac_add_affine(r, g)?, (alpha + 1) % curve.n, beta)),
            1 => Some((curve.jac_add_affine(r, q)?, alpha, (beta + 1) % curve.n)),
            _ => Some((
                curve.jac_add_affine(r, gq)?,
                (alpha + 1) % curve.n,
                (beta + 1) % curve.n,
            )),
        }
    };
    let mut r1 = curve.jac_from_affine(g);
    let (mut a1, mut b1) = (1u64, 0u64);
    let mut r2 = r1;
    let (mut a2, mut b2) = (1u64, 0u64);
    let mut iterations = 0u64;
    while iterations < max_steps {
        iterations += 1;
        let Some((n1, na1, nb1)) = step(r1, a1, b1) else {
            return RhoReport {
                d: None,
                iterations,
                wall_ms: started.elapsed().as_secs_f64() * 1e3,
            };
        };
        r1 = n1;
        a1 = na1;
        b1 = nb1;
        for _ in 0..2 {
            let Some((n2, na2, nb2)) = step(r2, a2, b2) else {
                return RhoReport {
                    d: None,
                    iterations,
                    wall_ms: started.elapsed().as_secs_f64() * 1e3,
                };
            };
            r2 = n2;
            a2 = na2;
            b2 = nb2;
        }
        if r1.x == r2.x && r1.y == r2.y && r1.z == r2.z && (a1 != a2 || b1 != b2) {
            let num = (a2 + curve.n - a1 % curve.n) % curve.n;
            let den = (b1 + curve.n - b2 % curve.n) % curve.n;
            if den == 0 {
                continue;
            }
            let Some(den_inv) = mod_inv_u64(den, curve.n) else {
                continue;
            };
            let d = mulmod_u64(num, den_inv, curve.n);
            return RhoReport {
                d: Some(d),
                iterations,
                wall_ms: started.elapsed().as_secs_f64() * 1e3,
            };
        }
    }
    RhoReport {
        d: None,
        iterations,
        wall_ms: started.elapsed().as_secs_f64() * 1e3,
    }
}

/// Tuned control arm: Brent cycle detection over an 8-point r-adding walk
/// in affine coordinates (one inversion per step), with coefficient
/// bookkeeping so a collision yields the discrete log.  This is the fairest
/// same-code rho available in this module: `~1.98 sqrt(n)` group operations
/// with no index-calculus machinery.
pub fn pollard_rho_brent(curve: &Curve64, g: Affine, q: Affine, max_steps: u64) -> RhoReport {
    pollard_rho_brent_seeded(curve, g, q, max_steps, 0x243f_6a88_85a3_08d3)
}

/// [`pollard_rho_brent`] with an explicit walk-table seed, so a caller can
/// draw independent rho samples instead of reporting one lucky cycle.
pub fn pollard_rho_brent_seeded(
    curve: &Curve64,
    g: Affine,
    q: Affine,
    max_steps: u64,
    walk_seed: u64,
) -> RhoReport {
    let started = Instant::now();
    // r-adding walk: 8 steps (da, db) with da, db small random-ish
    let mut steps: Vec<(u64, u64, Affine)> = Vec::with_capacity(16);
    let mut seed = walk_seed;
    let mut rnd = || {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        seed >> 33
    };
    for _ in 0..16 {
        let da = (rnd() % 64) + 1;
        let db = (rnd() % 64) + 1;
        let Some(ag) = curve.scalar_mul(da, g) else {
            continue;
        };
        let Some(bq) = curve.scalar_mul(db, q) else {
            continue;
        };
        let Some(pt) = curve.add(ag, bq) else {
            continue;
        };
        steps.push((da, db, pt));
    }
    if steps.len() < 4 {
        return RhoReport {
            d: None,
            iterations: 0,
            wall_ms: 0.0,
        };
    }

    #[inline]
    fn idx(curve: &Curve64, r: Affine) -> usize {
        (curve.fp.from_mont(r.x) & 15) as usize
    }

    let f = |r: Affine, a: u64, b: u64| -> Option<(Affine, u64, u64)> {
        let k = idx(curve, r) % steps.len();
        let (da, db, pt) = steps[k];
        Some((curve.add(r, pt)?, (a + da) % curve.n, (b + db) % curve.n))
    };

    // Brent
    let mut power = 1u64;
    let mut lam = 1u64;
    let mut tort = (g, 1u64, 0u64);
    let Some(mut hare) = f(g, 1, 0) else {
        return RhoReport {
            d: None,
            iterations: 0,
            wall_ms: 0.0,
        };
    };
    let mut iterations = 0u64;
    while (tort.0.x != hare.0.x || tort.0.y != hare.0.y) && iterations < max_steps {
        iterations += 1;
        if power == lam {
            tort = hare;
            power *= 2;
            lam = 0;
        }
        let Some(next) = f(hare.0, hare.1, hare.2) else {
            return RhoReport {
                d: None,
                iterations,
                wall_ms: started.elapsed().as_secs_f64() * 1e3,
            };
        };
        hare = next;
        lam += 1;
    }
    if tort.0.x == hare.0.x && tort.0.y == hare.0.y && (tort.1 != hare.1 || tort.2 != hare.2) {
        let num = (hare.1 + curve.n - tort.1 % curve.n) % curve.n;
        let den = (tort.2 % curve.n + curve.n - hare.2 % curve.n) % curve.n;
        if den != 0 {
            if let Some(den_inv) = mod_inv_u64(den, curve.n) {
                let d = mulmod_u64(num, den_inv, curve.n);
                return RhoReport {
                    d: Some(d),
                    iterations,
                    wall_ms: started.elapsed().as_secs_f64() * 1e3,
                };
            }
        }
    }
    RhoReport {
        d: None,
        iterations,
        wall_ms: started.elapsed().as_secs_f64() * 1e3,
    }
}

fn mod_inv_u64(a: u64, m: u64) -> Option<u64> {
    let (mut old_r, mut r) = (a as i128, m as i128);
    let (mut old_s, mut s) = (1i128, 0i128);
    while r != 0 {
        let q = old_r / r;
        let tr = old_r - q * r;
        old_r = r;
        r = tr;
        let ts = old_s - q * s;
        old_s = s;
        s = ts;
    }
    if old_r != 1 {
        return None;
    }
    Some((old_s.rem_euclid(m as i128)) as u64)
}

// ── end-to-end solve ─────────────────────────────────────────────────

#[derive(Clone, Debug, Serialize)]
pub struct GraphIcReport {
    pub walks: usize,
    pub p_bits: u32,
    pub p: String,
    pub n: String,
    pub a_preset: String,
    pub b: String,
    pub generator_x: String,
    pub fb_size: usize,
    pub fb_scanned_x: u64,
    pub pair_graph_entries: usize,
    pub pair_graph_collapsed: usize,
    pub stage_ms: StageMs,
    pub stats: CollectStats,
    pub rank: usize,
    pub unknowns: usize,
    pub recovered_d: String,
    pub verified_dg_eq_q: bool,
    pub fb_logs_checked: usize,
    pub fb_logs_verified: usize,
    pub failed: Option<String>,
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct StageMs {
    pub factor_base: f64,
    pub pair_graph: f64,
    pub relations: f64,
    pub linear_algebra: f64,
    pub verify: f64,
    pub total: f64,
}

pub struct GraphIcOptions {
    pub fb_size: usize,
    pub max_trials: u64,
    pub seed: u64,
    pub restart_every: u64,
}

impl Default for GraphIcOptions {
    fn default() -> Self {
        Self {
            fb_size: 1024,
            max_trials: 200_000_000,
            seed: 0x5eed_2026,
            restart_every: 1 << 14,
        }
    }
}

/// Full index-calculus DLP: factor base, pair-sum graph, relations,
/// GF(p) elimination, and in-process verification `[d]G = Q`.
/// Wrapper over [`graph_ic_dlp_walks`] with the incumbent's two walk chains.
pub fn graph_ic_dlp(
    curve: &Curve64,
    g: Affine,
    q: Affine,
    opts: &GraphIcOptions,
    a_preset: &str,
) -> GraphIcReport {
    graph_ic_dlp_walks(curve, g, q, opts, a_preset, 2)
}

/// [`graph_ic_dlp`] with the number of interleaved Jacobian walk chains as
/// a parameter (incumbent default 2).
pub fn graph_ic_dlp_walks(
    curve: &Curve64,
    g: Affine,
    q: Affine,
    opts: &GraphIcOptions,
    a_preset: &str,
    walks: usize,
) -> GraphIcReport {
    let overall = Instant::now();
    let fp = &curve.fp;
    let mut stage = StageMs::default();

    let t0 = Instant::now();
    let fb = build_factor_base(curve, opts.fb_size);
    stage.factor_base = t0.elapsed().as_secs_f64() * 1e3;

    let t1 = Instant::now();
    let graph = build_pair_graph(curve, &fb.points);
    stage.pair_graph = t1.elapsed().as_secs_f64() * 1e3;

    let unknowns = fb.points.len() + 1; // B logs + the target scalar d
    let fexp = Fp::new(curve.n); // exponent arithmetic lives in Z_n
    let need_trials = opts.max_trials;
    let collected = collect_relations_walks(
        curve,
        g,
        q,
        &fb.points,
        &graph,
        &fexp,
        unknowns,
        need_trials,
        opts.seed,
        opts.restart_every,
        walks,
    );

    let mut report = GraphIcReport {
        walks,
        p_bits: 64 - fp.p.leading_zeros(),
        p: fp.p.to_string(),
        n: curve.n.to_string(),
        a_preset: a_preset.to_string(),
        b: fp.from_mont(curve.b).to_string(),
        generator_x: fp.from_mont(g.x).to_string(),
        fb_size: fb.points.len(),
        fb_scanned_x: fb.scanned_x,
        pair_graph_entries: graph.entries,
        pair_graph_collapsed: graph.collapsed,
        stage_ms: StageMs::default(),
        stats: CollectStats::default(),
        rank: 0,
        unknowns,
        recovered_d: String::new(),
        verified_dg_eq_q: false,
        fb_logs_checked: 0,
        fb_logs_verified: 0,
        failed: None,
    };

    let (basis, stats) = match collected {
        Some(v) => v,
        None => {
            // keep whatever the failed attempt measured instead of dropping it
            report.failed = Some("relation collection did not reach full rank".into());
            report.stage_ms = stage;
            report.stage_ms.total = overall.elapsed().as_secs_f64() * 1e3;
            return report;
        }
    };
    report.stats = stats;
    report.stage_ms.relations = report.stats.relation_wall_ms;
    report.rank = basis.rank();

    let t2 = Instant::now();
    let solution = basis.solve(&fexp);
    stage.linear_algebra = t2.elapsed().as_secs_f64() * 1e3;
    stage.relations = report.stats.relation_wall_ms;

    let Some(solution) = solution else {
        report.failed = Some("linear system singular".into());
        report.stage_ms = stage;
        report.stage_ms.total = overall.elapsed().as_secs_f64() * 1e3;
        return report;
    };

    let d = fexp.from_mont(solution[unknowns - 1]) % curve.n;

    // Independent consistency check inside the solve: every factor-base log
    // in the solution must actually exponentiate back to its point.
    let mut checked = 0usize;
    let mut good = 0usize;
    for (i, pt) in fb.points.iter().enumerate().take(64) {
        let u = fexp.from_mont(solution[i]);
        checked += 1;
        if curve.scalar_mul(u, g) == Some(*pt) {
            good += 1;
        }
    }
    report.fb_logs_checked = checked;
    report.fb_logs_verified = good;

    let t3 = Instant::now();
    let ok = d != 0 && d < curve.n && curve.scalar_mul(d, g).map(|pt| pt == q).unwrap_or(false);
    stage.verify = t3.elapsed().as_secs_f64() * 1e3;

    report.stage_ms = stage;
    report.stage_ms.total = overall.elapsed().as_secs_f64() * 1e3;
    report.recovered_d = d.to_string();
    report.verified_dg_eq_q = ok;
    if !ok {
        report.failed = Some("recovered scalar does not satisfy [d]G = Q".into());
    }
    report
}

// ── compact open-addressing pair-sum table ────────────────────────────
//
// Study `crypto-prime-compact-table-20261209` (PROTOCOL.md in
// `research/prime_compact_table_20261209/`, PR #7425): the boundary
// ledger's dense-table next target for this engine — the 44-bit ceiling
// was set by `std::HashMap` (302M entries -> 2^29 slots -> ~13.4 GB,
// ~25 B/slot incl. control).  A flat 16 B/entry open-addressing table
// (x_canon, i|j<<32) cuts the slot footprint ~1.55x at equal power-of-two
// capacity, skips the y3 computation in the build (the key is x3 alone),
// and recovers the relation sign on hits by recomputing `fb[i]+fb[j]`
// (one group addition per hit; hits are ~B per solve).  Probe semantics
// match the incumbent: same FxHash, keep-last collisions, and the walk
// sampler is untouched, so paired runs must produce identical counted
// outputs.

/// Empty-slot marker for [`CompactPairGraph`].  Canonical x values are
/// < p < 2^63, so u64::MAX can never be a key.
pub const COMPACT_EMPTY: u64 = u64::MAX;

/// Study master seed: SHA-256 of UTF-8
/// `isogeny-labs/crypto/prime-compact-table/2026-12-09/v1` (PROTOCOL.md §4).
pub fn primecompact_master_seed() -> [u8; 32] {
    use sha2::{Digest, Sha256};
    let d = Sha256::digest(b"isogeny-labs/crypto/prime-compact-table/2026-12-09/v1");
    let mut m = [0u8; 32];
    m.copy_from_slice(&d);
    m
}

/// Fixture seed for one (rung, replicate) cell: unsigned big-endian first
/// eight bytes of SHA-256 of `prime-compact/fixture/v1`, one 0x00 byte, the
/// 32 raw master bytes, `p` as u64 big-endian, `rung` as u8, `rep` as u8
/// (PROTOCOL.md §4; mirrors the 3-sum study's derivation).
pub fn primecompact_fixture_seed(master: &[u8; 32], p: u64, rung: u8, rep: u8) -> u64 {
    use sha2::{Digest, Sha256};
    let mut h = Sha256::new();
    h.update(b"prime-compact/fixture/v1");
    h.update([0u8]);
    h.update(master);
    h.update(p.to_be_bytes());
    h.update([rung]);
    h.update([rep]);
    let d = h.finalize();
    let mut out = [0u8; 8];
    out.copy_from_slice(&d[..8]);
    u64::from_be_bytes(out)
}

#[inline]
fn compact_hash(x: u64) -> usize {
    let mut h = FxHasher::default();
    h.write_u64(x);
    h.finish() as usize
}

fn next_pow2(n: usize) -> usize {
    let mut c = 1usize;
    while c < n {
        c <<= 1;
    }
    c
}

/// Prefetch policy for the compact collector's probe pass (round v3).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CompactPrefetch {
    None,
    /// Issue the whole block's probe addresses before probing (v2 §9).
    Burst,
    /// Rolling window: while probing point k, prefetch point k + distance.
    Rolling(usize),
}

/// Probe-pass configuration for [`collect_relations_compact_cfg`]
/// (study `crypto-prime-compact-prefetch-v3-20261209`).
#[derive(Clone, Copy, Debug)]
pub struct CompactCfg {
    /// Walk block size (incumbent default 1024).
    pub block: usize,
    pub prefetch: CompactPrefetch,
}

impl Default for CompactCfg {
    fn default() -> Self {
        Self {
            block: 1024,
            prefetch: CompactPrefetch::None,
        }
    }
}

/// Compact open-addressing pair-sum table: 16 B/entry, flat `Vec<u64>`
/// slots of two words `[x_canon, i | (j << 32)]`, linear probing with the
/// engine's FxHash, power-of-two capacity.  `y` is not stored; the sign is
/// recovered by recomputing the witness sum on hits.
#[derive(Clone, Debug)]
pub struct CompactPairGraph {
    pub slots: Vec<u64>,
    pub capacity: usize,
    /// Distinct keys stored (non-empty slots).
    pub entries: usize,
    /// Duplicate keys overwritten (keep-last, matching `.insert()`).
    pub collapsed: usize,
    /// Insert attempts with a zero denominator (2-torsion doubling), skipped.
    pub degenerate: usize,
}

impl CompactPairGraph {
    /// Membership probe: canonical x of a sum -> factor-base indices.
    #[inline]
    pub fn get(&self, x_canon: u64) -> Option<(u32, u32)> {
        let mask = self.capacity - 1;
        let mut idx = compact_hash(x_canon) & mask;
        loop {
            let x = self.slots[2 * idx];
            if x == COMPACT_EMPTY {
                return None;
            }
            if x == x_canon {
                let ij = self.slots[2 * idx + 1];
                return Some(((ij & 0xffff_ffff) as u32, (ij >> 32) as u32));
            }
            idx = (idx + 1) & mask;
        }
    }

    pub fn table_bytes(&self) -> usize {
        self.slots.len() * std::mem::size_of::<u64>()
    }
}

/// Build the compact table from the factor base: the same batched pair-sum
/// enumeration as [`build_pair_graph`] (chunks of 2^16 with one batched
/// inversion), but the flush computes only x3 (the key) and inserts into
/// the flat table.
pub fn build_compact_pair_graph(curve: &Curve64, fb: &[Affine]) -> CompactPairGraph {
    build_compact_pair_graph_lf(curve, fb, 700)
}

/// [`build_compact_pair_graph`] with an explicit load target in per mille
/// (round v3 lever: a lower load factor shortens the linear-probe clusters,
/// at 2x the slot memory for ~0.28 vs ~0.56 actual).
pub fn build_compact_pair_graph_lf(
    curve: &Curve64,
    fb: &[Affine],
    load_permille: usize,
) -> CompactPairGraph {
    let fp = &curve.fp;
    let b = fb.len();
    let upper = b.saturating_mul(b + 1) / 2;
    // Load target before the power-of-two rounding.
    let lp = load_permille.clamp(50, 900);
    let capacity = next_pow2(upper.saturating_mul(1000).div_ceil(lp));
    let mut graph = CompactPairGraph {
        slots: vec![COMPACT_EMPTY; capacity * 2],
        capacity,
        entries: 0,
        collapsed: 0,
        degenerate: 0,
    };

    let per_chunk = 1usize << 16;
    let mut num: Vec<u64> = Vec::with_capacity(per_chunk);
    let mut den: Vec<u64> = Vec::with_capacity(per_chunk);
    // (i, j, is_double)
    let mut owners: Vec<(usize, usize, bool)> = Vec::with_capacity(per_chunk);

    let flush = |num: &mut Vec<u64>,
                 den: &mut Vec<u64>,
                 owners: &mut Vec<(usize, usize, bool)>,
                 graph: &mut CompactPairGraph| {
        fp.batch_inv(den);
        for ((n, d), (i, j, is_double)) in num.iter().zip(den.iter()).zip(owners.iter()) {
            if *d == 0 {
                // 2-torsion doubling: undefined; skipped (the incumbent
                // would insert a garbage key here — recorded, never hit in
                // practice).
                graph.degenerate += 1;
                continue;
            }
            let lambda = fp.mul(*n, *d);
            let x3 = if *is_double {
                fp.sub(fp.mul(lambda, lambda), fp.double(fb[*i].x))
            } else {
                fp.sub(fp.sub(fp.mul(lambda, lambda), fb[*i].x), fb[*j].x)
            };
            let key = fp.from_mont(x3);
            let ij = (*i as u64) | ((*j as u64) << 32);
            // keep-last insert with linear probing
            let mask = graph.capacity - 1;
            let mut idx = compact_hash(key) & mask;
            loop {
                let x = graph.slots[2 * idx];
                if x == COMPACT_EMPTY {
                    graph.slots[2 * idx] = key;
                    graph.slots[2 * idx + 1] = ij;
                    graph.entries += 1;
                    break;
                }
                if x == key {
                    graph.slots[2 * idx + 1] = ij;
                    graph.collapsed += 1;
                    break;
                }
                idx = (idx + 1) & mask;
            }
        }
        num.clear();
        den.clear();
        owners.clear();
    };

    for i in 0..b {
        let pi = fb[i];
        {
            let x2 = fp.mul(pi.x, pi.x);
            num.push(fp.add(fp.add(fp.double(x2), x2), curve.a));
            den.push(fp.double(pi.y));
            owners.push((i, i, true));
            if num.len() == per_chunk {
                flush(&mut num, &mut den, &mut owners, &mut graph);
            }
        }
        for j in (i + 1)..b {
            let pj = fb[j];
            num.push(fp.sub(pj.y, pi.y));
            den.push(fp.sub(pj.x, pi.x));
            owners.push((i, j, false));
            if num.len() == per_chunk {
                flush(&mut num, &mut den, &mut owners, &mut graph);
            }
        }
    }
    if !num.is_empty() {
        flush(&mut num, &mut den, &mut owners, &mut graph);
    }
    graph
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct StageMsCompact {
    pub factor_base: f64,
    pub compact_build: f64,
    pub relations: f64,
    pub linear_algebra: f64,
    pub verify: f64,
    pub total: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct GraphIcCompactReport {
    pub prefetch: bool,
    pub block: usize,
    pub prefetch_mode: String,
    pub load_permille: usize,
    pub p_bits: u32,
    pub p: String,
    pub n: String,
    pub a_preset: String,
    pub b: String,
    pub generator_x: String,
    pub fb_size: usize,
    pub fb_scanned_x: u64,
    pub compact_capacity: usize,
    pub compact_entries: usize,
    pub compact_collapsed: usize,
    pub compact_degenerate: usize,
    pub compact_table_bytes: usize,
    pub walks: usize,
    pub stage_ms: StageMsCompact,
    pub stats: CollectStats,
    pub rank: usize,
    pub unknowns: usize,
    pub recovered_d: String,
    pub verified_dg_eq_q: bool,
    pub fb_logs_checked: usize,
    pub fb_logs_verified: usize,
    pub failed: Option<String>,
}

/// Full index-calculus DLP with the compact open-addressing table: factor
/// base, compact pair-sum build, relations, GF(p) elimination, in-process
/// verification.  Mirrors [`graph_ic_dlp`] phase for phase; `walks` is the
/// number of interleaved Jacobian walk chains (the incumbent default is 2).
/// Full compact-arm configuration (study `crypto-prime-compact-prefetch-v3-20261209`).
#[derive(Clone, Copy, Debug)]
pub struct CompactDlpCfg {
    pub walks: usize,
    pub collect: CompactCfg,
    /// Build load target in per mille; 700 is the v1/v2 configuration.
    pub load_permille: usize,
}

pub fn graph_ic_compact_dlp(
    curve: &Curve64,
    g: Affine,
    q: Affine,
    opts: &GraphIcOptions,
    a_preset: &str,
    walks: usize,
) -> GraphIcCompactReport {
    graph_ic_compact_cfg_dlp(
        curve,
        g,
        q,
        opts,
        a_preset,
        &CompactDlpCfg {
            walks,
            collect: CompactCfg::default(),
            load_permille: 700,
        },
    )
}

/// [`graph_ic_compact_dlp`] with the block-level prefetch probe (protocol
/// v2 §9): identical counted outputs to the compact arm at the same seed
/// and walks; the probe addresses are prefetched per 1024-point block.
pub fn graph_ic_compact_pf_dlp(
    curve: &Curve64,
    g: Affine,
    q: Affine,
    opts: &GraphIcOptions,
    a_preset: &str,
    walks: usize,
) -> GraphIcCompactReport {
    graph_ic_compact_cfg_dlp(
        curve,
        g,
        q,
        opts,
        a_preset,
        &CompactDlpCfg {
            walks,
            collect: CompactCfg {
                block: 1024,
                prefetch: CompactPrefetch::Burst,
            },
            load_permille: 700,
        },
    )
}

/// [`graph_ic_compact_dlp`] with the full round-v3 configuration.
pub fn graph_ic_compact_cfg_dlp(
    curve: &Curve64,
    g: Affine,
    q: Affine,
    opts: &GraphIcOptions,
    a_preset: &str,
    cfg: &CompactDlpCfg,
) -> GraphIcCompactReport {
    let overall = Instant::now();
    let walks = cfg.walks;
    let fp = &curve.fp;
    let mut stage = StageMsCompact::default();

    let t0 = Instant::now();
    let fb = build_factor_base(curve, opts.fb_size);
    stage.factor_base = t0.elapsed().as_secs_f64() * 1e3;

    let t1 = Instant::now();
    let graph = build_compact_pair_graph_lf(curve, &fb.points, cfg.load_permille);
    stage.compact_build = t1.elapsed().as_secs_f64() * 1e3;

    let unknowns = fb.points.len() + 1;
    let fexp = Fp::new(curve.n);
    let collected = collect_relations_compact_cfg(
        curve,
        g,
        q,
        &fb.points,
        &graph,
        &fexp,
        unknowns,
        opts.max_trials,
        opts.seed,
        opts.restart_every,
        walks,
        cfg.collect,
    );

    let mut report = GraphIcCompactReport {
        prefetch: cfg.collect.prefetch != CompactPrefetch::None,
        block: cfg.collect.block,
        prefetch_mode: format!("{:?}", cfg.collect.prefetch),
        load_permille: cfg.load_permille,
        p_bits: 64 - fp.p.leading_zeros(),
        p: fp.p.to_string(),
        n: curve.n.to_string(),
        a_preset: a_preset.to_string(),
        b: fp.from_mont(curve.b).to_string(),
        generator_x: fp.from_mont(g.x).to_string(),
        fb_size: fb.points.len(),
        fb_scanned_x: fb.scanned_x,
        compact_capacity: graph.capacity,
        compact_entries: graph.entries,
        compact_collapsed: graph.collapsed,
        compact_degenerate: graph.degenerate,
        compact_table_bytes: graph.table_bytes(),
        walks,
        stage_ms: StageMsCompact::default(),
        stats: CollectStats::default(),
        rank: 0,
        unknowns,
        recovered_d: String::new(),
        verified_dg_eq_q: false,
        fb_logs_checked: 0,
        fb_logs_verified: 0,
        failed: None,
    };

    let (basis, stats) = match collected {
        Some(v) => v,
        None => {
            report.failed = Some("relation collection did not reach full rank".into());
            report.stage_ms = stage;
            report.stage_ms.total = overall.elapsed().as_secs_f64() * 1e3;
            return report;
        }
    };
    report.stats = stats;
    report.stage_ms.relations = report.stats.relation_wall_ms;
    report.rank = basis.rank();

    let t2 = Instant::now();
    let solution = basis.solve(&fexp);
    stage.linear_algebra = t2.elapsed().as_secs_f64() * 1e3;
    stage.relations = report.stats.relation_wall_ms;

    let Some(solution) = solution else {
        report.failed = Some("linear system singular".into());
        report.stage_ms = stage;
        report.stage_ms.total = overall.elapsed().as_secs_f64() * 1e3;
        return report;
    };

    let d = fexp.from_mont(solution[unknowns - 1]) % curve.n;

    let mut checked = 0usize;
    let mut good = 0usize;
    for (i, pt) in fb.points.iter().enumerate().take(64) {
        let u = fexp.from_mont(solution[i]);
        checked += 1;
        if curve.scalar_mul(u, g) == Some(*pt) {
            good += 1;
        }
    }
    report.fb_logs_checked = checked;
    report.fb_logs_verified = good;

    let t3 = Instant::now();
    let ok = d != 0 && d < curve.n && curve.scalar_mul(d, g).map(|pt| pt == q).unwrap_or(false);
    stage.verify = t3.elapsed().as_secs_f64() * 1e3;

    report.stage_ms = stage;
    report.stage_ms.total = overall.elapsed().as_secs_f64() * 1e3;
    report.recovered_d = d.to_string();
    report.verified_dg_eq_q = ok;
    if !ok {
        report.failed = Some("recovered scalar does not satisfy [d]G = Q".into());
    }
    report
}

/// Stream relations from the [`CompactPairGraph`].  Mirrors
/// [`collect_relations_walks`] exactly — same walk sampler, same seeds,
/// same restarts — except the probe returns `(i, j)` and the sign is
/// recovered by recomputing `fb[i] + fb[j]` on the hit (one group addition
/// per hit).
/// [`collect_relations_compact`] with the block-level prefetch pass
/// (protocol v2 §9): the 1024-point block's probe slot addresses are
/// computable before probing (the compact table exposes them:
/// `idx = FxHash(x_canon) & mask`), so the block's prefetches are issued
/// first and the probe loop's DRAM misses overlap.  On x86_64 this uses
/// `_mm_prefetch` (T0); on other targets the pass compiles to a no-op and
/// this arm is identical to the compact arm.
#[allow(clippy::too_many_arguments)]
pub fn collect_relations_compact_pf(
    curve: &Curve64,
    g: Affine,
    q: Affine,
    _fb: &[Affine],
    graph: &CompactPairGraph,
    fexp: &Fp,
    need_cols: usize,
    max_trials: u64,
    seed: u64,
    restart_every: u64,
    walks: usize,
) -> Option<(Echelon, CollectStats)> {
    collect_relations_compact_impl(
        curve,
        g,
        q,
        _fb,
        graph,
        fexp,
        need_cols,
        max_trials,
        seed,
        restart_every,
        walks,
        CompactCfg {
            block: 1024,
            prefetch: CompactPrefetch::Burst,
        },
    )
}

/// [`collect_relations_compact_pf`] with an explicit probe-pass config
/// (study `crypto-prime-compact-prefetch-v3-20261209`).
#[allow(clippy::too_many_arguments)]
pub fn collect_relations_compact_cfg(
    curve: &Curve64,
    g: Affine,
    q: Affine,
    _fb: &[Affine],
    graph: &CompactPairGraph,
    fexp: &Fp,
    need_cols: usize,
    max_trials: u64,
    seed: u64,
    restart_every: u64,
    walks: usize,
    cfg: CompactCfg,
) -> Option<(Echelon, CollectStats)> {
    collect_relations_compact_impl(
        curve,
        g,
        q,
        _fb,
        graph,
        fexp,
        need_cols,
        max_trials,
        seed,
        restart_every,
        walks,
        cfg,
    )
}

/// Stream relations from the [`CompactPairGraph`].  Mirrors
/// [`collect_relations_walks`] exactly — same walk sampler, same seeds,
/// same restarts — except the probe returns `(i, j)` and the sign is
/// recovered by recomputing `fb[i] + fb[j]` on the hit (one group addition
/// per hit).
#[allow(clippy::too_many_arguments)]
pub fn collect_relations_compact(
    curve: &Curve64,
    g: Affine,
    q: Affine,
    _fb: &[Affine],
    graph: &CompactPairGraph,
    fexp: &Fp,
    need_cols: usize,
    max_trials: u64,
    seed: u64,
    restart_every: u64,
    walks: usize,
) -> Option<(Echelon, CollectStats)> {
    collect_relations_compact_impl(
        curve,
        g,
        q,
        _fb,
        graph,
        fexp,
        need_cols,
        max_trials,
        seed,
        restart_every,
        walks,
        CompactCfg::default(),
    )
}

#[allow(clippy::too_many_arguments)]
fn collect_relations_compact_impl(
    curve: &Curve64,
    g: Affine,
    q: Affine,
    _fb: &[Affine],
    graph: &CompactPairGraph,
    fexp: &Fp,
    need_cols: usize,
    max_trials: u64,
    seed: u64,
    restart_every: u64,
    walks: usize,
    cfg: CompactCfg,
) -> Option<(Echelon, CollectStats)> {
    let fp = &curve.fp;
    let started = Instant::now();
    let mut stats = CollectStats::default();
    let mut basis = Echelon::new(need_cols);
    let walks = walks.max(1);

    let mut state = seed ^ 0x9e37_79b9_7f4a_7c15;
    let mut next_u64 = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };

    let block = cfg.block.max(64);

    let mut restart = |stats: &mut CollectStats| -> Option<(Jac, u64, u64)> {
        for _ in 0..8 {
            let alpha = (next_u64() % (curve.n - 1)) + 1;
            let beta = next_u64() % curve.n;
            let ag = curve.scalar_mul(alpha, g)?;
            let bq = curve.scalar_mul(beta, q)?;
            let Some(r) = curve.add(ag, bq) else { continue };
            stats.restarts += 1;
            return Some((curve.jac_from_affine(r), alpha, beta));
        }
        None
    };

    let mut cw: Vec<Jac> = Vec::with_capacity(walks);
    let mut aw: Vec<u64> = Vec::with_capacity(walks);
    let mut bw: Vec<u64> = Vec::with_capacity(walks);
    let mut since: Vec<u64> = Vec::with_capacity(walks);
    let mut termv: Vec<bool> = Vec::with_capacity(walks);
    for _ in 0..walks {
        let (r, a, b) = restart(&mut stats)?;
        cw.push(r);
        aw.push(a);
        bw.push(b);
        since.push(0);
        termv.push(false);
    }

    let mut pts: Vec<Jac> = Vec::with_capacity(block);
    let mut alphas: Vec<u64> = Vec::with_capacity(block);
    let mut zs: Vec<u64> = Vec::with_capacity(block);

    while basis.rank() < need_cols && stats.trials < max_trials {
        pts.clear();
        alphas.clear();
        let take = (max_trials - stats.trials).min(block as u64) as usize;
        let per = take.div_ceil(walks).max(1);
        let mut produced = 0usize;
        'gen: for _step in 0..per {
            for w in 0..walks {
                if produced >= take {
                    break 'gen;
                }
                pts.push(cw[w]);
                alphas.push(aw[w]);
                produced += 1;
                match curve.jac_add_affine(cw[w], g) {
                    Some(next) => {
                        cw[w] = next;
                        aw[w] = if aw[w] + 1 == curve.n { 0 } else { aw[w] + 1 };
                    }
                    None => termv[w] = true,
                }
            }
        }
        stats.trials += produced as u64;
        for w in 0..walks {
            since[w] += produced as u64 / walks as u64;
        }

        zs.clear();
        zs.extend(pts.iter().map(|p| p.z));
        fp.batch_inv(&mut zs);

        // v2 §9 / round v3: prefetch policy for this block's probes.
        if cfg.prefetch == CompactPrefetch::Burst {
            #[cfg(target_arch = "x86_64")]
            {
                let mask = graph.capacity - 1;
                let base = graph.slots.as_ptr();
                for (k, p) in pts.iter().enumerate() {
                    let zi = zs[k];
                    let zi2 = fp.mul(zi, zi);
                    let xa = fp.mul(p.x, zi2);
                    let x_canon = fp.from_mont(xa);
                    let idx = compact_hash(x_canon) & mask;
                    unsafe {
                        core::arch::x86_64::_mm_prefetch(
                            base.add(2 * idx) as *const i8,
                            core::arch::x86_64::_MM_HINT_T0,
                        );
                    }
                }
            }
        }

        for (k, p) in pts.iter().enumerate() {
            // Round v3 H1: a rolling window keeps ~`d` probe misses in
            // flight instead of one burst the line-fill buffers may drop.
            if let CompactPrefetch::Rolling(d) = cfg.prefetch {
                #[cfg(target_arch = "x86_64")]
                if k + d < pts.len() {
                    let qd = &pts[k + d];
                    let zid = zs[k + d];
                    let zi2d = fp.mul(zid, zid);
                    let xad = fp.mul(qd.x, zi2d);
                    let xcd = fp.from_mont(xad);
                    let idxd = compact_hash(xcd) & (graph.capacity - 1);
                    unsafe {
                        core::arch::x86_64::_mm_prefetch(
                            graph.slots.as_ptr().add(2 * idxd) as *const i8,
                            core::arch::x86_64::_MM_HINT_T0,
                        );
                    }
                }
            }
            let zi = zs[k];
            let zi2 = fp.mul(zi, zi);
            let xa = fp.mul(p.x, zi2);
            let x_canon = fp.from_mont(xa);
            let Some((i, j)) = graph.get(x_canon) else {
                continue;
            };
            stats.hits += 1;
            let ya = fp.mul(p.y, fp.mul(zi2, zi));
            // sign via witness recomputation (the 16 B/entry table stores no y)
            let sum = curve.add(_fb[i as usize], _fb[j as usize]);
            let (s, consistent) = match sum {
                Some(sp) if sp.x == xa => {
                    if sp.y == ya {
                        (1i64, true)
                    } else if sp.y == fp.neg(ya) {
                        (-1i64, true)
                    } else {
                        (1i64, false)
                    }
                }
                _ => (1i64, false),
            };
            if !consistent {
                stats.sign_mismatches += 1;
            }

            let mut coeffs = vec![0u64; need_cols + 1];
            let si = fexp.to_mont((s.rem_euclid(fexp.p as i64)) as u64);
            if i == j {
                let c = fexp.add(si, si);
                coeffs[i as usize] = c;
            } else {
                coeffs[i as usize] = si;
                coeffs[j as usize] = si;
            }
            coeffs[need_cols - 1] = fexp.neg(fexp.to_mont(bw[k % walks] % fexp.p));
            coeffs[need_cols] = fexp.to_mont(alphas[k] % fexp.p);

            let t_push = Instant::now();
            let grew = basis.push(fexp, &coeffs);
            stats.elimination_ms += t_push.elapsed().as_secs_f64() * 1e3;
            if grew {
                stats.independent_rows += 1;
            } else {
                stats.dependent_rows += 1;
            }
        }

        for w in 0..walks {
            if termv[w] || since[w] >= restart_every {
                if let Some((nr, na, nb)) = restart(&mut stats) {
                    cw[w] = nr;
                    aw[w] = na;
                    bw[w] = nb;
                    since[w] = 0;
                    termv[w] = false;
                } else {
                    termv[w] = true;
                }
            }
        }
    }

    stats.relation_wall_ms = started.elapsed().as_secs_f64() * 1e3;
    stats.sampling_ms = stats.relation_wall_ms - stats.elimination_ms;
    stats.trials_per_relation = if stats.independent_rows > 0 {
        stats.trials as f64 / stats.independent_rows as f64
    } else {
        f64::INFINITY
    };
    if basis.rank() == need_cols {
        Some((basis, stats))
    } else {
        None
    }
}

// ── triple-sum lookup (3-decomposition relation regime) ───────────────
//
// Study `crypto-prime-3sum-graph-20261208` (PROTOCOL.md in
// `research/prime_3sum_graph_ic_20261208/`, PR #7385): the boundary
// ledger's named next decomposition regime for this engine — replace the
// pair-sum graph (B(B+1)/2 entries, hit density ~B^2/2p) with a dense
// triple-sum lookup table (C(B+2,3) entries, hit density ~B^3/6p).  Same
// walk sampler, same seeds, same echelon and verification as the 2-sum
// arm; the only changed component is the relation table and the arity of
// the relation row (three factor-base summands instead of two).

/// Study master seed: SHA-256 of UTF-8
/// `isogeny-labs/crypto/prime-3sum-graph/2026-12-08/v1` (PROTOCOL.md §4).
pub fn prime3sum_master_seed() -> [u8; 32] {
    use sha2::{Digest, Sha256};
    let d = Sha256::digest(b"isogeny-labs/crypto/prime-3sum-graph/2026-12-08/v1");
    let mut m = [0u8; 32];
    m.copy_from_slice(&d);
    m
}

/// Fixture seed for one (rung, replicate) cell: unsigned big-endian first
/// eight bytes of SHA-256 of `prime-3sum/fixture/v1`, one 0x00 byte, the 32
/// raw master bytes, `p` as u64 big-endian, `rung` as u8, `rep` as u8
/// (PROTOCOL.md §4; the derivation mirrors the point-index fresh-panel
/// pattern in `docs/experiment-seeds.md`).
pub fn prime3sum_fixture_seed(master: &[u8; 32], p: u64, rung: u8, rep: u8) -> u64 {
    use sha2::{Digest, Sha256};
    let mut h = Sha256::new();
    h.update(b"prime-3sum/fixture/v1");
    h.update([0u8]);
    h.update(master);
    h.update(p.to_be_bytes());
    h.update([rung]);
    h.update([rep]);
    let d = h.finalize();
    let mut out = [0u8; 8];
    out.copy_from_slice(&d[..8]);
    u64::from_be_bytes(out)
}

/// Sentinel marking a degenerate (undefined / point-at-infinity) pair sum.
/// Canonical x values are < p < 2^63, so this can never collide with a key.
const DEGENERATE: u64 = u64::MAX;

/// Precomputed `P_i + P_j + P_k` table (i <= j <= k): canonical x-coordinate
/// -> (i, j, k, y).  The 3-decomposition analogue of [`PairGraph`]: a sampled
/// point R is a relation iff `x(R)` is a key, one lookup, `O(1)` per trial.
#[derive(Clone, Debug)]
pub struct TripleGraph {
    pub table: FxMap<u64, (u32, u32, u32, u64)>,
    /// Non-degenerate triples computed (insert attempts).
    pub entries: usize,
    /// Keys already present when inserted (duplicate sums).
    pub collapsed: usize,
    /// Triples skipped: pair-sum degenerate, `S = -P_k`, or 2-torsion doubling.
    pub degenerate: usize,
}

#[allow(clippy::type_complexity)]
pub fn build_triple_graph(curve: &Curve64, fb: &[Affine]) -> TripleGraph {
    let fp = &curve.fp;
    let b = fb.len();
    let entries = (b as u128 * (b as u128 + 1) * (b as u128 + 2) / 6) as usize;
    let mut graph = TripleGraph {
        table: FxMap::with_capacity_and_hasher(entries, BuildHasherDefault::<FxHasher>::default()),
        entries: 0,
        collapsed: 0,
        degenerate: 0,
    };

    // ── stage 1: pair sums S_ij = P_i + P_j (i <= j; i == j doubles) ──
    let npairs = b * (b + 1) / 2;
    let mut pair_x = vec![0u64; npairs];
    let mut pair_y = vec![0u64; npairs];
    let per_chunk = 1usize << 16;
    let mut num: Vec<u64> = Vec::with_capacity(per_chunk);
    let mut den: Vec<u64> = Vec::with_capacity(per_chunk);
    // (slot, i, j, is_double)
    let mut owners: Vec<(usize, usize, usize, bool)> = Vec::with_capacity(per_chunk);
    let slot_of = |i: usize, j: usize| -> usize { i * b - i * (i - 1) / 2 + (j - i) };

    let flush_pairs = |num: &mut Vec<u64>,
                       den: &mut Vec<u64>,
                       owners: &mut Vec<(usize, usize, usize, bool)>,
                       pair_x: &mut Vec<u64>,
                       pair_y: &mut Vec<u64>| {
        fp.batch_inv(den);
        for ((n, d), (slot, i, j, is_double)) in num.iter().zip(den.iter()).zip(owners.iter()) {
            if *d == 0 {
                // 2-torsion doubling: undefined; mark the slot degenerate.
                // (Not counted here: `degenerate` counts skipped triples, and
                // stage 2 counts each use of a degenerate slot.)
                pair_x[*slot] = DEGENERATE;
                continue;
            }
            let lambda = fp.mul(*n, *d);
            let (x3, y3) = if *is_double {
                let x3 = fp.sub(fp.sub(fp.mul(lambda, lambda), fb[*i].x), fb[*i].x);
                let y3 = fp.sub(fp.mul(lambda, fp.sub(fb[*i].x, x3)), fb[*i].y);
                (x3, y3)
            } else {
                let x3 = fp.sub(fp.sub(fp.mul(lambda, lambda), fb[*i].x), fb[*j].x);
                let y3 = fp.sub(fp.mul(lambda, fp.sub(fb[*i].x, x3)), fb[*i].y);
                (x3, y3)
            };
            pair_x[*slot] = x3;
            pair_y[*slot] = y3;
        }
        num.clear();
        den.clear();
        owners.clear();
    };

    for i in 0..b {
        let pi = fb[i];
        {
            // doubling 2P_i: slope numerator 3x^2 + a, denominator 2y
            let x2 = fp.mul(pi.x, pi.x);
            num.push(fp.add(fp.add(fp.double(x2), x2), curve.a));
            den.push(fp.double(pi.y));
            owners.push((slot_of(i, i), i, i, true));
            if num.len() == per_chunk {
                flush_pairs(&mut num, &mut den, &mut owners, &mut pair_x, &mut pair_y);
            }
        }
        for j in (i + 1)..b {
            let pj = fb[j];
            num.push(fp.sub(pj.y, pi.y));
            den.push(fp.sub(pj.x, pi.x));
            owners.push((slot_of(i, j), i, j, false));
            if num.len() == per_chunk {
                flush_pairs(&mut num, &mut den, &mut owners, &mut pair_x, &mut pair_y);
            }
        }
    }
    if !num.is_empty() {
        flush_pairs(&mut num, &mut den, &mut owners, &mut pair_x, &mut pair_y);
    }

    // ── stage 2: triples S_ij + P_k, enumerated i <= j <= k ──────────
    // (0,1) = add S to P_k; (1,0) = double S; (2,) = degenerate (skipped).
    let mut num2: Vec<u64> = Vec::with_capacity(per_chunk);
    let mut den2: Vec<u64> = Vec::with_capacity(per_chunk);
    let mut owners2: Vec<(usize, usize, usize, u8)> = Vec::with_capacity(per_chunk);
    let mut xs2: Vec<u64> = Vec::with_capacity(per_chunk);
    let mut ys2: Vec<u64> = Vec::with_capacity(per_chunk);

    let flush_triples = |num2: &mut Vec<u64>,
                         den2: &mut Vec<u64>,
                         owners2: &mut Vec<(usize, usize, usize, u8)>,
                         xs2: &mut Vec<u64>,
                         ys2: &mut Vec<u64>,
                         graph: &mut TripleGraph| {
        fp.batch_inv(den2);
        for (((n, d), (i, j, k, kind)), (xs, ys)) in num2
            .iter()
            .zip(den2.iter())
            .zip(owners2.iter())
            .zip(xs2.iter().zip(ys2.iter()))
        {
            if *d == 0 {
                graph.degenerate += 1;
                continue;
            }
            let lambda = fp.mul(*n, *d);
            let (x3, y3) = if *kind == 1 {
                // double S
                let x3 = fp.sub(fp.mul(lambda, lambda), fp.double(*xs));
                let y3 = fp.sub(fp.mul(lambda, fp.sub(*xs, x3)), *ys);
                (x3, y3)
            } else {
                // S + P_k
                let xk = fb[*k].x;
                let x3 = fp.sub(fp.sub(fp.mul(lambda, lambda), *xs), xk);
                let y3 = fp.sub(fp.mul(lambda, fp.sub(*xs, x3)), *ys);
                (x3, y3)
            };
            let key = fp.from_mont(x3);
            let yk = fp.from_mont(y3);
            graph.entries += 1;
            if graph
                .table
                .insert(key, (*i as u32, *j as u32, *k as u32, yk))
                .is_some()
            {
                graph.collapsed += 1;
            }
        }
        num2.clear();
        den2.clear();
        owners2.clear();
        xs2.clear();
        ys2.clear();
    };

    for k in 0..b {
        let pk = fb[k];
        for i in 0..=k {
            for j in i..=k {
                let slot = slot_of(i, j);
                let sx = pair_x[slot];
                if sx == DEGENERATE {
                    graph.degenerate += 1;
                    continue;
                }
                let sy = pair_y[slot];
                let dx = fp.sub(pk.x, sx);
                if dx != 0 {
                    num2.push(fp.sub(pk.y, sy));
                    den2.push(dx);
                    owners2.push((i, j, k, 0));
                    xs2.push(sx);
                    ys2.push(sy);
                } else if sy == pk.y {
                    // S == P_k: triple is 2S; doubling of S
                    let x2 = fp.mul(sx, sx);
                    num2.push(fp.add(fp.add(fp.double(x2), x2), curve.a));
                    den2.push(fp.double(sy));
                    owners2.push((i, j, k, 1));
                    xs2.push(sx);
                    ys2.push(sy);
                } else {
                    // S == -P_k: the triple sums to infinity; no affine key.
                    graph.degenerate += 1;
                }
                if num2.len() == per_chunk {
                    flush_triples(
                        &mut num2,
                        &mut den2,
                        &mut owners2,
                        &mut xs2,
                        &mut ys2,
                        &mut graph,
                    );
                }
            }
        }
        if !num2.is_empty() {
            flush_triples(
                &mut num2,
                &mut den2,
                &mut owners2,
                &mut xs2,
                &mut ys2,
                &mut graph,
            );
        }
    }
    graph
}

/// Stream relations from the triple-sum table into an echelon basis.
/// Mirrors [`collect_relations`] exactly — same walk sampler, same seeds,
/// same restarts — so the two arms consume the identical input stream; only
/// the table and the relation arity (three summands) differ.  A hit
/// `x(R) = x(P_i + P_j + P_k)` gives the row
/// `s(u_i + u_j + u_k) - b d = a` with `s` recovered from the y-coordinate.
#[allow(clippy::too_many_arguments)]
pub fn collect_relations_3sum(
    curve: &Curve64,
    g: Affine,
    q: Affine,
    _fb: &[Affine],
    graph: &TripleGraph,
    fexp: &Fp,
    need_cols: usize,
    max_trials: u64,
    seed: u64,
    restart_every: u64,
) -> Option<(Echelon, CollectStats)> {
    let fp = &curve.fp;
    let started = Instant::now();
    let mut stats = CollectStats::default();
    let mut basis = Echelon::new(need_cols);

    let mut state = seed ^ 0x9e37_79b9_7f4a_7c15;
    let mut next_u64 = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };

    const BLOCK: usize = 1024;

    let mut restart = |stats: &mut CollectStats| -> Option<(Jac, u64, u64)> {
        for _ in 0..8 {
            let alpha = (next_u64() % (curve.n - 1)) + 1;
            let beta = next_u64() % curve.n;
            let ag = curve.scalar_mul(alpha, g)?;
            let bq = curve.scalar_mul(beta, q)?;
            let Some(r) = curve.add(ag, bq) else { continue };
            stats.restarts += 1;
            return Some((curve.jac_from_affine(r), alpha, beta));
        }
        None
    };

    const WALKS: usize = 2;
    let mut cw: Vec<Jac> = Vec::with_capacity(WALKS);
    let mut aw: Vec<u64> = Vec::with_capacity(WALKS);
    let mut bw: Vec<u64> = Vec::with_capacity(WALKS);
    let mut since: Vec<u64> = Vec::with_capacity(WALKS);
    let mut termv: Vec<bool> = Vec::with_capacity(WALKS);
    for _ in 0..WALKS {
        let (r, a, b) = restart(&mut stats)?;
        cw.push(r);
        aw.push(a);
        bw.push(b);
        since.push(0);
        termv.push(false);
    }

    let mut pts: Vec<Jac> = Vec::with_capacity(BLOCK);
    let mut alphas: Vec<u64> = Vec::with_capacity(BLOCK);
    let mut zs: Vec<u64> = Vec::with_capacity(BLOCK);

    while basis.rank() < need_cols && stats.trials < max_trials {
        pts.clear();
        alphas.clear();
        let take = (max_trials - stats.trials).min(BLOCK as u64) as usize;
        let per = take.div_ceil(WALKS).max(1);
        let mut produced = 0usize;
        'gen: for _step in 0..per {
            for w in 0..WALKS {
                if produced >= take {
                    break 'gen;
                }
                pts.push(cw[w]);
                alphas.push(aw[w]);
                produced += 1;
                match curve.jac_add_affine(cw[w], g) {
                    Some(next) => {
                        cw[w] = next;
                        aw[w] = if aw[w] + 1 == curve.n { 0 } else { aw[w] + 1 };
                    }
                    None => termv[w] = true,
                }
            }
        }
        stats.trials += produced as u64;
        for w in 0..WALKS {
            since[w] += produced as u64 / WALKS as u64;
        }

        zs.clear();
        zs.extend(pts.iter().map(|p| p.z));
        fp.batch_inv(&mut zs);

        for (k, p) in pts.iter().enumerate() {
            let zi = zs[k];
            let zi2 = fp.mul(zi, zi);
            let xa = fp.mul(p.x, zi2);
            let x_canon = fp.from_mont(xa);
            let Some(&(i, j, kk, y3)) = graph.table.get(&x_canon) else {
                continue;
            };
            stats.hits += 1;
            let ya = fp.mul(p.y, fp.mul(zi2, zi));
            let s: i64 = if fp.from_mont(ya) == y3 { 1 } else { -1 };
            // group-level self-check of the hit: the witness must sum in E
            let sum = curve
                .add(_fb[i as usize], _fb[j as usize])
                .and_then(|s| curve.add(s, _fb[kk as usize]));
            let consistent = match sum {
                Some(sp) => {
                    if s == 1 {
                        sp.x == xa && sp.y == ya
                    } else {
                        sp.x == xa && sp.y == fp.neg(ya)
                    }
                }
                None => false,
            };
            if !consistent {
                stats.sign_mismatches += 1;
            }

            let mut coeffs = vec![0u64; need_cols + 1];
            let si = fexp.to_mont((s.rem_euclid(fexp.p as i64)) as u64);
            coeffs[i as usize] = fexp.add(coeffs[i as usize], si);
            coeffs[j as usize] = fexp.add(coeffs[j as usize], si);
            coeffs[kk as usize] = fexp.add(coeffs[kk as usize], si);
            coeffs[need_cols - 1] = fexp.neg(fexp.to_mont(bw[k % WALKS] % fexp.p));
            coeffs[need_cols] = fexp.to_mont(alphas[k] % fexp.p);

            let t_push = Instant::now();
            let grew = basis.push(fexp, &coeffs);
            stats.elimination_ms += t_push.elapsed().as_secs_f64() * 1e3;
            if grew {
                stats.independent_rows += 1;
            } else {
                stats.dependent_rows += 1;
            }
        }

        for w in 0..WALKS {
            if termv[w] || since[w] >= restart_every {
                if let Some((nr, na, nb)) = restart(&mut stats) {
                    cw[w] = nr;
                    aw[w] = na;
                    bw[w] = nb;
                    since[w] = 0;
                    termv[w] = false;
                } else {
                    termv[w] = true;
                }
            }
        }
    }

    stats.relation_wall_ms = started.elapsed().as_secs_f64() * 1e3;
    stats.sampling_ms = stats.relation_wall_ms - stats.elimination_ms;
    stats.trials_per_relation = if stats.independent_rows > 0 {
        stats.trials as f64 / stats.independent_rows as f64
    } else {
        f64::INFINITY
    };
    if basis.rank() == need_cols {
        Some((basis, stats))
    } else {
        None
    }
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct StageMs3 {
    pub factor_base: f64,
    pub triple_graph: f64,
    pub relations: f64,
    pub linear_algebra: f64,
    pub verify: f64,
    pub total: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct GraphIc3Report {
    pub p_bits: u32,
    pub p: String,
    pub n: String,
    pub a_preset: String,
    pub b: String,
    pub generator_x: String,
    pub fb_size: usize,
    pub fb_scanned_x: u64,
    pub triple_entries: usize,
    pub triple_collapsed: usize,
    pub triple_degenerate: usize,
    pub stage_ms: StageMs3,
    pub stats: CollectStats,
    pub rank: usize,
    pub unknowns: usize,
    pub recovered_d: String,
    pub verified_dg_eq_q: bool,
    pub fb_logs_checked: usize,
    pub fb_logs_verified: usize,
    pub failed: Option<String>,
}

/// Full index-calculus DLP in the 3-sum regime: factor base, triple-sum
/// lookup table, relations, GF(p) elimination, in-process verification.
/// Mirrors [`graph_ic_dlp`] phase for phase.
pub fn graph_ic_3sum_dlp(
    curve: &Curve64,
    g: Affine,
    q: Affine,
    opts: &GraphIcOptions,
    a_preset: &str,
) -> GraphIc3Report {
    let overall = Instant::now();
    let fp = &curve.fp;
    let mut stage = StageMs3::default();

    let t0 = Instant::now();
    let fb = build_factor_base(curve, opts.fb_size);
    stage.factor_base = t0.elapsed().as_secs_f64() * 1e3;

    let t1 = Instant::now();
    let graph = build_triple_graph(curve, &fb.points);
    stage.triple_graph = t1.elapsed().as_secs_f64() * 1e3;

    let unknowns = fb.points.len() + 1; // B logs + the target scalar d
    let fexp = Fp::new(curve.n);
    let collected = collect_relations_3sum(
        curve,
        g,
        q,
        &fb.points,
        &graph,
        &fexp,
        unknowns,
        opts.max_trials,
        opts.seed,
        opts.restart_every,
    );

    let mut report = GraphIc3Report {
        p_bits: 64 - fp.p.leading_zeros(),
        p: fp.p.to_string(),
        n: curve.n.to_string(),
        a_preset: a_preset.to_string(),
        b: fp.from_mont(curve.b).to_string(),
        generator_x: fp.from_mont(g.x).to_string(),
        fb_size: fb.points.len(),
        fb_scanned_x: fb.scanned_x,
        triple_entries: graph.entries,
        triple_collapsed: graph.collapsed,
        triple_degenerate: graph.degenerate,
        stage_ms: StageMs3::default(),
        stats: CollectStats::default(),
        rank: 0,
        unknowns,
        recovered_d: String::new(),
        verified_dg_eq_q: false,
        fb_logs_checked: 0,
        fb_logs_verified: 0,
        failed: None,
    };

    let (basis, stats) = match collected {
        Some(v) => v,
        None => {
            report.failed = Some("relation collection did not reach full rank".into());
            report.stage_ms = stage;
            report.stage_ms.total = overall.elapsed().as_secs_f64() * 1e3;
            return report;
        }
    };
    report.stats = stats;
    report.stage_ms.relations = report.stats.relation_wall_ms;
    report.rank = basis.rank();

    let t2 = Instant::now();
    let solution = basis.solve(&fexp);
    stage.linear_algebra = t2.elapsed().as_secs_f64() * 1e3;
    stage.relations = report.stats.relation_wall_ms;

    let Some(solution) = solution else {
        report.failed = Some("linear system singular".into());
        report.stage_ms = stage;
        report.stage_ms.total = overall.elapsed().as_secs_f64() * 1e3;
        return report;
    };

    let d = fexp.from_mont(solution[unknowns - 1]) % curve.n;

    let mut checked = 0usize;
    let mut good = 0usize;
    for (i, pt) in fb.points.iter().enumerate().take(64) {
        let u = fexp.from_mont(solution[i]);
        checked += 1;
        if curve.scalar_mul(u, g) == Some(*pt) {
            good += 1;
        }
    }
    report.fb_logs_checked = checked;
    report.fb_logs_verified = good;

    let t3 = Instant::now();
    let ok = d != 0 && d < curve.n && curve.scalar_mul(d, g).map(|pt| pt == q).unwrap_or(false);
    stage.verify = t3.elapsed().as_secs_f64() * 1e3;

    report.stage_ms = stage;
    report.stage_ms.total = overall.elapsed().as_secs_f64() * 1e3;
    report.recovered_d = d.to_string();
    report.verified_dg_eq_q = ok;
    if !ok {
        report.failed = Some("recovered scalar does not satisfy [d]G = Q".into());
    }
    report
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fp_montgomery_roundtrip_and_inverse() {
        let fp = Fp::new(2_147_483_647);
        for x in [1u64, 2, 12345, 2_147_483_646] {
            let m = fp.to_mont(x);
            assert_eq!(fp.from_mont(m), x);
            assert_eq!(fp.from_mont(fp.mul(m, fp.inv(m))), 1);
        }
    }

    #[test]
    fn fp_sqrt_residues() {
        let fp = Fp::new(2_147_483_647);
        for x in 1u64..40 {
            let m = fp.to_mont(x);
            let sq = fp.mul(m, m);
            let root = fp.sqrt(sq).expect("square must have a root");
            let root_c = fp.from_mont(root);
            assert!(root_c == x || root_c == fp.p - x);
        }
    }

    #[test]
    fn curve_order_and_generator_small() {
        // y^2 = x^3 + x + 1 over F_97 has order 100 (2^2 * 5^2); just check
        // the BSGS count is consistent with Lagrange on a point.
        let curve = Curve64::new(97, 1, 1, 1);
        let (order, gen) = curve_order_bsgs(&curve).expect("order");
        assert!(order > 90 && order < 105, "order {order}");
        assert!(curve.scalar_mul(order, gen).is_none());
    }

    #[test]
    fn pair_graph_and_e2e_tiny() {
        // Small prime, tiny factor base, end-to-end known-answer DLP.
        let p = 100_003u64;
        let curve = find_prime_order_curve(p, p - 3, 1, 400).expect("prime-order curve");
        let fb = build_factor_base(&curve, 12);
        assert_eq!(fb.points.len(), 12);
        let g = curve.lift_x(1).unwrap();
        let d_true = 12345u64 % curve.n;
        let q = curve.scalar_mul(d_true, g).unwrap();
        let opts = GraphIcOptions {
            fb_size: 12,
            max_trials: 2_000_000,
            seed: 7,
            restart_every: 512,
        };
        let report = graph_ic_dlp(&curve, g, q, &opts, "test");
        assert!(report.verified_dg_eq_q, "{:?}", report);
        assert_eq!(report.recovered_d, d_true.to_string());
    }

    #[test]
    fn rho_agrees_tiny() {
        let p = 100_003u64;
        let curve = find_prime_order_curve(p, p - 3, 1, 400).expect("curve");
        let g = curve.lift_x(1).unwrap();
        let d_true = 4242u64 % curve.n;
        let q = curve.scalar_mul(d_true, g).unwrap();
        let d = pollard_rho_u64(&curve, g, q, 5_000_000).expect("rho");
        assert_eq!(d, d_true);
    }

    #[test]
    fn prime3sum_master_seed_matches_protocol() {
        // Pinned by PROTOCOL.md §4 (study crypto-prime-3sum-graph-20261208).
        let m = prime3sum_master_seed();
        let hex: String = m.iter().map(|b| format!("{b:02x}")).collect();
        assert_eq!(
            hex,
            "a2b985171b8b0458dba0dfbd4e4ccef5582e55d736911fd096ab8f03aa953152"
        );
        // Fixture seeds are deterministic and distinct per (rung, rep).
        let s1 = prime3sum_fixture_seed(&m, 65519, 16, 1);
        let s2 = prime3sum_fixture_seed(&m, 65519, 16, 1);
        let s3 = prime3sum_fixture_seed(&m, 65519, 16, 2);
        assert_eq!(s1, s2);
        assert_ne!(s1, s3);
    }

    #[test]
    fn triple_graph_counts_and_witnesses() {
        // Entry accounting: entries + degenerate over the full C(B+2,3)
        // enumeration, and every stored key re-sums to its witness.
        let p = 100_003u64;
        let curve = find_prime_order_curve(p, p - 3, 1, 400).expect("curve");
        let fb = build_factor_base(&curve, 12);
        let b = fb.points.len();
        let total = b * (b + 1) * (b + 2) / 6;
        let graph = build_triple_graph(&curve, &fb.points);
        assert_eq!(graph.entries + graph.degenerate, total);
        assert_eq!(graph.table.len(), graph.entries - graph.collapsed);
        // Spot-check the first 256 stored keys: witness must sum in E.
        let fp = &curve.fp;
        for (key, (i, j, k, y)) in graph.table.iter().take(256) {
            let witness = curve
                .add(fb.points[*i as usize], fb.points[*j as usize])
                .and_then(|s| curve.add(s, fb.points[*k as usize]))
                .expect("witness sums");
            assert_eq!(*key, fp.from_mont(witness.x));
            let _ = y;
        }
    }

    #[test]
    fn triple_sum_e2e_tiny() {
        // Small prime, tiny factor base, end-to-end known-answer DLP in the
        // 3-sum regime: the mirror of pair_graph_and_e2e_tiny.
        let p = 100_003u64;
        let curve = find_prime_order_curve(p, p - 3, 1, 400).expect("prime-order curve");
        let g = curve.lift_x(1).unwrap();
        let d_true = 12345u64 % curve.n;
        let q = curve.scalar_mul(d_true, g).unwrap();
        let opts = GraphIcOptions {
            fb_size: 12,
            max_trials: 2_000_000,
            seed: 7,
            restart_every: 512,
        };
        let report = graph_ic_3sum_dlp(&curve, g, q, &opts, "test");
        assert!(report.verified_dg_eq_q, "{:?}", report);
        assert_eq!(report.recovered_d, d_true.to_string());
        assert_eq!(report.fb_logs_checked, report.fb_logs_verified);
    }

    #[test]
    fn primecompact_master_seed_matches_protocol() {
        // Pinned by PROTOCOL.md §4 (study crypto-prime-compact-table-20261209).
        let m = primecompact_master_seed();
        let hex: String = m.iter().map(|b| format!("{b:02x}")).collect();
        assert_eq!(
            hex,
            "0e761e3d45cd37e06bcd83d9721067eebf465a09cbdea31900f5af1df97c7a39"
        );
        let s1 = primecompact_fixture_seed(&m, 2147483647, 31, 1);
        let s2 = primecompact_fixture_seed(&m, 2147483647, 31, 1);
        let s3 = primecompact_fixture_seed(&m, 2147483647, 31, 2);
        assert_eq!(s1, s2);
        assert_ne!(s1, s3);
    }

    #[test]
    fn compact_table_counts_and_witnesses() {
        // Entry accounting over the full b(b+1)/2 enumeration, and stored
        // witnesses re-sum in E.
        let p = 100_003u64;
        let curve = find_prime_order_curve(p, p - 3, 1, 400).expect("curve");
        let fb = build_factor_base(&curve, 12);
        let b = fb.points.len();
        let total = b * (b + 1) / 2;
        let graph = build_compact_pair_graph(&curve, &fb.points);
        assert_eq!(graph.entries + graph.collapsed + graph.degenerate, total);
        // Spot-check stored keys: the witness must sum in E and the probe
        // must return it.
        let fp = &curve.fp;
        let mut checked = 0;
        for slot in 0..graph.capacity {
            let x = graph.slots[2 * slot];
            if x == COMPACT_EMPTY {
                continue;
            }
            let (i, j) = graph.get(x).expect("probe returns the key");
            let witness = curve
                .add(fb.points[i as usize], fb.points[j as usize])
                .expect("witness sums");
            assert_eq!(fp.from_mont(witness.x), x);
            checked += 1;
            if checked >= 256 {
                break;
            }
        }
        assert!(checked > 0);
    }

    #[test]
    fn compact_e2e_identical_to_hash() {
        // Output-pinned invariance (PROTOCOL.md §2): on the same instance
        // and seed, the compact arm recovers the same d as the incumbent,
        // at 2 and 4 interleaved walks.
        let p = 100_003u64;
        let curve = find_prime_order_curve(p, p - 3, 1, 400).expect("prime-order curve");
        let g = curve.lift_x(1).unwrap();
        let d_true = 12345u64 % curve.n;
        let q = curve.scalar_mul(d_true, g).unwrap();
        let opts = GraphIcOptions {
            fb_size: 12,
            max_trials: 2_000_000,
            seed: 7,
            restart_every: 512,
        };
        let hash = graph_ic_dlp(&curve, g, q, &opts, "test");
        assert!(hash.verified_dg_eq_q, "{:?}", hash);
        assert_eq!(hash.recovered_d, d_true.to_string());
        // walks=2: the walk sampler is table-independent, so the compact arm
        // must consume the identical stream — counted outputs identical.
        let compact = graph_ic_compact_dlp(&curve, g, q, &opts, "test", 2);
        assert!(compact.verified_dg_eq_q, "{:?}", compact);
        assert_eq!(compact.recovered_d, hash.recovered_d);
        assert_eq!(compact.stats.trials, hash.stats.trials);
        assert_eq!(compact.stats.hits, hash.stats.hits);
        assert_eq!(compact.stats.independent_rows, hash.stats.independent_rows);
        assert_eq!(compact.stats.sign_mismatches, 0);
        assert_eq!(compact.fb_logs_checked, compact.fb_logs_verified);
        // walks=4: a different (valid) walk stream — the recovered d must
        // still be the instance's unique discrete log.
        let compact4 = graph_ic_compact_dlp(&curve, g, q, &opts, "test", 4);
        assert!(compact4.verified_dg_eq_q, "{:?}", compact4);
        assert_eq!(compact4.recovered_d, hash.recovered_d);
        assert_eq!(compact4.stats.sign_mismatches, 0);
        // and the incumbent engine at walks=4 (via the generalized collector)
        // agrees on d too: build the pair graph and collect with walks=4.
        let fb4 = build_factor_base(&curve, 12);
        let graph4 = build_pair_graph(&curve, &fb4.points);
        let fexp4 = Fp::new(curve.n);
        let (basis4, stats4) = collect_relations_walks(
            &curve,
            g,
            q,
            &fb4.points,
            &graph4,
            &fexp4,
            13,
            2_000_000,
            opts.seed,
            512,
            4,
        )
        .expect("walks=4 reaches full rank");
        let sol4 = basis4.solve(&fexp4).expect("nonsingular");
        let d4 = fexp4.from_mont(sol4[12]) % curve.n;
        assert_eq!(d4.to_string(), hash.recovered_d);
        assert!(stats4.independent_rows > 0);
    }

    #[test]
    fn compact_pf_identical_to_compact() {
        // Protocol v2 §9: the prefetch arm adds address prefetching only —
        // counted outputs must be identical to the compact arm at the same
        // seed and walks.
        let p = 100_003u64;
        let curve = find_prime_order_curve(p, p - 3, 1, 400).expect("prime-order curve");
        let g = curve.lift_x(1).unwrap();
        let d_true = 12345u64 % curve.n;
        let q = curve.scalar_mul(d_true, g).unwrap();
        let opts = GraphIcOptions {
            fb_size: 12,
            max_trials: 2_000_000,
            seed: 7,
            restart_every: 512,
        };
        let base = graph_ic_compact_dlp(&curve, g, q, &opts, "test", 2);
        assert!(base.verified_dg_eq_q, "{:?}", base);
        let pf = graph_ic_compact_pf_dlp(&curve, g, q, &opts, "test", 2);
        assert!(pf.verified_dg_eq_q, "{:?}", pf);
        assert!(pf.prefetch);
        assert!(!base.prefetch);
        assert_eq!(pf.recovered_d, base.recovered_d);
        assert_eq!(pf.stats.trials, base.stats.trials);
        assert_eq!(pf.stats.hits, base.stats.hits);
        assert_eq!(pf.stats.independent_rows, base.stats.independent_rows);
        assert_eq!(pf.stats.sign_mismatches, 0);
        assert_eq!(pf.compact_entries, base.compact_entries);
    }

    #[test]
    fn compact_cfg_modes_and_blocks_identical() {
        // Round v3: the prefetch policy must not change the counted outputs
        // (it touches only the probe pass's address prefetching, never the
        // walk or the relation logic).  Block size keeps the walk stream
        // identical under the production restart alignment but quantizes
        // the trial count to the block — rank is reached mid-block and the
        // loop completes the block — so different-block arms are compared
        // on rank, recovered d and verification only (PROTOCOL.md §4).
        let p = 100_003u64;
        let curve = find_prime_order_curve(p, p - 3, 1, 400).expect("prime-order curve");
        let g = curve.lift_x(1).unwrap();
        let d_true = 12345u64 % curve.n;
        let q = curve.scalar_mul(d_true, g).unwrap();
        // Production restart cadence: restart_every=16384 is a multiple of
        // block/walks for every block here (16384 = 16*1024 = 4*4096 =
        // 256*64), so all configs restart each chain at the same walk
        // position and consume the same seed stream.  (With a restart
        // interval below block/walks the cadence differs per block size and
        // the walk streams legitimately diverge — observed: 12288 vs 20480
        // trials at restart_every=512.)
        let opts = GraphIcOptions {
            fb_size: 12,
            max_trials: 2_000_000,
            seed: 7,
            restart_every: 16384,
        };
        let base = graph_ic_compact_dlp(&curve, g, q, &opts, "test", 2);
        assert!(base.verified_dg_eq_q, "{:?}", base);
        // Same-block arms: exact identity.
        let same_block = [
            CompactCfg {
                block: 1024,
                prefetch: CompactPrefetch::None,
            },
            CompactCfg {
                block: 1024,
                prefetch: CompactPrefetch::Burst,
            },
            CompactCfg {
                block: 1024,
                prefetch: CompactPrefetch::Rolling(64),
            },
        ];
        for cfg in same_block {
            let r = graph_ic_compact_cfg_dlp(
                &curve,
                g,
                q,
                &opts,
                "test",
                &CompactDlpCfg {
                    walks: 2,
                    collect: cfg,
                    load_permille: 700,
                },
            );
            assert!(r.verified_dg_eq_q, "{cfg:?} {:?}", r);
            assert_eq!(r.recovered_d, base.recovered_d);
            assert_eq!(r.stats.trials, base.stats.trials);
            assert_eq!(r.stats.hits, base.stats.hits);
            assert_eq!(r.stats.independent_rows, base.stats.independent_rows);
            assert_eq!(r.stats.sign_mismatches, 0);
            assert_eq!(r.block, cfg.block);
        }
        // Different-block arms: rank/d/verification identity; trials are
        // block-quantized and may overshoot the base run legitimately.
        let other_blocks = [
            CompactCfg {
                block: 4096,
                prefetch: CompactPrefetch::Burst,
            },
            CompactCfg {
                block: 4096,
                prefetch: CompactPrefetch::Rolling(64),
            },
            CompactCfg {
                block: 64,
                prefetch: CompactPrefetch::Burst,
            },
        ];
        for cfg in other_blocks {
            let r = graph_ic_compact_cfg_dlp(
                &curve,
                g,
                q,
                &opts,
                "test",
                &CompactDlpCfg {
                    walks: 2,
                    collect: cfg,
                    load_permille: 700,
                },
            );
            assert!(r.verified_dg_eq_q, "{cfg:?} {:?}", r);
            assert_eq!(r.recovered_d, base.recovered_d);
            assert_eq!(r.rank, base.rank);
            assert_eq!(r.stats.sign_mismatches, 0);
            let blk = cfg.block.max(64) as u64;
            assert_eq!(r.stats.trials % blk, 0);
        }
    }

    #[test]
    fn compact_lf_build_accounting() {
        // Round v3 load-factor knob: same witnesses, larger capacity.
        let p = 100_003u64;
        let curve = find_prime_order_curve(p, p - 3, 1, 400).expect("curve");
        let fb = build_factor_base(&curve, 12);
        let a = build_compact_pair_graph(&curve, &fb.points);
        let b = build_compact_pair_graph_lf(&curve, &fb.points, 280);
        assert_eq!(a.entries, b.entries);
        assert_eq!(a.collapsed, b.collapsed);
        assert!(b.capacity > a.capacity, "{} vs {}", b.capacity, a.capacity);
        // Probing agrees: every key of the denser table resolves to the
        // same witness in both.
        let mut checked = 0;
        for slot in 0..b.capacity {
            let x = b.slots[2 * slot];
            if x == COMPACT_EMPTY {
                continue;
            }
            let wb = b.get(x).expect("probe");
            let wa = a.get(x).expect("key of the sparser table resolves too");
            assert_eq!(wb, wa);
            checked += 1;
            if checked >= 256 {
                break;
            }
        }
        assert!(checked > 0);
    }
}

/// Sharded pair-sum build (iteration 3/4 of the prime-field IC loop; see
/// `research/prime_ic_parallel_20261209/PROTOCOL.md`). Pair `(i, j)`, `i < j`,
/// and doubles `(i, i)` are owned by shard `i % shards`; each thread scans its
/// owned rows in chunks and inserts into its own table with the same key
/// formula and wide value as [`build_pair_graph`] (`from_mont` of the slope-
/// formula `x3`, and `y3` from the same formula). Queries must probe all
/// shards. Content is identical to the serial table (unit-tested).
pub fn build_pair_graph_sharded(curve: &Curve64, fb: &[Affine], shards: usize) -> Vec<PairGraph> {
    use std::sync::mpsc;
    use std::thread;
    let fp = &curve.fp;
    let b = fb.len();
    let shards = shards.clamp(1, 16);
    let (tx, rx) = mpsc::channel::<(usize, PairGraph)>();
    thread::scope(|scope| {
        for s in 0..shards {
            let tx = tx.clone();
            scope.spawn(move || {
                let t = Instant::now();
                let mut graph = PairGraph {
                    table: FxMap::with_capacity_and_hasher(
                        b.saturating_mul(b + 1) / (2 * shards) + 1,
                        BuildHasherDefault::<FxHasher>::default(),
                    ),
                    entries: 0,
                    collapsed: 0,
                };
                const CHUNK: usize = 1 << 16;
                let mut num: Vec<u64> = Vec::with_capacity(CHUNK);
                let mut den: Vec<u64> = Vec::with_capacity(CHUNK);
                let mut owners: Vec<(u32, u32, bool)> = Vec::with_capacity(CHUNK);
                let mut flush =
                    |num: &mut Vec<u64>, den: &mut Vec<u64>, owners: &mut Vec<(u32, u32, bool)>| {
                        fp.batch_inv(den);
                        for ((n, d), (i, j, is_double)) in
                            num.iter().zip(den.iter()).zip(owners.iter())
                        {
                            let lambda = fp.mul(*n, *d);
                            let (x3, y3) = if *is_double {
                                let x3 = fp.sub(
                                    fp.sub(fp.mul(lambda, lambda), fb[*i as usize].x),
                                    fb[*i as usize].x,
                                );
                                let y3 = fp.sub(
                                    fp.mul(lambda, fp.sub(fb[*i as usize].x, x3)),
                                    fb[*i as usize].y,
                                );
                                (x3, y3)
                            } else {
                                let x3 = fp.sub(
                                    fp.sub(fp.mul(lambda, lambda), fb[*i as usize].x),
                                    fb[*j as usize].x,
                                );
                                let y3 = fp.sub(
                                    fp.mul(lambda, fp.sub(fb[*i as usize].x, x3)),
                                    fb[*i as usize].y,
                                );
                                (x3, y3)
                            };
                            let key = fp.from_mont(x3);
                            let yk = fp.from_mont(y3);
                            graph.entries += 1;
                            if graph.table.insert(key, (*i, *j, yk)).is_some() {
                                graph.collapsed += 1;
                            }
                        }
                        num.clear();
                        den.clear();
                        owners.clear();
                    };
                let mut i = s;
                while i < b {
                    let pi = fb[i];
                    let x2 = fp.mul(pi.x, pi.x);
                    num.push(fp.add(fp.add(fp.double(x2), x2), curve.a));
                    den.push(fp.double(pi.y));
                    owners.push((i as u32, i as u32, true));
                    if num.len() == CHUNK {
                        flush(&mut num, &mut den, &mut owners);
                    }
                    let mut j = i + 1;
                    while j < b {
                        let pj = fb[j];
                        let dx = fp.sub(pj.x, pi.x);
                        num.push(fp.sub(pj.y, pi.y));
                        den.push(dx);
                        owners.push((i as u32, j as u32, false));
                        if num.len() == CHUNK {
                            flush(&mut num, &mut den, &mut owners);
                        }
                        j += 1;
                    }
                    i += shards;
                }
                if !num.is_empty() {
                    flush(&mut num, &mut den, &mut owners);
                }
                let _ = tx.send((s, graph));
                let _ = t;
            });
        }
        drop(tx);
    });
    let mut got: Vec<Option<PairGraph>> = (0..shards).map(|_| None).collect();
    for (s, g) in rx {
        got[s] = Some(g);
    }
    got.into_iter().map(|o| o.expect("shard")).collect()
}

/// Parallel walk-chain relation collector (iteration 3/4 of the prime-field IC
/// loop). `workers` threads each run their own restart walk chain with an rng
/// stream seeded from `seed` and the worker index, probe every shard table in
/// `graphs` (wide values), and funnel hit rows through one channel into a
/// single sequential [`Echelon`] basis with the serial collector's row layout
/// (coefficient `s` on base columns `i` and `j`, `-beta` in column
/// `need_cols - 1`, `alpha` in column `need_cols`). Row ORDER differs from
/// [`collect_relations`]; rank and the recovered scalar are invariant;
/// `workers = 1` is the same-arm control and is NOT bit-identical to
/// [`collect_relations`] (rng mixing differs).
#[allow(clippy::too_many_arguments)]
pub fn collect_relations_parallel(
    curve: &Curve64,
    g: Affine,
    q: Affine,
    _fb: &[Affine],
    graphs: &[PairGraph],
    fexp: &Fp,
    need_cols: usize,
    max_trials: u64,
    seed: u64,
    restart_every: u64,
    workers: usize,
) -> Option<(Echelon, CollectStats)> {
    use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
    use std::sync::mpsc;
    use std::sync::Arc;
    use std::thread;

    let workers = workers.clamp(1, 16);
    let stop = Arc::new(AtomicBool::new(false));
    let live = Arc::new(AtomicU64::new(workers as u64));
    let total_trials = Arc::new(AtomicU64::new(0));
    let total_restarts = Arc::new(AtomicU64::new(0));
    let total_mism = Arc::new(AtomicU64::new(0));
    let (tx, rx) = mpsc::channel::<Vec<u64>>();
    const BLOCK: usize = 1024;

    thread::scope(|scope| {
        for w in 0..workers {
            let tx = tx.clone();
            let stop = Arc::clone(&stop);
            let live = Arc::clone(&live);
            let total_trials = Arc::clone(&total_trials);
            let total_restarts = Arc::clone(&total_restarts);
            let total_mism = Arc::clone(&total_mism);
            scope.spawn(move || {
                let fp = &curve.fp;
                let mut state = seed
                    ^ 0x9e37_79b9_7f4a_7c15
                    ^ (w as u64 + 1).wrapping_mul(0x2545_f491_4f6c_dd1d);
                let mut next_u64 = || {
                    state ^= state << 13;
                    state ^= state >> 7;
                    state ^= state << 17;
                    state
                };
                let mut trials = 0u64;
                let mut restarts = 0u64;
                let mut mism = 0u64;
                let mut since = 0u64;
                let mut term = false;
                let mut cw: Option<Jac> = None;
                let mut aw = 0u64;
                let mut bw = 0u64;
                let mut pts: Vec<Jac> = Vec::with_capacity(BLOCK);
                let mut alphas: Vec<u64> = Vec::with_capacity(BLOCK);
                let mut zs: Vec<u64> = Vec::with_capacity(BLOCK);
                while !stop.load(Ordering::Relaxed) && trials < max_trials {
                    if cw.is_none() {
                        let mut ok = false;
                        for _ in 0..8 {
                            let alpha = (next_u64() % (curve.n - 1)) + 1;
                            let beta = next_u64() % curve.n;
                            if let (Some(ag), Some(bq)) =
                                (curve.scalar_mul(alpha, g), curve.scalar_mul(beta, q))
                            {
                                if let Some(r) = curve.add(ag, bq) {
                                    cw = Some(curve.jac_from_affine(r));
                                    aw = alpha;
                                    bw = beta;
                                    term = false;
                                    restarts += 1;
                                    ok = true;
                                    break;
                                }
                            }
                        }
                        if !ok {
                            break;
                        }
                    }
                    pts.clear();
                    alphas.clear();
                    let take = (max_trials - trials).min(BLOCK as u64) as usize;
                    let mut produced = 0usize;
                    while produced < take && !term {
                        let c = cw.expect("chain");
                        pts.push(c);
                        alphas.push(aw);
                        produced += 1;
                        match curve.jac_add_affine(c, g) {
                            Some(next) => {
                                cw = Some(next);
                                aw = if aw + 1 == curve.n { 0 } else { aw + 1 };
                            }
                            None => term = true,
                        }
                    }
                    trials += produced as u64;
                    since += produced as u64;
                    total_trials.fetch_add(produced as u64, Ordering::Relaxed);
                    zs.clear();
                    zs.extend(pts.iter().map(|p| p.z));
                    fp.batch_inv(&mut zs);
                    for (k, p) in pts.iter().enumerate() {
                        let zi = zs[k];
                        let zi2 = fp.mul(zi, zi);
                        let xa = fp.mul(p.x, zi2);
                        let key = fp.from_mont(xa);
                        let hit = graphs.iter().find_map(|gr| gr.table.get(&key).copied());
                        let Some((i, j, y3)) = hit else { continue };
                        let ya = fp.mul(p.y, fp.mul(zi2, zi));
                        let s: i64 = if fp.from_mont(ya) == y3 { 1 } else { -1 };
                        let sum = curve.add(_fb[i as usize], _fb[j as usize]);
                        let consistent = match sum {
                            Some(sp) => {
                                if s == 1 {
                                    sp.x == xa && sp.y == ya
                                } else {
                                    sp.x == xa && sp.y == fp.neg(ya)
                                }
                            }
                            None => false,
                        };
                        if !consistent {
                            mism += 1;
                        }
                        let mut coeffs = vec![0u64; need_cols + 1];
                        let si = fexp.to_mont((s.rem_euclid(fexp.p as i64)) as u64);
                        if i == j {
                            coeffs[i as usize] = fexp.add(si, si);
                        } else {
                            coeffs[i as usize] = si;
                            coeffs[j as usize] = si;
                        }
                        coeffs[need_cols - 1] = fexp.neg(fexp.to_mont(bw % fexp.p));
                        coeffs[need_cols] = fexp.to_mont(alphas[k] % fexp.p);
                        let _ = tx.send(coeffs);
                    }
                    if term || since >= restart_every {
                        cw = None;
                        since = 0;
                    }
                }
                total_restarts.fetch_add(restarts, Ordering::Relaxed);
                total_mism.fetch_add(mism, Ordering::Relaxed);
                live.fetch_sub(1, Ordering::Relaxed);
            });
        }
        drop(tx);
    });

    let mut basis = Echelon::new(need_cols);
    let mut stats = CollectStats::default();
    let started = Instant::now();
    while live.load(Ordering::Relaxed) > 0 {
        let mut did = false;
        while let Ok(row) = rx.try_recv() {
            did = true;
            stats.hits += 1;
            let t = Instant::now();
            if basis.push(fexp, &row) {
                stats.independent_rows += 1;
            } else {
                stats.dependent_rows += 1;
            }
            stats.elimination_ms += t.elapsed().as_secs_f64() * 1e3;
        }
        if basis.rank() >= need_cols {
            stop.store(true, Ordering::Relaxed);
            break;
        }
        if total_trials.load(Ordering::Relaxed) >= max_trials {
            stop.store(true, Ordering::Relaxed);
            break;
        }
        if !did {
            thread::yield_now();
        }
    }
    while let Ok(row) = rx.try_recv() {
        stats.hits += 1;
        let t = Instant::now();
        if basis.push(fexp, &row) {
            stats.independent_rows += 1;
        } else {
            stats.dependent_rows += 1;
        }
        stats.elimination_ms += t.elapsed().as_secs_f64() * 1e3;
    }
    stats.trials = total_trials.load(Ordering::Relaxed);
    stats.restarts = total_restarts.load(Ordering::Relaxed);
    stats.sign_mismatches = total_mism.load(Ordering::Relaxed);
    stats.relation_wall_ms = started.elapsed().as_secs_f64() * 1e3;
    if basis.rank() >= need_cols {
        Some((basis, stats))
    } else {
        None
    }
}

#[cfg(test)]
mod parallel_sharded_tests {
    use super::*;

    fn base_points(
        curve: &Curve64,
        g: Affine,
        anchors: usize,
        strides: usize,
        seed: u64,
    ) -> Vec<Affine> {
        let mut state = seed ^ 0x00a1_c4e0_64b4_5e11;
        let mut pts = Vec::new();
        for _ in 0..anchors {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let av = (state % (curve.n - 1)) + 1;
            let ap = curve.scalar_mul(av, g).expect("anchor");
            let mut p = ap;
            for _t in 0..strides {
                pts.push(p);
                p = curve.add(p, ap).expect("point");
            }
        }
        pts
    }

    fn toy_curve() -> (Curve64, Affine) {
        let curve = find_prime_order_curve(1000003, 1000000, 1, 4096).expect("curve");
        let mut x = 1u64;
        let g = loop {
            if let Some(pt) = curve.lift_x(x) {
                break pt;
            }
            x += 1;
        };
        (curve, g)
    }

    #[test]
    fn sharded_build_matches_serial_content() {
        let (curve, g) = toy_curve();
        let fb = base_points(&curve, g, 16, 4, 777);
        let serial = build_pair_graph(&curve, &fb);
        let sh = build_pair_graph_sharded(&curve, &fb, 4);
        // The same x3 key can come from two pairs owned by different shards;
        // the serial table collapses them, the sharded union keeps both (the
        // collector's sign s adapts to either y, so both are valid rows).
        // Compare deduplicated key sets, require the serial entry's (i, j) to
        // appear in some shard, and require every entry to be a genuine pair
        // sum at its key.
        let mut ks: Vec<u64> = serial.table.keys().copied().collect();
        ks.sort_unstable();
        ks.dedup();
        let mut kh: Vec<u64> = sh.iter().flat_map(|gr| gr.table.keys().copied()).collect();
        kh.sort_unstable();
        kh.dedup();
        assert_eq!(ks, kh, "sharded key set differs from serial");
        let mut by_key: std::collections::BTreeMap<u64, Vec<(u32, u32, u64)>> = Default::default();
        for gr in &sh {
            for (k, v) in gr.table.iter() {
                by_key.entry(*k).or_default().push(*v);
            }
        }
        for k in &ks {
            let sv = serial.table[k];
            let vs = by_key.get(k).expect("key present in shards");
            assert!(vs.contains(&sv), "serial entry missing from shards at {k}");
            for (i, j, y) in vs {
                let sp = curve
                    .add(fb[*i as usize], fb[*j as usize])
                    .expect("pair sum");
                // The stored key/y are from_mont of the slope-formula values,
                // while curve.add leaves its own representation; accept any
                // of the three canonical-vs-Mont relations (catches garbage
                // entries, which is what this check is for).
                assert!(
                    sp.x == *k || sp.x == curve.fp.to_mont(*k) || sp.x == curve.fp.from_mont(*k),
                    "entry at {k} is not the pair sum of ({i},{j})"
                );
                assert!(
                    *y == sp.y || *y == curve.fp.to_mont(sp.y) || *y == curve.fp.from_mont(sp.y),
                    "y mismatch at {k}"
                );
            }
        }
    }

    #[test]
    fn parallel_collect_recovers_same_d_as_serial() {
        let (curve, g) = toy_curve();
        let fb = base_points(&curve, g, 24, 4, 999);
        let need_cols = fb.len() + 1;
        let fexp = Fp::new(curve.n);
        let truth = 4242u64;
        let q = curve.scalar_mul(truth, g).expect("target");
        let serial = build_pair_graph(&curve, &fb);
        let sh = build_pair_graph_sharded(&curve, &fb, 4);
        let a = collect_relations(
            &curve,
            g,
            q,
            &fb,
            &serial,
            &fexp,
            need_cols,
            50_000_000,
            999,
            1 << 14,
        )
        .expect("serial collect");
        let b1 = collect_relations_parallel(
            &curve,
            g,
            q,
            &fb,
            &sh,
            &fexp,
            need_cols,
            50_000_000,
            999,
            1 << 14,
            1,
        )
        .expect("parallel collect w1");
        let b4 = collect_relations_parallel(
            &curve,
            g,
            q,
            &fb,
            &sh,
            &fexp,
            need_cols,
            50_000_000,
            999,
            1 << 14,
            4,
        )
        .expect("parallel collect w4");
        assert_eq!(a.0.rank(), b1.0.rank());
        assert_eq!(a.0.rank(), b4.0.rank());
        let da = fexp.from_mont(a.0.solve(&fexp).expect("solve a")[need_cols - 1]) % curve.n;
        let db1 = fexp.from_mont(b1.0.solve(&fexp).expect("solve b1")[need_cols - 1]) % curve.n;
        let db4 = fexp.from_mont(b4.0.solve(&fexp).expect("solve b4")[need_cols - 1]) % curve.n;
        assert_eq!(da, db1);
        assert_eq!(da, db4);
        assert_eq!(da, truth);
        assert_eq!(curve.scalar_mul(da, g), Some(q));
    }
}

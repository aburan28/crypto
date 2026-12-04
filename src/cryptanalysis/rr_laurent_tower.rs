//! # Riemann–Roch Laurent Meet-in-the-Middle, Radix-4, Cayley–Vélu, and Weighted Pole-Tower F4
//!
//! Self-contained prime-field Riemann–Roch + abscissa-tower polynomial system builders,
//! quasihomogeneous pole-order weight schemes, a 16-bit-lane (`u16 < 65,536`) / `u32`-degree-safe
//! **Sparse-Bitset + Dead-Basis GC Weighted F4** engine (`wdegrevlex`), and a Krylov normal-form
//! $E(\mathbb{F}_p)$ witness extractor (`solve_rr_tower_system`).
//!
//! ## Included Encodings ([`RrTowerEncoding`])
//!
//! - [`RrTowerEncoding::PrunedExact`]: $Z = X - x_R$ horizontal shift ($a_0 = y_R B(0)$),
//!   linear $m_r$ and boundary ($2^{\ell_0} = m$) pruning, and top linear quotient elimination.
//! - [`RrTowerEncoding::Radix4Quad`]: 2-level Radix-4 / base-jump scalar Horner carry chain
//!   with zero intermediate odd-level remainder polynomials for $t \le 4$.
//! - [`RrTowerEncoding::LaurentMitM`]: bidirectional Laurent meet-in-the-middle
//!   ($W(X) \equiv X^{-d_-} \pmod{M_c(X)}$, $\alpha^{2^t} W(X)^2 \equiv X^{d_+} \pmod{M_c(X)}$),
//!   closing Kummer unweighted solving degree $5 \to 4$ at $(4, 3)$ and $(5, 3)$, and
//!   holding $D_{\text{F4}}(2, t) = 3$ across $t = 2..6$.
//! - [`RrTowerEncoding::LaurentRadix4MitM`]: hybrid bidirectional Laurent + Radix-4/8 scalar
//!   Horner carry synthesis, achieving the strict unit-slope unweighted Kummer staircase
//!   $D_{\text{F4}} = 3, 4, 5$ on $m = 4, t = 2..4$ and full compatibility with weighted F4.
//! - [`RrTowerEncoding::CayleyVeluized`]: Möbius/Cayley bilinear conjugation
//!   ($z_\ell = (y_\ell + \beta_\ell)/(y_\ell - \beta_\ell)$ for Kummer,
//!   $z_\ell = (y_\ell + 2)/(y_\ell - 2)$ for Dickson), closing unweighted solving degree
//!   $5 \to 4$ on **both** Kummer and Dickson towers at $(4, 3)$ and $(5, 3)$.
//!
//! ## Included Weight Schemes ([`RrWeightScheme`])
//!
//! - [`RrWeightScheme::UniformDrl`]: uniform `degrevlex` ($w_i = 1$).
//! - [`RrWeightScheme::Exp12Pow2`]: exponential tower grading ($w(c)=1$, $w(m)=2$,
//!   $w(P^{(\ell)}, h_\ell) = 2^\ell$).
//! - [`RrWeightScheme::PoleTowerExact`]: exact Riemann–Roch pole-order quasihomogeneous
//!   grading ($w(c_j) = \text{pole}_j$, $w(m_r) = 2(m - r)$, $w(P^{(\ell)}_r) = 2^{\ell+1} - 2r$,
//!   $w(h_{j,d}) = 2^{j+1} - 2d$), collapsing productive F4 degree to $D_{\text{new}} \le 3$.

use std::cell::RefCell;
use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap, HashMap, HashSet, VecDeque};
use std::hash::{BuildHasherDefault, Hash, Hasher};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering as AtomicOrd};
use std::time::{Duration, Instant};

use rayon::prelude::*;

// ── Prime-Field Arithmetic, Barrett Reduction, & Elliptic Curves ──────

#[inline(always)]
pub fn addm(a: u64, b: u64, p: u64) -> u64 {
    let s = (a % p) + (b % p);
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline(always)]
pub fn subm(a: u64, b: u64, p: u64) -> u64 {
    let a = a % p;
    let b = b % p;
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

#[inline(always)]
pub fn negm(a: u64, p: u64) -> u64 {
    let r = a % p;
    if r == 0 {
        0
    } else {
        p - r
    }
}

#[inline(always)]
pub fn mulm(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

pub fn powm(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64 % p;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = mulm(r, a, p);
        }
        a = mulm(a, a, p);
        e >>= 1;
    }
    r
}

pub fn invm(a: u64, p: u64) -> u64 {
    let a = a % p;
    assert!(a != 0, "rr_laurent_tower: division by zero mod {p}");
    powm(a, p - 2, p)
}

#[derive(Clone, Copy, Debug)]
pub struct Barrett {
    pub p: u64,
    pub m: u64,
}

impl Barrett {
    pub fn new(p: u64) -> Self {
        assert!(
            (3..(1u64 << 32)).contains(&p),
            "Barrett requires odd prime 3 <= p < 2^32"
        );
        Self {
            p,
            m: ((u128::from(u64::MAX) + 1) / u128::from(p)) as u64,
        }
    }

    #[inline(always)]
    pub fn reduce(self, x: u64) -> u64 {
        let q = ((u128::from(x) * u128::from(self.m)) >> 64) as u64;
        let r = x - q * self.p;
        if r >= self.p {
            r - self.p
        } else {
            r
        }
    }

    #[inline(always)]
    pub fn mul(self, a: u64, b: u64) -> u64 {
        self.reduce(a * b)
    }

    #[inline(always)]
    pub fn inv(self, a: u64) -> u64 {
        let mut r = 1u64;
        let mut base = a % self.p;
        assert!(base != 0, "Barrett::inv of 0");
        let mut e = self.p - 2;
        while e > 0 {
            if e & 1 == 1 {
                r = self.reduce(r * base);
            }
            base = self.reduce(base * base);
            e >>= 1;
        }
        r
    }
}

#[derive(Clone, Copy, Debug)]
pub struct SplitMix64(pub u64);

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self(seed)
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn range(&mut self, lo: u64, hi: u64) -> u64 {
        assert!(lo < hi);
        let n = hi - lo;
        let zone = u64::MAX - (u64::MAX % n);
        loop {
            let v = self.next_u64();
            if v < zone {
                return lo + (v % n);
            }
        }
    }
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    for a in [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        let a = a % n;
        if a == 0 {
            continue;
        }
        let mut x = powm(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mulm(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

pub fn sqrtm(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if powm(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = powm(a, (p + 1) / 4, p);
        return Some(r.min(p - r));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while powm(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = powm(z, q, p);
    let mut t = powm(a, q, p);
    let mut r = powm(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mulm(t, t, p);
        while tt != 1 {
            tt = mulm(tt, tt, p);
            i += 1;
        }
        let b = powm(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mulm(b, b, p);
        t = mulm(t, c, p);
        r = mulm(r, b, p);
    }
    Some(r.min(p - r))
}

// ── Univariate Polynomials & Cantor–Zassenhaus over F_p ──────────────

fn upoly_trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

fn upoly_eval(a: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in a.iter().rev() {
        acc = addm(mulm(acc, x, p), c % p, p);
    }
    acc
}

fn upoly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut out = vec![0u64; a.len().max(b.len())];
    for (i, &v) in a.iter().enumerate() {
        out[i] = addm(out[i], v % p, p);
    }
    for (i, &v) in b.iter().enumerate() {
        out[i] = subm(out[i], v % p, p);
    }
    upoly_trim(&mut out);
    out
}

fn upoly_mul_counted(a: &[u64], b: &[u64], p: u64, muls: &mut u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        if x == 0 {
            continue;
        }
        for (j, &y) in b.iter().enumerate() {
            if y == 0 {
                continue;
            }
            *muls += 1;
            out[i + j] = addm(out[i + j], mulm(x, y, p), p);
        }
    }
    upoly_trim(&mut out);
    out
}

fn upoly_divrem_counted(a: &[u64], b: &[u64], p: u64, muls: &mut u64) -> (Vec<u64>, Vec<u64>) {
    let mut rem = a.to_vec();
    upoly_trim(&mut rem);
    let mut den = b.to_vec();
    upoly_trim(&mut den);
    assert!(!den.is_empty(), "upoly_divrem: division by zero polynomial");
    if rem.len() < den.len() {
        return (Vec::new(), rem);
    }
    let deg_d = den.len() - 1;
    let lead_inv = if den[deg_d] == 1 {
        1
    } else {
        *muls += 32;
        invm(den[deg_d], p)
    };
    let mut quot = vec![0u64; rem.len() - den.len() + 1];
    while rem.len() >= den.len() {
        let shift = rem.len() - den.len();
        let lc = *rem.last().unwrap();
        let q = if lead_inv == 1 {
            lc
        } else {
            *muls += 1;
            mulm(lc, lead_inv, p)
        };
        quot[shift] = q;
        rem.pop();
        for (i, &di) in den[..deg_d].iter().enumerate() {
            if di != 0 {
                *muls += 1;
                rem[shift + i] = subm(rem[shift + i], mulm(q, di, p), p);
            }
        }
        upoly_trim(&mut rem);
    }
    upoly_trim(&mut quot);
    (quot, rem)
}

fn upoly_make_monic(a: &mut Vec<u64>, p: u64, muls: &mut u64) {
    upoly_trim(a);
    if let Some(&lc) = a.last() {
        if lc != 1 {
            *muls += 32;
            let inv = invm(lc, p);
            for c in a.iter_mut() {
                if *c != 0 {
                    *muls += 1;
                    *c = mulm(*c, inv, p);
                }
            }
        }
    }
}

fn upoly_gcd_counted(mut a: Vec<u64>, mut b: Vec<u64>, p: u64, muls: &mut u64) -> Vec<u64> {
    upoly_trim(&mut a);
    upoly_trim(&mut b);
    while !b.is_empty() {
        let (_, r) = upoly_divrem_counted(&a, &b, p, muls);
        a = b;
        b = r;
    }
    upoly_make_monic(&mut a, p, muls);
    a
}

fn upoly_powmod_counted(
    mut base: Vec<u64>,
    mut exp: u64,
    modulus: &[u64],
    p: u64,
    muls: &mut u64,
) -> Vec<u64> {
    let (_, b0) = upoly_divrem_counted(&base, modulus, p, muls);
    base = b0;
    let mut acc = vec![1u64];
    while exp > 0 {
        if exp & 1 == 1 {
            let prod = upoly_mul_counted(&acc, &base, p, muls);
            acc = upoly_divrem_counted(&prod, modulus, p, muls).1;
        }
        exp >>= 1;
        if exp > 0 {
            let sq = upoly_mul_counted(&base, &base, p, muls);
            base = upoly_divrem_counted(&sq, modulus, p, muls).1;
        }
    }
    acc
}

pub fn poly_roots_fp_counted(poly: &[u64], p: u64, seed: u64, muls: &mut u64) -> Vec<u64> {
    let mut f: Vec<u64> = poly.iter().map(|&c| c % p).collect();
    upoly_make_monic(&mut f, p, muls);
    if f.len() <= 1 {
        return Vec::new();
    }
    let mut roots = Vec::new();
    if f[0] == 0 {
        roots.push(0);
        while !f.is_empty() && f[0] == 0 {
            f.remove(0);
        }
    }
    if f.len() <= 1 {
        return roots;
    }
    if f.len() == 2 {
        roots.push(negm(f[0], p));
        roots.sort_unstable();
        roots.dedup();
        return roots;
    }
    if f.len() == 3 {
        let b = f[1];
        let c = f[0];
        *muls += 3;
        let disc = subm(mulm(b, b, p), mulm(4 % p, c, p), p);
        if let Some(s) = sqrtm(disc, p) {
            let inv2 = p.div_ceil(2);
            roots.push(mulm(subm(s, b, p), inv2, p));
            roots.push(mulm(subm(negm(s, p), b, p), inv2, p));
        }
        roots.sort_unstable();
        roots.dedup();
        return roots;
    }
    let x_poly = vec![0u64, 1u64];
    let xp = upoly_powmod_counted(x_poly.clone(), p, &f, p, muls);
    let xp_minus_x = upoly_sub(&xp, &x_poly, p);
    let g = upoly_gcd_counted(f, xp_minus_x, p, muls);

    let mut rng = SplitMix64::new(seed ^ p.wrapping_mul(0x517C_C1B7_2722_0A95));
    fn split_linear(h: Vec<u64>, p: u64, rng: &mut SplitMix64, muls: &mut u64, out: &mut Vec<u64>) {
        if h.len() <= 1 {
            return;
        }
        if h.len() == 2 {
            out.push(negm(h[0], p));
            return;
        }
        if h.len() == 3 {
            let b = h[1];
            let c = h[0];
            *muls += 3;
            let disc = subm(mulm(b, b, p), mulm(4 % p, c, p), p);
            if let Some(s) = sqrtm(disc, p) {
                let inv2 = p.div_ceil(2);
                let r1 = mulm(subm(s, b, p), inv2, p);
                let r2 = mulm(subm(negm(s, p), b, p), inv2, p);
                out.push(r1);
                if r2 != r1 {
                    out.push(r2);
                }
            }
            return;
        }
        loop {
            let shift = rng.range(0, p);
            let lin = vec![shift, 1u64];
            let pw = upoly_powmod_counted(lin, (p - 1) / 2, &h, p, muls);
            let pw_m1 = upoly_sub(&pw, &[1u64], p);
            let d = upoly_gcd_counted(h.clone(), pw_m1, p, muls);
            if d.len() > 1 && d.len() < h.len() {
                let (q, _) = upoly_divrem_counted(&h, &d, p, muls);
                split_linear(d, p, rng, muls, out);
                split_linear(q, p, rng, muls, out);
                return;
            }
        }
    }
    split_linear(g, p, &mut rng, muls, &mut roots);
    roots.sort_unstable();
    roots.dedup();
    roots
}

// ── Elliptic Curve E(F_p) & Abscissa Towers ──────────────────────────

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct RrAffinePt {
    pub infinity: bool,
    pub x: u64,
    pub y: u64,
}

impl RrAffinePt {
    pub const INFINITY: Self = Self {
        infinity: true,
        x: 0,
        y: 0,
    };

    #[inline]
    pub fn new(x: u64, y: u64) -> Self {
        Self {
            infinity: false,
            x,
            y,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RrCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl RrCurve {
    pub fn new(p: u64, a: u64, b: u64) -> Result<Self, String> {
        if p <= 3 || !is_prime_u64(p) {
            return Err(format!("p = {p} must be a prime > 3"));
        }
        let a = a % p;
        let b = b % p;
        let disc = addm(
            mulm(4 % p, mulm(mulm(a, a, p), a, p), p),
            mulm(27 % p, mulm(b, b, p), p),
            p,
        );
        if disc == 0 {
            return Err("singular Weierstrass curve".into());
        }
        Ok(Self { p, a, b })
    }

    #[inline]
    pub fn rhs(&self, x: u64) -> u64 {
        let p = self.p;
        let x = x % p;
        let x2 = mulm(x, x, p);
        let x3 = mulm(x2, x, p);
        addm(addm(x3, mulm(self.a, x, p), p), self.b, p)
    }

    #[inline]
    pub fn is_on_curve(&self, pt: RrAffinePt) -> bool {
        if pt.infinity {
            return true;
        }
        if pt.x >= self.p || pt.y >= self.p {
            return false;
        }
        mulm(pt.y, pt.y, self.p) == self.rhs(pt.x)
    }

    #[inline]
    pub fn lift_x(&self, x: u64) -> Option<RrAffinePt> {
        let y = sqrtm(self.rhs(x), self.p)?;
        Some(RrAffinePt::new(x % self.p, y))
    }

    #[inline]
    pub fn neg(&self, pt: RrAffinePt) -> RrAffinePt {
        if pt.infinity {
            pt
        } else {
            RrAffinePt::new(pt.x, negm(pt.y, self.p))
        }
    }

    pub fn double(&self, pt: RrAffinePt) -> RrAffinePt {
        if pt.infinity || pt.y == 0 {
            return RrAffinePt::INFINITY;
        }
        let p = self.p;
        let num = addm(mulm(3, mulm(pt.x, pt.x, p), p), self.a, p);
        let den = invm(mulm(2, pt.y, p), p);
        let lam = mulm(num, den, p);
        let x3 = subm(mulm(lam, lam, p), mulm(2, pt.x, p), p);
        let y3 = subm(mulm(lam, subm(pt.x, x3, p), p), pt.y, p);
        RrAffinePt::new(x3, y3)
    }

    pub fn add(&self, p1: RrAffinePt, p2: RrAffinePt) -> RrAffinePt {
        if p1.infinity {
            return p2;
        }
        if p2.infinity {
            return p1;
        }
        let p = self.p;
        if p1.x == p2.x {
            if p1.y == p2.y {
                return self.double(p1);
            } else {
                return RrAffinePt::INFINITY;
            }
        }
        let lam = mulm(subm(p2.y, p1.y, p), invm(subm(p2.x, p1.x, p), p), p);
        let x3 = subm(subm(mulm(lam, lam, p), p1.x, p), p2.x, p);
        let y3 = subm(mulm(lam, subm(p1.x, x3, p), p), p1.y, p);
        RrAffinePt::new(x3, y3)
    }

    pub fn mul(&self, mut base: RrAffinePt, mut k: u64) -> RrAffinePt {
        let mut acc = RrAffinePt::INFINITY;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base);
            }
        }
        acc
    }

    #[inline]
    pub fn key(&self, pt: RrAffinePt) -> u64 {
        if pt.infinity {
            u64::MAX
        } else {
            (pt.x << 32) | pt.y
        }
    }
}

fn class_hits_bsgs(
    e: &RrCurve,
    pt: RrAffinePt,
    m: u64,
    lo: u64,
    hi: u64,
) -> (u64, Option<u64>, Option<u64>) {
    let i0 = lo.div_ceil(m);
    let i1 = hi / m;
    if i1 < i0 {
        return (0, None, None);
    }
    let len = i1 - i0 + 1;
    let pm = e.mul(pt, m);
    if pm.infinity {
        return (len, Some(i0 * m), (len > 1).then_some(1));
    }
    let w = (len as f64).sqrt().ceil().max(1.0) as u64;
    let mut table: HashMap<u64, u64> = HashMap::with_capacity(w as usize);
    let mut acc = pm;
    let mut order = None;
    for j in 1..w {
        if acc.infinity {
            order = Some(j);
            break;
        }
        table.entry(e.key(acc)).or_insert(j);
        acc = e.add(acc, pm);
    }
    let hits_of = |o: u64| {
        let first = i0.div_ceil(o) * o;
        if first > i1 {
            (0, None, None)
        } else {
            let n = (i1 - first) / o + 1;
            (n, Some(first * m), (n > 1).then_some(o))
        }
    };
    if let Some(o) = order {
        return hits_of(o);
    }
    let giant = acc;
    let mut s = e.mul(pm, i0);
    let mut hits = Vec::new();
    let mut base = i0;
    while base <= i1 && hits.len() < 2 {
        if s.infinity {
            hits.push(base);
        } else if let Some(&j) = table.get(&e.key(e.neg(s))) {
            if base + j <= i1 {
                hits.push(base + j);
            }
        }
        base += w;
        if base <= i1 {
            s = e.add(s, giant);
        }
    }
    match hits.as_slice() {
        [] => (0, None, None),
        [h] => (1, Some(h * m), None),
        [h1, h2, ..] => {
            let mut o = h2 - h1;
            let mut rest = o;
            let mut primes = Vec::new();
            let mut q = 2u64;
            while q * q <= rest {
                if rest.is_multiple_of(q) {
                    primes.push(q);
                    while rest.is_multiple_of(q) {
                        rest /= q;
                    }
                }
                q += 1;
            }
            if rest > 1 {
                primes.push(rest);
            }
            for q in primes {
                while o.is_multiple_of(q) && e.mul(pm, o / q).infinity {
                    o /= q;
                }
            }
            hits_of(o)
        }
    }
}

pub fn curve_order_mestre(e: &RrCurve, seed: u64) -> Option<u64> {
    let w = (4 * e.p).isqrt();
    let (lo, hi) = (e.p + 1 - w, e.p + 1 + w);
    let mut rng = SplitMix64::new(seed ^ e.p.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let mut m = 1u64;
    for _ in 0..32 {
        let pt = loop {
            let x = rng.range(0, e.p);
            if let Some(pt) = e.lift_x(x) {
                break pt;
            }
        };
        let (n, first, spacing) = class_hits_bsgs(e, pt, m, lo, hi);
        match (n, first, spacing) {
            (1, Some(k), _) => return Some(k),
            (_, _, Some(o)) if n >= 2 => m *= o,
            _ => return None,
        }
    }
    None
}

/// Deterministic prime-order Weierstrass curve over $\mathbb{F}_p$ (`(curve, order, generator)`).
pub fn find_prime_order_curve(p: u64, seed: u64) -> Result<(RrCurve, u64, RrAffinePt), String> {
    let mut rng = SplitMix64::new(seed ^ p);
    for _ in 0..50_000 {
        let a = rng.range(1, p);
        let b = rng.range(1, p);
        let Ok(e) = RrCurve::new(p, a, b) else {
            continue;
        };
        let Some(order) = curve_order_mestre(&e, rng.next_u64()) else {
            continue;
        };
        if is_prime_u64(order) && order > 5 {
            loop {
                let x = rng.range(0, p);
                if let Some(g) = e.lift_x(x) {
                    if !g.infinity && e.mul(g, order).infinity {
                        return Ok((e, order, g));
                    }
                }
            }
        }
    }
    Err(format!("failed to find prime-order curve over F_{p}"))
}

pub fn primitive_2t_root(p: u64, t: usize) -> Option<u64> {
    if t == 0 || t >= 62 || !is_prime_u64(p) || !(p - 1).is_multiple_of(1u64 << t) {
        return None;
    }
    let exp = (p - 1) >> t;
    let half = 1u64 << (t - 1);
    (2..p.min(1 << 20)).find_map(|g| {
        let z = powm(g, exp, p);
        (powm(z, half, p) == p - 1).then_some(z)
    })
}

/// Multiplicative Kummer abscissa tower $V_t = \alpha \cdot \mu_{2^t}$ ($x^{2^t} = \alpha^{2^t}$).
#[derive(Clone, Debug)]
pub struct KummerTower {
    pub p: u64,
    pub t: usize,
    pub alpha: u64,
    pub zeta: u64,
    pub alpha_pow_2t: u64,
    pub v: Vec<u64>,
}

impl KummerTower {
    pub fn build(p: u64, t: usize, alpha: u64) -> Result<Self, String> {
        let alpha = alpha % p;
        if alpha == 0 {
            return Err("alpha must be non-zero in F_p".into());
        }
        let zeta = primitive_2t_root(p, t)
            .ok_or_else(|| format!("2^{t} does not divide p - 1 = {}", p - 1))?;
        let mut v = Vec::with_capacity(1 << t);
        let mut cur = alpha;
        for _ in 0..(1usize << t) {
            v.push(cur);
            cur = mulm(cur, zeta, p);
        }
        v.sort_unstable();
        v.dedup();
        if v.len() != (1usize << t) {
            return Err(format!("KummerTower |V| = {} != 2^{t}", v.len()));
        }
        let alpha_pow_2t = powm(alpha, 1u64 << t, p);
        Ok(Self {
            p,
            t,
            alpha,
            zeta,
            alpha_pow_2t,
            v,
        })
    }
}

/// Evaluate Dickson $D_{2^t}(y, 1) \bmod p$ via $t$ iterations of $y \mapsto y^2 - 2$.
pub fn eval_dickson_2pow(mut y: u64, t: usize, p: u64) -> u64 {
    y %= p;
    for _ in 0..t {
        y = subm(mulm(y, y, p), 2 % p, p);
    }
    y
}

/// Exact univariate coefficients (ascending in $X$) of $D_{2^\ell}(X, 1) \bmod p$.
pub fn dickson_2pow_poly(l: usize, p: u64) -> Vec<u64> {
    let mut poly = vec![0u64, 1u64];
    let mut dummy = 0u64;
    for _ in 0..l {
        let mut sq = upoly_mul_counted(&poly, &poly, p, &mut dummy);
        if sq.is_empty() {
            sq.push(subm(0, 2 % p, p));
        } else {
            sq[0] = subm(sq[0], 2 % p, p);
        }
        upoly_trim(&mut sq);
        poly = sq;
    }
    poly
}

/// Unramified Dickson/Chebyshev abscissa tower $V_t = \{x \in \mathbb{F}_p : D_{2^t}(x, 1) = c_{\text{top}}\}$.
#[derive(Clone, Debug)]
pub struct DicksonTower {
    pub p: u64,
    pub t: usize,
    pub alpha_u: u64,
    pub c_top: u64,
    pub v: Vec<u64>,
}

impl DicksonTower {
    pub fn build(p: u64, t: usize, alpha_u: u64) -> Result<Self, String> {
        let alpha_u = alpha_u % p;
        if alpha_u == 0 {
            return Err("alpha_u must be non-zero".into());
        }
        let zeta = primitive_2t_root(p, t)
            .ok_or_else(|| format!("2^{t} does not divide p - 1 = {}", p - 1))?;
        let beta = powm(alpha_u, 1u64 << t, p);
        if beta == 1 || beta == p - 1 {
            return Err("alpha_u^{2^t} == +-1 gives ramified Dickson fiber c_top == +-2".into());
        }
        let c_top = addm(beta, invm(beta, p), p);
        let mut v = Vec::with_capacity(1 << t);
        let mut u = alpha_u;
        for _ in 0..(1usize << t) {
            let x = addm(u, invm(u, p), p);
            v.push(x);
            u = mulm(u, zeta, p);
        }
        v.sort_unstable();
        v.dedup();
        if v.len() != (1usize << t) {
            return Err(format!(
                "DicksonTower fiber collapsed: |V| = {} != 2^{t}",
                v.len()
            ));
        }
        for &x in &v {
            if eval_dickson_2pow(x, t, p) != c_top {
                return Err("DicksonTower internal check failed".into());
            }
        }
        Ok(Self {
            p,
            t,
            alpha_u,
            c_top,
            v,
        })
    }
}

#[derive(Clone, Copy, Debug)]
pub enum RrTowerRef<'a> {
    Kummer(&'a KummerTower),
    Dickson(&'a DicksonTower),
}

impl<'a> RrTowerRef<'a> {
    pub fn p(&self) -> u64 {
        match self {
            Self::Kummer(x) => x.p,
            Self::Dickson(x) => x.p,
        }
    }

    pub fn t(&self) -> usize {
        match self {
            Self::Kummer(x) => x.t,
            Self::Dickson(x) => x.t,
        }
    }

    pub fn v(&self) -> &[u64] {
        match self {
            Self::Kummer(x) => &x.v,
            Self::Dickson(x) => &x.v,
        }
    }

    pub fn kind_name(&self) -> &'static str {
        match self {
            Self::Kummer(_) => "kummer",
            Self::Dickson(_) => "dickson",
        }
    }
}

/// Build nested Kummer towers $V_2 \subset \dots \subset V_{t_{\max}}$ with rich curve intersection.
pub fn build_nested_kummer_towers(
    target_curve: &RrCurve,
    t_max: usize,
) -> Result<(u64, BTreeMap<usize, KummerTower>), String> {
    let p = target_curve.p;
    let mut best_alpha = None;
    let mut best_score = (0usize, usize::MAX);

    for cand in 2..p.min(20_000) {
        if powm(cand, 1u64 << (t_max + 1), p) == 1 {
            continue;
        }
        let Ok(kt2) = KummerTower::build(p, 2, cand) else {
            continue;
        };
        let l2 = kt2
            .v
            .iter()
            .filter(|&&x| target_curve.lift_x(x).is_some_and(|pt| pt.y != 0))
            .count();
        if l2 < 4 {
            continue;
        }
        let Ok(kt3) = KummerTower::build(p, 3, cand) else {
            continue;
        };
        let l3 = kt3
            .v
            .iter()
            .filter(|&&x| target_curve.lift_x(x).is_some_and(|pt| pt.y != 0))
            .count();
        if l3 < 7 {
            continue;
        }
        let Ok(kt5) = KummerTower::build(p, 5.min(t_max), cand) else {
            continue;
        };
        let l5 = kt5
            .v
            .iter()
            .filter(|&&x| target_curve.lift_x(x).is_some_and(|pt| pt.y != 0))
            .count();
        let score = (l3, l5);
        if l3 == 8 && (11..=14).contains(&l5) {
            best_alpha = Some(cand);
            break;
        }
        if score.0 > best_score.0 || (score.0 == best_score.0 && score.1 < best_score.1) {
            best_score = score;
            best_alpha = Some(cand);
        }
    }

    let alpha = best_alpha.ok_or_else(|| format!("no suitable Kummer alpha found over F_{p}"))?;
    let mut map = BTreeMap::new();
    for t in 2..=t_max {
        map.insert(t, KummerTower::build(p, t, alpha)?);
    }
    Ok((alpha, map))
}

/// Build nested Dickson towers $V_2 \subset \dots \subset V_{t_{\max}}$ with rich curve intersection.
pub fn build_nested_dickson_towers(
    target_curve: &RrCurve,
    t_max: usize,
) -> Result<(u64, BTreeMap<usize, DicksonTower>), String> {
    let p = target_curve.p;
    let mut best_alpha = None;
    let mut best_score = (0usize, usize::MAX);

    for cand in 2..p.min(25_000) {
        let b = powm(cand, 1u64 << (t_max + 1), p);
        if b == 1 || b == p - 1 {
            continue;
        }
        let Ok(dt2) = DicksonTower::build(p, 2, cand) else {
            continue;
        };
        if dt2.v.contains(&2) || dt2.v.contains(&(p - 2)) || dt2.v.contains(&0) {
            continue;
        }
        let l2 = dt2
            .v
            .iter()
            .filter(|&&x| target_curve.lift_x(x).is_some_and(|pt| pt.y != 0))
            .count();
        if l2 < 4 {
            continue;
        }
        let Ok(dt3) = DicksonTower::build(p, 3, cand) else {
            continue;
        };
        let l3 = dt3
            .v
            .iter()
            .filter(|&&x| target_curve.lift_x(x).is_some_and(|pt| pt.y != 0))
            .count();
        if l3 < 7 {
            continue;
        }
        let Ok(dt5) = DicksonTower::build(p, 5.min(t_max), cand) else {
            continue;
        };
        if dt5.v.contains(&2) || dt5.v.contains(&(p - 2)) || dt5.v.contains(&0) {
            continue;
        }
        let l5 = dt5
            .v
            .iter()
            .filter(|&&x| target_curve.lift_x(x).is_some_and(|pt| pt.y != 0))
            .count();
        if l3 == 8 && (11..=14).contains(&l5) {
            best_alpha = Some(cand);
            break;
        }
        let score = (l3, l5);
        if score.0 > best_score.0 || (score.0 == best_score.0 && score.1 < best_score.1) {
            best_score = score;
            best_alpha = Some(cand);
        }
    }

    let alpha_u =
        best_alpha.ok_or_else(|| format!("no suitable Dickson alpha_u found over F_{p}"))?;
    let mut map = BTreeMap::new();
    for t in 2..=t_max {
        map.insert(t, DicksonTower::build(p, t, alpha_u)?);
    }
    Ok((alpha_u, map))
}

fn binom_u128(n: usize, k: usize) -> u128 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut acc = 1u128;
    for i in 0..k {
        acc = acc * ((n - i) as u128) / ((i + 1) as u128);
    }
    acc
}

/// Deterministically sample both a planted SAT target $R = \sum_{i=1}^m P_i$ (`x_i` distinct in `v`)
/// and a certified unplanted target $R_{\text{miss}}$ with zero $m$-point decompositions in `v`.
pub fn sample_cell_targets(
    curve: &RrCurve,
    gen_g: RrAffinePt,
    v: &[u64],
    m: usize,
    seed: u64,
) -> (Option<(RrAffinePt, Vec<RrAffinePt>)>, RrAffinePt, bool) {
    let mut lifts: Vec<RrAffinePt> = v
        .iter()
        .filter_map(|&x| curve.lift_x(x))
        .filter(|pt| !pt.infinity && pt.y != 0)
        .collect();
    lifts.sort();

    let mut rng = SplitMix64::new(seed ^ ((m as u64) << 40) ^ (v.len() as u64));
    let planted = if lifts.len() >= m {
        let mut found = None;
        for attempt in 0..256 {
            let mut idxs: Vec<usize> = (0..lifts.len()).collect();
            for i in (1..idxs.len()).rev() {
                let j = rng.range(0, (i + 1) as u64) as usize;
                idxs.swap(i, j);
            }
            let mut chosen = Vec::with_capacity(m);
            let mut sum_pt = RrAffinePt::INFINITY;
            for &id in &idxs[..m] {
                let mut pt = lifts[id];
                if attempt > 0 && (rng.next_u64() & 1) == 1 {
                    pt = curve.neg(pt);
                }
                chosen.push(pt);
                sum_pt = curve.add(sum_pt, pt);
            }
            if !sum_pt.infinity && chosen.iter().all(|p| p.x != sum_pt.x) {
                chosen.sort();
                found = Some((sum_pt, chosen));
                break;
            }
        }
        if found.is_none() {
            for mask in 0..(1u64 << m) {
                let mut chosen = Vec::with_capacity(m);
                let mut sum_pt = RrAffinePt::INFINITY;
                for (j, &lift_j) in lifts[..m].iter().enumerate() {
                    let pt = if ((mask >> j) & 1) == 1 {
                        curve.neg(lift_j)
                    } else {
                        lift_j
                    };
                    chosen.push(pt);
                    sum_pt = curve.add(sum_pt, pt);
                }
                if !sum_pt.infinity {
                    chosen.sort();
                    found = Some((sum_pt, chosen));
                    break;
                }
            }
        }
        found
    } else {
        None
    };

    let n_l = lifts.len();
    let comb_est = binom_u128(n_l, m).saturating_mul(1u128 << m);
    if n_l < m {
        let r_un = curve.mul(gen_g, 1337 + (m as u64) * 17);
        let r_un = if r_un.infinity { gen_g } else { r_un };
        return (planted, r_un, true);
    }

    if comb_est <= 600_000 {
        let mut rep_keys: HashSet<u64> = HashSet::with_capacity(comb_est as usize);
        let mut comb: Vec<usize> = (0..m).collect();
        loop {
            for mask in 0..(1u64 << m) {
                let mut s = RrAffinePt::INFINITY;
                for (bit, &idx) in comb.iter().enumerate() {
                    let pt = if ((mask >> bit) & 1) == 1 {
                        curve.neg(lifts[idx])
                    } else {
                        lifts[idx]
                    };
                    s = curve.add(s, pt);
                }
                if !s.infinity {
                    rep_keys.insert(curve.key(s));
                }
            }
            let mut i = m;
            while i > 0 && comb[i - 1] == n_l - m + (i - 1) {
                i -= 1;
            }
            if i == 0 {
                break;
            }
            comb[i - 1] += 1;
            for j in i..m {
                comb[j] = comb[j - 1] + 1;
            }
        }
        let start = 101u64 + (m as u64) * 31 + (v.len() as u64) * 7;
        for mult in start..(start + curve.p) {
            let cand = curve.mul(gen_g, mult);
            if !cand.infinity && !rep_keys.contains(&curve.key(cand)) {
                return (planted, cand, true);
            }
        }
    }

    if m == 2 {
        let start = 101u64 + (m as u64) * 31 + (v.len() as u64) * 7;
        for mult in start..(start + 20_000) {
            let cand = curve.mul(gen_g, mult);
            if cand.infinity {
                continue;
            }
            let mut hit = false;
            for &p1 in &lifts {
                for sgn in [false, true] {
                    let q1 = if sgn { curve.neg(p1) } else { p1 };
                    let p2 = curve.add(cand, curve.neg(q1));
                    if !p2.infinity && p2.x != q1.x && v.binary_search(&p2.x).is_ok() {
                        hit = true;
                        break;
                    }
                }
                if hit {
                    break;
                }
            }
            if !hit {
                return (planted, cand, true);
            }
        }
    }

    let cand = curve.mul(gen_g, 4242 + (m as u64) * 97 + (v.len() as u64) * 13);
    let cand = if cand.infinity { gen_g } else { cand };
    (planted, cand, false)
}

// ── Multivariate Polynomials & Univariate Symbolic Polynomials ────────

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MPoly {
    pub n: usize,
    pub terms: BTreeMap<Vec<u16>, u64>,
}

impl MPoly {
    pub fn zero(n: usize) -> Self {
        Self {
            n,
            terms: BTreeMap::new(),
        }
    }

    pub fn constant(n: usize, c: u64, p: u64) -> Self {
        let mut f = Self::zero(n);
        let c = c % p;
        if c != 0 {
            f.terms.insert(vec![0u16; n], c);
        }
        f
    }

    pub fn var(n: usize, idx: usize) -> Self {
        assert!(idx < n);
        let mut f = Self::zero(n);
        let mut e = vec![0u16; n];
        e[idx] = 1;
        f.terms.insert(e, 1);
        f
    }

    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    pub fn degree(&self) -> u32 {
        self.terms
            .keys()
            .map(|e| e.iter().map(|&x| u32::from(x)).sum())
            .max()
            .unwrap_or(0)
    }

    pub fn add(&self, rhs: &Self, p: u64) -> Self {
        assert_eq!(self.n, rhs.n);
        let mut f = self.clone();
        for (e, &c) in &rhs.terms {
            let entry = f.terms.entry(e.clone()).or_insert(0);
            *entry = addm(*entry, c, p);
            if *entry == 0 {
                f.terms.remove(e);
            }
        }
        f
    }

    pub fn sub(&self, rhs: &Self, p: u64) -> Self {
        assert_eq!(self.n, rhs.n);
        let mut f = self.clone();
        for (e, &c) in &rhs.terms {
            let entry = f.terms.entry(e.clone()).or_insert(0);
            *entry = subm(*entry, c, p);
            if *entry == 0 {
                f.terms.remove(e);
            }
        }
        f
    }

    pub fn scale(&self, k: u64, p: u64) -> Self {
        let k = k % p;
        if k == 0 {
            return Self::zero(self.n);
        }
        let mut f = Self::zero(self.n);
        for (e, &c) in &self.terms {
            let v = mulm(c, k, p);
            if v != 0 {
                f.terms.insert(e.clone(), v);
            }
        }
        f
    }

    pub fn mul(&self, rhs: &Self, p: u64) -> Self {
        assert_eq!(self.n, rhs.n);
        if self.is_zero() || rhs.is_zero() {
            return Self::zero(self.n);
        }
        let n = self.n;
        if n <= 128
            && self
                .terms
                .keys()
                .chain(rhs.terms.keys())
                .all(|e| e.iter().all(|&x| x < 120))
        {
            let lhs_k: Vec<([u8; 128], u64)> = self
                .terms
                .iter()
                .map(|(e, &c)| {
                    let mut k = [0u8; 128];
                    for (i, &v) in e.iter().enumerate() {
                        k[i] = v as u8;
                    }
                    (k, c)
                })
                .collect();
            let rhs_k: Vec<([u8; 128], u64)> = rhs
                .terms
                .iter()
                .map(|(e, &c)| {
                    let mut k = [0u8; 128];
                    for (i, &v) in e.iter().enumerate() {
                        k[i] = v as u8;
                    }
                    (k, c)
                })
                .collect();
            let mut acc: HashMap<[u8; 128], u64> = HashMap::with_capacity(lhs_k.len() * 4);
            for &(ref ea, ca) in &lhs_k {
                for &(ref eb, cb) in &rhs_k {
                    let prod = mulm(ca, cb, p);
                    if prod == 0 {
                        continue;
                    }
                    let mut ek = [0u8; 128];
                    for i in 0..n {
                        ek[i] = ea[i] + eb[i];
                    }
                    let slot = acc.entry(ek).or_insert(0);
                    *slot = addm(*slot, prod, p);
                }
            }
            let mut f = Self::zero(n);
            for (ek, c) in acc {
                if c != 0 {
                    f.terms
                        .insert(ek[..n].iter().map(|&x| u16::from(x)).collect(), c);
                }
            }
            return f;
        }
        let mut f = Self::zero(self.n);
        for (ea, &ca) in &self.terms {
            for (eb, &cb) in &rhs.terms {
                let prod = mulm(ca, cb, p);
                if prod == 0 {
                    continue;
                }
                let e: Vec<u16> = ea.iter().zip(eb).map(|(&a, &b)| a + b).collect();
                let entry = f.terms.entry(e).or_insert(0);
                *entry = addm(*entry, prod, p);
            }
        }
        f.terms.retain(|_, &mut c| c != 0);
        f
    }

    pub fn eval(&self, vals: &[u64], p: u64) -> u64 {
        assert_eq!(vals.len(), self.n);
        let mut acc = 0u64;
        for (e, &c) in &self.terms {
            let mut term = c % p;
            for (i, &k) in e.iter().enumerate() {
                if k == 1 {
                    term = mulm(term, vals[i], p);
                } else if k > 1 {
                    term = mulm(term, powm(vals[i], u64::from(k), p), p);
                }
            }
            acc = addm(acc, term, p);
        }
        acc
    }

    pub fn remap(&self, n2: usize, new_pos_of_old: &[usize]) -> Self {
        assert_eq!(new_pos_of_old.len(), self.n);
        let mut out = Self::zero(n2);
        for (e, &c) in &self.terms {
            let mut e2 = vec![0u16; n2];
            for (i, &k) in e.iter().enumerate() {
                if k > 0 {
                    e2[new_pos_of_old[i]] += k;
                }
            }
            out.terms.insert(e2, c);
        }
        out
    }
}

type SymPolyX = Vec<MPoly>;

fn spx_trim(a: &mut SymPolyX) {
    while a.last().is_some_and(MPoly::is_zero) {
        a.pop();
    }
}

fn spx_coeff(a: &[MPoly], idx: usize, n_vars: usize) -> MPoly {
    a.get(idx).cloned().unwrap_or_else(|| MPoly::zero(n_vars))
}

fn spx_add(a: &[MPoly], b: &[MPoly], n_vars: usize, p: u64) -> SymPolyX {
    let len = a.len().max(b.len());
    let mut out = Vec::with_capacity(len);
    for i in 0..len {
        out.push(spx_coeff(a, i, n_vars).add(&spx_coeff(b, i, n_vars), p));
    }
    spx_trim(&mut out);
    out
}

fn spx_sub(a: &[MPoly], b: &[MPoly], n_vars: usize, p: u64) -> SymPolyX {
    let len = a.len().max(b.len());
    let mut out = Vec::with_capacity(len);
    for i in 0..len {
        out.push(spx_coeff(a, i, n_vars).sub(&spx_coeff(b, i, n_vars), p));
    }
    spx_trim(&mut out);
    out
}

fn spx_scale_fp(a: &[MPoly], scalar: u64, p: u64) -> SymPolyX {
    let mut out: SymPolyX = a.iter().map(|c| c.scale(scalar, p)).collect();
    spx_trim(&mut out);
    out
}

fn spx_mul(a: &[MPoly], b: &[MPoly], n_vars: usize, p: u64) -> SymPolyX {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![MPoly::zero(n_vars); a.len() + b.len() - 1];
    for (i, ca) in a.iter().enumerate() {
        if ca.is_zero() {
            continue;
        }
        for (j, cb) in b.iter().enumerate() {
            if cb.is_zero() {
                continue;
            }
            let prod = ca.mul(cb, p);
            out[i + j] = out[i + j].add(&prod, p);
        }
    }
    spx_trim(&mut out);
    out
}

fn spx_eval_x(a: &[MPoly], x0: u64, n_vars: usize, p: u64) -> MPoly {
    let mut acc = MPoly::zero(n_vars);
    for c in a.iter().rev() {
        acc = acc.scale(x0, p).add(c, p);
    }
    acc
}

fn spx_div_by_x_minus(a: &[MPoly], x0: u64, n_vars: usize, p: u64) -> (SymPolyX, MPoly) {
    if a.is_empty() {
        return (Vec::new(), MPoly::zero(n_vars));
    }
    let deg = a.len() - 1;
    if deg == 0 {
        return (Vec::new(), a[0].clone());
    }
    let mut quot = vec![MPoly::zero(n_vars); deg];
    let mut carry = a[deg].clone();
    for i in (0..deg).rev() {
        quot[i] = carry.clone();
        carry = a[i].add(&carry.scale(x0, p), p);
    }
    spx_trim(&mut quot);
    (quot, carry)
}

/// Exact quotient dimension $\dim_{\mathbb{F}_p}(R / \langle \operatorname{LM}(G) \rangle)$ up to `cap`.
pub fn compute_staircase_qdim(leaders: &[Vec<u16>], n_vars: usize, cap: usize) -> Option<usize> {
    if leaders.iter().any(|l| l.iter().all(|&x| x == 0)) {
        return Some(0);
    }
    let zero = vec![0u16; n_vars];
    let mut visited: HashSet<Vec<u16>> = HashSet::new();
    let mut dq: VecDeque<Vec<u16>> = VecDeque::new();
    visited.insert(zero.clone());
    dq.push_back(zero);
    while let Some(cur) = dq.pop_front() {
        if visited.len() > cap {
            return None;
        }
        for j in 0..n_vars {
            let mut nxt = cur.clone();
            nxt[j] += 1;
            if visited.contains(&nxt) {
                continue;
            }
            let divisible = leaders
                .iter()
                .any(|la| la.iter().zip(&nxt).all(|(&a, &b)| a <= b));
            if divisible {
                continue;
            }
            visited.insert(nxt.clone());
            dq.push_back(nxt);
        }
    }
    Some(visited.len())
}

// ── RR + Tower Encodings & Pole-Tower Weight Schemes ──────────────────

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum RrTowerEncoding {
    PrunedExact,
    Radix4Quad,
    LaurentMitM,
    LaurentRadix4MitM,
    CayleyVeluized,
}

impl RrTowerEncoding {
    pub fn name(self) -> &'static str {
        match self {
            Self::PrunedExact => "RR_Pruned_Exact",
            Self::Radix4Quad => "RR_Radix4_Quad",
            Self::LaurentMitM => "RR_Laurent_MitM",
            Self::LaurentRadix4MitM => "RR_Laurent_Radix4_MitM",
            Self::CayleyVeluized => "RR_Cayley_Veluized",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum RrWeightScheme {
    UniformDrl,
    Exp12Pow2,
    PoleTowerExact,
}

impl RrWeightScheme {
    pub fn name(self) -> &'static str {
        match self {
            Self::UniformDrl => "W_Uniform_DRL",
            Self::Exp12Pow2 => "W_Exp_12_Pow2",
            Self::PoleTowerExact => "W_RR_PoleTower_Exact",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RrVarRole {
    CoreA(usize),
    CoreB(usize),
    DivisorM(usize),
    RemP(usize, usize),
    QuotQ(usize, usize),
    CarryH(usize, usize),
    BiRem {
        d_eff: usize,
        r: usize,
    },
    BiCarry {
        pole_top: usize,
        deg_d: usize,
        exp_w: u32,
    },
}

#[derive(Clone, Debug)]
pub struct BuiltRrSystem {
    pub p: u64,
    pub curve: RrCurve,
    pub target: RrAffinePt,
    pub m: usize,
    pub t: usize,
    pub tower_kind: &'static str,
    pub encoding: RrTowerEncoding,
    pub shifted_to_zero: bool,
    pub v_set: Vec<u64>,
    pub n_vars: usize,
    pub n_eqs: usize,
    pub max_gen_deg: u32,
    pub total_terms: usize,
    pub var_names: Vec<String>,
    pub var_roles: Vec<RrVarRole>,
    pub c_var_indices: Vec<usize>,
    pub eqs: Vec<MPoly>,
}

pub fn reconstruct_abm_numerical(
    curve: &RrCurve,
    target: RrAffinePt,
    m: usize,
    c_vals: &[u64],
    shifted_to_zero: bool,
) -> (Vec<u64>, Vec<u64>, Vec<u64>) {
    let p = curve.p;
    let (xr, yr) = (target.x % p, target.y % p);
    assert_eq!(c_vals.len(), m - 1);

    let (mut a_poly, b_poly) = if m % 2 == 1 {
        let d = m.div_ceil(2);
        let mut a = vec![0u64; d + 1];
        a[d] = 1;
        for i in 1..d {
            a[i] = c_vals[i - 1] % p;
        }
        let mut b = vec![0u64; d.saturating_sub(1)];
        for j in 0..d.saturating_sub(1) {
            b[j] = c_vals[(d - 1) + j] % p;
        }
        (a, b)
    } else {
        let d = m / 2;
        let mut a = vec![0u64; d + 1];
        for i in 1..=d {
            a[i] = c_vals[i - 1] % p;
        }
        let mut b = vec![0u64; d];
        b[d - 1] = 1;
        for j in 0..(d - 1) {
            b[j] = c_vals[d + j] % p;
        }
        (a, b)
    };

    let zr = if shifted_to_zero { 0 } else { xr };
    let a_tilde = upoly_eval(&a_poly, zr, p);
    let b_at_r = upoly_eval(&b_poly, zr, p);
    a_poly[0] = subm(mulm(yr, b_at_r, p), a_tilde, p);

    let mut dummy = 0u64;
    let w_poly = if shifted_to_zero {
        let c0 = curve.rhs(xr);
        let c1 = addm(mulm(3, mulm(xr, xr, p), p), curve.a, p);
        let c2 = mulm(3, xr, p);
        vec![c0, c1, c2, 1]
    } else {
        vec![curve.b, curve.a, 0, 1]
    };

    let a2 = upoly_mul_counted(&a_poly, &a_poly, p, &mut dummy);
    let b2 = upoly_mul_counted(&b_poly, &b_poly, p, &mut dummy);
    let wb2 = upoly_mul_counted(&w_poly, &b2, p, &mut dummy);
    let numer = if m % 2 == 1 {
        upoly_sub(&a2, &wb2, p)
    } else {
        upoly_sub(&wb2, &a2, p)
    };
    let lin_div = vec![negm(zr, p), 1];
    let (m_poly, rem) = upoly_divrem_counted(&numer, &lin_div, p, &mut dummy);
    assert!(rem.is_empty(), "numerical RR division by (X - z_R) failed");
    assert_eq!(m_poly.len(), m + 1);
    assert_eq!(m_poly[m], 1);
    (a_poly, b_poly, m_poly)
}

impl BuiltRrSystem {
    /// Verify a candidate $\mathbb{F}_p$ solution vector `sol` against all generators and
    /// recover the sorted $m$-tuple of curve points `[P_1, ..., P_m]` summing to `self.target`.
    pub fn verify_solution_on_curve(&self, sol: &[u64]) -> Result<Vec<RrAffinePt>, String> {
        if sol.len() != self.n_vars {
            return Err(format!("sol len {} != n_vars {}", sol.len(), self.n_vars));
        }
        let p = self.p;
        for (idx, f) in self.eqs.iter().enumerate() {
            if f.eval(sol, p) != 0 {
                return Err(format!("generator {idx} evaluated to non-zero"));
            }
        }
        let c_vals: Vec<u64> = self.c_var_indices.iter().map(|&i| sol[i] % p).collect();
        let (a_poly, b_poly, m_poly) = reconstruct_abm_numerical(
            &self.curve,
            self.target,
            self.m,
            &c_vals,
            self.shifted_to_zero,
        );

        let mut dummy = 0u64;
        let z_roots = poly_roots_fp_counted(&m_poly, p, 0xCAFEF00D, &mut dummy);
        if z_roots.len() != self.m {
            return Err(format!(
                "M_c yielded {} distinct F_p roots, expected m={}",
                z_roots.len(),
                self.m
            ));
        }

        let mut pts = Vec::with_capacity(self.m);
        for &zi in &z_roots {
            let xi = if self.shifted_to_zero {
                addm(zi, self.target.x, p)
            } else {
                zi
            };
            if self.v_set.binary_search(&xi).is_err() {
                return Err(format!("root x_i={xi} not in tower set V"));
            }
            let av = upoly_eval(&a_poly, zi, p);
            let bv = upoly_eval(&b_poly, zi, p);
            let yi = if bv != 0 {
                mulm(negm(av, p), invm(bv, p), p)
            } else {
                if xi != self.target.x % p {
                    return Err(format!("B(z_i)==0 at x_i={xi} != x_R={}", self.target.x));
                }
                self.target.y % p
            };
            let pt = RrAffinePt::new(xi, yi);
            if !self.curve.is_on_curve(pt) {
                return Err(format!("point ({xi},{yi}) not on E(F_{p})"));
            }
            pts.push(pt);
        }

        let mut acc = RrAffinePt::INFINITY;
        for &pt in &pts {
            acc = self.curve.add(acc, pt);
        }
        if acc != self.target {
            return Err(format!(
                "curve sum mismatch: sum P_i = ({},{}) != R = ({},{})",
                acc.x, acc.y, self.target.x, self.target.y
            ));
        }
        pts.sort();
        Ok(pts)
    }

    /// Compute positive variable weights $\mathbf{w} \in \mathbb{Z}_{>0}^{N_{\text{vars}}}$
    /// for `scheme`.
    pub fn compute_weights(&self, scheme: RrWeightScheme) -> Vec<u32> {
        let m = self.m;
        match scheme {
            RrWeightScheme::UniformDrl => vec![1u32; self.n_vars],
            RrWeightScheme::Exp12Pow2 => self
                .var_roles
                .iter()
                .map(|r| match *r {
                    RrVarRole::CoreA(_) | RrVarRole::CoreB(_) => 1,
                    RrVarRole::DivisorM(_) => 2,
                    RrVarRole::RemP(l, _) => 1u32 << l.min(16),
                    RrVarRole::QuotQ(l, _) => 1u32 << (l + 1).min(16),
                    RrVarRole::CarryH(j, _) => 1u32 << j.min(16),
                    RrVarRole::BiRem { d_eff, .. } => (d_eff as u32).max(1),
                    RrVarRole::BiCarry { exp_w, .. } => exp_w.max(2),
                })
                .collect(),
            RrWeightScheme::PoleTowerExact => self
                .var_roles
                .iter()
                .map(|role| match *role {
                    RrVarRole::CoreA(i) => {
                        if m % 2 == 1 {
                            let d = m.div_ceil(2);
                            (2 * (d - i)) as u32
                        } else {
                            let d = m / 2;
                            (2 * (d - i) + 1) as u32
                        }
                    }
                    RrVarRole::CoreB(j) => {
                        if m % 2 == 1 {
                            let d = m.div_ceil(2);
                            (2 * (d - 1 - j) - 1) as u32
                        } else {
                            let d = m / 2;
                            (2 * (d - 1 - j)) as u32
                        }
                    }
                    RrVarRole::DivisorM(r) => (2 * (m - r)) as u32,
                    RrVarRole::RemP(l, r) => {
                        let w_sq = 1i64 << (l + 1);
                        (w_sq - 2 * (r as i64)).max(1) as u32
                    }
                    RrVarRole::QuotQ(l, j_idx) => {
                        let w_sq = 1i64 << (l + 2);
                        (w_sq - 2 * (m as i64) - 2 * (j_idx as i64)).max(2) as u32
                    }
                    RrVarRole::CarryH(j, deg_d) => {
                        let w_sq = 1i64 << (j + 1);
                        (w_sq - 2 * (deg_d as i64)).max(2) as u32
                    }
                    RrVarRole::BiRem { d_eff, r } => {
                        (2 * (d_eff as i64) - 2 * (r as i64)).max(1) as u32
                    }
                    RrVarRole::BiCarry {
                        pole_top, deg_d, ..
                    } => ((pole_top as i64) - 2 * (deg_d as i64)).max(2) as u32,
                })
                .collect(),
        }
    }
}

fn build_symbolic_rr_mc(
    curve: &RrCurve,
    target: RrAffinePt,
    m: usize,
    c_base: usize,
    init_vars: usize,
    shifted_to_zero: bool,
) -> SymPolyX {
    let p = curve.p;
    let (xr, yr) = (target.x % p, target.y % p);
    let zr = if shifted_to_zero { 0 } else { xr };

    let (mut a_sym, b_sym) = if m % 2 == 1 {
        let d = m.div_ceil(2);
        let mut a = vec![MPoly::zero(init_vars); d + 1];
        a[d] = MPoly::constant(init_vars, 1, p);
        for i in 1..d {
            a[i] = MPoly::var(init_vars, c_base + (i - 1));
        }
        let mut b = Vec::new();
        if d >= 2 {
            b.resize(d - 1, MPoly::zero(init_vars));
            for (j, slot) in b.iter_mut().enumerate() {
                *slot = MPoly::var(init_vars, c_base + (d - 1) + j);
            }
        }
        (a, b)
    } else {
        let d = m / 2;
        let mut a = vec![MPoly::zero(init_vars); d + 1];
        for i in 1..=d {
            a[i] = MPoly::var(init_vars, c_base + (i - 1));
        }
        let mut b = vec![MPoly::zero(init_vars); d];
        b[d - 1] = MPoly::constant(init_vars, 1, p);
        for (j, slot) in b[..(d - 1)].iter_mut().enumerate() {
            *slot = MPoly::var(init_vars, c_base + d + j);
        }
        (a, b)
    };

    let a_tilde = spx_eval_x(&a_sym, zr, init_vars, p);
    let b_at_r = spx_eval_x(&b_sym, zr, init_vars, p);
    a_sym[0] = b_at_r.scale(yr, p).sub(&a_tilde, p);

    let w_sym = if shifted_to_zero {
        let c0 = curve.rhs(xr);
        let c1 = addm(mulm(3, mulm(xr, xr, p), p), curve.a, p);
        let c2 = mulm(3, xr, p);
        vec![
            MPoly::constant(init_vars, c0, p),
            MPoly::constant(init_vars, c1, p),
            MPoly::constant(init_vars, c2, p),
            MPoly::constant(init_vars, 1, p),
        ]
    } else {
        vec![
            MPoly::constant(init_vars, curve.b, p),
            MPoly::constant(init_vars, curve.a, p),
            MPoly::zero(init_vars),
            MPoly::constant(init_vars, 1, p),
        ]
    };

    let a2 = spx_mul(&a_sym, &a_sym, init_vars, p);
    let b2 = spx_mul(&b_sym, &b_sym, init_vars, p);
    let wb2 = spx_mul(&w_sym, &b2, init_vars, p);
    let numer = if m % 2 == 1 {
        spx_sub(&a2, &wb2, init_vars, p)
    } else {
        spx_sub(&wb2, &a2, init_vars, p)
    };
    let (q_div, rem) = spx_div_by_x_minus(&numer, zr, init_vars, p);
    assert!(rem.is_zero(), "symbolic RR division by (X - z_R) failed");
    assert_eq!(q_div.len(), m + 1);
    q_div
}

fn make_c_names_and_roles(m: usize) -> (Vec<String>, Vec<RrVarRole>) {
    let mut names = Vec::with_capacity(m - 1);
    let mut roles = Vec::with_capacity(m - 1);
    if m % 2 == 1 {
        let d = m.div_ceil(2);
        for i in 1..d {
            names.push(format!("a{i}"));
            roles.push(RrVarRole::CoreA(i));
        }
        for j in 0..d.saturating_sub(1) {
            names.push(format!("b{j}"));
            roles.push(RrVarRole::CoreB(j));
        }
    } else {
        let d = m / 2;
        for i in 1..=d {
            names.push(format!("a{i}"));
            roles.push(RrVarRole::CoreA(i));
        }
        for j in 0..(d - 1) {
            names.push(format!("b{j}"));
            roles.push(RrVarRole::CoreB(j));
        }
    }
    (names, roles)
}

fn const_upoly_to_spx(coeffs: &[u64], shift_x: u64, n_vars: usize, p: u64) -> SymPolyX {
    if coeffs.is_empty() {
        return Vec::new();
    }
    if shift_x == 0 {
        let mut out: SymPolyX = coeffs
            .iter()
            .map(|&c| MPoly::constant(n_vars, c, p))
            .collect();
        spx_trim(&mut out);
        return out;
    }
    let z_plus_s = vec![
        MPoly::constant(n_vars, shift_x, p),
        MPoly::constant(n_vars, 1, p),
    ];
    let mut acc: SymPolyX = Vec::new();
    for &c in coeffs.iter().rev() {
        acc = spx_mul(&acc, &z_plus_s, n_vars, p);
        let c_term = vec![MPoly::constant(n_vars, c, p)];
        acc = spx_add(&acc, &c_term, n_vars, p);
    }
    acc
}

/// Build an exact Riemann–Roch + Kummer/Dickson abscissa-tower polynomial system.
pub fn build_rr_tower_system(
    curve: &RrCurve,
    tower: RrTowerRef<'_>,
    target: RrAffinePt,
    m: usize,
    encoding: RrTowerEncoding,
) -> Result<BuiltRrSystem, String> {
    if curve.p != tower.p() {
        return Err("curve.p != tower.p".into());
    }
    if target.infinity || !curve.is_on_curve(target) {
        return Err("target must be a finite point on curve".into());
    }
    if m < 2 {
        return Err("m must be >= 2".into());
    }

    match encoding {
        RrTowerEncoding::PrunedExact => build_pruned_exact(curve, tower, target, m),
        RrTowerEncoding::Radix4Quad => build_radix4_quad(curve, tower, target, m),
        RrTowerEncoding::LaurentMitM => build_laurent_mitm(curve, tower, target, m),
        RrTowerEncoding::LaurentRadix4MitM => build_laurent_radix4_mitm(curve, tower, target, m),
        RrTowerEncoding::CayleyVeluized => build_cayley_veluized(curve, tower, target, m),
    }
}

#[allow(clippy::too_many_arguments)]
fn finalize_system(
    curve: &RrCurve,
    tower: RrTowerRef<'_>,
    target: RrAffinePt,
    m: usize,
    encoding: RrTowerEncoding,
    shifted_to_zero: bool,
    var_names: Vec<String>,
    var_roles: Vec<RrVarRole>,
    c_var_indices: Vec<usize>,
    eqs: Vec<MPoly>,
) -> BuiltRrSystem {
    let eqs_nonempty: Vec<MPoly> = eqs.into_iter().filter(|f| !f.is_zero()).collect();
    let max_gen_deg = eqs_nonempty.iter().map(MPoly::degree).max().unwrap_or(0);
    let total_terms: usize = eqs_nonempty.iter().map(|f| f.terms.len()).sum();
    let n_vars = var_names.len();
    let n_eqs = eqs_nonempty.len();
    BuiltRrSystem {
        p: curve.p,
        curve: *curve,
        target,
        m,
        t: tower.t(),
        tower_kind: tower.kind_name(),
        encoding,
        shifted_to_zero,
        v_set: tower.v().to_vec(),
        n_vars,
        n_eqs,
        max_gen_deg,
        total_terms,
        var_names,
        var_roles,
        c_var_indices,
        eqs: eqs_nonempty,
    }
}

fn build_pruned_exact(
    curve: &RrCurve,
    tower: RrTowerRef<'_>,
    target: RrAffinePt,
    m: usize,
) -> Result<BuiltRrSystem, String> {
    let p = curve.p;
    let t = tower.t();
    let shift_x = target.x % p;

    if (1usize << t) == m {
        let (c_names, c_roles) = make_c_names_and_roles(m);
        let n_c = c_names.len();
        let q_div = build_symbolic_rr_mc(curve, target, m, 0, n_c, true);
        let phi_spx = match tower {
            RrTowerRef::Kummer(kt) => {
                let mut u = vec![0u64; m + 1];
                u[0] = negm(kt.alpha_pow_2t, p);
                u[m] = 1;
                const_upoly_to_spx(&u, shift_x, n_c, p)
            }
            RrTowerRef::Dickson(dt) => {
                let mut u = dickson_2pow_poly(t, p);
                u[0] = subm(u[0], dt.c_top, p);
                const_upoly_to_spx(&u, shift_x, n_c, p)
            }
        };
        let eqs: Vec<MPoly> = (0..m)
            .map(|r| spx_coeff(&phi_spx, r, n_c).sub(&q_div[r], p))
            .collect();
        return Ok(finalize_system(
            curve,
            tower,
            target,
            m,
            RrTowerEncoding::PrunedExact,
            true,
            c_names,
            c_roles,
            (0..n_c).collect(),
            eqs,
        ));
    }

    let l_p = (m.ilog2() as usize).min(t - 1);
    let (l_start, start_is_pruned_boundary) = if (1usize << l_p) == m {
        (l_p, true)
    } else {
        (((m - 1).ilog2() as usize).min(t - 1), false)
    };
    let s_steps = t - l_start;

    let (c_names, c_roles) = make_c_names_and_roles(m);
    let n_c = c_names.len();
    let n_a_blocks = s_steps.saturating_sub(1);
    let n_a = n_a_blocks * m;
    let n_b = s_steps * (m - 1);
    let init_vars = n_c + m + n_a + n_b;

    let mut init_names = c_names;
    let mut init_roles = c_roles;
    let m_base = init_names.len();
    for r in 0..m {
        init_names.push(format!("m{r}"));
        init_roles.push(RrVarRole::DivisorM(r));
    }
    let a_base = init_names.len();
    for blk in 0..n_a_blocks {
        let l_idx = l_start + 1 + blk;
        for r in 0..m {
            init_names.push(format!("a{l_idx}_{r}"));
            init_roles.push(RrVarRole::RemP(l_idx, r));
        }
    }
    let b_base = init_names.len();
    for blk in 0..s_steps {
        let l_idx = l_start + blk;
        for j in 0..(m - 1) {
            init_names.push(format!("b{l_idx}_{j}"));
            init_roles.push(RrVarRole::QuotQ(l_idx, j));
        }
    }

    let q_div = build_symbolic_rr_mc(curve, target, m, 0, init_vars, true);
    let mut eliminated: Vec<Option<MPoly>> = vec![None; init_vars];
    let mut raw_eqs: Vec<MPoly> = Vec::new();

    let mut m_sym: SymPolyX = Vec::with_capacity(m + 1);
    for (r, qr) in q_div[..m].iter().enumerate() {
        if qr.degree() <= 1 {
            eliminated[m_base + r] = Some(qr.clone());
            m_sym.push(qr.clone());
        } else {
            let mr = MPoly::var(init_vars, m_base + r);
            raw_eqs.push(mr.sub(qr, p));
            m_sym.push(mr);
        }
    }
    m_sym.push(MPoly::constant(init_vars, 1, p));

    let build_p_level = |blk_idx: usize| -> SymPolyX {
        if blk_idx == 0 {
            match tower {
                RrTowerRef::Kummer(_) => {
                    let deg0 = 1usize << l_start;
                    let mut u = vec![0u64; deg0 + 1];
                    u[deg0] = 1;
                    let phi = const_upoly_to_spx(&u, shift_x, init_vars, p);
                    if start_is_pruned_boundary {
                        spx_sub(&phi, &m_sym, init_vars, p)
                    } else {
                        phi
                    }
                }
                RrTowerRef::Dickson(_) => {
                    let u = dickson_2pow_poly(l_start, p);
                    let phi = const_upoly_to_spx(&u, shift_x, init_vars, p);
                    if start_is_pruned_boundary {
                        spx_sub(&phi, &m_sym, init_vars, p)
                    } else {
                        phi
                    }
                }
            }
        } else if blk_idx == s_steps {
            let c_top = match tower {
                RrTowerRef::Kummer(kt) => kt.alpha_pow_2t,
                RrTowerRef::Dickson(dt) => dt.c_top,
            };
            vec![MPoly::constant(init_vars, c_top, p)]
        } else {
            let off = a_base + (blk_idx - 1) * m;
            (0..m).map(|r| MPoly::var(init_vars, off + r)).collect()
        }
    };

    for blk in 0..s_steps {
        let p_cur = build_p_level(blk);
        let p_nxt = build_p_level(blk + 1);
        let h_sym = match tower {
            RrTowerRef::Kummer(_) => {
                let sq = spx_mul(&p_cur, &p_cur, init_vars, p);
                spx_sub(&sq, &p_nxt, init_vars, p)
            }
            RrTowerRef::Dickson(_) => {
                let sq = spx_mul(&p_cur, &p_cur, init_vars, p);
                let two_c = vec![MPoly::constant(init_vars, 2 % p, p)];
                spx_sub(&spx_sub(&sq, &two_c, init_vars, p), &p_nxt, init_vars, p)
            }
        };

        let b_off = b_base + blk * (m - 1);
        let mut q_sym: SymPolyX = (0..(m - 1))
            .map(|j| MPoly::var(init_vars, b_off + j))
            .collect();
        let mut elim_mask = vec![false; m - 1];
        for j in (0..(m - 1)).rev() {
            let mut expr = spx_coeff(&h_sym, m + j, init_vars);
            for u in (j + 1)..(m - 1) {
                let m_deg = m + j - u;
                if m_deg < m {
                    let term = q_sym[u].mul(&m_sym[m_deg], p);
                    expr = expr.sub(&term, p);
                }
            }
            if expr.degree() <= 1 {
                q_sym[j] = expr.clone();
                eliminated[b_off + j] = Some(expr);
                elim_mask[j] = true;
            }
        }
        let qm = spx_mul(&q_sym, &m_sym, init_vars, p);
        let diff = spx_sub(&h_sym, &qm, init_vars, p);
        for r in 0..(2 * m - 1) {
            if r >= m && elim_mask[r - m] {
                continue;
            }
            raw_eqs.push(spx_coeff(&diff, r, init_vars));
        }
    }

    let active_old: Vec<usize> = (0..init_vars)
        .filter(|&v| eliminated[v].is_none())
        .collect();
    let final_n = active_old.len();
    let mut remap = vec![0usize; init_vars];
    let mut var_names = Vec::with_capacity(final_n);
    let mut var_roles = Vec::with_capacity(final_n);
    for (new_i, &old_v) in active_old.iter().enumerate() {
        remap[old_v] = new_i;
        var_names.push(init_names[old_v].clone());
        var_roles.push(init_roles[old_v]);
    }
    let c_var_indices: Vec<usize> = (0..n_c).map(|v| remap[v]).collect();
    let eqs: Vec<MPoly> = raw_eqs
        .into_iter()
        .map(|f| f.remap(final_n, &remap))
        .collect();

    Ok(finalize_system(
        curve,
        tower,
        target,
        m,
        RrTowerEncoding::PrunedExact,
        true,
        var_names,
        var_roles,
        c_var_indices,
        eqs,
    ))
}

fn build_radix4_quad(
    curve: &RrCurve,
    tower: RrTowerRef<'_>,
    target: RrAffinePt,
    m: usize,
) -> Result<BuiltRrSystem, String> {
    let p = curve.p;
    let t = tower.t();
    let c_top = match tower {
        RrTowerRef::Kummer(kt) => kt.alpha_pow_2t,
        RrTowerRef::Dickson(dt) => dt.c_top,
    };
    let is_dickson = matches!(tower, RrTowerRef::Dickson(_));
    let checkpoints: Vec<usize> = if t <= 4 { vec![t] } else { (4..=t).collect() };

    let max_vars = 128usize;
    let (c_names, c_roles) = make_c_names_and_roles(m);
    let n_c = c_names.len();
    let mut alloc_names = c_names;
    let mut alloc_roles = c_roles;
    let m_base = alloc_names.len();
    for r in 0..m {
        alloc_names.push(format!("m{r}"));
        alloc_roles.push(RrVarRole::DivisorM(r));
    }

    let q_div = build_symbolic_rr_mc(curve, target, m, 0, max_vars, false);
    let mut raw_eqs: Vec<MPoly> = Vec::new();
    for (r, qr) in q_div[..m].iter().enumerate() {
        raw_eqs.push(MPoly::var(max_vars, m_base + r).sub(qr, p));
    }
    let m_vars: Vec<MPoly> = (0..m).map(|r| MPoly::var(max_vars, m_base + r)).collect();

    let mut prev_level = 0usize;
    let mut prev_poly: Option<SymPolyX> = None;

    for &cp_j in &checkpoints {
        let sq: SymPolyX = if let Some(ref pv) = prev_poly {
            assert_eq!(cp_j, prev_level + 1);
            let mut s = spx_mul(pv, pv, max_vars, p);
            if is_dickson {
                let two_c = vec![MPoly::constant(max_vars, 2 % p, p)];
                s = spx_sub(&s, &two_c, max_vars, p);
            }
            s
        } else {
            let deg_d = 1usize << cp_j;
            if is_dickson {
                let u = dickson_2pow_poly(cp_j, p);
                const_upoly_to_spx(&u, 0, max_vars, p)
            } else {
                let mut u = vec![0u64; deg_d + 1];
                u[deg_d] = 1;
                const_upoly_to_spx(&u, 0, max_vars, p)
            }
        };

        if (1usize << cp_j) == m && prev_poly.is_none() {
            let mut rem_lin: SymPolyX = (0..m)
                .map(|i| spx_coeff(&sq, i, max_vars).sub(&m_vars[i], p))
                .collect();
            if cp_j == t {
                for (i, ri) in rem_lin.iter().enumerate() {
                    let rhs = if i == 0 {
                        MPoly::constant(max_vars, c_top, p)
                    } else {
                        MPoly::zero(max_vars)
                    };
                    raw_eqs.push(ri.sub(&rhs, p));
                }
            } else {
                spx_trim(&mut rem_lin);
                prev_poly = Some(rem_lin);
                prev_level = cp_j;
            }
            continue;
        }

        let deg_sq = sq.len().saturating_sub(1);
        let mut coeffs: Vec<MPoly> = (0..=deg_sq.max(m - 1))
            .map(|i| spx_coeff(&sq, i, max_vars))
            .collect();
        if deg_sq >= m {
            for (s_idx, deg_d) in (m..=deg_sq).rev().enumerate() {
                let top_c = coeffs.pop().unwrap();
                let mult = if top_c.degree() <= 1 {
                    top_c
                } else {
                    let h_idx = alloc_names.len();
                    assert!(
                        h_idx < max_vars,
                        "exceeded max_vars={max_vars} in Radix4Quad"
                    );
                    alloc_names.push(format!("h{cp_j}_{s_idx}"));
                    alloc_roles.push(RrVarRole::CarryH(cp_j, deg_d));
                    let hv = MPoly::var(max_vars, h_idx);
                    raw_eqs.push(hv.sub(&top_c, p));
                    hv
                };
                let shift = deg_d - m;
                for i in 0..m {
                    let prod = mult.mul(&m_vars[i], p);
                    coeffs[shift + i] = coeffs[shift + i].sub(&prod, p);
                }
            }
        }

        if cp_j == t {
            for (i, ci) in coeffs[..m].iter().enumerate() {
                let rhs = if i == 0 {
                    MPoly::constant(max_vars, c_top, p)
                } else {
                    MPoly::zero(max_vars)
                };
                raw_eqs.push(ci.sub(&rhs, p));
            }
        } else {
            let mut rj_poly = Vec::with_capacity(m);
            for (i, ci) in coeffs[..m].iter().enumerate() {
                let r_idx = alloc_names.len();
                assert!(r_idx < max_vars, "exceeded max_vars={max_vars} in R_j");
                alloc_names.push(format!("r{cp_j}_{i}"));
                alloc_roles.push(RrVarRole::RemP(cp_j, i));
                let rv = MPoly::var(max_vars, r_idx);
                raw_eqs.push(rv.sub(ci, p));
                rj_poly.push(rv);
            }
            prev_poly = Some(rj_poly);
            prev_level = cp_j;
        }
    }

    let used_n = alloc_names.len();
    let mut h_idxs = Vec::new();
    let mut r_idxs = Vec::new();
    for (idx, role) in alloc_roles.iter().enumerate().take(used_n).skip(n_c + m) {
        match role {
            RrVarRole::CarryH(_, _) => h_idxs.push(idx),
            _ => r_idxs.push(idx),
        }
    }
    let mut ordered_old = Vec::with_capacity(used_n);
    ordered_old.extend(h_idxs);
    ordered_old.extend(r_idxs);
    ordered_old.extend(n_c..(n_c + m));
    ordered_old.extend(0..n_c);

    let mut remap = vec![0usize; max_vars];
    let mut var_names = Vec::with_capacity(used_n);
    let mut var_roles = Vec::with_capacity(used_n);
    for (new_i, &old_v) in ordered_old.iter().enumerate() {
        remap[old_v] = new_i;
        var_names.push(alloc_names[old_v].clone());
        var_roles.push(alloc_roles[old_v]);
    }
    let c_var_indices: Vec<usize> = (0..n_c).map(|v| remap[v]).collect();
    let eqs: Vec<MPoly> = raw_eqs
        .into_iter()
        .map(|f| f.remap(used_n, &remap))
        .collect();

    Ok(finalize_system(
        curve,
        tower,
        target,
        m,
        RrTowerEncoding::Radix4Quad,
        false,
        var_names,
        var_roles,
        c_var_indices,
        eqs,
    ))
}

fn build_laurent_mitm(
    curve: &RrCurve,
    tower: RrTowerRef<'_>,
    target: RrAffinePt,
    m: usize,
) -> Result<BuiltRrSystem, String> {
    let RrTowerRef::Kummer(kt) = tower else {
        return Err("RR_Laurent_MitM applies to multiplicative Kummer towers".into());
    };
    let p = curve.p;
    let t = kt.t;
    let alpha_2t = kt.alpha_pow_2t;

    let max_vars = 128usize;
    let (c_names, c_roles) = make_c_names_and_roles(m);
    let n_c = c_names.len();
    let mut alloc_names = c_names;
    let mut alloc_roles = c_roles;
    let m_base = alloc_names.len();
    for r in 0..m {
        alloc_names.push(format!("m{r}"));
        alloc_roles.push(RrVarRole::DivisorM(r));
    }

    let q_div = build_symbolic_rr_mc(curve, target, m, 0, max_vars, false);
    let mut raw_eqs: Vec<MPoly> = Vec::new();
    for (r, qr) in q_div[..m].iter().enumerate() {
        raw_eqs.push(MPoly::var(max_vars, m_base + r).sub(qr, p));
    }
    let m_low: SymPolyX = (0..m).map(|r| MPoly::var(max_vars, m_base + r)).collect();
    let mut m_sym = m_low.clone();
    m_sym.push(MPoly::constant(max_vars, 1, p));

    let alloc_poly = |prefix: &str,
                      d_eff: usize,
                      names: &mut Vec<String>,
                      roles: &mut Vec<RrVarRole>|
     -> SymPolyX {
        let mut v = Vec::with_capacity(m);
        for r in 0..m {
            let idx = names.len();
            assert!(
                idx < max_vars,
                "exceeded max_vars={max_vars} in LaurentMitM"
            );
            names.push(format!("{prefix}_{r}"));
            roles.push(RrVarRole::BiRem { d_eff, r });
            v.push(MPoly::var(max_vars, idx));
        }
        v
    };

    let emit_mod_mc = |dividend: &SymPolyX,
                       q_prefix: &str,
                       d_div: usize,
                       names: &mut Vec<String>,
                       roles: &mut Vec<RrVarRole>,
                       eqs: &mut Vec<MPoly>| {
        if dividend.len() <= m {
            for r in 0..m {
                eqs.push(spx_coeff(dividend, r, max_vars));
            }
            return;
        }
        let deg_h = dividend.len() - 1;
        let q_len = deg_h - m + 1;
        let mut q_sym = vec![MPoly::zero(max_vars); q_len];
        let mut elim_mask = vec![false; q_len];
        for j in (0..q_len).rev() {
            let mut expr = spx_coeff(dividend, m + j, max_vars);
            for (u, qu) in q_sym.iter().enumerate().take(q_len).skip(j + 1) {
                let m_deg = m + j - u;
                if m_deg < m {
                    let term = qu.mul(&m_sym[m_deg], p);
                    expr = expr.sub(&term, p);
                }
            }
            if expr.degree() <= 1 {
                q_sym[j] = expr;
                elim_mask[j] = true;
            } else {
                let q_idx = names.len();
                assert!(
                    q_idx < max_vars,
                    "exceeded max_vars={max_vars} in LaurentMitM Q"
                );
                names.push(format!("{q_prefix}_{j}"));
                roles.push(RrVarRole::BiCarry {
                    pole_top: 2 * d_div,
                    deg_d: m + j,
                    exp_w: d_div as u32,
                });
                q_sym[j] = MPoly::var(max_vars, q_idx);
            }
        }
        let qm = spx_mul(&q_sym, &m_sym, max_vars, p);
        let diff = spx_sub(dividend, &qm, max_vars, p);
        for r in 0..=deg_h {
            if r >= m && elim_mask[r - m] {
                continue;
            }
            eqs.push(spx_coeff(&diff, r, max_vars));
        }
    };

    let x_pow = |d: usize| -> SymPolyX {
        if d == m {
            m_low
                .iter()
                .map(|f| MPoly::zero(max_vars).sub(f, p))
                .collect()
        } else {
            let mut u = vec![MPoly::zero(max_vars); d + 1];
            u[d] = MPoly::constant(max_vars, 1, p);
            u
        }
    };
    let one_spx = vec![MPoly::constant(max_vars, 1, p)];

    match t {
        2 => {
            if m >= 3 {
                let mut h = x_pow(4);
                h = spx_sub(&h, &[MPoly::constant(max_vars, alpha_2t, p)], max_vars, p);
                emit_mod_mc(
                    &h,
                    "q0",
                    4,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
            } else {
                let w1 = alloc_poly("w1", 1, &mut alloc_names, &mut alloc_roles);
                let h1 = spx_sub(&spx_mul(&w1, &x_pow(1), max_vars, p), &one_spx, max_vars, p);
                emit_mod_mc(
                    &h1,
                    "q1",
                    2,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                let h2 = spx_sub(
                    &spx_scale_fp(&spx_mul(&w1, &w1, max_vars, p), alpha_2t, p),
                    &x_pow(2),
                    max_vars,
                    p,
                );
                emit_mod_mc(
                    &h2,
                    "q2",
                    2,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
            }
        }
        3 => {
            if m >= 4 {
                let w1 = alloc_poly("w1", 3, &mut alloc_names, &mut alloc_roles);
                let h1 = spx_sub(&spx_mul(&w1, &x_pow(1), max_vars, p), &one_spx, max_vars, p);
                emit_mod_mc(
                    &h1,
                    "q1",
                    4,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                let h2 = spx_sub(
                    &spx_scale_fp(&spx_mul(&w1, &w1, max_vars, p), alpha_2t, p),
                    &x_pow(6),
                    max_vars,
                    p,
                );
                emit_mod_mc(
                    &h2,
                    "q2",
                    6,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
            } else {
                let w2 = alloc_poly("w2", 2, &mut alloc_names, &mut alloc_roles);
                let h1 = spx_sub(&spx_mul(&w2, &x_pow(2), max_vars, p), &one_spx, max_vars, p);
                emit_mod_mc(
                    &h1,
                    "q1",
                    4,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                let x4_expr = if m == 2 {
                    spx_mul(&m_low, &m_low, max_vars, p)
                } else {
                    x_pow(4)
                };
                let h2 = spx_sub(
                    &spx_scale_fp(&spx_mul(&w2, &w2, max_vars, p), alpha_2t, p),
                    &x4_expr,
                    max_vars,
                    p,
                );
                emit_mod_mc(
                    &h2,
                    "q2",
                    4,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
            }
        }
        4 => {
            let w4 = if m >= 4 {
                let w4 = alloc_poly("w4", 4, &mut alloc_names, &mut alloc_roles);
                let h1 = spx_sub(&spx_mul(&w4, &x_pow(4), max_vars, p), &one_spx, max_vars, p);
                emit_mod_mc(
                    &h1,
                    "q1",
                    8,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                w4
            } else {
                let w2 = alloc_poly("w2", 2, &mut alloc_names, &mut alloc_roles);
                let h1 = spx_sub(&spx_mul(&w2, &x_pow(2), max_vars, p), &one_spx, max_vars, p);
                emit_mod_mc(
                    &h1,
                    "q1",
                    4,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                let w4 = alloc_poly("w4", 4, &mut alloc_names, &mut alloc_roles);
                let hw = spx_sub(&spx_mul(&w2, &w2, max_vars, p), &w4, max_vars, p);
                emit_mod_mc(
                    &hw,
                    "qw2",
                    4,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                w4
            };
            let x8_sq = if m >= 5 {
                x_pow(8)
            } else if m == 4 {
                spx_mul(&m_low, &m_low, max_vars, p)
            } else {
                let p4 = alloc_poly("p4", 4, &mut alloc_names, &mut alloc_roles);
                let x4_in = if m == 2 {
                    spx_mul(&m_low, &m_low, max_vars, p)
                } else {
                    x_pow(4)
                };
                let hp = spx_sub(&x4_in, &p4, max_vars, p);
                emit_mod_mc(
                    &hp,
                    "qp4",
                    4,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                spx_mul(&p4, &p4, max_vars, p)
            };
            let h_mid = spx_sub(
                &spx_scale_fp(&spx_mul(&w4, &w4, max_vars, p), alpha_2t, p),
                &x8_sq,
                max_vars,
                p,
            );
            emit_mod_mc(
                &h_mid,
                "qmid",
                8,
                &mut alloc_names,
                &mut alloc_roles,
                &mut raw_eqs,
            );
        }
        t_hi if t_hi >= 5 => {
            let mut w_cur = if m >= 4 {
                let w4 = alloc_poly("w4", 4, &mut alloc_names, &mut alloc_roles);
                let h1 = spx_sub(&spx_mul(&w4, &x_pow(4), max_vars, p), &one_spx, max_vars, p);
                emit_mod_mc(
                    &h1,
                    "qw0",
                    8,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                w4
            } else {
                let w2 = alloc_poly("w2", 2, &mut alloc_names, &mut alloc_roles);
                let h1 = spx_sub(&spx_mul(&w2, &x_pow(2), max_vars, p), &one_spx, max_vars, p);
                emit_mod_mc(
                    &h1,
                    "qw0",
                    4,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                let w4 = alloc_poly("w4", 4, &mut alloc_names, &mut alloc_roles);
                let hw = spx_sub(&spx_mul(&w2, &w2, max_vars, p), &w4, max_vars, p);
                emit_mod_mc(
                    &hw,
                    "qw1",
                    4,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                w4
            };
            for lvl in 3..=(t_hi - 2) {
                let d = 1usize << lvl;
                let w_nxt = alloc_poly(&format!("w{d}"), d, &mut alloc_names, &mut alloc_roles);
                let hw = spx_sub(&spx_mul(&w_cur, &w_cur, max_vars, p), &w_nxt, max_vars, p);
                emit_mod_mc(
                    &hw,
                    &format!("qw{}", lvl - 1),
                    d,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                w_cur = w_nxt;
            }

            let mut p_cur = if m >= 5 {
                let p8 = alloc_poly("p8", 8, &mut alloc_names, &mut alloc_roles);
                let hp8 = spx_sub(&x_pow(8), &p8, max_vars, p);
                emit_mod_mc(
                    &hp8,
                    "qp2",
                    8,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                p8
            } else if m == 4 {
                let p8 = alloc_poly("p8", 8, &mut alloc_names, &mut alloc_roles);
                let hp8 = spx_sub(&spx_mul(&m_low, &m_low, max_vars, p), &p8, max_vars, p);
                emit_mod_mc(
                    &hp8,
                    "qp2",
                    8,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                p8
            } else {
                let p4 = alloc_poly("p4", 4, &mut alloc_names, &mut alloc_roles);
                let x4_in = if m == 2 {
                    spx_mul(&m_low, &m_low, max_vars, p)
                } else {
                    x_pow(4)
                };
                let hp4 = spx_sub(&x4_in, &p4, max_vars, p);
                emit_mod_mc(
                    &hp4,
                    "qp1",
                    4,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                let p8 = alloc_poly("p8", 8, &mut alloc_names, &mut alloc_roles);
                let hp8 = spx_sub(&spx_mul(&p4, &p4, max_vars, p), &p8, max_vars, p);
                emit_mod_mc(
                    &hp8,
                    "qp2",
                    8,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                p8
            };
            for lvl in 4..=(t_hi - 2) {
                let d = 1usize << lvl;
                let p_nxt = alloc_poly(&format!("p{d}"), d, &mut alloc_names, &mut alloc_roles);
                let hp = spx_sub(&spx_mul(&p_cur, &p_cur, max_vars, p), &p_nxt, max_vars, p);
                emit_mod_mc(
                    &hp,
                    &format!("qp{}", lvl - 1),
                    d,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                p_cur = p_nxt;
            }

            let h_mid = spx_sub(
                &spx_scale_fp(&spx_mul(&w_cur, &w_cur, max_vars, p), alpha_2t, p),
                &spx_mul(&p_cur, &p_cur, max_vars, p),
                max_vars,
                p,
            );
            emit_mod_mc(
                &h_mid,
                "qmid",
                1usize << (t_hi - 1),
                &mut alloc_names,
                &mut alloc_roles,
                &mut raw_eqs,
            );
        }
        _ => return Err(format!("unsupported t={t} in LaurentMitM")),
    }

    let used_n = alloc_names.len();
    let mut q_idxs = Vec::new();
    let mut r_idxs = Vec::new();
    for (idx, role) in alloc_roles.iter().enumerate().take(used_n).skip(n_c + m) {
        match role {
            RrVarRole::QuotQ(_, _) | RrVarRole::BiCarry { .. } => q_idxs.push(idx),
            _ => r_idxs.push(idx),
        }
    }
    let mut ordered_old = Vec::with_capacity(used_n);
    ordered_old.extend(q_idxs);
    ordered_old.extend(r_idxs);
    ordered_old.extend(n_c..(n_c + m));
    ordered_old.extend(0..n_c);

    let mut remap = vec![0usize; max_vars];
    let mut var_names = Vec::with_capacity(used_n);
    let mut var_roles = Vec::with_capacity(used_n);
    for (new_i, &old_v) in ordered_old.iter().enumerate() {
        remap[old_v] = new_i;
        var_names.push(alloc_names[old_v].clone());
        var_roles.push(alloc_roles[old_v]);
    }
    let c_var_indices: Vec<usize> = (0..n_c).map(|v| remap[v]).collect();
    let eqs: Vec<MPoly> = raw_eqs
        .into_iter()
        .map(|f| f.remap(used_n, &remap))
        .collect();

    Ok(finalize_system(
        curve,
        tower,
        target,
        m,
        RrTowerEncoding::LaurentMitM,
        false,
        var_names,
        var_roles,
        c_var_indices,
        eqs,
    ))
}

#[allow(clippy::too_many_arguments)]
fn horner_reduce_bi(
    sq: &SymPolyX,
    pole_top: usize,
    exp_w: u32,
    prefix: &str,
    m: usize,
    max_vars: usize,
    p: u64,
    m_vars: &[MPoly],
    names: &mut Vec<String>,
    roles: &mut Vec<RrVarRole>,
    eqs: &mut Vec<MPoly>,
) -> SymPolyX {
    let deg_sq = sq.len().saturating_sub(1);
    let mut coeffs: Vec<MPoly> = (0..=deg_sq.max(m - 1))
        .map(|i| spx_coeff(sq, i, max_vars))
        .collect();
    if deg_sq >= m {
        for (s_idx, deg_d) in (m..=deg_sq).rev().enumerate() {
            let top_c = coeffs.pop().unwrap();
            let mult = if top_c.degree() <= 1 {
                top_c
            } else {
                let h_idx = names.len();
                assert!(
                    h_idx < max_vars,
                    "exceeded max_vars={max_vars} in horner_reduce_bi"
                );
                names.push(format!("{prefix}_{s_idx}"));
                roles.push(RrVarRole::BiCarry {
                    pole_top,
                    deg_d,
                    exp_w,
                });
                let hv = MPoly::var(max_vars, h_idx);
                eqs.push(hv.sub(&top_c, p));
                hv
            };
            let shift = deg_d - m;
            for i in 0..m {
                let prod = mult.mul(&m_vars[i], p);
                coeffs[shift + i] = coeffs[shift + i].sub(&prod, p);
            }
        }
    }
    coeffs.truncate(m);
    coeffs
}

#[allow(clippy::too_many_arguments)]
fn materialize_rem_bi(
    rem_quad: &[MPoly],
    d_eff: usize,
    prefix: &str,
    m: usize,
    max_vars: usize,
    p: u64,
    names: &mut Vec<String>,
    roles: &mut Vec<RrVarRole>,
    eqs: &mut Vec<MPoly>,
) -> SymPolyX {
    let mut out = Vec::with_capacity(m);
    for (r, rq) in rem_quad[..m].iter().enumerate() {
        if rq.degree() <= 1 {
            out.push(rq.clone());
        } else {
            let idx = names.len();
            assert!(
                idx < max_vars,
                "exceeded max_vars={max_vars} in materialize_rem_bi"
            );
            names.push(format!("{prefix}_{r}"));
            roles.push(RrVarRole::BiRem { d_eff, r });
            let rv = MPoly::var(max_vars, idx);
            eqs.push(rv.sub(rq, p));
            out.push(rv);
        }
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn build_recip_base_bi(
    d0: usize,
    d_eff: usize,
    need_linear_rem: bool,
    prefix: &str,
    m: usize,
    max_vars: usize,
    p: u64,
    m_sym: &[MPoly],
    names: &mut Vec<String>,
    roles: &mut Vec<RrVarRole>,
    eqs: &mut Vec<MPoly>,
) -> SymPolyX {
    let mut e_poly = Vec::with_capacity(d0);
    for k in 1..=d0 {
        let idx = names.len();
        assert!(
            idx < max_vars,
            "exceeded max_vars={max_vars} in build_recip_base_bi"
        );
        names.push(format!("{prefix}_eta{k}"));
        roles.push(RrVarRole::BiCarry {
            pole_top: 2 * (d_eff + d0),
            deg_d: m + k - 1,
            exp_w: d_eff as u32,
        });
        e_poly.push(MPoly::var(max_vars, idx));
    }
    let one_spx = vec![MPoly::constant(max_vars, 1, p)];
    let em = spx_mul(&e_poly, m_sym, max_vars, p);
    let numer = spx_sub(&one_spx, &em, max_vars, p);
    for j in 0..d0 {
        eqs.push(spx_coeff(&numer, j, max_vars));
    }
    let w_quad: Vec<MPoly> = (0..m)
        .map(|r| spx_coeff(&numer, d0 + r, max_vars))
        .collect();
    if need_linear_rem {
        materialize_rem_bi(&w_quad, d_eff, prefix, m, max_vars, p, names, roles, eqs)
    } else {
        w_quad
    }
}

fn build_laurent_radix4_mitm(
    curve: &RrCurve,
    tower: RrTowerRef<'_>,
    target: RrAffinePt,
    m: usize,
) -> Result<BuiltRrSystem, String> {
    let RrTowerRef::Kummer(kt) = tower else {
        return Err("RR_Laurent_Radix4_MitM applies to Kummer towers".into());
    };
    let p = curve.p;
    let t = kt.t;
    let alpha_2t = kt.alpha_pow_2t;
    let max_vars = 128usize;

    let (c_names, c_roles) = make_c_names_and_roles(m);
    let n_c = c_names.len();
    let mut alloc_names = c_names;
    let mut alloc_roles = c_roles;
    let m_base = alloc_names.len();
    for r in 0..m {
        alloc_names.push(format!("m{r}"));
        alloc_roles.push(RrVarRole::DivisorM(r));
    }

    let q_div = build_symbolic_rr_mc(curve, target, m, 0, max_vars, false);
    let mut raw_eqs: Vec<MPoly> = Vec::new();
    for (r, qr) in q_div[..m].iter().enumerate() {
        raw_eqs.push(MPoly::var(max_vars, m_base + r).sub(qr, p));
    }
    let m_vars: Vec<MPoly> = (0..m).map(|r| MPoly::var(max_vars, m_base + r)).collect();
    let mut m_sym = m_vars.clone();
    m_sym.push(MPoly::constant(max_vars, 1, p));

    let const_x_pow = |d: usize| -> SymPolyX {
        let mut u = vec![MPoly::zero(max_vars); d + 1];
        u[d] = MPoly::constant(max_vars, 1, p);
        u
    };

    match t {
        2 => {
            if m >= 3 {
                let mut h = const_x_pow(4);
                h[0] = MPoly::constant(max_vars, negm(alpha_2t, p), p);
                let rem = horner_reduce_bi(
                    &h,
                    8,
                    4,
                    "hf2",
                    m,
                    max_vars,
                    p,
                    &m_vars,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                raw_eqs.extend_from_slice(&rem[..m]);
            } else {
                let r_fwd = horner_reduce_bi(
                    &const_x_pow(2),
                    4,
                    2,
                    "hf1",
                    m,
                    max_vars,
                    p,
                    &m_vars,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                let w2 = build_recip_base_bi(
                    2,
                    2,
                    false,
                    "w2",
                    m,
                    max_vars,
                    p,
                    &m_sym,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                for r in 0..m {
                    raw_eqs.push(r_fwd[r].sub(&w2[r].scale(alpha_2t, p), p));
                }
            }
        }
        3 => {
            if m >= 4 {
                let w1 = build_recip_base_bi(
                    1,
                    3,
                    true,
                    "w1",
                    m,
                    max_vars,
                    p,
                    &m_sym,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                let r_fwd = horner_reduce_bi(
                    &const_x_pow(6),
                    12,
                    6,
                    "hf6",
                    m,
                    max_vars,
                    p,
                    &m_vars,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                let w1_sq = spx_scale_fp(&spx_mul(&w1, &w1, max_vars, p), alpha_2t, p);
                let diff = spx_sub(&w1_sq, &r_fwd, max_vars, p);
                let rem = horner_reduce_bi(
                    &diff,
                    12,
                    6,
                    "hmid",
                    m,
                    max_vars,
                    p,
                    &m_vars,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                raw_eqs.extend_from_slice(&rem[..m]);
            } else {
                let w2 = build_recip_base_bi(
                    2,
                    2,
                    true,
                    "w2",
                    m,
                    max_vars,
                    p,
                    &m_sym,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                let r_fwd = horner_reduce_bi(
                    &const_x_pow(4),
                    8,
                    4,
                    "hf4",
                    m,
                    max_vars,
                    p,
                    &m_vars,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                let w2_sq = spx_scale_fp(&spx_mul(&w2, &w2, max_vars, p), alpha_2t, p);
                let diff = spx_sub(&w2_sq, &r_fwd, max_vars, p);
                let rem = horner_reduce_bi(
                    &diff,
                    8,
                    4,
                    "hmid",
                    m,
                    max_vars,
                    p,
                    &m_vars,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                raw_eqs.extend_from_slice(&rem[..m]);
            }
        }
        4 => {
            let r_fwd = horner_reduce_bi(
                &const_x_pow(8),
                16,
                8,
                "hf8",
                m,
                max_vars,
                p,
                &m_vars,
                &mut alloc_names,
                &mut alloc_roles,
                &mut raw_eqs,
            );
            if m == 2 {
                let w4 = build_recip_base_bi(
                    4,
                    4,
                    true,
                    "w4",
                    m,
                    max_vars,
                    p,
                    &m_sym,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                let w4_sq = spx_scale_fp(&spx_mul(&w4, &w4, max_vars, p), alpha_2t, p);
                let diff = spx_sub(&w4_sq, &r_fwd, max_vars, p);
                let rem = horner_reduce_bi(
                    &diff,
                    16,
                    8,
                    "hmid",
                    m,
                    max_vars,
                    p,
                    &m_vars,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                raw_eqs.extend_from_slice(&rem[..m]);
            } else {
                let w8 = build_recip_base_bi(
                    8,
                    8,
                    false,
                    "w8",
                    m,
                    max_vars,
                    p,
                    &m_sym,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                for r in 0..m {
                    raw_eqs.push(r_fwd[r].sub(&w8[r].scale(alpha_2t, p), p));
                }
            }
        }
        5 => {
            let f_mid = if m == 2 {
                let r8 = horner_reduce_bi(
                    &const_x_pow(8),
                    16,
                    8,
                    "hf8",
                    m,
                    max_vars,
                    p,
                    &m_vars,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                let p8 = materialize_rem_bi(
                    &r8,
                    8,
                    "p8",
                    m,
                    max_vars,
                    p,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                spx_mul(&p8, &p8, max_vars, p)
            } else {
                horner_reduce_bi(
                    &const_x_pow(16),
                    32,
                    16,
                    "hf16",
                    m,
                    max_vars,
                    p,
                    &m_vars,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                )
            };
            let w8 = if m == 2 {
                let w4 = build_recip_base_bi(
                    4,
                    4,
                    true,
                    "w4",
                    m,
                    max_vars,
                    p,
                    &m_sym,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                let w4_sq = spx_mul(&w4, &w4, max_vars, p);
                let rw8 = horner_reduce_bi(
                    &w4_sq,
                    16,
                    8,
                    "hw8",
                    m,
                    max_vars,
                    p,
                    &m_vars,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                materialize_rem_bi(
                    &rw8,
                    8,
                    "w8",
                    m,
                    max_vars,
                    p,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                )
            } else {
                build_recip_base_bi(
                    8,
                    8,
                    true,
                    "w8",
                    m,
                    max_vars,
                    p,
                    &m_sym,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                )
            };
            let w_mid = spx_scale_fp(&spx_mul(&w8, &w8, max_vars, p), alpha_2t, p);
            let diff = spx_sub(&w_mid, &f_mid, max_vars, p);
            let rem = horner_reduce_bi(
                &diff,
                32,
                16,
                "hmid",
                m,
                max_vars,
                p,
                &m_vars,
                &mut alloc_names,
                &mut alloc_roles,
                &mut raw_eqs,
            );
            raw_eqs.extend_from_slice(&rem[..m]);
        }
        t_hi if t_hi >= 6 => {
            let w_start_lvl = if m == 2 {
                2usize
            } else if m <= 4 {
                3usize
            } else {
                4usize
            };
            let d_w0 = 1usize << w_start_lvl;
            let mut w_cur = build_recip_base_bi(
                d_w0,
                d_w0,
                true,
                &format!("w{d_w0}"),
                m,
                max_vars,
                p,
                &m_sym,
                &mut alloc_names,
                &mut alloc_roles,
                &mut raw_eqs,
            );
            for lvl in (w_start_lvl + 1)..=(t_hi - 2) {
                let d = 1usize << lvl;
                let sq = spx_mul(&w_cur, &w_cur, max_vars, p);
                let rw = horner_reduce_bi(
                    &sq,
                    2 * d,
                    d as u32,
                    &format!("hw{d}"),
                    m,
                    max_vars,
                    p,
                    &m_vars,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                w_cur = materialize_rem_bi(
                    &rw,
                    d,
                    &format!("w{d}"),
                    m,
                    max_vars,
                    p,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
            }

            let p_start_lvl = if m == 2 { 3usize } else { 4usize };
            let d_p0 = 1usize << p_start_lvl;
            let r_p0 = horner_reduce_bi(
                &const_x_pow(d_p0),
                2 * d_p0,
                d_p0 as u32,
                &format!("hf{d_p0}"),
                m,
                max_vars,
                p,
                &m_vars,
                &mut alloc_names,
                &mut alloc_roles,
                &mut raw_eqs,
            );
            let mut p_cur = materialize_rem_bi(
                &r_p0,
                d_p0,
                &format!("p{d_p0}"),
                m,
                max_vars,
                p,
                &mut alloc_names,
                &mut alloc_roles,
                &mut raw_eqs,
            );
            for lvl in (p_start_lvl + 1)..=(t_hi - 2) {
                let d = 1usize << lvl;
                let sq = spx_mul(&p_cur, &p_cur, max_vars, p);
                let rp = horner_reduce_bi(
                    &sq,
                    2 * d,
                    d as u32,
                    &format!("hp{d}"),
                    m,
                    max_vars,
                    p,
                    &m_vars,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
                p_cur = materialize_rem_bi(
                    &rp,
                    d,
                    &format!("p{d}"),
                    m,
                    max_vars,
                    p,
                    &mut alloc_names,
                    &mut alloc_roles,
                    &mut raw_eqs,
                );
            }

            let d_mid = 1usize << (t_hi - 1);
            let diff = spx_sub(
                &spx_scale_fp(&spx_mul(&w_cur, &w_cur, max_vars, p), alpha_2t, p),
                &spx_mul(&p_cur, &p_cur, max_vars, p),
                max_vars,
                p,
            );
            let rem = horner_reduce_bi(
                &diff,
                2 * d_mid,
                d_mid as u32,
                "hmid",
                m,
                max_vars,
                p,
                &m_vars,
                &mut alloc_names,
                &mut alloc_roles,
                &mut raw_eqs,
            );
            raw_eqs.extend_from_slice(&rem[..m]);
        }
        _ => return Err(format!("unsupported t={t} in LaurentRadix4MitM")),
    }

    let used_n = alloc_names.len();
    let mut h_idxs = Vec::new();
    let mut r_idxs: Vec<(usize, usize, usize)> = Vec::new();
    for (idx, role) in alloc_roles.iter().enumerate().take(used_n).skip(n_c + m) {
        match *role {
            RrVarRole::BiCarry { .. } | RrVarRole::CarryH(_, _) | RrVarRole::QuotQ(_, _) => {
                h_idxs.push(idx);
            }
            RrVarRole::BiRem { d_eff, r } => {
                r_idxs.push((d_eff, r, idx));
            }
            _ => {
                r_idxs.push((0, 0, idx));
            }
        }
    }
    r_idxs.sort_by(|a, b| {
        b.0.cmp(&a.0)
            .then_with(|| a.1.cmp(&b.1))
            .then_with(|| a.2.cmp(&b.2))
    });

    let mut ordered_old = Vec::with_capacity(used_n);
    ordered_old.extend(h_idxs);
    ordered_old.extend(r_idxs.into_iter().map(|x| x.2));
    ordered_old.extend(n_c..(n_c + m));
    ordered_old.extend(0..n_c);

    let mut remap = vec![0usize; max_vars];
    let mut var_names = Vec::with_capacity(used_n);
    let mut var_roles = Vec::with_capacity(used_n);
    for (new_i, &old_v) in ordered_old.iter().enumerate() {
        remap[old_v] = new_i;
        var_names.push(alloc_names[old_v].clone());
        var_roles.push(alloc_roles[old_v]);
    }
    let c_var_indices: Vec<usize> = (0..n_c).map(|v| remap[v]).collect();
    let eqs: Vec<MPoly> = raw_eqs
        .into_iter()
        .map(|f| f.remap(used_n, &remap))
        .collect();

    Ok(finalize_system(
        curve,
        tower,
        target,
        m,
        RrTowerEncoding::LaurentRadix4MitM,
        false,
        var_names,
        var_roles,
        c_var_indices,
        eqs,
    ))
}

fn build_cayley_veluized(
    curve: &RrCurve,
    tower: RrTowerRef<'_>,
    target: RrAffinePt,
    m: usize,
) -> Result<BuiltRrSystem, String> {
    let p = curve.p;
    let t = tower.t();
    let max_vars = 96usize;

    let (c_names, c_roles) = make_c_names_and_roles(m);
    let n_c = c_names.len();
    let mut alloc_names = c_names;
    let mut alloc_roles = c_roles;
    let m_base = alloc_names.len();
    for r in 0..m {
        alloc_names.push(format!("m{r}"));
        alloc_roles.push(RrVarRole::DivisorM(r));
    }

    let q_div = build_symbolic_rr_mc(curve, target, m, 0, max_vars, false);
    let mut raw_eqs: Vec<MPoly> = Vec::new();
    for (r, qr) in q_div[..m].iter().enumerate() {
        raw_eqs.push(MPoly::var(max_vars, m_base + r).sub(qr, p));
    }
    let mut m_sym: SymPolyX = (0..m).map(|r| MPoly::var(max_vars, m_base + r)).collect();
    m_sym.push(MPoly::constant(max_vars, 1, p));

    let mut z_polys: Vec<SymPolyX> = Vec::new();
    for l in 1..t {
        let mut zp = Vec::with_capacity(m);
        for r in 0..m {
            let idx = alloc_names.len();
            alloc_names.push(format!("z{l}_{r}"));
            alloc_roles.push(RrVarRole::RemP(l, r));
            zp.push(MPoly::var(max_vars, idx));
        }
        z_polys.push(zp);
    }

    let z_top_val = match tower {
        RrTowerRef::Kummer(kt) => {
            let beta0 = if kt.alpha_pow_2t != 1 { 1u64 } else { 2u64 };
            let beta_2t = powm(beta0, 1u64 << t, p);
            assert_ne!(kt.alpha_pow_2t, beta_2t);
            mulm(
                addm(kt.alpha_pow_2t, beta_2t, p),
                invm(subm(kt.alpha_pow_2t, beta_2t, p), p),
                p,
            )
        }
        RrTowerRef::Dickson(dt) => mulm(addm(dt.c_top, 2, p), invm(subm(dt.c_top, 2, p), p), p),
    };

    let z1: SymPolyX = if t == 1 {
        vec![MPoly::constant(max_vars, z_top_val, p)]
    } else {
        z_polys[0].clone()
    };
    let (den_x2, num_x2) = match tower {
        RrTowerRef::Kummer(kt) => {
            let beta0 = if kt.alpha_pow_2t != 1 { 1u64 } else { 2u64 };
            let beta1 = mulm(beta0, beta0, p);
            (
                const_upoly_to_spx(&[negm(beta1, p), 0, 1], 0, max_vars, p),
                const_upoly_to_spx(&[beta1, 0, 1], 0, max_vars, p),
            )
        }
        RrTowerRef::Dickson(_) => (
            const_upoly_to_spx(&[negm(4 % p, p), 0, 1], 0, max_vars, p),
            const_upoly_to_spx(&[0, 0, 1], 0, max_vars, p),
        ),
    };
    let h0 = spx_sub(&spx_mul(&z1, &den_x2, max_vars, p), &num_x2, max_vars, p);
    let top_q01 = spx_coeff(&h0, m + 1, max_vars);
    let q0_0_idx = alloc_names.len();
    alloc_names.push("q0_0".to_string());
    alloc_roles.push(RrVarRole::QuotQ(0, 0));
    let q0_sym = vec![MPoly::var(max_vars, q0_0_idx), top_q01];
    let diff0 = spx_sub(&h0, &spx_mul(&q0_sym, &m_sym, max_vars, p), max_vars, p);
    for r in 0..=m {
        raw_eqs.push(spx_coeff(&diff0, r, max_vars));
    }

    let one_spx = vec![MPoly::constant(max_vars, 1, p)];
    for l in 1..t {
        let z_prev = &z_polys[l - 1];
        let z_cur: SymPolyX = if l + 1 == t {
            vec![MPoly::constant(max_vars, z_top_val, p)]
        } else {
            z_polys[l].clone()
        };
        let hl = match tower {
            RrTowerRef::Kummer(_) => {
                let two_zz = spx_scale_fp(&spx_mul(&z_cur, z_prev, max_vars, p), 2 % p, p);
                let z2 = spx_mul(z_prev, z_prev, max_vars, p);
                spx_sub(&spx_sub(&two_zz, &z2, max_vars, p), &one_spx, max_vars, p)
            }
            RrTowerRef::Dickson(_) => {
                let four_zz = spx_scale_fp(&spx_mul(&z_cur, z_prev, max_vars, p), 4 % p, p);
                let zp1 = spx_add(z_prev, &one_spx, max_vars, p);
                let zp1_sq = spx_mul(&zp1, &zp1, max_vars, p);
                spx_sub(&four_zz, &zp1_sq, max_vars, p)
            }
        };
        let mut ql = Vec::with_capacity(m - 1);
        for j in 0..(m - 1) {
            let idx = alloc_names.len();
            alloc_names.push(format!("q{l}_{j}"));
            alloc_roles.push(RrVarRole::QuotQ(l, j));
            ql.push(MPoly::var(max_vars, idx));
        }
        let diffl = spx_sub(&hl, &spx_mul(&ql, &m_sym, max_vars, p), max_vars, p);
        for r in 0..(2 * m - 1) {
            raw_eqs.push(spx_coeff(&diffl, r, max_vars));
        }
    }

    let used_n = alloc_names.len();
    let mut q_idxs = Vec::new();
    let mut z_idxs = Vec::new();
    for (idx, role) in alloc_roles.iter().enumerate().take(used_n).skip(n_c + m) {
        match role {
            RrVarRole::QuotQ(_, _) => q_idxs.push(idx),
            _ => z_idxs.push(idx),
        }
    }
    let mut ordered_old = Vec::with_capacity(used_n);
    ordered_old.extend(q_idxs);
    ordered_old.extend(z_idxs);
    ordered_old.extend(n_c..(n_c + m));
    ordered_old.extend(0..n_c);

    let mut remap = vec![0usize; max_vars];
    let mut var_names = Vec::with_capacity(used_n);
    let mut var_roles = Vec::with_capacity(used_n);
    for (new_i, &old_v) in ordered_old.iter().enumerate() {
        remap[old_v] = new_i;
        var_names.push(alloc_names[old_v].clone());
        var_roles.push(alloc_roles[old_v]);
    }
    let c_var_indices: Vec<usize> = (0..n_c).map(|v| remap[v]).collect();
    let eqs: Vec<MPoly> = raw_eqs
        .into_iter()
        .map(|f| f.remap(used_n, &remap))
        .collect();

    Ok(finalize_system(
        curve,
        tower,
        target,
        m,
        RrTowerEncoding::CayleyVeluized,
        false,
        var_names,
        var_roles,
        c_var_indices,
        eqs,
    ))
}

// ── 16-Bit-Lane / u32-Degree Sparse-Bitset + Dead-Basis GC Weighted F4 ─

pub const MAX_PACKED_VARS: usize = 144;
const PUBLIC_WORDS: usize = 36; // 36 * 4 = 144 u16 lanes

/// Const-generic packed monomial with `WORDS * 4` 16-bit (`u16`) exponent lanes (`0..=65535`)
/// and explicit `u32` weighted/unweighted degrees.
#[repr(C, align(16))]
#[derive(Clone, Copy, Debug)]
pub struct MonoW<const WORDS: usize> {
    pub wdeg: u32,
    pub udeg: u32,
    pub exps: [[u16; 4]; WORDS],
}

pub type Mono72W = MonoW<PUBLIC_WORDS>;

impl<const WORDS: usize> Default for MonoW<WORDS> {
    #[inline(always)]
    fn default() -> Self {
        Self {
            wdeg: 0,
            udeg: 0,
            exps: [[0u16; 4]; WORDS],
        }
    }
}

impl<const WORDS: usize> PartialEq for MonoW<WORDS> {
    #[inline(always)]
    fn eq(&self, other: &Self) -> bool {
        self.wdeg == other.wdeg && self.udeg == other.udeg && self.exps == other.exps
    }
}

impl<const WORDS: usize> Eq for MonoW<WORDS> {}

impl<const WORDS: usize> Hash for MonoW<WORDS> {
    #[inline(always)]
    fn hash<H: Hasher>(&self, state: &mut H) {
        state.write_u64(self.fast_hash());
    }
}

#[derive(Default, Clone, Copy)]
struct IdentityHasher(u64);

impl Hasher for IdentityHasher {
    #[inline(always)]
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = self.0.wrapping_mul(0x0100_0000_01b3) ^ u64::from(b);
        }
    }

    #[inline(always)]
    fn write_u64(&mut self, i: u64) {
        if self.0 == 0 {
            self.0 = i;
        } else {
            self.0 = self.0.rotate_left(23).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ i;
        }
    }

    #[inline(always)]
    fn write_usize(&mut self, i: usize) {
        self.0 = (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ self.0.rotate_left(19);
    }

    #[inline(always)]
    fn finish(&self) -> u64 {
        self.0
    }
}

type FastMap<K, V> = HashMap<K, V, BuildHasherDefault<IdentityHasher>>;
type FastSet<K> = HashSet<K, BuildHasherDefault<IdentityHasher>>;

const WORD_MIX: [u64; 36] = [
    0x9E37_79B9_7F4A_7C15,
    0xBF58_476D_1CE4_E5B9,
    0x94D0_49BB_1331_11EB,
    0xD6E8_FEB8_6659_FD93,
    0xA5A3_5625_AA39_649D,
    0xC2B2_AE3D_27D4_EB4F,
    0x1656_67B1_9E37_79F9,
    0x85EB_CA77_C2B2_AE63,
    0x27D4_EB2F_1656_67C5,
    0x9E37_79B1_85EB_CA87,
    0x517C_C1B7_2722_0A95,
    0x90B1_5A32_614F_87C3,
    0x6C62_272E_07BB_0143,
    0xD816_3841_2F9A_BC57,
    0x7F4A_7C15_9E37_79B9,
    0x1CE4_E5B9_BF58_476D,
    0x1331_11EB_94D0_49BB,
    0x6659_FD93_D6E8_FEB9,
    0xAA39_649D_A5A3_5625,
    0x27D4_EB4F_C2B2_AE3D,
    0x9E37_79F9_1656_67B1,
    0xC2B2_AE63_85EB_CA77,
    0x1656_67C5_27D4_EB2F,
    0x85EB_CA87_9E37_79B1,
    0x2722_0A95_517C_C1B7,
    0x614F_87C3_90B1_5A33,
    0x07BB_0143_6C62_272F,
    0x2F9A_BC57_D816_3841,
    0x3C6E_F372_FE94_F82B,
    0xBB67_AE85_84CA_A73B,
    0x510E_527F_ADE6_82D1,
    0x9B05_688C_2B3E_6C1F,
    0x1F83_D9AB_FB41_BD6B,
    0x5BE0_CD19_137E_2179,
    0x6A09_E667_F3BC_C909,
    0xA54F_F53A_5F1D_36F1,
];

#[inline(always)]
fn word_hash_contrib(k: usize, w: u64) -> u64 {
    w.wrapping_mul(WORD_MIX[k]).rotate_left(31)
}

#[inline(always)]
fn finalize_mono_hash(word_sum: u64, wdeg: u32, udeg: u32) -> u64 {
    let mut h = word_sum ^ ((u64::from(wdeg) << 32) | u64::from(udeg));
    h = (h ^ (h >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    h = (h ^ (h >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    h ^ (h >> 31)
}

impl<const WORDS: usize> MonoW<WORDS> {
    #[inline(always)]
    pub fn one() -> Self {
        Self::default()
    }

    #[inline(always)]
    pub fn word4(&self, k: usize) -> u64 {
        let [a, b, c, d] = self.exps[k];
        u64::from(a) | (u64::from(b) << 16) | (u64::from(c) << 32) | (u64::from(d) << 48)
    }

    #[inline(always)]
    pub fn word_hash_sum(&self, active_words: usize) -> u64 {
        let mut s = 0u64;
        for k in 0..active_words.min(WORDS) {
            let w = self.word4(k);
            if w != 0 {
                s = s.wrapping_add(word_hash_contrib(k, w));
            }
        }
        s
    }

    #[inline(always)]
    pub fn fast_hash(&self) -> u64 {
        finalize_mono_hash(self.word_hash_sum(WORDS), self.wdeg, self.udeg)
    }

    #[inline(always)]
    pub fn eq_active(&self, other: &Self, active_words: usize) -> bool {
        if self.wdeg != other.wdeg || self.udeg != other.udeg {
            return false;
        }
        self.exps[..active_words] == other.exps[..active_words]
    }

    pub fn from_exps(exps: &[u16], weights: &[u32]) -> Self {
        assert!(
            exps.len() <= WORDS * 4,
            "exps.len()={} > capacity={}",
            exps.len(),
            WORDS * 4
        );
        assert_eq!(exps.len(), weights.len());
        let mut arr = [[0u16; 4]; WORDS];
        let mut udeg = 0u32;
        let mut wdeg = 0u64;
        for (i, &e) in exps.iter().enumerate() {
            arr[i >> 2][i & 3] = e;
            udeg = udeg.checked_add(u32::from(e)).expect("udeg overflow u32");
            wdeg += u64::from(e) * u64::from(weights[i]);
        }
        assert!(wdeg <= u64::from(u32::MAX), "wdeg {wdeg} overflows u32");
        Self {
            wdeg: wdeg as u32,
            udeg,
            exps: arr,
        }
    }

    pub fn to_exps(&self, n_vars: usize) -> Vec<u16> {
        (0..n_vars).map(|i| self.exps[i >> 2][i & 3]).collect()
    }

    #[inline(always)]
    pub fn exp(&self, i: usize) -> u16 {
        self.exps[i >> 2][i & 3]
    }

    #[inline(always)]
    pub fn cast_words<const W2: usize>(&self) -> MonoW<W2> {
        let mut out = [[0u16; 4]; W2];
        let common = WORDS.min(W2);
        out[..common].copy_from_slice(&self.exps[..common]);
        MonoW {
            wdeg: self.wdeg,
            udeg: self.udeg,
            exps: out,
        }
    }

    #[inline(always)]
    pub fn mul(self, rhs: Self, active_words: usize) -> Self {
        let udeg = self
            .udeg
            .checked_add(rhs.udeg)
            .expect("unweighted degree overflow u32");
        let wdeg = self
            .wdeg
            .checked_add(rhs.wdeg)
            .expect("weighted degree overflow u32");
        let mut exps = [[0u16; 4]; WORDS];
        for (k, slot) in exps[..active_words].iter_mut().enumerate() {
            *slot = [
                self.exps[k][0]
                    .checked_add(rhs.exps[k][0])
                    .expect("packed u16 exponent overflow > 65535"),
                self.exps[k][1]
                    .checked_add(rhs.exps[k][1])
                    .expect("packed u16 exponent overflow > 65535"),
                self.exps[k][2]
                    .checked_add(rhs.exps[k][2])
                    .expect("packed u16 exponent overflow > 65535"),
                self.exps[k][3]
                    .checked_add(rhs.exps[k][3])
                    .expect("packed u16 exponent overflow > 65535"),
            ];
        }
        Self { wdeg, udeg, exps }
    }

    #[inline(always)]
    pub fn div_exact(self, divisor: Self, active_words: usize) -> Self {
        let mut exps = [[0u16; 4]; WORDS];
        for (k, slot) in exps[..active_words].iter_mut().enumerate() {
            *slot = [
                self.exps[k][0] - divisor.exps[k][0],
                self.exps[k][1] - divisor.exps[k][1],
                self.exps[k][2] - divisor.exps[k][2],
                self.exps[k][3] - divisor.exps[k][3],
            ];
        }
        Self {
            wdeg: self.wdeg - divisor.wdeg,
            udeg: self.udeg - divisor.udeg,
            exps,
        }
    }

    #[inline(always)]
    pub fn divides(&self, target: &Self, active_words: usize) -> bool {
        if self.wdeg > target.wdeg || self.udeg > target.udeg {
            return false;
        }
        for k in 0..active_words {
            let [a0, a1, a2, a3] = self.exps[k];
            let [b0, b1, b2, b3] = target.exps[k];
            if (a0 > b0) | (a1 > b1) | (a2 > b2) | (a3 > b3) {
                return false;
            }
        }
        true
    }

    #[inline(always)]
    pub fn lcm_equals(&self, rhs: &Self, target: &Self, active_words: usize) -> bool {
        for k in 0..active_words {
            let [a0, a1, a2, a3] = self.exps[k];
            let [b0, b1, b2, b3] = rhs.exps[k];
            let [t0, t1, t2, t3] = target.exps[k];
            if (a0.max(b0) != t0) | (a1.max(b1) != t1) | (a2.max(b2) != t2) | (a3.max(b3) != t3) {
                return false;
            }
        }
        true
    }

    #[inline]
    pub fn lcm_padded(
        &self,
        rhs: &Self,
        weights_padded: &[[u32; 4]; WORDS],
        active_words: usize,
    ) -> Self {
        let mut exps = [[0u16; 4]; WORDS];
        let mut udeg = 0u32;
        let mut wdeg = 0u64;
        for (k, slot) in exps[..active_words].iter_mut().enumerate() {
            let [a0, a1, a2, a3] = self.exps[k];
            let [b0, b1, b2, b3] = rhs.exps[k];
            if (a0 | a1 | a2 | a3 | b0 | b1 | b2 | b3) == 0 {
                continue;
            }
            let e0 = a0.max(b0);
            let e1 = a1.max(b1);
            let e2 = a2.max(b2);
            let e3 = a3.max(b3);
            *slot = [e0, e1, e2, e3];
            udeg += u32::from(e0) + u32::from(e1) + u32::from(e2) + u32::from(e3);
            let [w0, w1, w2, w3] = weights_padded[k];
            wdeg += u64::from(e0) * u64::from(w0)
                + u64::from(e1) * u64::from(w1)
                + u64::from(e2) * u64::from(w2)
                + u64::from(e3) * u64::from(w3);
        }
        assert!(wdeg <= u64::from(u32::MAX), "lcm wdeg overflow u32");
        Self {
            wdeg: wdeg as u32,
            udeg,
            exps,
        }
    }

    #[inline(always)]
    pub fn supp_mask(&self, active_words: usize) -> u128 {
        let mut mask = 0u128;
        for k in 0..active_words {
            let [e0, e1, e2, e3] = self.exps[k];
            if (e0 | e1 | e2 | e3) == 0 {
                continue;
            }
            let base = (k * 4) & 127;
            if e0 != 0 {
                mask |= 1u128 << base;
            }
            if e1 != 0 {
                mask |= 1u128 << ((base + 1) & 127);
            }
            if e2 != 0 {
                mask |= 1u128 << ((base + 2) & 127);
            }
            if e3 != 0 {
                mask |= 1u128 << ((base + 3) & 127);
            }
        }
        mask
    }

    #[inline(always)]
    pub fn coprime(&self, rhs: &Self, active_words: usize) -> bool {
        for k in 0..active_words {
            let [a0, a1, a2, a3] = self.exps[k];
            let [b0, b1, b2, b3] = rhs.exps[k];
            if ((a0 != 0) & (b0 != 0))
                | ((a1 != 0) & (b1 != 0))
                | ((a2 != 0) & (b2 != 0))
                | ((a3 != 0) & (b3 != 0))
            {
                return false;
            }
        }
        true
    }

    /// Weighted Grevlex (`wdegrevlex`): compare `wdeg` first, then reverse-lexicographically.
    #[inline(always)]
    pub fn cmp_wgrevlex(&self, other: &Self, active_words: usize) -> Ordering {
        match self.wdeg.cmp(&other.wdeg) {
            Ordering::Equal => {}
            ord => return ord,
        }
        for k in (0..active_words).rev() {
            let wa = self.word4(k);
            let wb = other.word4(k);
            if wa != wb {
                return wb.cmp(&wa);
            }
        }
        Ordering::Equal
    }
}

pub type WF4PolyW<const WORDS: usize> = Vec<(MonoW<WORDS>, u32)>;
pub type WF4Poly = WF4PolyW<PUBLIC_WORDS>;

pub fn mpoly_to_wf4poly(f: &MPoly, weights: &[u32], p: u64, active_words: usize) -> WF4Poly {
    let fp = Barrett::new(p);
    let mut out: WF4Poly = f
        .terms
        .iter()
        .filter_map(|(e, &c)| {
            let v = (c % p) as u32;
            (v != 0).then(|| (Mono72W::from_exps(e, weights), v))
        })
        .collect();
    normalise_wf4poly(&mut out, fp, active_words);
    out
}

pub fn wf4poly_to_mpoly(f: &WF4Poly, n_vars: usize) -> MPoly {
    let mut out = MPoly::zero(n_vars);
    for &(m, c) in f {
        if c != 0 {
            out.terms.insert(m.to_exps(n_vars), u64::from(c));
        }
    }
    out
}

pub fn normalise_wf4poly_w<const WORDS: usize>(
    out: &mut WF4PolyW<WORDS>,
    fp: Barrett,
    active_words: usize,
) {
    let p = fp.p as u32;
    out.retain(|(_, c)| *c % p != 0);
    out.sort_unstable_by(|(a, _), (b, _)| b.cmp_wgrevlex(a, active_words));
    out.dedup_by(|later, kept| {
        if later.0 == kept.0 {
            let s = kept.1 + later.1;
            kept.1 = if s >= p { s - p } else { s };
            true
        } else {
            false
        }
    });
    out.retain(|(_, c)| *c != 0);
    if !out.is_empty() && out[0].1 != 1 {
        let inv = fp.inv(u64::from(out[0].1));
        out[0].1 = 1;
        for (_, c) in &mut out[1..] {
            *c = fp.mul(u64::from(*c), inv) as u32;
        }
    }
}

pub fn normalise_wf4poly(out: &mut WF4Poly, fp: Barrett, active_words: usize) {
    normalise_wf4poly_w::<PUBLIC_WORDS>(out, fp, active_words);
}

/// Two-Level 64-Bit Hierarchical Bitset Accumulator (`O(nnz)` scatter, jump, extract, and clear).
struct SparseAcc {
    vals: Vec<u64>,
    l2: Vec<u64>,
    l1: Vec<u64>,
    active_l1_len: usize,
}

impl SparseAcc {
    fn new() -> Self {
        Self {
            vals: Vec::new(),
            l2: Vec::new(),
            l1: Vec::new(),
            active_l1_len: 0,
        }
    }

    #[inline]
    fn clear_all(&mut self) {
        for i1 in 0..self.active_l1_len {
            let mut w1 = self.l1[i1];
            if w1 != 0 {
                self.l1[i1] = 0;
                while w1 != 0 {
                    let b1 = w1.trailing_zeros() as usize;
                    w1 &= w1 - 1;
                    let i2 = (i1 << 6) | b1;
                    let mut w2 = self.l2[i2];
                    self.l2[i2] = 0;
                    while w2 != 0 {
                        let b2 = w2.trailing_zeros() as usize;
                        w2 &= w2 - 1;
                        self.vals[(i2 << 6) | b2] = 0;
                    }
                }
            }
        }
    }

    #[inline]
    fn prepare(&mut self, n_cols: usize) {
        self.clear_all();
        let n_cols = n_cols.max(1);
        let l2_len = n_cols.div_ceil(64);
        let l1_len = l2_len.div_ceil(64);
        if self.vals.len() < n_cols {
            self.vals.resize(n_cols.next_power_of_two().max(64), 0);
        }
        if self.l2.len() < l2_len {
            self.l2.resize(l2_len.next_power_of_two().max(4), 0);
        }
        if self.l1.len() < l1_len {
            self.l1.resize(l1_len.next_power_of_two().max(4), 0);
        }
        self.active_l1_len = l1_len;
    }

    #[inline(always)]
    fn set_nonzero(&mut self, col: usize, val: u64) {
        if val == 0 {
            return;
        }
        self.vals[col] = val;
        let i2 = col >> 6;
        let prev2 = self.l2[i2];
        self.l2[i2] = prev2 | (1u64 << (col & 63));
        if prev2 == 0 {
            self.l1[i2 >> 6] |= 1u64 << (i2 & 63);
        }
    }

    #[inline(always)]
    fn add_single(&mut self, col: usize, val: u64, overflow_guard: u64, fp: Barrett) {
        if val == 0 {
            return;
        }
        let mut cur = self.vals[col];
        if cur == 0 {
            let i2 = col >> 6;
            let prev2 = self.l2[i2];
            self.l2[i2] = prev2 | (1u64 << (col & 63));
            if prev2 == 0 {
                self.l1[i2 >> 6] |= 1u64 << (i2 & 63);
            }
        } else if cur > overflow_guard {
            cur = fp.reduce(cur);
        }
        self.vals[col] = cur + val;
    }

    #[inline(always)]
    fn add_mul_slice(&mut self, neg: u64, tail: &[(u32, u32)], overflow_guard: u64, fp: Barrett) {
        if tail.is_empty() {
            return;
        }
        let vals = self.vals.as_mut_slice();
        let l2 = self.l2.as_mut_slice();
        let l1 = self.l1.as_mut_slice();
        let mut cur_i2 = (tail[0].0 as usize) >> 6;
        let mut acc_w2 = 0u64;
        for &(cc_u32, rv) in tail {
            let cc = cc_u32 as usize;
            let i2 = cc >> 6;
            if i2 != cur_i2 {
                if acc_w2 != 0 {
                    let prev2 = l2[cur_i2];
                    l2[cur_i2] = prev2 | acc_w2;
                    if prev2 == 0 {
                        l1[cur_i2 >> 6] |= 1u64 << (cur_i2 & 63);
                    }
                    acc_w2 = 0;
                }
                cur_i2 = i2;
            }
            let mut cur = vals[cc];
            if cur == 0 {
                acc_w2 |= 1u64 << (cc & 63);
            } else if cur > overflow_guard {
                cur = fp.reduce(cur);
            }
            vals[cc] = cur + neg * u64::from(rv);
        }
        if acc_w2 != 0 {
            let prev2 = l2[cur_i2];
            l2[cur_i2] = prev2 | acc_w2;
            if prev2 == 0 {
                l1[cur_i2 >> 6] |= 1u64 << (cur_i2 & 63);
            }
        }
    }

    #[inline(always)]
    fn add_mul_zip(
        &mut self,
        neg: u64,
        cols: &[u32],
        coeffs: &[u32],
        overflow_guard: u64,
        fp: Barrett,
    ) {
        if cols.is_empty() {
            return;
        }
        let vals = self.vals.as_mut_slice();
        let l2 = self.l2.as_mut_slice();
        let l1 = self.l1.as_mut_slice();
        let mut cur_i2 = (cols[0] as usize) >> 6;
        let mut acc_w2 = 0u64;
        for (&cc_u32, &rv) in cols.iter().zip(coeffs) {
            let cc = cc_u32 as usize;
            let i2 = cc >> 6;
            if i2 != cur_i2 {
                if acc_w2 != 0 {
                    let prev2 = l2[cur_i2];
                    l2[cur_i2] = prev2 | acc_w2;
                    if prev2 == 0 {
                        l1[cur_i2 >> 6] |= 1u64 << (cur_i2 & 63);
                    }
                    acc_w2 = 0;
                }
                cur_i2 = i2;
            }
            let mut cur = vals[cc];
            if cur == 0 {
                acc_w2 |= 1u64 << (cc & 63);
            } else if cur > overflow_guard {
                cur = fp.reduce(cur);
            }
            vals[cc] = cur + neg * u64::from(rv);
        }
        if acc_w2 != 0 {
            let prev2 = l2[cur_i2];
            l2[cur_i2] = prev2 | acc_w2;
            if prev2 == 0 {
                l1[cur_i2 >> 6] |= 1u64 << (cur_i2 & 63);
            }
        }
    }

    #[inline(always)]
    fn next_and_clear(&mut self, cur_idx1: &mut usize, fp: Barrett) -> Option<(usize, u64)> {
        let l1_len = self.active_l1_len;
        let mut i1 = *cur_idx1;
        while i1 < l1_len {
            let w1 = self.l1[i1];
            if w1 != 0 {
                *cur_idx1 = i1;
                let b1 = w1.trailing_zeros() as usize;
                let i2 = (i1 << 6) | b1;
                let w2 = self.l2[i2];
                debug_assert!(w2 != 0);
                let b2 = w2.trailing_zeros() as usize;
                let col = (i2 << 6) | b2;
                let raw = self.vals[col];
                self.vals[col] = 0;
                let nw2 = w2 & (w2 - 1);
                self.l2[i2] = nw2;
                if nw2 == 0 {
                    self.l1[i1] = w1 & (w1 - 1);
                }
                return Some((col, fp.reduce(raw)));
            }
            i1 += 1;
        }
        *cur_idx1 = l1_len;
        None
    }
}

thread_local! {
    static TLS_SPARSE_ACC: RefCell<(SparseAcc, SparseAcc)> =
        RefCell::new((SparseAcc::new(), SparseAcc::new()));
}

/// Generation-tagged open-addressed monomial interner (`O(n_cols)` per round, zero `memset` between rounds).
struct MonoInterner {
    slots: Vec<(u64, u32, u32)>,
    cur_gen: u32,
}

impl MonoInterner {
    fn with_capacity(cap_pow2: usize) -> Self {
        let cap = cap_pow2.next_power_of_two().max(1024);
        Self {
            slots: vec![(0, 0, 0); cap],
            cur_gen: 1,
        }
    }

    #[inline]
    fn begin_round(&mut self) {
        self.cur_gen = self.cur_gen.wrapping_add(1);
        if self.cur_gen == 0 {
            self.slots.fill((0, 0, 0));
            self.cur_gen = 1;
        }
    }

    #[cold]
    fn grow<const WORDS: usize>(&mut self, monos: &[MonoW<WORDS>], active_words: usize) {
        let new_cap = (self.slots.len() * 2).max(2048);
        self.slots = vec![(0, 0, 0); new_cap];
        self.cur_gen = 1;
        let mask = new_cap - 1;
        for (id, m) in monos.iter().enumerate() {
            let h = finalize_mono_hash(m.word_hash_sum(active_words), m.wdeg, m.udeg);
            let mut slot = (h as usize) & mask;
            while self.slots[slot].1 == 1 {
                slot = (slot + 1) & mask;
            }
            self.slots[slot] = (h, 1, id as u32);
        }
    }

    #[inline(always)]
    fn intern_with_hash<const WORDS: usize>(
        &mut self,
        m: &MonoW<WORDS>,
        h: u64,
        active_words: usize,
        monos: &mut Vec<MonoW<WORDS>>,
        done: &mut Vec<bool>,
        queue: &mut Vec<u32>,
    ) -> u32 {
        if (monos.len() + 1) * 2 > self.slots.len() {
            self.grow(monos, active_words);
        }
        let g = self.cur_gen;
        let mask = self.slots.len() - 1;
        let mut slot = (h as usize) & mask;
        loop {
            let (sh, sg, sid) = self.slots[slot];
            if sg != g {
                let id = monos.len() as u32;
                self.slots[slot] = (h, g, id);
                monos.push(*m);
                done.push(false);
                queue.push(id);
                return id;
            }
            if sh == h && monos[sid as usize].eq_active(m, active_words) {
                return sid;
            }
            slot = (slot + 1) & mask;
        }
    }
}

#[derive(Clone, Debug)]
pub struct WF4Config {
    pub max_wdegree: u32,
    pub stop_after_wdeg: Option<u32>,
    pub max_cols_cap: usize,
    pub max_nnz_cap: usize,
    pub max_pivot_nnz_cap: usize,
    pub budget: Option<Duration>,
    pub parallel_la: bool,
}

impl Default for WF4Config {
    fn default() -> Self {
        Self {
            max_wdegree: 100_000_000,
            stop_after_wdeg: None,
            max_cols_cap: 3_000_000,
            max_nnz_cap: 800_000_000,
            max_pivot_nnz_cap: 250_000_000,
            budget: Some(Duration::from_secs(60)),
            parallel_la: true,
        }
    }
}

#[inline]
fn reserve_gentle_u32(v: &mut Vec<u32>, add: usize) {
    if v.len() + add > v.capacity() {
        let cap = v.capacity();
        if cap >= (1usize << 25) {
            let need = (v.len() + add) - cap;
            v.reserve_exact(need.max(1usize << 25));
        } else {
            v.reserve(add);
        }
    }
}

#[inline]
fn reserve_gentle_pair(v: &mut Vec<(u32, u32)>, add: usize) {
    if v.len() + add > v.capacity() {
        let cap = v.capacity();
        if cap >= (1usize << 24) {
            let need = (v.len() + add) - cap;
            v.reserve_exact(need.max(1usize << 24));
        } else {
            v.reserve(add);
        }
    }
}

/// Compact sparse-exponent basis polynomial (`~16B/term`), freed via `pair_refcnt` GC once dead.
struct CompactBasisPoly {
    len: u32,
    hdrs: Vec<(u32, u32)>, // (wdeg, nz_end)
    nz: Vec<(u16, u16)>,   // (var_idx, exp)
}

impl CompactBasisPoly {
    fn from_wf4poly<const WORDS: usize>(f: &WF4PolyW<WORDS>, active_words: usize) -> Self {
        let mut hdrs = Vec::with_capacity(f.len());
        let mut nz = Vec::with_capacity(f.len() * 2);
        for (m, _) in f {
            for k in 0..active_words {
                let [e0, e1, e2, e3] = m.exps[k];
                if (e0 | e1 | e2 | e3) == 0 {
                    continue;
                }
                let base = (k * 4) as u16;
                if e0 != 0 {
                    nz.push((base, e0));
                }
                if e1 != 0 {
                    nz.push((base + 1, e1));
                }
                if e2 != 0 {
                    nz.push((base + 2, e2));
                }
                if e3 != 0 {
                    nz.push((base + 3, e3));
                }
            }
            hdrs.push((m.wdeg, nz.len() as u32));
        }
        hdrs.shrink_to_fit();
        nz.shrink_to_fit();
        Self {
            len: f.len() as u32,
            hdrs,
            nz,
        }
    }

    #[inline]
    fn len(&self) -> usize {
        self.len as usize
    }

    #[inline]
    fn free_memory(&mut self) {
        self.hdrs = Vec::new();
        self.nz = Vec::new();
    }

    #[inline]
    fn to_wf4poly<const WORDS: usize>(&self, coeffs: &[u32]) -> WF4PolyW<WORDS> {
        assert_eq!(self.hdrs.len(), self.len as usize);
        assert_eq!(coeffs.len(), self.len as usize);
        let mut out = Vec::with_capacity(self.len as usize);
        let mut prev_end = 0usize;
        for (&(wdeg, nz_end_u32), &c) in self.hdrs.iter().zip(coeffs) {
            let nz_end = nz_end_u32 as usize;
            let mut exps = [[0u16; 4]; WORDS];
            let mut udeg = 0u32;
            for &(vi, e) in &self.nz[prev_end..nz_end] {
                let v = vi as usize;
                exps[v >> 2][v & 3] = e;
                udeg += u32::from(e);
            }
            out.push((MonoW { wdeg, udeg, exps }, c));
            prev_end = nz_end;
        }
        out
    }

    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn push_multiplied_ids<const WORDS: usize>(
        &self,
        mult: MonoW<WORDS>,
        active_words: usize,
        interner: &mut MonoInterner,
        monos: &mut Vec<MonoW<WORDS>>,
        done: &mut Vec<bool>,
        queue: &mut Vec<u32>,
        raw_col_ids: &mut Vec<u32>,
    ) {
        debug_assert_eq!(self.hdrs.len(), self.len as usize);
        let mult_sum = mult.word_hash_sum(active_words);
        let mut work = mult;
        let mut prev_end = 0usize;
        for &(term_wdeg, nz_end_u32) in &self.hdrs {
            let nz_end = nz_end_u32 as usize;
            let term_len = nz_end - prev_end;
            if term_len == 1 {
                let (vi, e) = self.nz[prev_end];
                let v = vi as usize;
                let k = v >> 2;
                let lane = v & 3;
                let old_w = mult.word4(k);
                work.exps[k][lane] = mult.exps[k][lane]
                    .checked_add(e)
                    .expect("packed u16 exponent overflow > 65535");
                work.wdeg = mult.wdeg.checked_add(term_wdeg).expect("wdeg overflow u32");
                work.udeg = mult
                    .udeg
                    .checked_add(u32::from(e))
                    .expect("udeg overflow u32");
                let new_w = work.word4(k);
                let h_sum = mult_sum
                    .wrapping_sub(word_hash_contrib(k, old_w))
                    .wrapping_add(word_hash_contrib(k, new_w));
                let h = finalize_mono_hash(h_sum, work.wdeg, work.udeg);
                let id = interner.intern_with_hash(&work, h, active_words, monos, done, queue);
                raw_col_ids.push(id);
                work.exps[k][lane] = mult.exps[k][lane];
            } else if term_len == 0 {
                let h = finalize_mono_hash(mult_sum, mult.wdeg, mult.udeg);
                let id = interner.intern_with_hash(&mult, h, active_words, monos, done, queue);
                raw_col_ids.push(id);
            } else {
                let mut h_sum = mult_sum;
                let mut touched: u64 = 0;
                let mut udeg_add = 0u32;
                for &(vi, e) in &self.nz[prev_end..nz_end] {
                    let v = vi as usize;
                    let k = v >> 2;
                    let bit = 1u64 << k;
                    if (touched & bit) == 0 {
                        touched |= bit;
                        let old_w = mult.word4(k);
                        if old_w != 0 {
                            h_sum = h_sum.wrapping_sub(word_hash_contrib(k, old_w));
                        }
                    }
                    work.exps[k][v & 3] = work.exps[k][v & 3]
                        .checked_add(e)
                        .expect("packed u16 exponent overflow > 65535");
                    udeg_add += u32::from(e);
                }
                work.wdeg = mult.wdeg.checked_add(term_wdeg).expect("wdeg overflow u32");
                work.udeg = mult.udeg.checked_add(udeg_add).expect("udeg overflow u32");
                let mut tm = touched;
                while tm != 0 {
                    let k = tm.trailing_zeros() as usize;
                    tm &= tm - 1;
                    h_sum = h_sum.wrapping_add(word_hash_contrib(k, work.word4(k)));
                }
                let h = finalize_mono_hash(h_sum, work.wdeg, work.udeg);
                let id = interner.intern_with_hash(&work, h, active_words, monos, done, queue);
                raw_col_ids.push(id);
                let mut rm = touched;
                while rm != 0 {
                    let k = rm.trailing_zeros() as usize;
                    rm &= rm - 1;
                    work.exps[k] = mult.exps[k];
                }
            }
            prev_end = nz_end;
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct WF4Metrics {
    pub inconsistent: bool,
    pub timed_out: bool,
    pub capped: bool,
    pub cap_reason: String,
    pub d_f4_weighted: u32,
    pub d_new_weighted: u32,
    pub degree_reached_weighted: u32,
    pub max_unweighted_deg: u32,
    pub input_max_wdeg: u32,
    pub input_max_udeg: u32,
    pub steps: usize,
    pub max_rows: usize,
    pub max_cols: usize,
    pub max_free_cols: usize,
    pub max_nnz: usize,
    pub max_pivot_nnz: usize,
    pub field_ops: u64,
    pub ms: f64,
    pub basis_size: usize,
}

pub struct WF4Result {
    pub basis: Vec<WF4Poly>,
    pub metrics: WF4Metrics,
}

#[derive(Clone)]
struct CritPairW<const WORDS: usize> {
    seq: u64,
    i: usize,
    j: usize,
    supp: u128,
    lcm: MonoW<WORDS>,
}

#[allow(clippy::too_many_arguments)]
fn gm_update_w<const WORDS: usize>(
    h: MonoW<WORDS>,
    lms: &[MonoW<WORDS>],
    lm_supps: &[u128],
    pairs: &mut Vec<CritPairW<WORDS>>,
    pair_refcnt: &mut [u32],
    alive: &mut [bool],
    k: usize,
    weights_padded: &[[u32; 4]; WORDS],
    active_words: usize,
    div_buckets: &mut [Vec<(usize, u128, u32)>],
) -> Vec<(usize, u128, MonoW<WORDS>)> {
    let h_supp = h.supp_mask(active_words);
    let mut write_idx = 0usize;
    for read_idx in 0..pairs.len() {
        let keep = {
            let pr = &pairs[read_idx];
            (h_supp & !pr.supp) != 0
                || h.wdeg > pr.lcm.wdeg
                || h.udeg > pr.lcm.udeg
                || !h.divides(&pr.lcm, active_words)
                || lms[pr.i].lcm_equals(&h, &pr.lcm, active_words)
                || lms[pr.j].lcm_equals(&h, &pr.lcm, active_words)
        };
        if keep {
            if write_idx != read_idx {
                pairs[write_idx] = pairs[read_idx].clone();
            }
            write_idx += 1;
        } else {
            let pr = &pairs[read_idx];
            pair_refcnt[pr.i] -= 1;
            pair_refcnt[pr.j] -= 1;
        }
    }
    pairs.truncate(write_idx);

    let mut cand: Vec<(usize, usize, u128, bool, MonoW<WORDS>)> = Vec::with_capacity(k.min(4096));
    for i in 0..k {
        if !alive[i] {
            continue;
        }
        let lmi = lms[i];
        let i_supp = lm_supps[i];
        if (h_supp & !i_supp) == 0 && h.divides(&lmi, active_words) {
            alive[i] = false;
        }
        let cp = if WORDS <= 32 {
            (h_supp & i_supp) == 0
        } else {
            (h_supp & i_supp) == 0 && h.coprime(&lmi, active_words)
        };
        let l = if cp {
            h.mul(lmi, active_words)
        } else {
            h.lcm_padded(&lmi, weights_padded, active_words)
        };
        let l_supp = h_supp | i_supp;
        cand.push((cand.len(), i, l_supp, cp, l));
    }

    cand.sort_unstable_by(|a, b| {
        a.4.wdeg
            .cmp(&b.4.wdeg)
            .then_with(|| a.4.udeg.cmp(&b.4.udeg))
            .then_with(|| a.0.cmp(&b.0))
    });

    let n_c = cand.len();
    let mut kept = vec![true; n_c];

    if n_c <= 64 || WORDS > 32 {
        for a in 0..n_c {
            if cand[a].3 {
                continue;
            }
            let a_supp = cand[a].2;
            let a_wdeg = cand[a].4.wdeg;
            let a_udeg = cand[a].4.udeg;
            let a_orig = cand[a].0;
            for b in 0..n_c {
                if cand[b].4.wdeg > a_wdeg {
                    break;
                }
                if b == a || !kept[b] || (cand[b].2 & !a_supp) != 0 || cand[b].4.udeg > a_udeg {
                    continue;
                }
                if cand[b].4.divides(&cand[a].4, active_words) {
                    if cand[b].4.eq_active(&cand[a].4, active_words) && cand[b].0 < a_orig {
                        continue;
                    }
                    kept[a] = false;
                    break;
                }
            }
        }
    } else {
        for b in div_buckets.iter_mut() {
            b.clear();
        }
        let mut grp_order: Vec<(u64, usize)> = Vec::new();
        let mut grp_start = 0usize;
        while grp_start < n_c {
            let g_wdeg = cand[grp_start].4.wdeg;
            let g_udeg = cand[grp_start].4.udeg;
            let mut grp_end = grp_start + 1;
            while grp_end < n_c && cand[grp_end].4.wdeg == g_wdeg && cand[grp_end].4.udeg == g_udeg
            {
                grp_end += 1;
            }

            let grp_len = grp_end - grp_start;
            if grp_len == 1 {
                let a = grp_start;
                let a_supp = cand[a].2;
                if !cand[a].3 {
                    let mut rem = a_supp;
                    'outer1: while rem != 0 {
                        let v = rem.trailing_zeros() as usize;
                        rem &= rem - 1;
                        for &(b, b_supp, b_udeg) in &div_buckets[v] {
                            if (b_supp & !a_supp) == 0
                                && b_udeg < g_udeg
                                && cand[b].4.divides(&cand[a].4, active_words)
                            {
                                kept[a] = false;
                                break 'outer1;
                            }
                        }
                    }
                }
                if kept[a] {
                    debug_assert!(a_supp != 0);
                    let anchor = 127 - (a_supp.leading_zeros() as usize);
                    div_buckets[anchor].push((a, a_supp, g_udeg));
                }
            } else if grp_len <= 8 {
                for a in grp_start..grp_end {
                    if cand[a].3 {
                        continue;
                    }
                    let has_later_dup =
                        ((a + 1)..grp_end).any(|b| cand[b].4.eq_active(&cand[a].4, active_words));
                    if has_later_dup {
                        kept[a] = false;
                        continue;
                    }
                    let a_supp = cand[a].2;
                    let mut rem = a_supp;
                    'outer8: while rem != 0 {
                        let v = rem.trailing_zeros() as usize;
                        rem &= rem - 1;
                        for &(b, b_supp, b_udeg) in &div_buckets[v] {
                            if (b_supp & !a_supp) == 0
                                && b_udeg < g_udeg
                                && cand[b].4.divides(&cand[a].4, active_words)
                            {
                                kept[a] = false;
                                break 'outer8;
                            }
                        }
                    }
                }
                for a in grp_start..grp_end {
                    if kept[a]
                        && !((a + 1)..grp_end)
                            .any(|b| kept[b] && cand[b].4.eq_active(&cand[a].4, active_words))
                    {
                        let a_supp = cand[a].2;
                        let anchor = 127 - (a_supp.leading_zeros() as usize);
                        div_buckets[anchor].push((a, a_supp, g_udeg));
                    }
                }
            } else {
                grp_order.clear();
                grp_order.reserve(grp_len);
                for (offset, cand_item) in cand[grp_start..grp_end].iter().enumerate() {
                    let idx = grp_start + offset;
                    let h =
                        finalize_mono_hash(cand_item.4.word_hash_sum(active_words), g_wdeg, g_udeg);
                    grp_order.push((h, idx));
                }
                grp_order.sort_unstable_by(|x, y| {
                    x.0.cmp(&y.0)
                        .then_with(|| {
                            cand[x.1].4.exps[..active_words].cmp(&cand[y.1].4.exps[..active_words])
                        })
                        .then_with(|| x.1.cmp(&y.1))
                });
                let mut r0 = 0usize;
                while r0 < grp_len {
                    let base_idx = grp_order[r0].1;
                    let mut r1 = r0 + 1;
                    while r1 < grp_len
                        && grp_order[r1].0 == grp_order[r0].0
                        && cand[grp_order[r1].1]
                            .4
                            .eq_active(&cand[base_idx].4, active_words)
                    {
                        r1 += 1;
                    }
                    for &(_, idx) in &grp_order[r0..(r1 - 1)] {
                        if !cand[idx].3 {
                            kept[idx] = false;
                        }
                    }
                    let rep = grp_order[r1 - 1].1;
                    let rep_supp = cand[rep].2;
                    if !cand[rep].3 {
                        let mut rem = rep_supp;
                        'outer_g: while rem != 0 {
                            let v = rem.trailing_zeros() as usize;
                            rem &= rem - 1;
                            for &(b, b_supp, b_udeg) in &div_buckets[v] {
                                if (b_supp & !rep_supp) == 0
                                    && b_udeg < g_udeg
                                    && cand[b].4.divides(&cand[rep].4, active_words)
                                {
                                    kept[rep] = false;
                                    break 'outer_g;
                                }
                            }
                        }
                    }
                    let any_kept =
                        kept[rep] || grp_order[r0..(r1 - 1)].iter().any(|&(_, idx)| kept[idx]);
                    if any_kept {
                        let anchor = 127 - (rep_supp.leading_zeros() as usize);
                        div_buckets[anchor].push((rep, rep_supp, g_udeg));
                    }
                    r0 = r1;
                }
            }
            grp_start = grp_end;
        }
    }

    cand.into_iter()
        .zip(kept)
        .filter_map(|((_, i, s, cp, l), keep)| (!cp && keep).then_some((i, s, l)))
        .collect()
}

pub fn wf4_solve_gb(eqs: &[MPoly], weights: &[u32], p: u64, cfg: &WF4Config) -> WF4Result {
    let n_vars = weights.len();
    let aw = n_vars.div_ceil(4).max(1);
    let polys: Vec<WF4Poly> = eqs
        .iter()
        .map(|f| mpoly_to_wf4poly(f, weights, p, aw))
        .filter(|f| !f.is_empty())
        .collect();
    wf4_core(&polys, weights, p, cfg)
}

pub fn wf4_core(input: &[WF4Poly], weights: &[u32], p: u64, cfg: &WF4Config) -> WF4Result {
    let aw = weights.len().div_ceil(4).max(1);
    match aw {
        1..=6 => wf4_core_dispatch::<6>(input, weights, p, cfg),
        7..=8 => wf4_core_dispatch::<8>(input, weights, p, cfg),
        9..=12 => wf4_core_dispatch::<12>(input, weights, p, cfg),
        13..=16 => wf4_core_dispatch::<16>(input, weights, p, cfg),
        _ => wf4_core_dispatch::<PUBLIC_WORDS>(input, weights, p, cfg),
    }
}

fn wf4_core_dispatch<const WORDS: usize>(
    input: &[WF4Poly],
    weights: &[u32],
    p: u64,
    cfg: &WF4Config,
) -> WF4Result {
    let converted: Vec<WF4PolyW<WORDS>> = input
        .iter()
        .map(|poly| {
            poly.iter()
                .map(|&(m, c)| (m.cast_words::<WORDS>(), c))
                .collect()
        })
        .collect();
    let (basis_w, metrics) = wf4_core_sized::<WORDS>(&converted, weights, p, cfg);
    if metrics.timed_out || metrics.capped {
        return WF4Result {
            basis: Vec::new(),
            metrics,
        };
    }
    let basis: Vec<WF4Poly> = basis_w
        .into_iter()
        .map(|poly| {
            poly.into_iter()
                .map(|(m, c)| (m.cast_words::<PUBLIC_WORDS>(), c))
                .collect()
        })
        .collect();
    WF4Result { basis, metrics }
}

#[allow(clippy::type_complexity)]
fn wf4_core_sized<const WORDS: usize>(
    input: &[WF4PolyW<WORDS>],
    weights: &[u32],
    p: u64,
    cfg: &WF4Config,
) -> (Vec<WF4PolyW<WORDS>>, WF4Metrics) {
    let t0 = Instant::now();
    let deadline = cfg.budget.map(|b| t0 + b);
    let fp = Barrett::new(p);
    let active_words = weights.len().div_ceil(4).max(1);
    let max_prod = u128::from(p - 1) * u128::from(p - 1);
    let overflow_guard = (u128::from(u64::MAX) - max_prod) as u64;

    let mut weights_padded = [[0u32; 4]; WORDS];
    for (i, &w) in weights.iter().enumerate() {
        weights_padded[i >> 2][i & 3] = w;
    }

    let input_max_wdeg = input
        .iter()
        .flat_map(|f| f.iter().map(|(m, _)| m.wdeg))
        .max()
        .unwrap_or(0);
    let input_max_udeg = input
        .iter()
        .flat_map(|f| f.iter().map(|(m, _)| m.udeg))
        .max()
        .unwrap_or(0);

    let mut metrics = WF4Metrics {
        input_max_wdeg,
        input_max_udeg,
        max_unweighted_deg: input_max_udeg,
        ..Default::default()
    };

    let mut basis: Vec<CompactBasisPoly> = Vec::new();
    let mut basis_coeffs: Vec<Vec<u32>> = Vec::new();
    let mut lms: Vec<MonoW<WORDS>> = Vec::new();
    let mut lm_supps: Vec<u128> = Vec::new();
    let mut alive: Vec<bool> = Vec::new();
    let mut pair_refcnt: Vec<u32> = Vec::new();
    let mut pairs: Vec<CritPairW<WORDS>> = Vec::new();
    let mut next_pair_seq = 0u64;
    let mut pairs_dirty = false;
    let mut gm_div_buckets: Vec<Vec<(usize, u128, u32)>> = vec![Vec::new(); 128];

    let add_poly = |f: WF4PolyW<WORDS>,
                    basis: &mut Vec<CompactBasisPoly>,
                    basis_coeffs: &mut Vec<Vec<u32>>,
                    lms: &mut Vec<MonoW<WORDS>>,
                    lm_supps: &mut Vec<u128>,
                    alive: &mut Vec<bool>,
                    pair_refcnt: &mut Vec<u32>,
                    pairs: &mut Vec<CritPairW<WORDS>>,
                    next_seq: &mut u64,
                    pairs_dirty: &mut bool,
                    div_buckets: &mut [Vec<(usize, u128, u32)>],
                    metrics: &mut WF4Metrics| {
        let k = basis.len();
        let h = f[0].0;
        let new_p = gm_update_w(
            h,
            lms,
            lm_supps,
            pairs,
            pair_refcnt,
            alive,
            k,
            &weights_padded,
            active_words,
            div_buckets,
        );
        pair_refcnt.push(0);
        for (i, s, l) in new_p {
            if l.wdeg <= cfg.max_wdegree {
                pair_refcnt[i] += 1;
                pair_refcnt[k] += 1;
                let seq = *next_seq;
                *next_seq += 1;
                pairs.push(CritPairW {
                    seq,
                    i,
                    j: k,
                    supp: s,
                    lcm: l,
                });
                *pairs_dirty = true;
            } else {
                metrics.capped = true;
                if metrics.cap_reason.is_empty() {
                    metrics.cap_reason =
                        format!("pair wdeg {} > max_wdegree {}", l.wdeg, cfg.max_wdegree);
                }
            }
        }
        lms.push(h);
        lm_supps.push(h.supp_mask(active_words));
        let mut coeffs: Vec<u32> = f.iter().map(|&(_, c)| c).collect();
        coeffs.shrink_to_fit();
        basis_coeffs.push(coeffs);
        basis.push(CompactBasisPoly::from_wf4poly(&f, active_words));
        alive.push(true);
    };

    let mut sorted_in: Vec<WF4PolyW<WORDS>> =
        input.iter().filter(|f| !f.is_empty()).cloned().collect();
    sorted_in.sort_by(|a, b| a[0].0.cmp_wgrevlex(&b[0].0, active_words));

    for mut f in sorted_in {
        normalise_wf4poly_w(&mut f, fp, active_words);
        if f.is_empty() {
            continue;
        }
        if f[0].0.udeg == 0 {
            metrics.inconsistent = true;
            metrics.ms = t0.elapsed().as_secs_f64() * 1e3;
            metrics.basis_size = 1;
            return (vec![vec![(MonoW::one(), 1)]], metrics);
        }
        add_poly(
            f,
            &mut basis,
            &mut basis_coeffs,
            &mut lms,
            &mut lm_supps,
            &mut alive,
            &mut pair_refcnt,
            &mut pairs,
            &mut next_pair_seq,
            &mut pairs_dirty,
            &mut gm_div_buckets,
            &mut metrics,
        );
    }
    for ((bp, coeffs), (&is_alive, &rc)) in basis
        .iter_mut()
        .zip(basis_coeffs.iter_mut())
        .zip(alive.iter().zip(pair_refcnt.iter()))
    {
        if !is_alive && rc == 0 && !coeffs.is_empty() {
            bp.free_memory();
            *coeffs = Vec::new();
        }
    }

    let total_ops = AtomicU64::new(0);

    let mut interner = MonoInterner::with_capacity(4096);
    let mut monos: Vec<MonoW<WORDS>> = Vec::with_capacity(4096);
    let mut done: Vec<bool> = Vec::with_capacity(4096);
    let mut queue: Vec<u32> = Vec::with_capacity(4096);
    let mut selected: Vec<CritPairW<WORDS>> = Vec::new();
    let mut seed_rows: Vec<(usize, MonoW<WORDS>)> = Vec::new();
    let mut seen_mult: FastSet<(usize, MonoW<WORDS>)> = FastSet::default();
    let mut alive_lms: Vec<(usize, u128, u32, u32)> = Vec::new();
    let mut lm_buckets: Vec<Vec<(usize, u128, u32, u32)>> = vec![Vec::new(); 128];
    let mut lms_dirty = true;

    let mut raw_row_meta: Vec<(u32, u32, u32)> = Vec::new();
    let mut raw_col_ids: Vec<u32> = Vec::new();
    let mut col_order: Vec<(u32, u32)> = Vec::new();
    let mut col_of_id: Vec<u32> = Vec::new();
    let mut col_dispatch: Vec<u32> = Vec::new();
    let mut input_lm: Vec<bool> = Vec::new();
    let mut free_cols: Vec<u32> = Vec::new();

    let mut pivot_at_free: Vec<u32> = Vec::new();
    let mut piv_ranges: Vec<(u32, u32)> = Vec::new();
    let mut piv_entries: Vec<(u32, u32)> = Vec::new();
    let mut serial_free_acc = SparseAcc::new();
    let mut rref_acc = SparseAcc::new();

    const NONE: u32 = u32::MAX;
    const IS_FREE_BIT: u32 = 0x8000_0000;

    while !pairs.is_empty() {
        if deadline.is_some_and(|dl| Instant::now() >= dl) {
            metrics.timed_out = true;
            break;
        }

        if pairs_dirty {
            pairs.sort_by(|a, b| b.lcm.wdeg.cmp(&a.lcm.wdeg).then_with(|| b.seq.cmp(&a.seq)));
            pairs_dirty = false;
        }

        let d = pairs.last().unwrap().lcm.wdeg;
        if cfg.stop_after_wdeg.is_some_and(|lim| d > lim) {
            break;
        }
        metrics.degree_reached_weighted = metrics.degree_reached_weighted.max(d);

        selected.clear();
        while pairs.last().is_some_and(|pr| pr.lcm.wdeg == d) {
            selected.push(pairs.pop().unwrap());
        }

        seed_rows.clear();
        seen_mult.clear();
        for pr in &selected {
            for &idx in &[pr.i, pr.j] {
                let m = pr.lcm.div_exact(lms[idx], active_words);
                if seen_mult.insert((idx, m)) {
                    seed_rows.push((idx, m));
                }
            }
        }

        if lms_dirty {
            alive_lms.clear();
            let n_b = (active_words * 4).min(128);
            if WORDS <= 32 {
                for b in &mut lm_buckets[..n_b] {
                    b.clear();
                }
            }
            for (i, &is_alive) in alive.iter().enumerate() {
                if is_alive {
                    let s = lm_supps[i];
                    let entry = (i, s, lms[i].wdeg, lms[i].udeg);
                    alive_lms.push(entry);
                    if WORDS <= 32 {
                        debug_assert!(s != 0);
                        let anchor = 127 - (s.leading_zeros() as usize);
                        lm_buckets[anchor].push(entry);
                    }
                }
            }
            lms_dirty = false;
        }

        interner.begin_round();
        monos.clear();
        done.clear();
        queue.clear();
        raw_row_meta.clear();
        raw_col_ids.clear();

        let n_pair_rows = seed_rows.len();
        for &(idx, mult) in &seed_rows {
            let poly = &basis[idx];
            reserve_gentle_u32(&mut raw_col_ids, poly.len());
            let start = raw_col_ids.len() as u32;
            poly.push_multiplied_ids(
                mult,
                active_words,
                &mut interner,
                &mut monos,
                &mut done,
                &mut queue,
                &mut raw_col_ids,
            );
            let first_id = raw_col_ids[start as usize] as usize;
            done[first_id] = true;
            raw_row_meta.push((idx as u32, start, poly.len() as u32));
        }

        let mut hit_cap = false;
        let mut hit_timeout = false;
        let mut q_head = 0usize;
        while q_head < queue.len() {
            if (q_head & 1023) == 0 {
                if deadline.is_some_and(|dl| Instant::now() >= dl) {
                    hit_timeout = true;
                    break;
                }
                let total_nnz = raw_col_ids.len();
                if monos.len() > cfg.max_cols_cap || total_nnz > cfg.max_nnz_cap {
                    hit_cap = true;
                    metrics.cap_reason = format!(
                        "symbolic preprocessing exceeded cap (cols={}, nnz={})",
                        monos.len(),
                        total_nnz
                    );
                    break;
                }
            }
            let id = queue[q_head];
            q_head += 1;
            if done[id as usize] {
                continue;
            }
            done[id as usize] = true;
            let (found_reducer, mult_opt) = {
                let mono = &monos[id as usize];
                let m_supp = mono.supp_mask(active_words);
                let red = if WORDS <= 32 {
                    let mut best_b = usize::MAX;
                    let mut rem = m_supp;
                    while rem != 0 {
                        let v = 127 - (rem.leading_zeros() as usize);
                        rem &= !(1u128 << v);
                        for &(i, s, wd, ud) in &lm_buckets[v] {
                            if i >= best_b {
                                break;
                            }
                            if (s & !m_supp) == 0
                                && wd <= mono.wdeg
                                && ud <= mono.udeg
                                && lms[i].divides(mono, active_words)
                            {
                                best_b = i;
                                break;
                            }
                        }
                    }
                    (best_b != usize::MAX).then_some(best_b)
                } else {
                    alive_lms
                        .iter()
                        .find(|&&(i, s, wd, ud)| {
                            (s & !m_supp) == 0
                                && wd <= mono.wdeg
                                && ud <= mono.udeg
                                && lms[i].divides(mono, active_words)
                        })
                        .map(|x| x.0)
                };
                if let Some(b_idx) = red {
                    (Some(b_idx), Some(mono.div_exact(lms[b_idx], active_words)))
                } else {
                    (None, None)
                }
            };
            if let (Some(b_idx), Some(mult)) = (found_reducer, mult_opt) {
                let poly = &basis[b_idx];
                reserve_gentle_u32(&mut raw_col_ids, poly.len());
                let start = raw_col_ids.len() as u32;
                poly.push_multiplied_ids(
                    mult,
                    active_words,
                    &mut interner,
                    &mut monos,
                    &mut done,
                    &mut queue,
                    &mut raw_col_ids,
                );
                raw_row_meta.push((b_idx as u32, start, poly.len() as u32));
            }
        }

        let total_nnz = raw_col_ids.len();
        if hit_timeout {
            metrics.max_rows = metrics.max_rows.max(raw_row_meta.len());
            metrics.max_cols = metrics.max_cols.max(monos.len());
            metrics.max_nnz = metrics.max_nnz.max(total_nnz);
            metrics.timed_out = true;
            break;
        }
        if hit_cap || monos.len() > cfg.max_cols_cap || total_nnz > cfg.max_nnz_cap {
            if metrics.cap_reason.is_empty() {
                metrics.cap_reason = format!(
                    "symbolic preprocessing exceeded cap (cols={}, nnz={})",
                    monos.len(),
                    total_nnz
                );
            }
            metrics.max_rows = metrics.max_rows.max(raw_row_meta.len());
            metrics.max_cols = metrics.max_cols.max(monos.len());
            metrics.max_nnz = metrics.max_nnz.max(total_nnz);
            metrics.capped = true;
            break;
        }

        let mut step_max_udeg = 0u32;
        let n_cols = monos.len();
        let n_rows = raw_row_meta.len();
        assert!(n_cols < IS_FREE_BIT as usize, "n_cols >= 2^31");

        col_order.clear();
        col_order.reserve(n_cols);
        for (id, m) in monos.iter().enumerate() {
            step_max_udeg = step_max_udeg.max(m.udeg);
            col_order.push((u32::MAX - m.wdeg, id as u32));
        }
        metrics.max_unweighted_deg = metrics.max_unweighted_deg.max(step_max_udeg);

        let cmp_cols = |a: &(u32, u32), b: &(u32, u32)| -> Ordering {
            match a.0.cmp(&b.0) {
                Ordering::Equal => {
                    monos[b.1 as usize].cmp_wgrevlex(&monos[a.1 as usize], active_words)
                }
                ord => ord,
            }
        };
        if cfg.parallel_la && n_cols >= 262_144 {
            col_order.par_sort_unstable_by(cmp_cols);
        } else {
            col_order.sort_unstable_by(cmp_cols);
        }

        col_of_id.clear();
        col_of_id.resize(n_cols, 0);
        for (col, &(_, id)) in col_order.iter().enumerate() {
            col_of_id[id as usize] = col as u32;
        }

        if cfg.parallel_la && total_nnz >= 4_000_000 {
            raw_col_ids.par_iter_mut().for_each(|id| {
                *id = col_of_id[*id as usize];
            });
        } else {
            for id in &mut raw_col_ids {
                *id = col_of_id[*id as usize];
            }
        }

        let (pair_meta, red_meta) = raw_row_meta.split_at(n_pair_rows);

        col_dispatch.clear();
        col_dispatch.resize(n_cols, NONE);
        for (k, &(_, start, _)) in red_meta.iter().enumerate() {
            let lead_col = raw_col_ids[start as usize] as usize;
            col_dispatch[lead_col] = k as u32;
        }

        input_lm.clear();
        input_lm.resize(n_cols, false);
        for &(_, start, _) in &raw_row_meta {
            let lead_col = raw_col_ids[start as usize] as usize;
            input_lm[lead_col] = true;
        }

        free_cols.clear();
        for (c, slot) in col_dispatch.iter_mut().enumerate() {
            if *slot == NONE {
                let fc = free_cols.len() as u32;
                *slot = IS_FREE_BIT | fc;
                free_cols.push(c as u32);
            }
        }
        let n_free = free_cols.len();

        metrics.steps += 1;
        metrics.max_rows = metrics.max_rows.max(n_rows);
        metrics.max_cols = metrics.max_cols.max(n_cols);
        metrics.max_free_cols = metrics.max_free_cols.max(n_free);
        metrics.max_nnz = metrics.max_nnz.max(total_nnz);

        pivot_at_free.clear();
        pivot_at_free.resize(n_free, NONE);
        piv_ranges.clear();
        piv_entries.clear();

        let abort_flag = AtomicBool::new(false);
        let hit_mem_cap = AtomicBool::new(false);
        const CHUNK: usize = 64;

        for chunk in pair_meta.chunks(CHUNK) {
            if piv_ranges.len() == n_free || n_free == 0 {
                break;
            }
            if deadline.is_some_and(|dl| Instant::now() >= dl) {
                abort_flag.store(true, AtomicOrd::Relaxed);
                break;
            }
            if piv_entries.len() > cfg.max_pivot_nnz_cap {
                hit_mem_cap.store(true, AtomicOrd::Relaxed);
                metrics.cap_reason = format!(
                    "sparse Schur pivot guard (pivot_nnz={}, n_free={})",
                    piv_entries.len(),
                    n_free,
                );
                break;
            }

            let reduce_one = |&(b_idx, start, len): &(u32, u32, u32)| -> Option<Vec<(u32, u32)>> {
                if abort_flag.load(AtomicOrd::Relaxed) {
                    return None;
                }
                if len == 0 {
                    return Some(Vec::new());
                }
                let r_cols = &raw_col_ids[(start as usize)..(start as usize + len as usize)];
                let r_coeffs = &basis_coeffs[b_idx as usize];
                TLS_SPARSE_ACC.with(|cell| {
                    let mut borrow = cell.borrow_mut();
                    let (col_acc, free_acc) = &mut *borrow;
                    col_acc.prepare(n_cols);
                    free_acc.prepare(n_free);

                    for (&c, &v) in r_cols.iter().zip(r_coeffs) {
                        col_acc.set_nonzero(c as usize, u64::from(v));
                    }
                    let mut local_ops = 0u64;
                    let mut step_checks = 0usize;
                    let mut cur_idx1 = (r_cols[0] as usize) >> 12;

                    while let Some((c, f)) = col_acc.next_and_clear(&mut cur_idx1, fp) {
                        step_checks += 1;
                        if (step_checks & 2047) == 0
                            && deadline.is_some_and(|dl| Instant::now() >= dl)
                        {
                            abort_flag.store(true, AtomicOrd::Relaxed);
                            col_acc.clear_all();
                            free_acc.clear_all();
                            return None;
                        }
                        if f == 0 {
                            continue;
                        }
                        let tag = col_dispatch[c];
                        if (tag & IS_FREE_BIT) != 0 {
                            free_acc.set_nonzero((tag & !IS_FREE_BIT) as usize, f);
                        } else {
                            let (rb_idx, rstart, rlen) = red_meta[tag as usize];
                            let red_cols = &raw_col_ids
                                [(rstart as usize + 1)..(rstart as usize + rlen as usize)];
                            let red_coeffs = &basis_coeffs[rb_idx as usize][1..];
                            col_acc.add_mul_zip(fp.p - f, red_cols, red_coeffs, overflow_guard, fp);
                            local_ops += red_cols.len() as u64;
                        }
                    }

                    let mut out_sparse = Vec::new();
                    let mut f_idx1 = 0usize;
                    while let Some((fc, f)) = free_acc.next_and_clear(&mut f_idx1, fp) {
                        step_checks += 1;
                        if (step_checks & 2047) == 0
                            && deadline.is_some_and(|dl| Instant::now() >= dl)
                        {
                            abort_flag.store(true, AtomicOrd::Relaxed);
                            free_acc.clear_all();
                            return None;
                        }
                        if f == 0 {
                            continue;
                        }
                        let pidx = pivot_at_free[fc];
                        if pidx != NONE {
                            let (ps, pe) = piv_ranges[pidx as usize];
                            let piv_tail = &piv_entries[(ps as usize + 1)..(pe as usize)];
                            free_acc.add_mul_slice(fp.p - f, piv_tail, overflow_guard, fp);
                            local_ops += piv_tail.len() as u64;
                        } else {
                            out_sparse.push((fc as u32, f as u32));
                        }
                    }

                    total_ops.fetch_add(local_ops, AtomicOrd::Relaxed);
                    Some(out_sparse)
                })
            };

            let use_par_chunk = cfg.parallel_la
                && chunk.len() >= 16
                && n_cols >= 4_096
                && (total_nnz >= 1_000_000 || piv_entries.len() >= 250_000);
            let chunk_res: Vec<Option<Vec<(u32, u32)>>> = if use_par_chunk {
                chunk.par_iter().map(reduce_one).collect()
            } else {
                chunk.iter().map(reduce_one).collect()
            };

            if abort_flag.load(AtomicOrd::Relaxed) {
                break;
            }

            let pivots_before = piv_ranges.len();
            let mut serial_ops = 0u64;

            for opt_row in chunk_res {
                let Some(mut row) = opt_row else { continue };
                if row.is_empty() {
                    continue;
                }

                if piv_ranges.len() > pivots_before
                    && row
                        .iter()
                        .any(|&(fc, _)| pivot_at_free[fc as usize] != NONE)
                {
                    serial_free_acc.prepare(n_free);
                    for &(fc, v) in &row {
                        serial_free_acc.set_nonzero(fc as usize, u64::from(v));
                    }
                    let mut f_idx1 = (row[0].0 as usize) >> 12;
                    row.clear();
                    while let Some((fc, f)) = serial_free_acc.next_and_clear(&mut f_idx1, fp) {
                        if f == 0 {
                            continue;
                        }
                        let pidx = pivot_at_free[fc];
                        if pidx != NONE {
                            let (ps, pe) = piv_ranges[pidx as usize];
                            let piv_tail = &piv_entries[(ps as usize + 1)..(pe as usize)];
                            serial_free_acc.add_mul_slice(fp.p - f, piv_tail, overflow_guard, fp);
                            serial_ops += piv_tail.len() as u64;
                        } else {
                            row.push((fc as u32, f as u32));
                        }
                    }
                    if row.is_empty() {
                        continue;
                    }
                }

                let lead_fc = row[0].0 as usize;
                let lead_val = row[0].1;
                if lead_val != 1 {
                    let inv = fp.inv(u64::from(lead_val));
                    row[0].1 = 1;
                    for (_, coeff) in &mut row[1..] {
                        *coeff = fp.mul(u64::from(*coeff), inv) as u32;
                    }
                    serial_ops += (row.len() - 1) as u64;
                }

                let new_pidx = piv_ranges.len() as u32;
                reserve_gentle_pair(&mut piv_entries, row.len());
                let ps = piv_entries.len() as u32;
                piv_entries.extend_from_slice(&row);
                let pe = piv_entries.len() as u32;
                piv_ranges.push((ps, pe));
                pivot_at_free[lead_fc] = new_pidx;

                if piv_entries.len() > cfg.max_pivot_nnz_cap {
                    hit_mem_cap.store(true, AtomicOrd::Relaxed);
                    metrics.cap_reason = format!(
                        "sparse Schur pivot guard (pivot_nnz={}, n_free={})",
                        piv_entries.len(),
                        n_free,
                    );
                    break;
                }

                if piv_ranges.len() == n_free {
                    break;
                }
            }
            total_ops.fetch_add(serial_ops, AtomicOrd::Relaxed);
        }

        metrics.max_pivot_nnz = metrics.max_pivot_nnz.max(piv_entries.len());

        // Release dead intermediate basis polynomials whose last critical pair just completed!
        for pr in &selected {
            pair_refcnt[pr.i] -= 1;
            pair_refcnt[pr.j] -= 1;
            if !alive[pr.i] && pair_refcnt[pr.i] == 0 && !basis_coeffs[pr.i].is_empty() {
                basis[pr.i].free_memory();
                basis_coeffs[pr.i] = Vec::new();
            }
            if !alive[pr.j] && pair_refcnt[pr.j] == 0 && !basis_coeffs[pr.j].is_empty() {
                basis[pr.j].free_memory();
                basis_coeffs[pr.j] = Vec::new();
            }
        }

        if hit_mem_cap.load(AtomicOrd::Relaxed) {
            metrics.capped = true;
            break;
        }
        if abort_flag.load(AtomicOrd::Relaxed) || deadline.is_some_and(|dl| Instant::now() >= dl) {
            metrics.timed_out = true;
            break;
        }

        let n_piv = piv_ranges.len();
        let mut found_unit = false;
        let mut productive_pidxs: Vec<u32> = Vec::new();
        for (pidx, &(ps, _)) in piv_ranges.iter().enumerate() {
            let lead_fc = piv_entries[ps as usize].0 as usize;
            let orig_col = free_cols[lead_fc] as usize;
            if !input_lm[orig_col] {
                let mono_id = col_order[orig_col].1 as usize;
                if monos[mono_id].udeg == 0 {
                    found_unit = true;
                    break;
                }
                productive_pidxs.push(pidx as u32);
            }
        }

        if found_unit {
            metrics.inconsistent = true;
            metrics.d_f4_weighted = metrics.d_f4_weighted.max(d);
            metrics.d_new_weighted = d;
            metrics.field_ops = total_ops.load(AtomicOrd::Relaxed);
            metrics.ms = t0.elapsed().as_secs_f64() * 1e3;
            metrics.basis_size = 1;
            return (vec![vec![(MonoW::one(), 1)]], metrics);
        }

        if productive_pidxs.is_empty() {
            continue;
        }

        let mut order: Vec<u32> = (0..n_piv as u32).collect();
        order.sort_unstable_by_key(|&pidx| piv_entries[piv_ranges[pidx as usize].0 as usize].0);

        let mut needed = vec![false; n_piv];
        for &pidx in &productive_pidxs {
            needed[pidx as usize] = true;
        }
        for &pidx_u32 in &order {
            let pidx = pidx_u32 as usize;
            if !needed[pidx] {
                continue;
            }
            let (ps, pe) = piv_ranges[pidx];
            for &(fc, _) in &piv_entries[(ps as usize + 1)..(pe as usize)] {
                let p2 = pivot_at_free[fc as usize];
                if p2 != NONE {
                    needed[p2 as usize] = true;
                }
            }
        }

        let mut rref_rows: Vec<Vec<(u32, u32)>> = vec![Vec::new(); n_piv];
        rref_acc.prepare(n_free);
        let mut b_ops = 0u64;
        let mut back_aborted = false;

        for (step_k, &pidx_u32) in order.iter().rev().enumerate() {
            let pidx = pidx_u32 as usize;
            if !needed[pidx] {
                continue;
            }
            if (step_k & 63) == 0 && deadline.is_some_and(|dl| Instant::now() >= dl) {
                back_aborted = true;
                break;
            }
            let (ps, pe) = piv_ranges[pidx];
            let lead_fc = piv_entries[ps as usize].0;
            let tail = &piv_entries[(ps as usize + 1)..(pe as usize)];
            for &(fc, v) in tail {
                let p2 = pivot_at_free[fc as usize];
                if p2 == NONE {
                    rref_acc.add_single(fc as usize, u64::from(v), overflow_guard, fp);
                } else {
                    let r2_tail = &rref_rows[p2 as usize][1..];
                    rref_acc.add_mul_slice(fp.p - u64::from(v), r2_tail, overflow_guard, fp);
                    b_ops += r2_tail.len() as u64;
                }
            }
            let mut out = Vec::new();
            out.push((lead_fc, 1u32));
            let mut idx1 = ((lead_fc as usize) + 1) >> 12;
            while let Some((fc, f)) = rref_acc.next_and_clear(&mut idx1, fp) {
                if f != 0 {
                    out.push((fc as u32, f as u32));
                }
            }
            rref_rows[pidx] = out;
        }
        total_ops.fetch_add(b_ops, AtomicOrd::Relaxed);

        if back_aborted {
            metrics.timed_out = true;
            break;
        }

        for (rrow, &(ps, _)) in rref_rows.iter_mut().zip(&piv_ranges) {
            if !rrow.is_empty() {
                let lead_fc = piv_entries[ps as usize].0 as usize;
                let orig_col = free_cols[lead_fc] as usize;
                if input_lm[orig_col] {
                    *rrow = Vec::new();
                }
            }
        }

        if !productive_pidxs.is_empty() {
            metrics.d_f4_weighted = metrics.d_f4_weighted.max(d);
            metrics.d_new_weighted = d;
            lms_dirty = true;
            let mut add_cnt = 0usize;
            let mut add_aborted = false;
            for &pidx_u32 in &order {
                let pidx = pidx_u32 as usize;
                let lead_fc = piv_entries[piv_ranges[pidx].0 as usize].0 as usize;
                let orig_col = free_cols[lead_fc] as usize;
                if input_lm[orig_col] {
                    continue;
                }
                if (add_cnt & 31) == 0 && deadline.is_some_and(|dl| Instant::now() >= dl) {
                    add_aborted = true;
                    break;
                }
                add_cnt += 1;
                let row = std::mem::take(&mut rref_rows[pidx]);
                let poly: WF4PolyW<WORDS> = row
                    .into_iter()
                    .map(|(fc, v)| {
                        let oc = free_cols[fc as usize] as usize;
                        let mid = col_order[oc].1 as usize;
                        (monos[mid], v)
                    })
                    .collect();
                add_poly(
                    poly,
                    &mut basis,
                    &mut basis_coeffs,
                    &mut lms,
                    &mut lm_supps,
                    &mut alive,
                    &mut pair_refcnt,
                    &mut pairs,
                    &mut next_pair_seq,
                    &mut pairs_dirty,
                    &mut gm_div_buckets,
                    &mut metrics,
                );
            }
            drop(rref_rows);
            for ((bp, coeffs), (&is_alive, &rc)) in basis
                .iter_mut()
                .zip(basis_coeffs.iter_mut())
                .zip(alive.iter().zip(pair_refcnt.iter()))
            {
                if !is_alive && rc == 0 && !coeffs.is_empty() {
                    bp.free_memory();
                    *coeffs = Vec::new();
                }
            }
            if add_aborted {
                metrics.timed_out = true;
                break;
            }
        }
        if raw_col_ids.capacity() > (1usize << 26) && total_nnz < (1usize << 22) {
            raw_col_ids = Vec::with_capacity(1usize << 22);
        }
        if piv_entries.capacity() > (1usize << 24) {
            piv_entries = Vec::new();
        }
    }

    if metrics.timed_out || metrics.capped {
        metrics.field_ops = total_ops.load(AtomicOrd::Relaxed);
        metrics.ms = t0.elapsed().as_secs_f64() * 1e3;
        metrics.basis_size = alive.iter().filter(|&&a| a).count();
        return (Vec::new(), metrics);
    }

    drop(interner);
    drop(monos);
    drop(done);
    drop(queue);
    drop(selected);
    drop(raw_row_meta);
    drop(raw_col_ids);
    drop(col_order);
    drop(col_of_id);
    drop(col_dispatch);
    drop(input_lm);
    drop(free_cols);
    drop(pivot_at_free);
    drop(piv_ranges);
    drop(piv_entries);

    let mut kept: Vec<WF4PolyW<WORDS>> = basis
        .into_iter()
        .zip(basis_coeffs)
        .zip(alive)
        .filter_map(|((f, coeffs), a)| a.then(|| f.to_wf4poly::<WORDS>(&coeffs)))
        .collect();
    kept.sort_by(|a, b| a[0].0.cmp_wgrevlex(&b[0].0, active_words));
    interreduce_basis_w(&mut kept, fp, active_words, &total_ops);

    metrics.field_ops = total_ops.load(AtomicOrd::Relaxed);
    metrics.ms = t0.elapsed().as_secs_f64() * 1e3;
    metrics.basis_size = kept.len();
    (kept, metrics)
}

#[derive(Clone, Copy)]
struct HeapTerm<const WORDS: usize> {
    m: MonoW<WORDS>,
    c: u32,
}

impl<const WORDS: usize> PartialEq for HeapTerm<WORDS> {
    #[inline(always)]
    fn eq(&self, other: &Self) -> bool {
        self.m == other.m
    }
}

impl<const WORDS: usize> Eq for HeapTerm<WORDS> {}

impl<const WORDS: usize> PartialOrd for HeapTerm<WORDS> {
    #[inline(always)]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl<const WORDS: usize> Ord for HeapTerm<WORDS> {
    #[inline(always)]
    fn cmp(&self, other: &Self) -> Ordering {
        self.m.cmp_wgrevlex(&other.m, WORDS)
    }
}

/// `O(nnz log nnz)` max-heap tail interreduction with `u128` `supp_mask` prefiltering.
fn interreduce_basis_w<const WORDS: usize>(
    basis: &mut [WF4PolyW<WORDS>],
    fp: Barrett,
    active_words: usize,
    total_ops: &AtomicU64,
) {
    let p = fp.p as u32;
    let mut ops = 0u64;
    let supps: Vec<u128> = basis
        .iter()
        .map(|g| g[0].0.supp_mask(active_words))
        .collect();
    let mut heap: BinaryHeap<HeapTerm<WORDS>> = BinaryHeap::new();

    for i in 1..basis.len() {
        let (earlier, rest) = basis.split_at_mut(i);
        let target = &mut rest[0];
        if target.len() <= 1 {
            continue;
        }

        let any_reducible = target[1..].iter().any(|&(tm, _)| {
            let t_supp = tm.supp_mask(active_words);
            earlier.iter().enumerate().any(|(j, g)| {
                (supps[j] & !t_supp) == 0
                    && g[0].0.wdeg <= tm.wdeg
                    && g[0].0.udeg <= tm.udeg
                    && g[0].0.divides(&tm, active_words)
            })
        });
        if !any_reducible {
            continue;
        }

        heap.clear();
        for &(m, c) in &target[1..] {
            heap.push(HeapTerm { m, c });
        }
        let mut out: WF4PolyW<WORDS> = Vec::with_capacity(target.len());
        out.push(target[0]);

        while let Some(top) = heap.pop() {
            let tm = top.m;
            let mut tc = top.c;
            while let Some(nxt) = heap.peek() {
                if nxt.m == tm {
                    let s = tc + nxt.c;
                    tc = if s >= p { s - p } else { s };
                    heap.pop();
                } else {
                    break;
                }
            }
            if tc == 0 {
                continue;
            }
            let t_supp = tm.supp_mask(active_words);
            if let Some((_, red)) = earlier.iter().enumerate().find(|&(j, g)| {
                (supps[j] & !t_supp) == 0
                    && g[0].0.wdeg <= tm.wdeg
                    && g[0].0.udeg <= tm.udeg
                    && g[0].0.divides(&tm, active_words)
            }) {
                let mult = tm.div_exact(red[0].0, active_words);
                let neg = p - tc;
                for &(rm, rc) in &red[1..] {
                    let v = fp.mul(u64::from(neg), u64::from(rc)) as u32;
                    if v != 0 {
                        heap.push(HeapTerm {
                            m: rm.mul(mult, active_words),
                            c: v,
                        });
                        ops += 1;
                    }
                }
            } else {
                out.push((tm, tc));
            }
        }
        *target = out;
    }
    total_ops.fetch_add(ops, AtomicOrd::Relaxed);
}

/// Reduce `poly` modulo reduced Gröbner basis `gb` via max-heap + `u128` `supp_mask`.
fn normal_form_wf4(
    poly: WF4Poly,
    gb: &[WF4Poly],
    gb_supps: &[u128],
    fp: Barrett,
    active_words: usize,
) -> WF4Poly {
    let p = fp.p as u32;
    let mut heap: BinaryHeap<HeapTerm<PUBLIC_WORDS>> = BinaryHeap::with_capacity(poly.len());
    for (m, c) in poly {
        let c = c % p;
        if c != 0 {
            heap.push(HeapTerm { m, c });
        }
    }
    let mut out: WF4Poly = Vec::new();
    while let Some(top) = heap.pop() {
        let lm = top.m;
        let mut lc = top.c;
        while let Some(nxt) = heap.peek() {
            if nxt.m == lm {
                let s = lc + nxt.c;
                lc = if s >= p { s - p } else { s };
                heap.pop();
            } else {
                break;
            }
        }
        if lc == 0 {
            continue;
        }
        let l_supp = lm.supp_mask(active_words);
        if let Some((_, red)) = gb.iter().enumerate().find(|&(j, g)| {
            (gb_supps[j] & !l_supp) == 0
                && g[0].0.wdeg <= lm.wdeg
                && g[0].0.udeg <= lm.udeg
                && g[0].0.divides(&lm, active_words)
        }) {
            let mult = lm.div_exact(red[0].0, active_words);
            let neg = p - lc;
            for &(rm, rc) in &red[1..] {
                let v = fp.mul(u64::from(neg), u64::from(rc)) as u32;
                if v != 0 {
                    heap.push(HeapTerm {
                        m: rm.mul(mult, active_words),
                        c: v,
                    });
                }
            }
        } else {
            out.push((lm, lc));
        }
    }
    out
}

// ── Krylov Normal-Form Quotient Rootfinder & Curve Witness Solver ─────

fn eval_wf4poly(f: &WF4Poly, vals: &[u64], p: u64) -> u64 {
    let mut acc = 0u64;
    for &(m, c) in f {
        let mut t = u64::from(c);
        for (i, &v) in vals.iter().enumerate() {
            let e = m.exp(i);
            if e == 1 {
                t = mulm(t, v, p);
            } else if e > 1 {
                t = mulm(t, powm(v, u64::from(e), p), p);
            }
        }
        acc = addm(acc, t, p);
    }
    acc
}

fn krylov_minpoly_dense(mat: &[u64], s: usize, seed_idx: usize, p: u64) -> Vec<u64> {
    let mut rref_pivots: Vec<(usize, Vec<u64>, Vec<u64>)> = Vec::with_capacity(s);
    let mut cur_vec = vec![0u64; s];
    cur_vec[seed_idx] = 1;

    for step in 0..=s {
        let mut vec_d = cur_vec.clone();
        let mut comb = vec![0u64; step + 1];
        comb[step] = 1;

        for (pc, prow, pcomb) in &rref_pivots {
            let f = vec_d[*pc];
            if f != 0 {
                for j in *pc..s {
                    vec_d[j] = subm(vec_d[j], mulm(f, prow[j], p), p);
                }
                for (j, &cv) in pcomb.iter().enumerate() {
                    comb[j] = subm(comb[j], mulm(f, cv, p), p);
                }
            }
        }

        if let Some(lead) = vec_d.iter().position(|&v| v != 0) {
            let inv = invm(vec_d[lead], p);
            for x in &mut vec_d[lead..] {
                *x = mulm(*x, inv, p);
            }
            for x in &mut comb {
                *x = mulm(*x, inv, p);
            }
            let ins = rref_pivots.partition_point(|(pc, _, _)| *pc < lead);
            rref_pivots.insert(ins, (lead, vec_d, comb));
        } else {
            return comb;
        }

        if step < s {
            let mut nxt = vec![0u64; s];
            for r in 0..s {
                let mut acc = 0u64;
                let row_off = r * s;
                for c in 0..s {
                    if cur_vec[c] != 0 && mat[row_off + c] != 0 {
                        acc = addm(acc, mulm(mat[row_off + c], cur_vec[c], p), p);
                    }
                }
                nxt[r] = acc;
            }
            cur_vec = nxt;
        }
    }
    vec![1]
}

fn rref_columns_fp(mut cols: Vec<Vec<u64>>, d: usize, p: u64) -> (Vec<Vec<u64>>, Vec<usize>) {
    let mut piv_rows = Vec::with_capacity(cols.len());
    let mut c_idx = 0usize;
    for r in 0..d {
        if c_idx >= cols.len() {
            break;
        }
        let Some(hit) = (c_idx..cols.len()).find(|&k| cols[k][r] != 0) else {
            continue;
        };
        cols.swap(c_idx, hit);
        let inv = invm(cols[c_idx][r], p);
        for v in &mut cols[c_idx][r..d] {
            *v = mulm(*v, inv, p);
        }
        let pcol = cols[c_idx].clone();
        for (k, col_vec) in cols.iter_mut().enumerate() {
            if k != c_idx && col_vec[r] != 0 {
                let f = col_vec[r];
                for (slot, &pv) in col_vec[r..d].iter_mut().zip(&pcol[r..d]) {
                    *slot = subm(*slot, mulm(f, pv, p), p);
                }
            }
        }
        piv_rows.push(r);
        c_idx += 1;
    }
    cols.truncate(c_idx);
    (cols, piv_rows)
}

fn nullspace_dense_fp(mat: &[u64], s: usize, p: u64) -> Vec<Vec<u64>> {
    let mut rows: Vec<Vec<u64>> = (0..s).map(|r| mat[r * s..(r + 1) * s].to_vec()).collect();
    let mut piv_col_of_row: Vec<usize> = Vec::new();
    let mut is_piv_col = vec![false; s];
    let mut r = 0usize;
    for col in 0..s {
        if let Some(hit) = (r..s).find(|&i| rows[i][col] != 0) {
            rows.swap(r, hit);
            let inv = invm(rows[r][col], p);
            for v in &mut rows[r][col..s] {
                *v = mulm(*v, inv, p);
            }
            let prow = rows[r].clone();
            for (i, row) in rows.iter_mut().enumerate() {
                if i != r && row[col] != 0 {
                    let f = row[col];
                    for (slot, &pv) in row[col..s].iter_mut().zip(&prow[col..s]) {
                        *slot = subm(*slot, mulm(f, pv, p), p);
                    }
                }
            }
            piv_col_of_row.push(col);
            is_piv_col[col] = true;
            r += 1;
        }
    }
    let mut basis = Vec::new();
    for free_c in 0..s {
        if !is_piv_col[free_c] {
            let mut v = vec![0u64; s];
            v[free_c] = 1;
            for (ri, &pc) in piv_col_of_row.iter().enumerate() {
                v[pc] = negm(rows[ri][free_c], p);
            }
            basis.push(v);
        }
    }
    basis
}

/// Extract all $\mathbb{F}_p$-rational solutions of a zero-dimensional Gröbner basis
/// `gb` ordered in `wdegrevlex(weights)` via commuting quotient multiplication matrices
/// (zero recursive F4 solves). Returns `(qdim, solutions)`.
pub fn extract_fp_solutions_from_gb(
    gb: &[WF4Poly],
    weights: &[u32],
    p: u64,
) -> (Option<usize>, Vec<Vec<u64>>) {
    let n_vars = weights.len();
    let fp = Barrett::new(p);
    if gb.iter().any(|g| !g.is_empty() && g[0].0.udeg == 0) {
        return (Some(0), Vec::new());
    }
    if n_vars == 0 {
        return (Some(1), vec![Vec::new()]);
    }
    let leaders: Vec<Vec<u16>> = gb.iter().map(|g| g[0].0.to_exps(n_vars)).collect();
    let Some(qdim) = compute_staircase_qdim(&leaders, n_vars, 4096) else {
        return (None, Vec::new());
    };
    if qdim == 0 {
        return (Some(0), Vec::new());
    }

    // 1. Fast Gauss-Jordan linear shortcut when qdim == 1.
    let mut lin_rows: Vec<Vec<u64>> = Vec::new();
    for g in gb {
        if !g.is_empty() && g[0].0.udeg == 1 && g.iter().all(|(m, _)| m.udeg <= 1) {
            let mut row = vec![0u64; n_vars + 1];
            for &(m, c) in g {
                if m.udeg == 0 {
                    row[n_vars] = subm(row[n_vars], u64::from(c), p);
                } else if let Some(vi) = (0..n_vars).find(|&i| m.exp(i) == 1) {
                    row[vi] = addm(row[vi], u64::from(c), p);
                }
            }
            lin_rows.push(row);
        }
    }
    if lin_rows.len() >= n_vars {
        let mut r = 0usize;
        for col in 0..n_vars {
            if let Some(piv) = (r..lin_rows.len()).find(|&i| lin_rows[i][col] != 0) {
                lin_rows.swap(r, piv);
                let inv = invm(lin_rows[r][col], p);
                for v in &mut lin_rows[r][col..=n_vars] {
                    *v = mulm(*v, inv, p);
                }
                let prow = lin_rows[r].clone();
                for (i, row) in lin_rows.iter_mut().enumerate() {
                    if i != r && row[col] != 0 {
                        let f = row[col];
                        for (slot, &pv) in row[col..=n_vars].iter_mut().zip(&prow[col..=n_vars]) {
                            *slot = subm(*slot, mulm(f, pv, p), p);
                        }
                    }
                }
                r += 1;
            }
        }
        if r == n_vars {
            let cand: Vec<u64> = (0..n_vars).map(|i| lin_rows[i][n_vars]).collect();
            let sols = if gb.iter().all(|g| eval_wf4poly(g, &cand, p) == 0) {
                vec![cand]
            } else {
                Vec::new()
            };
            return (Some(qdim), sols);
        }
    }

    // 2. Build standard-monomial staircase and evaluation multiplication matrices C_j.
    let aw = n_vars.div_ceil(4).max(1);
    let mut staircase: Vec<Mono72W> = vec![Mono72W::one()];
    let mut mono_idx: FastMap<Mono72W, usize> = FastMap::default();
    mono_idx.insert(Mono72W::one(), 0);
    let mut head = 0usize;
    while head < staircase.len() && staircase.len() <= 512 {
        let cur = staircase[head];
        head += 1;
        for j in 0..n_vars {
            let mut exps = cur.to_exps(n_vars);
            exps[j] += 1;
            let nxt = Mono72W::from_exps(&exps, weights);
            if mono_idx.contains_key(&nxt) || gb.iter().any(|g| g[0].0.divides(&nxt, aw)) {
                continue;
            }
            let idx = staircase.len();
            staircase.push(nxt);
            mono_idx.insert(nxt, idx);
        }
    }
    let d = staircase.len();
    if d > 512 {
        return (Some(qdim), Vec::new());
    }

    let gb_supps: Vec<u128> = gb.iter().map(|g| g[0].0.supp_mask(aw)).collect();

    let mut c_mats: Vec<Vec<u64>> = Vec::with_capacity(n_vars);
    for j in 0..n_vars {
        let mut vj_exps = vec![0u16; n_vars];
        vj_exps[j] = 1;
        let vj_mono = Mono72W::from_exps(&vj_exps, weights);
        let mut mat = vec![0u64; d * d];
        for (k, &sm) in staircase.iter().enumerate() {
            let prod = sm.mul(vj_mono, aw);
            if let Some(&pos) = mono_idx.get(&prod) {
                mat[k * d + pos] = 1;
            } else {
                let nf = normal_form_wf4(vec![(prod, 1)], gb, &gb_supps, fp, aw);
                for (rm, rc) in nf {
                    if let Some(&pos) = mono_idx.get(&rm) {
                        mat[k * d + pos] = u64::from(rc);
                    }
                }
            }
        }
        c_mats.push(mat);
    }

    // 3. Simultaneous eigenspace splitting across j = 0..n_vars.
    let init_cols: Vec<Vec<u64>> = (0..d)
        .map(|i| {
            let mut v = vec![0u64; d];
            v[i] = 1;
            v
        })
        .collect();
    let init_pivs: Vec<usize> = (0..d).collect();
    let mut out_sols: Vec<Vec<u64>> = Vec::new();

    #[allow(clippy::too_many_arguments)]
    fn split_eigenspaces(
        j: usize,
        cols: Vec<Vec<u64>>,
        piv_rows: Vec<usize>,
        c_mats: &[Vec<u64>],
        gb: &[WF4Poly],
        d: usize,
        p: u64,
        out: &mut Vec<Vec<u64>>,
    ) {
        let s = cols.len();
        if s == 0 {
            return;
        }
        if s == 1 || j == c_mats.len() {
            if s != 1 || cols[0][0] == 0 {
                return;
            }
            let inv0 = invm(cols[0][0], p);
            let u: Vec<u64> = cols[0].iter().map(|&x| mulm(x, inv0, p)).collect();
            let cand: Vec<u64> = c_mats
                .iter()
                .map(|cm| {
                    let mut acc = 0u64;
                    for (r, &ur) in u.iter().enumerate() {
                        if ur != 0 && cm[r] != 0 {
                            acc = addm(acc, mulm(cm[r], ur, p), p);
                        }
                    }
                    acc
                })
                .collect();
            if gb.iter().all(|g| eval_wf4poly(g, &cand, p) == 0) {
                out.push(cand);
            }
            return;
        }

        // Restrict C_j to span(cols): C_j * cols[b] = sum_a m_bar[a, b] * cols[a].
        let cm = &c_mats[j];
        let mut m_bar = vec![0u64; s * s];
        for b in 0..s {
            let ub = &cols[b];
            for (a, &pr) in piv_rows.iter().enumerate() {
                let row_off = pr * d;
                let mut acc = 0u64;
                for r in 0..d {
                    if ub[r] != 0 && cm[row_off + r] != 0 {
                        acc = addm(acc, mulm(cm[row_off + r], ub[r], p), p);
                    }
                }
                m_bar[a * s + b] = acc;
            }
        }

        // Fast scalar-matrix check: if m_bar == lambda * I_s, no splitting occurs on var j.
        let lam0 = m_bar[0];
        let is_scalar =
            (0..s).all(|a| (0..s).all(|b| m_bar[a * s + b] == if a == b { lam0 } else { 0 }));
        if is_scalar {
            split_eigenspaces(j + 1, cols, piv_rows, c_mats, gb, d, p, out);
            return;
        }

        let mut eigs = Vec::new();
        let mut dummy_muls = 0u64;
        for seed_idx in 0..s {
            let mp = krylov_minpoly_dense(&m_bar, s, seed_idx, p);
            let rts = poly_roots_fp_counted(
                &mp,
                p,
                0xA1A2_2026 ^ ((j as u64) << 8) ^ (seed_idx as u64),
                &mut dummy_muls,
            );
            eigs.extend(rts);
        }
        eigs.sort_unstable();
        eigs.dedup();

        for lam in eigs {
            let mut shifted = m_bar.clone();
            for a in 0..s {
                shifted[a * s + a] = subm(shifted[a * s + a], lam, p);
            }
            let z_basis = nullspace_dense_fp(&shifted, s, p);
            if z_basis.is_empty() {
                continue;
            }
            let sub_cols: Vec<Vec<u64>> = z_basis
                .into_iter()
                .map(|z| {
                    let mut v = vec![0u64; d];
                    for (b, &zb) in z.iter().enumerate() {
                        if zb != 0 {
                            for (r, &ub_r) in cols[b].iter().enumerate() {
                                if ub_r != 0 {
                                    v[r] = addm(v[r], mulm(zb, ub_r, p), p);
                                }
                            }
                        }
                    }
                    v
                })
                .collect();
            let (r_cols, r_pivs) = rref_columns_fp(sub_cols, d, p);
            split_eigenspaces(j + 1, r_cols, r_pivs, c_mats, gb, d, p, out);
        }
    }

    split_eigenspaces(0, init_cols, init_pivs, &c_mats, gb, d, p, &mut out_sols);
    out_sols.sort();
    out_sols.dedup();
    (Some(qdim), out_sols)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RrSolveStatus {
    Sat,
    UnSat,
    TimedOut,
    Capped,
}

#[derive(Clone, Debug)]
pub struct RrSolveOutcome {
    pub status: RrSolveStatus,
    pub metrics: WF4Metrics,
    pub qdim: Option<usize>,
    pub fp_solutions: Vec<Vec<u64>>,
    pub curve_witnesses: Vec<Vec<RrAffinePt>>,
}

/// End-to-end solver: runs Sparse-Bitset Weighted F4 under `scheme`, extracts all
/// $\mathbb{F}_p$-rational roots via Krylov quotient multiplication matrices, and
/// verifies every candidate decomposition $\sum_{i=1}^m P_i = R$ directly on $E(\mathbb{F}_p)$.
pub fn solve_rr_tower_system(
    sys: &BuiltRrSystem,
    scheme: RrWeightScheme,
    cfg: &WF4Config,
) -> RrSolveOutcome {
    let weights = sys.compute_weights(scheme);
    let res = wf4_solve_gb(&sys.eqs, &weights, sys.p, cfg);
    if res.metrics.timed_out {
        return RrSolveOutcome {
            status: RrSolveStatus::TimedOut,
            metrics: res.metrics,
            qdim: None,
            fp_solutions: Vec::new(),
            curve_witnesses: Vec::new(),
        };
    }
    if res.metrics.capped {
        return RrSolveOutcome {
            status: RrSolveStatus::Capped,
            metrics: res.metrics,
            qdim: None,
            fp_solutions: Vec::new(),
            curve_witnesses: Vec::new(),
        };
    }
    if res.metrics.inconsistent {
        return RrSolveOutcome {
            status: RrSolveStatus::UnSat,
            metrics: res.metrics,
            qdim: Some(0),
            fp_solutions: Vec::new(),
            curve_witnesses: Vec::new(),
        };
    }

    let (qdim, fp_solutions) = extract_fp_solutions_from_gb(&res.basis, &weights, sys.p);
    let mut curve_witnesses = Vec::new();
    for sol in &fp_solutions {
        let pts = sys
            .verify_solution_on_curve(sol)
            .expect("extracted F_p root of RR tower system failed curve check");
        curve_witnesses.push(pts);
    }
    curve_witnesses.sort();
    curve_witnesses.dedup();
    let status = if curve_witnesses.is_empty() {
        RrSolveStatus::UnSat
    } else {
        RrSolveStatus::Sat
    };

    RrSolveOutcome {
        status,
        metrics: res.metrics,
        qdim,
        fp_solutions,
        curve_witnesses,
    }
}

// ── Unit Tests ────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    fn test_cfg() -> WF4Config {
        WF4Config {
            max_wdegree: 4096,
            stop_after_wdeg: None,
            max_cols_cap: 100_000,
            max_nnz_cap: 20_000_000,
            max_pivot_nnz_cap: 20_000_000,
            budget: Some(Duration::from_secs(15)),
            parallel_la: false,
        }
    }

    fn cap_d4_cfg() -> WF4Config {
        WF4Config {
            max_wdegree: 4,
            ..test_cfg()
        }
    }

    fn sat_d4_cfg() -> WF4Config {
        WF4Config {
            stop_after_wdeg: Some(4),
            ..test_cfg()
        }
    }

    fn fixture_65537() -> (
        RrCurve,
        RrAffinePt,
        BTreeMap<usize, KummerTower>,
        BTreeMap<usize, DicksonTower>,
    ) {
        let p = 65537u64;
        // Deterministic prime-order curve E / F_65537 : y^2 = x^3 - 3x + 5 (#E = 65651 prime).
        let curve = RrCurve::new(p, p - 3, 5).unwrap();
        let gen_g = (1..200u64)
            .find_map(|x| curve.lift_x(x).filter(|pt| pt.y != 0))
            .unwrap();
        let (_, kummer_map) = build_nested_kummer_towers(&curve, 5).unwrap();
        let (_, dickson_map) = build_nested_dickson_towers(&curve, 5).unwrap();
        (curve, gen_g, kummer_map, dickson_map)
    }

    #[test]
    fn kummer_m4_t3_and_m5_t3_laurent_degree_drop_and_witness() {
        let (curve, gen_g, kummer_map, _) = fixture_65537();
        let kt3 = &kummer_map[&3];
        let cfg = test_cfg();
        let cfg_d4 = cap_d4_cfg();

        for &m in &[4usize, 5usize] {
            let (pl_opt, un_pt, certified) = sample_cell_targets(&curve, gen_g, &kt3.v, m, 0x1111);
            assert!(certified);
            let (pl_pt, mut planted_pts) = pl_opt.expect("planted Kummer target");
            planted_pts.sort();

            // Forward PrunedExact cannot close at degree <= 4 (requires D_F4 = 5).
            let sys_pruned_un = build_rr_tower_system(
                &curve,
                RrTowerRef::Kummer(kt3),
                un_pt,
                m,
                RrTowerEncoding::PrunedExact,
            )
            .unwrap();
            let out_pruned_d4 =
                solve_rr_tower_system(&sys_pruned_un, RrWeightScheme::UniformDrl, &cfg_d4);
            assert_eq!(out_pruned_d4.status, RrSolveStatus::Capped);
            assert!(!out_pruned_d4.metrics.inconsistent);
            if m == 4 {
                let out_pruned_full =
                    solve_rr_tower_system(&sys_pruned_un, RrWeightScheme::UniformDrl, &cfg);
                assert_eq!(out_pruned_full.status, RrSolveStatus::UnSat);
                assert_eq!(out_pruned_full.metrics.d_f4_weighted, 5);
            }

            let encs: &[RrTowerEncoding] = if m == 4 {
                &[
                    RrTowerEncoding::LaurentMitM,
                    RrTowerEncoding::LaurentRadix4MitM,
                ]
            } else {
                &[RrTowerEncoding::LaurentRadix4MitM]
            };
            for &enc in encs {
                let sys_pl =
                    build_rr_tower_system(&curve, RrTowerRef::Kummer(kt3), pl_pt, m, enc).unwrap();
                let out_pl =
                    solve_rr_tower_system(&sys_pl, RrWeightScheme::UniformDrl, &sat_d4_cfg());
                assert_eq!(out_pl.status, RrSolveStatus::Sat);
                assert_eq!(
                    out_pl.metrics.d_f4_weighted,
                    4,
                    "{} failed 5->4 drop at Kummer ({m},3)",
                    enc.name()
                );
                assert!(out_pl.curve_witnesses.contains(&planted_pts));

                let sys_un =
                    build_rr_tower_system(&curve, RrTowerRef::Kummer(kt3), un_pt, m, enc).unwrap();
                let out_un = solve_rr_tower_system(&sys_un, RrWeightScheme::UniformDrl, &cfg);
                assert_eq!(out_un.status, RrSolveStatus::UnSat);
                assert!(out_un.metrics.inconsistent);
                assert_eq!(out_un.qdim, Some(0));
                assert_eq!(out_un.metrics.d_f4_weighted, 4);
            }
        }
    }

    #[test]
    fn dickson_m4_t3_cayley_veluized_degree_drop_and_witness() {
        let (curve, gen_g, _, dickson_map) = fixture_65537();
        let dt3 = &dickson_map[&3];
        let cfg = test_cfg();
        let cfg_d4 = cap_d4_cfg();

        let (pl_opt, un_pt, certified) = sample_cell_targets(&curve, gen_g, &dt3.v, 4, 0x2222);
        assert!(certified);
        let (pl_pt, mut planted_pts) = pl_opt.expect("planted Dickson target");
        planted_pts.sort();

        // Forward PrunedExact on Dickson (4, 3) cannot close at degree <= 4 (requires D_F4 = 5).
        let sys_pruned_un = build_rr_tower_system(
            &curve,
            RrTowerRef::Dickson(dt3),
            un_pt,
            4,
            RrTowerEncoding::PrunedExact,
        )
        .unwrap();
        let out_pruned_d4 =
            solve_rr_tower_system(&sys_pruned_un, RrWeightScheme::UniformDrl, &cfg_d4);
        assert_eq!(out_pruned_d4.status, RrSolveStatus::Capped);
        assert!(!out_pruned_d4.metrics.inconsistent);

        let sys_cayley = build_rr_tower_system(
            &curve,
            RrTowerRef::Dickson(dt3),
            pl_pt,
            4,
            RrTowerEncoding::CayleyVeluized,
        )
        .unwrap();
        let out_cayley =
            solve_rr_tower_system(&sys_cayley, RrWeightScheme::UniformDrl, &sat_d4_cfg());
        assert_eq!(out_cayley.status, RrSolveStatus::Sat);
        assert_eq!(out_cayley.metrics.d_f4_weighted, 4);
        assert!(out_cayley.curve_witnesses.contains(&planted_pts));

        let sys_cayley_un = build_rr_tower_system(
            &curve,
            RrTowerRef::Dickson(dt3),
            un_pt,
            4,
            RrTowerEncoding::CayleyVeluized,
        )
        .unwrap();
        let out_cayley_un = solve_rr_tower_system(&sys_cayley_un, RrWeightScheme::UniformDrl, &cfg);
        assert_eq!(out_cayley_un.status, RrSolveStatus::UnSat);
        assert!(out_cayley_un.metrics.inconsistent);
        assert_eq!(out_cayley_un.metrics.d_f4_weighted, 4);
    }

    #[test]
    fn kummer_m2_t5_laurent_and_two_torsion_target_drops() {
        let (curve, gen_g, kummer_map, _) = fixture_65537();
        let kt5 = &kummer_map[&5];
        let cfg = test_cfg();

        // 1. Generic non-2-torsion target at (m = 2, t = 5): PrunedExact D = 4, LaurentMitM D = 3.
        let (pl_opt, _, _) = sample_cell_targets(&curve, gen_g, &kt5.v, 2, 0x3333);
        let (pl_pt, mut planted_pts) = pl_opt.expect("planted (2,5)");
        planted_pts.sort();

        let sys_fwd = build_rr_tower_system(
            &curve,
            RrTowerRef::Kummer(kt5),
            pl_pt,
            2,
            RrTowerEncoding::PrunedExact,
        )
        .unwrap();
        let out_fwd = solve_rr_tower_system(&sys_fwd, RrWeightScheme::UniformDrl, &cfg);
        assert_eq!(out_fwd.status, RrSolveStatus::Sat);
        assert_eq!(out_fwd.metrics.d_f4_weighted, 4);

        let sys_laur = build_rr_tower_system(
            &curve,
            RrTowerRef::Kummer(kt5),
            pl_pt,
            2,
            RrTowerEncoding::LaurentMitM,
        )
        .unwrap();
        let out_laur = solve_rr_tower_system(&sys_laur, RrWeightScheme::UniformDrl, &cfg);
        assert_eq!(out_laur.status, RrSolveStatus::Sat);
        assert_eq!(out_laur.metrics.d_f4_weighted, 3);
        assert!(out_laur.curve_witnesses.contains(&planted_pts));

        // 2. 2-torsion target y_R = 0 on E_2: y^2 = (x - 7)(x^2 + 7x + 3) = x^3 - 46x - 21 mod 65537.
        let p = 65537u64;
        let curve_2tor = RrCurve::new(p, p - 46, p - 21).unwrap();
        let r_2tor = RrAffinePt::new(7, 0);
        assert!(curve_2tor.is_on_curve(r_2tor));
        let sys_2tor = build_rr_tower_system(
            &curve_2tor,
            RrTowerRef::Kummer(kt5),
            r_2tor,
            2,
            RrTowerEncoding::PrunedExact,
        )
        .unwrap();
        let out_2tor = solve_rr_tower_system(&sys_2tor, RrWeightScheme::UniformDrl, &cfg);
        assert_eq!(out_2tor.metrics.d_f4_weighted, 3);
        assert!(out_2tor.metrics.max_cols * 3 < out_fwd.metrics.max_cols);
    }

    #[test]
    fn weighted_radix4_poletower_and_exp12pow2_compression() {
        let (curve, gen_g, kummer_map, _) = fixture_65537();
        let cfg = test_cfg();
        let cfg_d4 = cap_d4_cfg();

        for &(m, t) in &[(3usize, 4usize), (4usize, 3usize)] {
            let kt = &kummer_map[&t];
            let (pl_opt, un_pt, _) = sample_cell_targets(&curve, gen_g, &kt.v, m, 0x4444);
            let (pl_pt, mut planted_pts) = pl_opt.expect("planted weighted cell");
            planted_pts.sort();

            let sys_pl = build_rr_tower_system(
                &curve,
                RrTowerRef::Kummer(kt),
                pl_pt,
                m,
                RrTowerEncoding::Radix4Quad,
            )
            .unwrap();
            let out_exp = solve_rr_tower_system(&sys_pl, RrWeightScheme::Exp12Pow2, &cfg);
            let out_pole = solve_rr_tower_system(&sys_pl, RrWeightScheme::PoleTowerExact, &cfg);

            assert_eq!(out_exp.status, RrSolveStatus::Sat);
            assert_eq!(out_pole.status, RrSolveStatus::Sat);
            assert!(out_exp.metrics.d_new_weighted <= 5);
            assert!(out_pole.metrics.d_new_weighted <= 3);
            assert!(out_exp.curve_witnesses.contains(&planted_pts));
            assert!(out_pole.curve_witnesses.contains(&planted_pts));

            if m == 3 {
                let out_unwt =
                    solve_rr_tower_system(&sys_pl, RrWeightScheme::UniformDrl, &sat_d4_cfg());
                assert_eq!(out_unwt.status, RrSolveStatus::Sat);
                assert!(out_exp.metrics.max_cols * 5 < out_unwt.metrics.max_cols);
                assert!(out_pole.metrics.field_ops * 20 < out_unwt.metrics.field_ops);
            } else {
                // At (4, 3), even capping UniformDrl at d <= 4 already exceeds weighted width/ops,
                // while full LaurentRadix4MitM UniformDrl (6,713 cols) is >5x wider than weighted.
                let out_unwt_d4 =
                    solve_rr_tower_system(&sys_pl, RrWeightScheme::UniformDrl, &cfg_d4);
                assert_eq!(out_unwt_d4.status, RrSolveStatus::Capped);
                assert!(out_exp.metrics.max_cols * 2 < out_unwt_d4.metrics.max_cols);
                assert!(out_pole.metrics.max_cols < out_unwt_d4.metrics.max_cols);
            }

            let sys_un = build_rr_tower_system(
                &curve,
                RrTowerRef::Kummer(kt),
                un_pt,
                m,
                RrTowerEncoding::Radix4Quad,
            )
            .unwrap();
            let out_pole_un = solve_rr_tower_system(&sys_un, RrWeightScheme::PoleTowerExact, &cfg);
            assert_eq!(out_pole_un.status, RrSolveStatus::UnSat);
            assert!(out_pole_un.metrics.d_new_weighted <= 3);
        }
    }

    #[test]
    fn u16_exponent_lane_capacity_at_32768() {
        // Verify 16-bit u16 exponent lanes handle e = 32,768 (which overflowed 15-bit < 32,768 lanes)
        // up to 65,535, plus u32 weighted degrees at high-t Kummer pole-tower scale (t = 14 -> D_w = 32,768).
        let weights = [2u32, 32_768u32, 5u32, 7u32, 11u32];
        let aw = weights.len().div_ceil(4);
        let m_hi = Mono72W::from_exps(&[32_768, 0, 0, 0, 1], &weights);
        let m_step = Mono72W::from_exps(&[32_767, 1, 0, 0, 0], &weights);
        assert_eq!(m_hi.exp(0), 32_768);
        assert_eq!(m_hi.udeg, 32_769);
        assert_eq!(m_hi.wdeg, 2 * 32_768 + 11);

        let prod = m_hi.mul(m_step, aw);
        assert_eq!(prod.exp(0), 65_535);
        assert_eq!(prod.exp(1), 1);
        assert_eq!(prod.exp(4), 1);
        assert!(m_hi.divides(&prod, aw));
        assert_eq!(prod.div_exact(m_hi, aw), m_step);

        // End-to-end WF4 solve with degree-32,768 generator over F_65537:
        // y - 5 = 0, x^16384 - y = 0, x^32768 - z = 0  ==>  z = 25, exercising e = 32,768 in WF4.
        let p = 65537u64;
        let mut f_y = MPoly::zero(3);
        f_y.terms.insert(vec![0, 1, 0], 1);
        f_y.terms.insert(vec![0, 0, 0], p - 5);

        let mut f_mid = MPoly::zero(3);
        f_mid.terms.insert(vec![16_384, 0, 0], 1);
        f_mid.terms.insert(vec![0, 1, 0], p - 1);

        let mut f_hi = MPoly::zero(3);
        f_hi.terms.insert(vec![32_768, 0, 0], 1);
        f_hi.terms.insert(vec![0, 0, 1], p - 1);

        let cfg = WF4Config {
            max_wdegree: 100_000,
            stop_after_wdeg: None,
            max_cols_cap: 10_000,
            max_nnz_cap: 1_000_000,
            max_pivot_nnz_cap: 1_000_000,
            budget: Some(Duration::from_secs(5)),
            parallel_la: false,
        };
        let res = wf4_solve_gb(&[f_y, f_mid, f_hi], &[1, 16_384, 32_768], p, &cfg);
        assert!(!res.metrics.inconsistent && !res.metrics.capped && !res.metrics.timed_out);
        assert_eq!(res.metrics.max_unweighted_deg, 32_768);
        assert!(res.basis.iter().any(|g| g.len() == 2
            && g[0].0.to_exps(3) == vec![0, 0, 1]
            && g[1].1 == (p - 25) as u32));
    }
}

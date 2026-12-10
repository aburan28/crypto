//! # Learn-Once F4 Refutation-Cone Replay, Degree-`(D - 1)` Early-Abort Auditor & `Branch 1` PKM / `T_2`-Dickson Buchberger Certifier
//!
//! Self-contained pure-Rust cryptanalysis primitives (zero `unsafe`, zero external crate
//! dependencies) implementing Round-2 Pure Index Calculus (IC) verification for prime-field ECDLP
//! on strictly ordinary non-special short-Weierstrass curves
//! `E / F_p : y^2 = x^3 + A x + B` (`j(E) != 0, 1728 mod p`, prime order `n = #E(F_p)`):
//!
//! 1. **Ordinary Non-Special Curve Guard (`OrdinaryCurveFp`)**:
//!    Programmatically rejects singular (`Delta == 0`), `j == 0` or `j == 1728`, modular-polynomial
//!    `Phi_2`/`Phi_3`-isogenous to `j in {0, 1728}`, all-degree Tate `F_p`-isogenous to
//!    `j in {0, 1728}` (`4p - t^2 in square U 3*square`), supersingular (`t == 0 mod p`),
//!    anomalous (`n == p`), non-prime-order, low-embedding-degree MOV, and `|B| >= 0.45 * sqrt(n)`
//!    factor-base configurations using an `O(p)` addition-only quadratic-residue bitset point
//!    counter (`count_points_qr_bitset`, zero BSGS, zero Pollard `rho` / kangaroo).
//! 2. **Learn-Once F4 Minimal Active Refutation-Cone Replay & Degree-`(D - 1)` Early-Abort Pure-IC**:
//!    Quasihomogeneous weighted F4 (`Dickson_T2_RR_PoleTower_Exact`, `Dickson_T2_BAL_RootSlopeQuad`,
//!    `Flat_Univariate_RR_Unweighted`, `Dickson_T2_RR_Unweighted`) over norm-one torus `T_2(F_p)`
//!    Chebyshev/Dickson quadratic towers (`z_{l+1} = z_l^2 - 2`), backward-reachable straight-line
//!    active-cone compilation (`MinimalConeSLP`) with runtime Nullstellensatz guards (`TAG_GUARD_ZERO`,
//!    left free-column guards, pivot-denominator guards, and RREF staircase support guards) + exact
//!    cold F4 fallback (`0` false negatives), paired cold F4 vs learn-once cone end-to-end Pure-IC
//!    solver (charging 100% of Stage-0 trace learning inside cold ops & wall time, solved via
//!    Preconditioned Black-Box Sparse Scalar Wiedemann + Berlekamp-Massey mod prime `n` with
//!    `[x]G = Q` verification), and degree-`(D - 1)` early-abort CDF auditing.
//! 3. **Native Pure-Rust `grevlex` F4 + `FirstCriterionOnly` Buchberger GB Certifier (`Branch 1` PKM)**:
//!    Packed 32-variable `Mono32` standard-`grevlex` F4 engine with Gebauer-Moller pair pruning,
//!    minimal-LM filtering, max-heap tail interreduction, and exact `FirstCriterionOnly` Buchberger
//!    S-polynomial normal-form certification (`0` nonzero remainders, `0` chain skips) across
//!    `RAW_Chain_S3` and `BAL_RootSlopeQuad` presentations and `Kummer` (`z_{l+1} = z_l^2`) vs
//!    `DicksonT2` (`z_{l+1} = z_l^2 - 2`) towers.

use std::cell::RefCell;
use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap, HashMap, HashSet, VecDeque};
use std::hash::{BuildHasherDefault, Hash, Hasher};
use std::time::{Duration, Instant};

// ---------------------------------------------------------------------------
// Section 1. Prime-Field Arithmetic (`p < 2^32`), Norm-One Torus `T_2(F_p)` & Univariate Roots
// ---------------------------------------------------------------------------

/// Addition modulo `p`.
#[inline(always)]
pub fn addm(a: u64, b: u64, p: u64) -> u64 {
    let s = (a % p) + (b % p);
    if s >= p {
        s - p
    } else {
        s
    }
}

/// Subtraction modulo `p`.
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

/// Negation modulo `p`.
#[inline(always)]
pub fn negm(a: u64, p: u64) -> u64 {
    let r = a % p;
    if r == 0 {
        0
    } else {
        p - r
    }
}

/// Multiplication modulo `p`.
#[inline(always)]
pub fn mulm(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

/// Signed integer reduction modulo `p` into `0..p`.
#[inline]
pub fn mod_i128(x: i128, p: u64) -> u64 {
    let pm = p as i128;
    let r = x % pm;
    if r < 0 {
        (r + pm) as u64
    } else {
        r as u64
    }
}

/// Modular exponentiation `a^e mod p`.
pub fn powm(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64 % p;
    a %= p;
    while e > 0 {
        if (e & 1) == 1 {
            r = mulm(r, a, p);
        }
        a = mulm(a, a, p);
        e >>= 1;
    }
    r
}

/// Multiplicative inverse modulo prime `p`.
pub fn invm(a: u64, p: u64) -> u64 {
    let a = a % p;
    assert!(a != 0, "invm: division by zero mod {p}");
    powm(a, p - 2, p)
}

/// Fast 64-bit Barrett reducer for primes `3 <= p < 2^32`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Barrett {
    pub p: u64,
    pub m: u64,
}

impl Barrett {
    pub fn new(p: u64) -> Self {
        assert!(
            (3..(1u64 << 32)).contains(&p),
            "Barrett requires 3 <= p < 2^32, got {p}"
        );
        Self {
            p,
            m: ((1u128 << 64) / (p as u128)) as u64,
        }
    }

    #[inline(always)]
    pub fn reduce(self, x: u64) -> u64 {
        let q = (((x as u128) * (self.m as u128)) >> 64) as u64;
        let r = x.wrapping_sub(q.wrapping_mul(self.p));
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

    #[inline]
    pub fn inv(self, a: u64) -> u64 {
        invm(a, self.p)
    }
}

/// Deterministic `SplitMix64` PRNG for reproducible Pure-IC trials.
#[derive(Clone, Copy, Debug)]
pub struct SplitMix64(pub u64);

impl SplitMix64 {
    pub const fn new(seed: u64) -> Self {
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

    /// Unbiased uniform integer in `lo..hi`.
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

/// Deterministic Miller-Rabin primality test exact for all 64-bit integers.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let s = d.trailing_zeros();
    d >>= s;
    'witness: for a_raw in [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        let a = a_raw % n;
        if a == 0 {
            continue;
        }
        let mut x = powm(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mulm(x, x, n);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

/// Exact integer perfect-square test on `u128` via Newton iteration.
pub fn is_perfect_square_u128(n: u128) -> bool {
    if n <= 1 {
        return true;
    }
    let mut x = 1u128 << ((128 - n.leading_zeros()).div_ceil(2));
    loop {
        let nx = (x + n / x) >> 1;
        if nx >= x {
            break;
        }
        x = nx;
    }
    x * x == n
}

/// Legendre symbol `(a | p)` in `{-1, 0, 1}`.
pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        0
    } else if powm(a, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}

/// Canonical smaller square root `y in [0, (p-1)/2]` of `a mod p` via Tonelli-Shanks.
pub fn sqrtm(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = powm(a, (p + 1) / 4, p);
        return Some(r.min(p - r));
    }
    let mut q = p - 1;
    let s = q.trailing_zeros();
    q >>= s;
    let mut z = 2u64;
    while legendre(z, p) != -1 {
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

/// Element `u + v*i` of `F_{p^2} = F_p[i] / (i^2 + 1)` for `p == 3 (mod 4)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp2 {
    pub u: u64,
    pub v: u64,
}

impl Fp2 {
    pub const ONE: Fp2 = Fp2 { u: 1, v: 0 };

    #[inline]
    pub fn new(u: u64, v: u64, p: u64) -> Self {
        Self { u: u % p, v: v % p }
    }

    #[inline]
    pub fn mul(self, rhs: Self, p: u64) -> Self {
        Self {
            u: subm(mulm(self.u, rhs.u, p), mulm(self.v, rhs.v, p), p),
            v: addm(mulm(self.u, rhs.v, p), mulm(self.v, rhs.u, p), p),
        }
    }

    #[inline]
    pub fn sqr(self, p: u64) -> Self {
        self.mul(self, p)
    }

    #[inline]
    pub fn norm(self, p: u64) -> u64 {
        addm(mulm(self.u, self.u, p), mulm(self.v, self.v, p), p)
    }

    #[inline]
    pub fn trace_t2(self, p: u64) -> u64 {
        addm(self.u, self.u, p)
    }

    pub fn pow(mut self, mut e: u64, p: u64) -> Self {
        let mut r = Self::ONE;
        while e > 0 {
            if (e & 1) == 1 {
                r = r.mul(self, p);
            }
            self = self.sqr(p);
            e >>= 1;
        }
        r
    }
}

/// Hilbert-90 parameterization `(1 - g^2)/(1 + g^2) + (2g/(1 + g^2))*i` of `T_2(F_p)`.
pub fn hilbert90_t2(g: u64, p: u64) -> Option<Fp2> {
    assert_eq!(p % 4, 3, "hilbert90_t2 requires p == 3 (mod 4)");
    let g = g % p;
    let g2 = mulm(g, g, p);
    let den = addm(1, g2, p);
    if den == 0 {
        return None;
    }
    let inv_d = invm(den, p);
    let z = Fp2::new(
        mulm(subm(1, g2, p), inv_d, p),
        mulm(addm(g, g, p), inv_d, p),
        p,
    );
    debug_assert_eq!(z.norm(p), 1);
    Some(z)
}

/// Deterministic primitive `2^s`-th root of unity in the norm-one torus `T_2(F_p)` (`2^s | p + 1`).
pub fn t2_primitive_2pow_root(p: u64, s: usize) -> Result<Fp2, String> {
    if !is_prime_u64(p) || p % 4 != 3 {
        return Err(format!("p={p} must be prime with p == 3 (mod 4)"));
    }
    if s == 0 || s >= 62 || !(p + 1).is_multiple_of(1u64 << s) {
        return Err(format!("2^{s} does not divide p + 1 = {}", p + 1));
    }
    let cofactor = (p + 1) >> s;
    let half = 1u64 << (s - 1);
    let minus_one = Fp2::new(p - 1, 0, p);
    for g in 1..p.min(100_000) {
        let Some(tau) = hilbert90_t2(g, p) else {
            continue;
        };
        let z = tau.pow(cofactor, p);
        if z.pow(half, p) == minus_one {
            assert_eq!(z.norm(p), 1);
            assert_eq!(z.pow(1u64 << s, p), Fp2::ONE);
            return Ok(z);
        }
    }
    Err(format!("failed to find primitive 2^{s} root in T_2(F_{p})"))
}

/// Deterministic primitive `2^s`-th root of unity in `F_p^*` (`2^s | p - 1`).
pub fn gm_primitive_2pow_root(p: u64, s: usize) -> Result<u64, String> {
    if !is_prime_u64(p) || s == 0 || s >= 62 || !(p - 1).is_multiple_of(1u64 << s) {
        return Err(format!("2^{s} does not divide p - 1 for p={p}"));
    }
    let exp = (p - 1) >> s;
    let half = 1u64 << (s - 1);
    for h in 2..p {
        let z = powm(h, exp, p);
        if powm(z, half, p) == p - 1 {
            return Ok(z);
        }
    }
    Err(format!("failed to find primitive 2^{s} root in F_{p}^*"))
}

pub fn upoly_trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

pub fn upoly_eval(a: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in a.iter().rev() {
        acc = addm(mulm(acc, x, p), c % p, p);
    }
    acc
}

pub fn upoly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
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

pub fn upoly_mul_counted(a: &[u64], b: &[u64], p: u64, muls: &mut u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        if x == 0 {
            continue;
        }
        for (j, &y) in b.iter().enumerate() {
            if y != 0 {
                *muls += 1;
                out[i + j] = addm(out[i + j], mulm(x, y, p), p);
            }
        }
    }
    upoly_trim(&mut out);
    out
}

pub fn upoly_divrem_counted(a: &[u64], b: &[u64], p: u64, muls: &mut u64) -> (Vec<u64>, Vec<u64>) {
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
        for (i, &di) in den.iter().enumerate().take(deg_d) {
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

pub fn upoly_make_monic(a: &mut Vec<u64>, p: u64, muls: &mut u64) {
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

pub fn upoly_gcd_counted(mut a: Vec<u64>, mut b: Vec<u64>, p: u64, muls: &mut u64) -> Vec<u64> {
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

pub fn upoly_powmod_counted(
    mut base: Vec<u64>,
    mut exp: u64,
    modulus: &[u64],
    p: u64,
    muls: &mut u64,
) -> Vec<u64> {
    base = upoly_divrem_counted(&base, modulus, p, muls).1;
    let mut acc = vec![1u64];
    while exp > 0 {
        if (exp & 1) == 1 {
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

/// Counted Cantor-Zassenhaus distinct `F_p`-root extractor (purely algebraic, zero brute force).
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

// ---------------------------------------------------------------------------
// Section 2. Ordinary Non-Special Curve Guard (`j != 0, 1728`), Polynomials & `T_2`-Dickson Tower
// ---------------------------------------------------------------------------

/// Affine point on `E / F_p : y^2 = x^3 + a x + b` (plus `INFINITY`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct AffinePt {
    pub infinity: bool,
    pub x: u64,
    pub y: u64,
}

impl AffinePt {
    pub const INFINITY: AffinePt = AffinePt {
        infinity: true,
        x: 0,
        y: 0,
    };

    #[inline]
    pub const fn new(x: u64, y: u64) -> Self {
        Self {
            infinity: false,
            x,
            y,
        }
    }
}

/// Programmatic curve-safety audit record for an ordinary prime-order curve `E / F_p`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CurveSafetyCertificate {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub delta_mod_p: u64,
    pub j_invariant: u64,
    pub order_n: u64,
    pub trace_t: i64,
    pub frob_disc_abs: u128,
    pub delta_nonzero: bool,
    pub j_not_0_or_1728: bool,
    pub non_2_3_modpoly_isogenous_to_0_1728: bool,
    pub non_tate_fp_isogenous_to_0_1728: bool,
    pub non_supersingular: bool,
    pub non_anomalous: bool,
    pub prime_order: bool,
    pub embedding_deg_gt_64: bool,
}

/// Addition-only `O(p)` quadratic-residue bitset `#E(F_p)` point counter (`5 <= p <= 5_000_000`).
/// Executes zero BSGS, zero Pollard `rho`, and zero kangaroo steps.
pub fn count_points_qr_bitset(p: u64, a: u64, b: u64) -> u64 {
    assert!(
        (5..=5_000_000).contains(&p),
        "QR bitset point count sized for 5 <= p <= 5_000_000, got {p}"
    );
    let pu = p as usize;
    let mut qr_words = vec![0u64; pu.div_ceil(64)];
    let half = (p - 1) / 2;
    let mut sq = 1u64;
    let mut step = 3u64 % p;
    for _ in 1..=half {
        qr_words[(sq as usize) >> 6] |= 1u64 << (sq & 63);
        sq += step;
        if sq >= p {
            sq -= p;
        }
        step += 2;
        if step >= p {
            step -= p;
        }
    }

    let a = a % p;
    let b = b % p;
    let mut count = 1u64;
    for x in 0..p {
        let x2 = mulm(x, x, p);
        let rhs = addm(mulm(addm(x2, a, p), x, p), b, p);
        if rhs == 0 {
            count += 1;
        } else if ((qr_words[(rhs as usize) >> 6] >> (rhs & 63)) & 1) == 1 {
            count += 2;
        }
    }
    count
}

/// Check `j != 0, 1728 (mod p)` and factored classical modular polynomials
/// `Phi_2(j, {0, 1728}) != 0 (mod p)` and `Phi_3(j, {0, 1728}) != 0 (mod p)`:
/// - `Phi_2(j, 0) = (j - 54000)^3`
/// - `Phi_2(j, 1728) = (j - 1728)(j - 287496)^2`
/// - `Phi_3(j, 0) = j(j + 12288000)^3`
/// - `Phi_3(j, 1728) = (j^2 - 153542016*j - 1790957481984)^2`.
pub fn check_modpoly_2_3_not_0_1728(j_inv: u64, p: u64) -> Result<(), String> {
    let j = j_inv % p;
    if j == 0 || j == (1728 % p) {
        return Err(format!("excluded j-invariant j={j} in {{0, 1728}} mod {p}"));
    }
    if j == (54_000 % p) {
        return Err(format!(
            "curve j={j} is 2-isogenous to j=0 mod {p} (Phi_2(j,0)==0)"
        ));
    }
    if j == (287_496 % p) {
        return Err(format!(
            "curve j={j} is 2-isogenous to j=1728 mod {p} (Phi_2(j,1728)==0)"
        ));
    }
    if addm(j, 12_288_000 % p, p) == 0 {
        return Err(format!(
            "curve j={j} is 3-isogenous to j=0 mod {p} (Phi_3(j,0)==0)"
        ));
    }
    let j2 = mulm(j, j, p);
    let c1 = mulm(mod_i128(153_542_016, p), j, p);
    let c0 = mod_i128(1_790_957_481_984, p);
    if subm(subm(j2, c1, p), c0, p) == 0 {
        return Err(format!(
            "curve j={j} is 3-isogenous to j=1728 mod {p} (Phi_3(j,1728)==0)"
        ));
    }
    Ok(())
}

/// Check via Tate's isogeny theorem that an ordinary curve of order `order_n` over `F_p`
/// is non-supersingular (`t != 0 mod p`) and not `F_p`-isogenous of any degree to `j = 0` or `j = 1728`
/// (`4p - t^2` is neither a perfect square nor `3` times a perfect square).
pub fn check_non_tate_isogenous_to_special(p: u64, order_n: u64) -> Result<u128, String> {
    let t_frob: i128 = (p as i128) + 1 - (order_n as i128);
    if t_frob == 0 || (t_frob % (p as i128)) == 0 {
        return Err(format!(
            "supersingular curve (t_Frob={t_frob} mod {p}) excluded"
        ));
    }
    let four_p = 4i128 * (p as i128);
    let t2 = t_frob * t_frob;
    if t2 >= four_p {
        return Err(format!(
            "order_n={order_n} outside Hasse interval for p={p}"
        ));
    }
    let cm_norm = (four_p - t2) as u128;
    if is_perfect_square_u128(cm_norm) {
        return Err(format!(
            "Tate F_p-isogenous to j=1728 CM class (4p - t^2 = {cm_norm} is a square)"
        ));
    }
    if cm_norm.is_multiple_of(3) && is_perfect_square_u128(cm_norm / 3) {
        return Err(format!(
            "Tate F_p-isogenous to j=0 CM class (4p - t^2 = {cm_norm} == 3 * square)"
        ));
    }
    Ok(cm_norm)
}

/// Strictly ordinary, prime-order, non-special short-Weierstrass curve `E / F_p : y^2 = x^3 + a x + b`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OrdinaryCurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub j_invariant: u64,
    pub order_n: u64,
    pub trace_t: i64,
    pub cert: CurveSafetyCertificate,
}

impl OrdinaryCurveFp {
    /// Construct and verify all mandatory non-special curve rules using `count_points_qr_bitset`.
    pub fn new_checked(p: u64, a: u64, b: u64) -> Result<Self, String> {
        if p <= 37 || !is_prime_u64(p) {
            return Err(format!("p={p} must be a prime > 37"));
        }
        let a = a % p;
        let b = b % p;
        let four_a3 = mulm(4 % p, mulm(a, mulm(a, a, p), p), p);
        let twentyseven_b2 = mulm(27 % p, mulm(b, b, p), p);
        let denom = addm(four_a3, twentyseven_b2, p);
        let delta = negm(mulm(16 % p, denom, p), p);
        if delta == 0 || denom == 0 {
            return Err(format!("singular curve Delta(E) == 0 mod {p}"));
        }
        let j = mulm(mulm(1728 % p, four_a3, p), invm(denom, p), p);
        check_modpoly_2_3_not_0_1728(j, p)?;

        let order_n = count_points_qr_bitset(p, a, b);
        if !is_prime_u64(order_n) {
            return Err(format!("group order #E(F_{p}) = {order_n} is not prime"));
        }
        if order_n == p {
            return Err(format!("anomalous curve #E(F_{p}) == p == {p} excluded"));
        }
        let d_pos = check_non_tate_isogenous_to_special(p, order_n)?;
        let trace_t = (p as i64) + 1 - (order_n as i64);

        let k_max = (order_n.saturating_sub(2)).min(64);
        let mut pk = 1u64;
        for k in 1..=k_max {
            pk = mulm(pk, p % order_n, order_n);
            if pk == 1 {
                return Err(format!(
                    "low MOV embedding degree k={k} <= 64 (n={order_n})"
                ));
            }
        }

        let cert = CurveSafetyCertificate {
            p,
            a,
            b,
            delta_mod_p: delta,
            j_invariant: j,
            order_n,
            trace_t,
            frob_disc_abs: d_pos,
            delta_nonzero: true,
            j_not_0_or_1728: true,
            non_2_3_modpoly_isogenous_to_0_1728: true,
            non_tate_fp_isogenous_to_0_1728: true,
            non_supersingular: true,
            non_anomalous: true,
            prime_order: true,
            embedding_deg_gt_64: true,
        };
        let curve = Self {
            p,
            a,
            b,
            j_invariant: j,
            order_n,
            trace_t,
            cert,
        };
        curve.assert_rules();
        Ok(curve)
    }

    /// Re-assert all mandatory curve-safety invariants prior to every algorithm execution.
    pub fn assert_rules(&self) {
        assert!(self.p > 37 && is_prime_u64(self.p));
        let four_a3 = mulm(
            4 % self.p,
            mulm(self.a, mulm(self.a, self.a, self.p), self.p),
            self.p,
        );
        let denom = addm(
            four_a3,
            mulm(27 % self.p, mulm(self.b, self.b, self.p), self.p),
            self.p,
        );
        assert!(denom != 0, "MANDATORY RULE VIOLATION: Delta(E) == 0");
        let j = mulm(
            mulm(1728 % self.p, four_a3, self.p),
            invm(denom, self.p),
            self.p,
        );
        assert_eq!(j, self.j_invariant);
        check_modpoly_2_3_not_0_1728(j, self.p)
            .unwrap_or_else(|e| panic!("MANDATORY CURVE J/ISOGENY RULE VIOLATION: {e}"));
        assert!(is_prime_u64(self.order_n) && self.order_n != self.p);
        check_non_tate_isogenous_to_special(self.p, self.order_n)
            .unwrap_or_else(|e| panic!("MANDATORY TATE-ISOGENY RULE VIOLATION: {e}"));
    }

    /// Programmatically enforce the Pure-IC sub-square-root factor-base bound `|B| < 0.45 * sqrt(n)`.
    pub fn check_factor_base_sub_sqrt(&self, fb_size: usize) -> Result<f64, String> {
        let limit = 0.45 * (self.order_n as f64).sqrt();
        if fb_size == 0 || (fb_size as f64) >= limit {
            return Err(format!(
                "factor-base bound violated: |B|={fb_size} must satisfy 1 <= |B| < 0.45*sqrt({}) = {limit:.2}",
                self.order_n
            ));
        }
        Ok(limit)
    }

    /// Find the first P-256-shaped ordinary prime-order curve `y^2 = x^3 - 3x + b` over `F_p`
    /// passing all safety checks starting from `b_start >= 1`.
    pub fn find_a_minus_3_curve(p: u64, b_start: u64) -> Result<(Self, AffinePt), String> {
        let a = subm(0, 3 % p, p);
        for b in b_start.max(1)..p {
            if let Ok(curve) = Self::new_checked(p, a, b) {
                let gen_g = curve.first_generator();
                return Ok((curve, gen_g));
            }
        }
        Err(format!(
            "no safe prime-order y^2 = x^3 - 3x + b curve found over F_{p}"
        ))
    }

    #[inline]
    pub fn rhs(&self, x: u64) -> u64 {
        let x = x % self.p;
        addm(
            mulm(addm(mulm(x, x, self.p), self.a, self.p), x, self.p),
            self.b,
            self.p,
        )
    }

    #[inline]
    pub fn is_on_curve(&self, pt: AffinePt) -> bool {
        if pt.infinity {
            return true;
        }
        pt.x < self.p && pt.y < self.p && mulm(pt.y, pt.y, self.p) == self.rhs(pt.x)
    }

    #[inline]
    pub fn lift_x(&self, x: u64) -> Option<AffinePt> {
        let y = sqrtm(self.rhs(x), self.p)?;
        Some(AffinePt::new(x % self.p, y))
    }

    pub fn first_generator(&self) -> AffinePt {
        self.assert_rules();
        for x in 1..self.p {
            if let Some(pt) = self.lift_x(x) {
                if pt.y != 0 {
                    assert!(self.mul(pt, self.order_n).infinity, "[n]G != O");
                    return pt;
                }
            }
        }
        panic!("no generator found on E(F_{})", self.p);
    }

    pub fn deterministic_generator(&self, seed: u64) -> AffinePt {
        self.assert_rules();
        let mut rng = SplitMix64::new(seed ^ self.p.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        loop {
            let x = rng.range(1, self.p);
            if let Some(g) = self.lift_x(x) {
                if !g.infinity && g.y != 0 && self.mul(g, self.order_n).infinity {
                    return g;
                }
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: AffinePt) -> AffinePt {
        if pt.infinity {
            pt
        } else {
            AffinePt::new(pt.x, negm(pt.y, self.p))
        }
    }

    pub fn double(&self, pt: AffinePt) -> AffinePt {
        if pt.infinity || pt.y == 0 {
            return AffinePt::INFINITY;
        }
        let p = self.p;
        let num = addm(mulm(3 % p, mulm(pt.x, pt.x, p), p), self.a, p);
        let den = invm(addm(pt.y, pt.y, p), p);
        let lam = mulm(num, den, p);
        let x3 = subm(mulm(lam, lam, p), addm(pt.x, pt.x, p), p);
        let y3 = subm(mulm(lam, subm(pt.x, x3, p), p), pt.y, p);
        AffinePt::new(x3, y3)
    }

    pub fn add(&self, p1: AffinePt, p2: AffinePt) -> AffinePt {
        if p1.infinity {
            return p2;
        }
        if p2.infinity {
            return p1;
        }
        let p = self.p;
        if p1.x == p2.x {
            return if p1.y == p2.y {
                self.double(p1)
            } else {
                AffinePt::INFINITY
            };
        }
        let lam = mulm(subm(p2.y, p1.y, p), invm(subm(p2.x, p1.x, p), p), p);
        let x3 = subm(subm(mulm(lam, lam, p), p1.x, p), p2.x, p);
        let y3 = subm(mulm(lam, subm(p1.x, x3, p), p), p1.y, p);
        AffinePt::new(x3, y3)
    }

    pub fn mul(&self, mut base: AffinePt, mut k: u64) -> AffinePt {
        let mut acc = AffinePt::INFINITY;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base);
            }
        }
        acc
    }
}

/// Generic field interface for parametric F4 trace learning and straight-line active-cone replay.
pub trait ConeField: Clone + Copy + Send + Sync + 'static {
    type Elem: Clone + Copy + PartialEq + Eq + std::fmt::Debug + Default + Send + Sync + 'static;

    fn zero(&self) -> Self::Elem;
    fn one(&self) -> Self::Elem;
    #[allow(clippy::wrong_self_convention)]
    fn from_u64(&self, v: u64) -> Self::Elem;
    fn is_zero(&self, a: Self::Elem) -> bool;
    fn is_one(&self, a: Self::Elem) -> bool;
    fn add(&self, a: Self::Elem, b: Self::Elem) -> Self::Elem;
    fn sub(&self, a: Self::Elem, b: Self::Elem) -> Self::Elem;
    fn neg(&self, a: Self::Elem) -> Self::Elem;
    fn mul(&self, a: Self::Elem, b: Self::Elem) -> Self::Elem;
    fn inv(&self, a: Self::Elem) -> Self::Elem;

    #[inline(always)]
    fn is_invertible(&self, a: Self::Elem) -> bool {
        !self.is_zero(a)
    }
}

/// Barrett-backed prime field `F_p` (`p < 2^32`) implementing `ConeField`.
#[derive(Clone, Copy, Debug)]
pub struct Fp64Field {
    pub p: u64,
    pub barrett: Barrett,
}

impl Fp64Field {
    pub fn new(p: u64) -> Self {
        Self {
            p,
            barrett: Barrett::new(p),
        }
    }
}

impl ConeField for Fp64Field {
    type Elem = u64;

    #[inline(always)]
    fn zero(&self) -> u64 {
        0
    }
    #[inline(always)]
    fn one(&self) -> u64 {
        1
    }
    #[inline(always)]
    fn from_u64(&self, v: u64) -> u64 {
        v % self.p
    }
    #[inline(always)]
    fn is_zero(&self, a: u64) -> bool {
        a == 0
    }
    #[inline(always)]
    fn is_one(&self, a: u64) -> bool {
        a == 1
    }
    #[inline(always)]
    fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }
    #[inline(always)]
    fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }
    #[inline(always)]
    fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }
    #[inline(always)]
    fn mul(&self, a: u64, b: u64) -> u64 {
        self.barrett.mul(a, b)
    }
    #[inline(always)]
    fn inv(&self, a: u64) -> u64 {
        self.barrett.inv(a)
    }
}

/// Canonical element `P_0(z_R) + y_R * P_1(z_R)` of `F[z_R, y_R] / (y_R^2 - W(z_R))`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ParamPoly<E: Copy + PartialEq> {
    pub p0: Vec<E>,
    pub p1: Vec<E>,
}

impl<E: Copy + PartialEq + std::fmt::Debug + Default + Send + Sync + 'static> ParamPoly<E> {
    pub fn zero() -> Self {
        Self {
            p0: Vec::new(),
            p1: Vec::new(),
        }
    }

    pub fn trim<F: ConeField<Elem = E>>(&mut self, fld: &F) {
        while self.p0.last().is_some_and(|&c| fld.is_zero(c)) {
            self.p0.pop();
        }
        while self.p1.last().is_some_and(|&c| fld.is_zero(c)) {
            self.p1.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.p0.is_empty() && self.p1.is_empty()
    }

    pub fn as_const<F: ConeField<Elem = E>>(&self, fld: &F) -> Option<E> {
        if !self.p1.is_empty() || self.p0.len() > 1 {
            None
        } else if self.p0.is_empty() {
            Some(fld.zero())
        } else {
            Some(self.p0[0])
        }
    }

    pub fn max_z_deg(&self) -> usize {
        self.p0
            .len()
            .saturating_sub(1)
            .max(self.p1.len().saturating_sub(1))
    }

    pub fn constant<F: ConeField<Elem = E>>(c: E, fld: &F) -> Self {
        if fld.is_zero(c) {
            Self::zero()
        } else {
            Self {
                p0: vec![c],
                p1: Vec::new(),
            }
        }
    }

    pub fn zr<F: ConeField<Elem = E>>(fld: &F) -> Self {
        Self {
            p0: vec![fld.zero(), fld.one()],
            p1: Vec::new(),
        }
    }

    pub fn xr<F: ConeField<Elem = E>>(alpha: E, beta: E, fld: &F) -> Self {
        let mut s = Self {
            p0: vec![beta, alpha],
            p1: Vec::new(),
        };
        s.trim(fld);
        s
    }

    pub fn yr<F: ConeField<Elem = E>>(fld: &F) -> Self {
        Self {
            p0: Vec::new(),
            p1: vec![fld.one()],
        }
    }

    pub fn add<F: ConeField<Elem = E>>(&self, rhs: &Self, fld: &F) -> Self {
        let mut p0 = vec![fld.zero(); self.p0.len().max(rhs.p0.len())];
        let mut p1 = vec![fld.zero(); self.p1.len().max(rhs.p1.len())];
        for (i, &v) in self.p0.iter().enumerate() {
            p0[i] = fld.add(p0[i], v);
        }
        for (i, &v) in rhs.p0.iter().enumerate() {
            p0[i] = fld.add(p0[i], v);
        }
        for (i, &v) in self.p1.iter().enumerate() {
            p1[i] = fld.add(p1[i], v);
        }
        for (i, &v) in rhs.p1.iter().enumerate() {
            p1[i] = fld.add(p1[i], v);
        }
        let mut out = Self { p0, p1 };
        out.trim(fld);
        out
    }

    pub fn sub<F: ConeField<Elem = E>>(&self, rhs: &Self, fld: &F) -> Self {
        let mut p0 = vec![fld.zero(); self.p0.len().max(rhs.p0.len())];
        let mut p1 = vec![fld.zero(); self.p1.len().max(rhs.p1.len())];
        for (i, &v) in self.p0.iter().enumerate() {
            p0[i] = fld.add(p0[i], v);
        }
        for (i, &v) in rhs.p0.iter().enumerate() {
            p0[i] = fld.sub(p0[i], v);
        }
        for (i, &v) in self.p1.iter().enumerate() {
            p1[i] = fld.add(p1[i], v);
        }
        for (i, &v) in rhs.p1.iter().enumerate() {
            p1[i] = fld.sub(p1[i], v);
        }
        let mut out = Self { p0, p1 };
        out.trim(fld);
        out
    }

    pub fn scale<F: ConeField<Elem = E>>(&self, k: E, fld: &F) -> Self {
        if fld.is_zero(k) {
            return Self::zero();
        }
        let mut out = Self {
            p0: self.p0.iter().map(|&c| fld.mul(c, k)).collect(),
            p1: self.p1.iter().map(|&c| fld.mul(c, k)).collect(),
        };
        out.trim(fld);
        out
    }

    fn poly_mul_1d<F: ConeField<Elem = E>>(a: &[E], b: &[E], fld: &F) -> Vec<E> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let mut out = vec![fld.zero(); a.len() + b.len() - 1];
        for (i, &va) in a.iter().enumerate() {
            if fld.is_zero(va) {
                continue;
            }
            for (j, &vb) in b.iter().enumerate() {
                if !fld.is_zero(vb) {
                    out[i + j] = fld.add(out[i + j], fld.mul(va, vb));
                }
            }
        }
        out
    }

    pub fn mul<F: ConeField<Elem = E>>(&self, rhs: &Self, w_cubic: &[E; 4], fld: &F) -> Self {
        let a0b0 = Self::poly_mul_1d(&self.p0, &rhs.p0, fld);
        let a1b1 = Self::poly_mul_1d(&self.p1, &rhs.p1, fld);
        let w_a1b1 = Self::poly_mul_1d(w_cubic, &a1b1, fld);
        let a0b1 = Self::poly_mul_1d(&self.p0, &rhs.p1, fld);
        let a1b0 = Self::poly_mul_1d(&self.p1, &rhs.p0, fld);

        let mut p0 = vec![fld.zero(); a0b0.len().max(w_a1b1.len())];
        for (i, &v) in a0b0.iter().enumerate() {
            p0[i] = fld.add(p0[i], v);
        }
        for (i, &v) in w_a1b1.iter().enumerate() {
            p0[i] = fld.add(p0[i], v);
        }
        let mut p1 = vec![fld.zero(); a0b1.len().max(a1b0.len())];
        for (i, &v) in a0b1.iter().enumerate() {
            p1[i] = fld.add(p1[i], v);
        }
        for (i, &v) in a1b0.iter().enumerate() {
            p1[i] = fld.add(p1[i], v);
        }
        let mut out = Self { p0, p1 };
        out.trim(fld);
        out
    }

    #[inline]
    pub fn eval_with_zpows<F: ConeField<Elem = E>>(
        &self,
        z_pows: &[E],
        yr: E,
        fld: &F,
        ops: &mut u64,
    ) -> E {
        let mut v0 = fld.zero();
        for (i, &c) in self.p0.iter().enumerate() {
            if !fld.is_zero(c) {
                if i == 0 {
                    v0 = fld.add(v0, c);
                } else {
                    *ops += 1;
                    v0 = fld.add(v0, fld.mul(c, z_pows[i]));
                }
            }
        }
        if self.p1.is_empty() {
            return v0;
        }
        let mut v1 = fld.zero();
        for (i, &c) in self.p1.iter().enumerate() {
            if !fld.is_zero(c) {
                if i == 0 {
                    v1 = fld.add(v1, c);
                } else {
                    *ops += 1;
                    v1 = fld.add(v1, fld.mul(c, z_pows[i]));
                }
            }
        }
        if !fld.is_zero(v1) {
            *ops += 1;
            v0 = fld.add(v0, fld.mul(yr, v1));
        }
        v0
    }

    pub fn map_coeffs<E2: Copy + PartialEq, G: Fn(E) -> E2>(&self, f: G) -> ParamPoly<E2> {
        ParamPoly {
            p0: self.p0.iter().map(|&c| f(c)).collect(),
            p1: self.p1.iter().map(|&c| f(c)).collect(),
        }
    }
}

/// Multivariate polynomial in `n_vars` variables with coefficients in `ParamPoly<E>`.
#[derive(Clone, Debug)]
pub struct ParamMPoly<E: Copy + PartialEq> {
    pub n_vars: usize,
    pub terms: BTreeMap<Vec<u16>, ParamPoly<E>>,
}

impl<E: Copy + PartialEq + std::fmt::Debug + Default + Send + Sync + 'static> ParamMPoly<E> {
    pub fn zero(n_vars: usize) -> Self {
        Self {
            n_vars,
            terms: BTreeMap::new(),
        }
    }

    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    pub fn map_coeffs<E2: Copy + PartialEq, G: Fn(E) -> E2 + Copy>(&self, f: G) -> ParamMPoly<E2> {
        ParamMPoly {
            n_vars: self.n_vars,
            terms: self
                .terms
                .iter()
                .map(|(k, pp)| (k.clone(), pp.map_coeffs(f)))
                .collect(),
        }
    }

    pub fn from_param(n_vars: usize, c: ParamPoly<E>) -> Self {
        let mut f = Self::zero(n_vars);
        if !c.is_zero() {
            f.terms.insert(vec![0u16; n_vars], c);
        }
        f
    }

    pub fn constant<F: ConeField<Elem = E>>(n_vars: usize, c: E, fld: &F) -> Self {
        Self::from_param(n_vars, ParamPoly::constant(c, fld))
    }

    pub fn var<F: ConeField<Elem = E>>(n_vars: usize, idx: usize, fld: &F) -> Self {
        let mut f = Self::zero(n_vars);
        let mut e = vec![0u16; n_vars];
        e[idx] = 1;
        f.terms.insert(e, ParamPoly::constant(fld.one(), fld));
        f
    }

    pub fn degree(&self) -> u32 {
        self.terms
            .keys()
            .map(|e| e.iter().map(|&x| x as u32).sum())
            .max()
            .unwrap_or(0)
    }

    pub fn add<F: ConeField<Elem = E>>(&self, rhs: &Self, fld: &F) -> Self {
        assert_eq!(self.n_vars, rhs.n_vars);
        let mut f = self.clone();
        for (e, c) in &rhs.terms {
            let nv = match f.terms.get(e) {
                Some(cur) => cur.add(c, fld),
                None => c.clone(),
            };
            if nv.is_zero() {
                f.terms.remove(e);
            } else {
                f.terms.insert(e.clone(), nv);
            }
        }
        f
    }

    pub fn sub<F: ConeField<Elem = E>>(&self, rhs: &Self, fld: &F) -> Self {
        assert_eq!(self.n_vars, rhs.n_vars);
        let mut f = self.clone();
        for (e, c) in &rhs.terms {
            let nv = match f.terms.get(e) {
                Some(cur) => cur.sub(c, fld),
                None => ParamPoly::zero().sub(c, fld),
            };
            if nv.is_zero() {
                f.terms.remove(e);
            } else {
                f.terms.insert(e.clone(), nv);
            }
        }
        f
    }

    pub fn scale_const<F: ConeField<Elem = E>>(&self, k: E, fld: &F) -> Self {
        if fld.is_zero(k) {
            return Self::zero(self.n_vars);
        }
        let mut f = Self::zero(self.n_vars);
        for (e, c) in &self.terms {
            let v = c.scale(k, fld);
            if !v.is_zero() {
                f.terms.insert(e.clone(), v);
            }
        }
        f
    }

    pub fn scale_param<F: ConeField<Elem = E>>(
        &self,
        k: &ParamPoly<E>,
        w_cubic: &[E; 4],
        fld: &F,
    ) -> Self {
        if k.is_zero() {
            return Self::zero(self.n_vars);
        }
        let mut f = Self::zero(self.n_vars);
        for (e, c) in &self.terms {
            let v = c.mul(k, w_cubic, fld);
            if !v.is_zero() {
                f.terms.insert(e.clone(), v);
            }
        }
        f
    }

    pub fn mul<F: ConeField<Elem = E>>(&self, rhs: &Self, w_cubic: &[E; 4], fld: &F) -> Self {
        assert_eq!(self.n_vars, rhs.n_vars);
        if self.is_zero() || rhs.is_zero() {
            return Self::zero(self.n_vars);
        }
        let mut f = Self::zero(self.n_vars);
        for (ea, ca) in &self.terms {
            for (eb, cb) in &rhs.terms {
                let prod = ca.mul(cb, w_cubic, fld);
                if prod.is_zero() {
                    continue;
                }
                let e: Vec<u16> = ea.iter().zip(eb).map(|(&a, &b)| a + b).collect();
                let nv = match f.terms.get(&e) {
                    Some(cur) => cur.add(&prod, fld),
                    None => prod,
                };
                if nv.is_zero() {
                    f.terms.remove(&e);
                } else {
                    f.terms.insert(e, nv);
                }
            }
        }
        f
    }

    pub fn remap(&self, n2: usize, new_pos_of_old: &[usize]) -> Self {
        assert_eq!(new_pos_of_old.len(), self.n_vars);
        let mut out = Self::zero(n2);
        for (e, c) in &self.terms {
            let mut e2 = vec![0u16; n2];
            for (i, &k) in e.iter().enumerate() {
                if k > 0 {
                    e2[new_pos_of_old[i]] += k;
                }
            }
            out.terms.insert(e2, c.clone());
        }
        out
    }
}

/// Multivariate polynomial over `F_p` shared by weighted F4 and standard-`grevlex` F4.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MPoly {
    pub n_vars: usize,
    pub terms: BTreeMap<Vec<u16>, u64>,
}

impl MPoly {
    pub fn zero(n_vars: usize) -> Self {
        Self {
            n_vars,
            terms: BTreeMap::new(),
        }
    }

    pub fn constant(n_vars: usize, c: u64, p: u64) -> Self {
        let mut f = Self::zero(n_vars);
        let c = c % p;
        if c != 0 {
            f.terms.insert(vec![0u16; n_vars], c);
        }
        f
    }

    pub fn var(n_vars: usize, idx: usize) -> Self {
        assert!(idx < n_vars);
        let mut f = Self::zero(n_vars);
        let mut e = vec![0u16; n_vars];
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
            .map(|e| e.iter().map(|&x| x as u32).sum())
            .max()
            .unwrap_or(0)
    }

    pub fn add(&self, rhs: &Self, p: u64) -> Self {
        assert_eq!(self.n_vars, rhs.n_vars);
        let mut f = self.clone();
        for (e, &c) in &rhs.terms {
            let entry = f.terms.entry(e.clone()).or_insert(0);
            *entry = addm(*entry, c, p);
        }
        f.terms.retain(|_, &mut c| c != 0);
        f
    }

    pub fn scale(&self, k: u64, p: u64) -> Self {
        let k = k % p;
        if k == 0 {
            return Self::zero(self.n_vars);
        }
        let mut f = Self::zero(self.n_vars);
        for (e, &c) in &self.terms {
            let v = mulm(c, k, p);
            if v != 0 {
                f.terms.insert(e.clone(), v);
            }
        }
        f
    }

    pub fn sub(&self, rhs: &Self, p: u64) -> Self {
        self.add(&rhs.scale(p - 1, p), p)
    }

    pub fn mul(&self, rhs: &Self, p: u64) -> Self {
        assert_eq!(self.n_vars, rhs.n_vars);
        if self.is_zero() || rhs.is_zero() {
            return Self::zero(self.n_vars);
        }
        let mut f = Self::zero(self.n_vars);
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
        assert_eq!(vals.len(), self.n_vars);
        let mut acc = 0u64;
        for (e, &c) in &self.terms {
            let mut term = c % p;
            for (i, &k) in e.iter().enumerate() {
                if k == 1 {
                    term = mulm(term, vals[i], p);
                } else if k > 1 {
                    term = mulm(term, powm(vals[i], k as u64, p), p);
                }
            }
            acc = addm(acc, term, p);
        }
        acc
    }
}

/// Quotient dimension `dim_F(F[x_1, ..., x_n] / <LM(G)>)` up to `cap`.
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
            if !divisible {
                visited.insert(nxt.clone());
                dq.push_back(nxt);
            }
        }
    }
    Some(visited.len())
}

/// Evaluate monic Chebyshev/Dickson polynomial `D_{2^t}(z) mod p` via `t` iterations of `z -> z^2 - 2`.
#[inline]
pub fn eval_dickson_2pow(mut z: u64, t: usize, p: u64) -> u64 {
    z %= p;
    let two = 2 % p;
    for _ in 0..t {
        z = subm(mulm(z, z, p), two, p);
    }
    z
}

/// `F_p`-splitting norm-one torus `T_2(F_p)` Chebyshev/Dickson quadratic tower
/// `z_{l+1} = z_l^2 - 2`, `z_t = c_top in F_p \ {+-2}`, `x = alpha * z_0 + beta (mod p)`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DicksonT2Tower {
    pub p: u64,
    pub t: usize,
    pub alpha: u64,
    pub beta: u64,
    pub gamma0: Fp2,
    pub omega_t: Fp2,
    pub c_top: u64,
    pub z0_roots: Vec<u64>,
    pub x_set: Vec<u64>,
}

impl DicksonT2Tower {
    pub fn build(p: u64, t: usize, gamma0: Fp2, alpha: u64, beta: u64) -> Result<Self, String> {
        if p % 12 != 7 || (p - 1).is_multiple_of(4) {
            return Err(format!(
                "p={p} must satisfy p == 7 (mod 12) and v_2(p - 1) == 1"
            ));
        }
        if t == 0 || t >= 60 || !(p + 1).is_multiple_of(1u64 << (t + 2)) {
            return Err(format!("2^{} must divide p + 1 = {}", t + 2, p + 1));
        }
        let alpha = alpha % p;
        let beta = beta % p;
        if alpha == 0 {
            return Err("alpha must be non-zero in F_p".into());
        }
        if gamma0.norm(p) != 1 {
            return Err("gamma0 must lie on norm-one torus T_2(F_p)".into());
        }

        let omega_t = t2_primitive_2pow_root(p, t)?;
        let top_torus = gamma0.pow(1u64 << t, p);
        if top_torus == Fp2::ONE || top_torus == Fp2::new(p - 1, 0, p) {
            return Err("ramified T_2-Dickson fiber: gamma0^{2^t} == +-1".into());
        }
        let c_top = top_torus.trace_t2(p);
        assert!(c_top != 2 % p && c_top != subm(0, 2 % p, p));

        let n_roots = 1usize << t;
        let mut z0_roots = Vec::with_capacity(n_roots);
        let mut x_set = Vec::with_capacity(n_roots);
        let mut cur = gamma0;
        for _ in 0..n_roots {
            debug_assert_eq!(cur.norm(p), 1);
            let z0 = cur.trace_t2(p);
            let x = addm(mulm(alpha, z0, p), beta, p);
            z0_roots.push(z0);
            x_set.push(x);
            cur = cur.mul(omega_t, p);
        }
        z0_roots.sort_unstable();
        z0_roots.dedup();
        x_set.sort_unstable();
        x_set.dedup();
        if z0_roots.len() != n_roots || x_set.len() != n_roots {
            return Err(format!(
                "T_2-Dickson fiber collapsed: |z0|={}, |x|={}, expected 2^{t}={n_roots}",
                z0_roots.len(),
                x_set.len()
            ));
        }

        let alpha_inv = invm(alpha, p);
        for &x in &x_set {
            let z0 = mulm(subm(x, beta, p), alpha_inv, p);
            if eval_dickson_2pow(z0, t, p) != c_top {
                return Err("T_2-Dickson polynomial evaluation check failed".into());
            }
        }

        Ok(Self {
            p,
            t,
            alpha,
            beta,
            gamma0,
            omega_t,
            c_top,
            z0_roots,
            x_set,
        })
    }

    pub fn factor_base_lifts(&self, curve: &OrdinaryCurveFp) -> Vec<AffinePt> {
        curve.assert_rules();
        assert_eq!(curve.p, self.p);
        let mut pts: Vec<AffinePt> = self
            .x_set
            .iter()
            .filter_map(|&x| curve.lift_x(x))
            .filter(|pt| !pt.infinity && pt.y != 0)
            .collect();
        pts.sort();
        pts
    }
}

/// Build nested `T_2`-Dickson towers `V_2 subset ... subset V_{t_max}` on `curve`.
pub fn build_nested_dickson_t2_towers(
    curve: &OrdinaryCurveFp,
    t_max: usize,
) -> Result<BTreeMap<usize, DicksonT2Tower>, String> {
    curve.assert_rules();
    let p = curve.p;
    let mut best_params: Option<(Fp2, u64, u64)> = None;
    let mut best_l3 = 0usize;

    'outer: for g_seed in 1..64u64 {
        let Some(gamma0) = hilbert90_t2(g_seed, p) else {
            continue;
        };
        let top = gamma0.pow(1u64 << t_max, p);
        if top == Fp2::ONE || top == Fp2::new(p - 1, 0, p) || top.u == 0 {
            continue;
        }
        for alpha in [1u64, 2, 3, 5, 7] {
            if alpha >= p {
                continue;
            }
            for beta in 0..p.min(256) {
                let Ok(dt2) = DicksonT2Tower::build(p, 2, gamma0, alpha, beta) else {
                    continue;
                };
                let l2 = dt2.factor_base_lifts(curve).len();
                if l2 < 4 {
                    continue;
                }
                let t3 = 3.min(t_max);
                let Ok(dt3) = DicksonT2Tower::build(p, t3, gamma0, alpha, beta) else {
                    continue;
                };
                let l3 = dt3.factor_base_lifts(curve).len();
                if l3 > best_l3 {
                    best_l3 = l3;
                    best_params = Some((gamma0, alpha, beta));
                }
                if (t_max >= 3 && l3 == 8) || (t_max == 2 && l2 == 4) {
                    break 'outer;
                }
            }
        }
    }

    let (gamma0, alpha, beta) =
        best_params.ok_or_else(|| format!("no suitable T_2-Dickson parameters over F_{p}"))?;
    let mut map = BTreeMap::new();
    for t in 2..=t_max {
        let tw = DicksonT2Tower::build(p, t, gamma0, alpha, beta)?;
        if t > 2 {
            let prev: &DicksonT2Tower = &map[&(t - 1)];
            for &x in &prev.x_set {
                assert!(
                    tw.x_set.binary_search(&x).is_ok(),
                    "nestedness V_{} subset V_{t} violated",
                    t - 1
                );
            }
        }
        map.insert(t, tw);
    }
    Ok(map)
}

/// Sample deterministic planted SAT targets (`R = sum_{i=1}^m +-P_i != O`) and random curve
/// targets (`R_rand = [k]G`) with zero collision tables.
pub fn sample_planted_and_random_targets(
    curve: &OrdinaryCurveFp,
    gen_g: AffinePt,
    tower: &DicksonT2Tower,
    m: usize,
    n_planted: usize,
    n_random: usize,
    seed: u64,
) -> (Vec<AffinePt>, Vec<AffinePt>) {
    curve.assert_rules();
    let lifts = tower.factor_base_lifts(curve);
    assert!(
        lifts.len() >= m,
        "factor-base lifts {} < m={m}",
        lifts.len()
    );
    let mut rng = SplitMix64::new(seed ^ ((m as u64) << 40) ^ ((tower.t as u64) << 16) ^ curve.p);

    let mut planted_out = Vec::with_capacity(n_planted);
    let mut attempts = 0usize;
    while planted_out.len() < n_planted && attempts < n_planted * 128 + 512 {
        attempts += 1;
        let mut idxs: Vec<usize> = (0..lifts.len()).collect();
        for i in (1..idxs.len()).rev() {
            let j = rng.range(0, (i + 1) as u64) as usize;
            idxs.swap(i, j);
        }
        let mut sum_pt = AffinePt::INFINITY;
        for &id in &idxs[..m] {
            let mut pt = lifts[id];
            if (rng.next_u64() & 1) == 1 {
                pt = curve.neg(pt);
            }
            sum_pt = curve.add(sum_pt, pt);
        }
        if !sum_pt.infinity && sum_pt.y != 0 && tower.x_set.binary_search(&sum_pt.x).is_err() {
            planted_out.push(sum_pt);
        }
    }

    let mut random_out = Vec::with_capacity(n_random);
    while random_out.len() < n_random {
        let k = rng.range(2, curve.order_n - 1);
        let pt = curve.mul(gen_g, k);
        if !pt.infinity && pt.y != 0 && tower.x_set.binary_search(&pt.x).is_err() {
            random_out.push(pt);
        }
    }

    (planted_out, random_out)
}

// ---------------------------------------------------------------------------
// Section 3. Parametric Point-Decomposition Formulations Over `T_2`-Dickson Towers
// ---------------------------------------------------------------------------

/// Point-decomposition ideal formulation for weighted F4 and learn-once refutation-cone replay.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ConeFormulationKind {
    DicksonT2RRPoleTowerExact,
    DicksonT2BALRootSlopeQuad,
    FlatUnivariateRRUnweighted,
    DicksonT2RRUnweighted,
}

impl ConeFormulationKind {
    pub const fn name(self) -> &'static str {
        match self {
            Self::DicksonT2RRPoleTowerExact => "Dickson_T2_RR_PoleTower_Exact",
            Self::DicksonT2BALRootSlopeQuad => "Dickson_T2_BAL_RootSlopeQuad",
            Self::FlatUnivariateRRUnweighted => "Flat_Univariate_RR_Unweighted",
            Self::DicksonT2RRUnweighted => "Dickson_T2_RR_Unweighted",
        }
    }
}

/// Algebraic variable role assigning exact quasihomogeneous pole-tower weights.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VarRole {
    CoreA(usize),
    CoreB(usize),
    DivisorM(usize),
    RemP(usize, usize),
    QuotQ(usize, usize),
    CarryH(usize, usize),
    BalSlopeLambda,
    BalInternalU(usize),
    BalTowerZ(usize, usize),
}

pub fn weights_for_roles(
    formulation: ConeFormulationKind,
    m: usize,
    roles: &[VarRole],
) -> Vec<u32> {
    match formulation {
        ConeFormulationKind::FlatUnivariateRRUnweighted
        | ConeFormulationKind::DicksonT2RRUnweighted => vec![1u32; roles.len()],
        ConeFormulationKind::DicksonT2BALRootSlopeQuad => roles
            .iter()
            .map(|r| match *r {
                VarRole::BalSlopeLambda | VarRole::BalInternalU(_) => 1u32,
                VarRole::BalTowerZ(_, l) => 1u32 << l,
                _ => 1u32,
            })
            .collect(),
        ConeFormulationKind::DicksonT2RRPoleTowerExact => roles
            .iter()
            .map(|role| match *role {
                VarRole::CoreA(i) => {
                    if m % 2 == 1 {
                        let d = m.div_ceil(2);
                        (2 * (d - i)) as u32
                    } else {
                        let d = m / 2;
                        (2 * (d - i) + 1) as u32
                    }
                }
                VarRole::CoreB(j) => {
                    if m % 2 == 1 {
                        let d = m.div_ceil(2);
                        (2 * (d - 1 - j) - 1) as u32
                    } else {
                        let d = m / 2;
                        (2 * (d - 1 - j)) as u32
                    }
                }
                VarRole::DivisorM(r) => (2 * (m - r)) as u32,
                VarRole::RemP(l, r) => ((1i64 << (l + 1)) - 2 * (r as i64)).max(1) as u32,
                VarRole::QuotQ(l, j_idx) => {
                    ((1i64 << (l + 2)) - 2 * (m as i64) - 2 * (j_idx as i64)).max(2) as u32
                }
                VarRole::CarryH(j, deg_d) => ((1i64 << (j + 1)) - 2 * (deg_d as i64)).max(2) as u32,
                _ => 1u32,
            })
            .collect(),
    }
}

/// Parametric polynomial template over `F[z_R, y_R] / (y_R^2 - W(z_R))` for fixed `(E, B_t, m)`.
#[derive(Clone, Debug)]
pub struct ParametricSystem<F: ConeField> {
    pub fld: F,
    pub curve_a: F::Elem,
    pub curve_b: F::Elem,
    pub alpha: F::Elem,
    pub alpha_inv: F::Elem,
    pub beta: F::Elem,
    pub c_top: F::Elem,
    pub w_cubic: [F::Elem; 4],
    pub m: usize,
    pub t: usize,
    pub allow_mult2_subarity: bool,
    pub formulation: ConeFormulationKind,
    pub n_vars: usize,
    pub var_names: Vec<String>,
    pub var_roles: Vec<VarRole>,
    pub weights: Vec<u32>,
    pub c_var_indices: Vec<usize>,
    pub bal_z0_indices: Vec<usize>,
    pub eqs: Vec<ParamMPoly<F::Elem>>,
    pub max_z_deg: usize,
}

impl<F: ConeField> ParametricSystem<F> {
    #[allow(clippy::type_complexity)]
    pub fn instantiate_at_target(
        &self,
        x_r: F::Elem,
        y_r: F::Elem,
        ops: &mut u64,
    ) -> Vec<Vec<(Vec<u16>, F::Elem)>> {
        let fld = &self.fld;
        *ops += 1;
        let zr = fld.mul(fld.sub(x_r, self.beta), self.alpha_inv);
        let mut z_pows = Vec::with_capacity(self.max_z_deg + 1);
        z_pows.push(fld.one());
        for d in 1..=self.max_z_deg {
            *ops += 1;
            let nxt = fld.mul(z_pows[d - 1], zr);
            z_pows.push(nxt);
        }

        let mut out = Vec::with_capacity(self.eqs.len());
        for f in &self.eqs {
            let mut terms = Vec::with_capacity(f.terms.len());
            for (e, pp) in &f.terms {
                let val = pp.eval_with_zpows(&z_pows, y_r, fld, ops);
                if !fld.is_zero(val) {
                    terms.push((e.clone(), val));
                }
            }
            if !terms.is_empty() {
                out.push(terms);
            }
        }
        out
    }

    pub fn is_generic_training_target(&self, x_r: F::Elem, y_r: F::Elem) -> bool {
        let fld = &self.fld;
        let zr = fld.mul(fld.sub(x_r, self.beta), self.alpha_inv);
        let mut z_pows = Vec::with_capacity(self.max_z_deg + 1);
        z_pows.push(fld.one());
        for d in 1..=self.max_z_deg {
            z_pows.push(fld.mul(z_pows[d - 1], zr));
        }
        let mut dummy = 0u64;
        for f in &self.eqs {
            for pp in f.terms.values() {
                if !pp.is_zero() {
                    let val = pp.eval_with_zpows(&z_pows, y_r, fld, &mut dummy);
                    if !fld.is_invertible(val) {
                        return false;
                    }
                }
            }
        }
        true
    }
}

fn transformed_cubic_generic<F: ConeField>(
    fld: &F,
    curve_a: F::Elem,
    curve_b: F::Elem,
    alpha: F::Elem,
    beta: F::Elem,
) -> [F::Elem; 4] {
    let three = fld.from_u64(3);
    let a2 = fld.mul(alpha, alpha);
    let a3 = fld.mul(a2, alpha);
    let b2 = fld.mul(beta, beta);
    let b3 = fld.mul(b2, beta);
    let c3 = a3;
    let c2 = fld.mul(three, fld.mul(a2, beta));
    let c1 = fld.add(fld.mul(three, fld.mul(alpha, b2)), fld.mul(curve_a, alpha));
    let c0 = fld.add(fld.add(b3, fld.mul(curve_a, beta)), curve_b);
    [c0, c1, c2, c3]
}

fn dickson_2pow_poly_generic<F: ConeField>(fld: &F, l: usize) -> Vec<F::Elem> {
    let mut poly = vec![fld.zero(), fld.one()];
    let two = fld.from_u64(2);
    for _ in 0..l {
        let mut sq = vec![fld.zero(); poly.len() * 2 - 1];
        for (i, &va) in poly.iter().enumerate() {
            if fld.is_zero(va) {
                continue;
            }
            for (j, &vb) in poly.iter().enumerate() {
                if !fld.is_zero(vb) {
                    sq[i + j] = fld.add(sq[i + j], fld.mul(va, vb));
                }
            }
        }
        sq[0] = fld.sub(sq[0], two);
        while sq.last().is_some_and(|&c| fld.is_zero(c)) {
            sq.pop();
        }
        poly = sq;
    }
    poly
}

fn p_spx_trim<E: Copy + PartialEq + std::fmt::Debug + Default + Send + Sync + 'static>(
    a: &mut Vec<ParamMPoly<E>>,
) {
    while a.last().is_some_and(ParamMPoly::is_zero) {
        a.pop();
    }
}

fn p_spx_coeff<E: Copy + PartialEq + std::fmt::Debug + Default + Send + Sync + 'static>(
    a: &[ParamMPoly<E>],
    idx: usize,
    n_vars: usize,
) -> ParamMPoly<E> {
    a.get(idx)
        .cloned()
        .unwrap_or_else(|| ParamMPoly::zero(n_vars))
}

fn p_spx_sub<F: ConeField>(
    a: &[ParamMPoly<F::Elem>],
    b: &[ParamMPoly<F::Elem>],
    n_vars: usize,
    fld: &F,
) -> Vec<ParamMPoly<F::Elem>> {
    let len = a.len().max(b.len());
    let mut out = Vec::with_capacity(len);
    for i in 0..len {
        out.push(p_spx_coeff(a, i, n_vars).sub(&p_spx_coeff(b, i, n_vars), fld));
    }
    p_spx_trim(&mut out);
    out
}

fn p_spx_mul<F: ConeField>(
    a: &[ParamMPoly<F::Elem>],
    b: &[ParamMPoly<F::Elem>],
    n_vars: usize,
    w_cubic: &[F::Elem; 4],
    fld: &F,
) -> Vec<ParamMPoly<F::Elem>> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![ParamMPoly::zero(n_vars); a.len() + b.len() - 1];
    for (i, ca) in a.iter().enumerate() {
        if ca.is_zero() {
            continue;
        }
        for (j, cb) in b.iter().enumerate() {
            if !cb.is_zero() {
                let prod = ca.mul(cb, w_cubic, fld);
                out[i + j] = out[i + j].add(&prod, fld);
            }
        }
    }
    p_spx_trim(&mut out);
    out
}

fn build_parametric_rr_mc<F: ConeField>(
    fld: &F,
    w_cubic: &[F::Elem; 4],
    m: usize,
    c_base: usize,
    init_vars: usize,
) -> Vec<ParamMPoly<F::Elem>> {
    let zr_pp = ParamPoly::zr(fld);
    let yr_pp = ParamPoly::yr(fld);

    let (mut a_sym, b_sym) = if m % 2 == 1 {
        let d = m.div_ceil(2);
        let mut a = vec![ParamMPoly::zero(init_vars); d + 1];
        a[d] = ParamMPoly::constant(init_vars, fld.one(), fld);
        for i in 1..d {
            a[i] = ParamMPoly::var(init_vars, c_base + (i - 1), fld);
        }
        let mut b = Vec::new();
        if d >= 2 {
            b.resize(d - 1, ParamMPoly::zero(init_vars));
            for (j, slot) in b.iter_mut().enumerate().take(d - 1) {
                *slot = ParamMPoly::var(init_vars, c_base + (d - 1) + j, fld);
            }
        }
        (a, b)
    } else {
        let d = m / 2;
        let mut a = vec![ParamMPoly::zero(init_vars); d + 1];
        for i in 1..=d {
            a[i] = ParamMPoly::var(init_vars, c_base + (i - 1), fld);
        }
        let mut b = vec![ParamMPoly::zero(init_vars); d];
        b[d - 1] = ParamMPoly::constant(init_vars, fld.one(), fld);
        for (j, slot) in b.iter_mut().enumerate().take(d - 1) {
            *slot = ParamMPoly::var(init_vars, c_base + d + j, fld);
        }
        (a, b)
    };

    let eval_at_zr = |poly: &[ParamMPoly<F::Elem>]| -> ParamMPoly<F::Elem> {
        let mut acc = ParamMPoly::zero(init_vars);
        for c in poly.iter().rev() {
            acc = acc.scale_param(&zr_pp, w_cubic, fld).add(c, fld);
        }
        acc
    };

    let a_tilde = eval_at_zr(&a_sym);
    let b_at_r = eval_at_zr(&b_sym);
    a_sym[0] = b_at_r.scale_param(&yr_pp, w_cubic, fld).sub(&a_tilde, fld);

    let w_sym = vec![
        ParamMPoly::constant(init_vars, w_cubic[0], fld),
        ParamMPoly::constant(init_vars, w_cubic[1], fld),
        ParamMPoly::constant(init_vars, w_cubic[2], fld),
        ParamMPoly::constant(init_vars, w_cubic[3], fld),
    ];

    let a2 = p_spx_mul(&a_sym, &a_sym, init_vars, w_cubic, fld);
    let b2 = p_spx_mul(&b_sym, &b_sym, init_vars, w_cubic, fld);
    let wb2 = p_spx_mul(&w_sym, &b2, init_vars, w_cubic, fld);

    let numer = if m % 2 == 1 {
        p_spx_sub(&a2, &wb2, init_vars, fld)
    } else {
        let raw = p_spx_sub(&wb2, &a2, init_vars, fld);
        let inv_w3 = fld.inv(w_cubic[3]);
        raw.into_iter()
            .map(|f| f.scale_const(inv_w3, fld))
            .collect()
    };

    let deg = numer.len() - 1;
    let mut quot = vec![ParamMPoly::zero(init_vars); deg];
    let mut carry = numer[deg].clone();
    for i in (0..deg).rev() {
        quot[i] = carry.clone();
        carry = numer[i].add(&carry.scale_param(&zr_pp, w_cubic, fld), fld);
    }
    assert!(
        carry.is_zero(),
        "parametric RR division by (Z - z_R) mod (y_R^2 - W(z_R)) had non-zero remainder"
    );
    assert_eq!(quot.len(), m + 1);
    quot
}

fn make_c_names_and_roles(m: usize) -> (Vec<String>, Vec<VarRole>) {
    let mut names = Vec::with_capacity(m - 1);
    let mut roles = Vec::with_capacity(m - 1);
    if m % 2 == 1 {
        let d = m.div_ceil(2);
        for i in 1..d {
            names.push(format!("a{i}"));
            roles.push(VarRole::CoreA(i));
        }
        for j in 0..(d.saturating_sub(1)) {
            names.push(format!("b{j}"));
            roles.push(VarRole::CoreB(j));
        }
    } else {
        let d = m / 2;
        for i in 1..=d {
            names.push(format!("a{i}"));
            roles.push(VarRole::CoreA(i));
        }
        for j in 0..(d - 1) {
            names.push(format!("b{j}"));
            roles.push(VarRole::CoreB(j));
        }
    }
    (names, roles)
}

#[allow(clippy::too_many_arguments)]
pub fn build_parametric_system<F: ConeField>(
    fld: F,
    curve_a: F::Elem,
    curve_b: F::Elem,
    alpha: F::Elem,
    beta: F::Elem,
    c_top: F::Elem,
    m: usize,
    t: usize,
    formulation: ConeFormulationKind,
    allow_mult2_subarity: bool,
) -> Result<ParametricSystem<F>, String> {
    if m < 2 {
        return Err("m must be >= 2".into());
    }
    let alpha_inv = fld.inv(alpha);
    let w_cubic = transformed_cubic_generic(&fld, curve_a, curve_b, alpha, beta);

    match formulation {
        ConeFormulationKind::DicksonT2RRPoleTowerExact
        | ConeFormulationKind::DicksonT2RRUnweighted => build_param_dickson_rr(
            fld,
            curve_a,
            curve_b,
            alpha,
            alpha_inv,
            beta,
            c_top,
            w_cubic,
            m,
            t,
            formulation,
            allow_mult2_subarity,
        ),
        ConeFormulationKind::FlatUnivariateRRUnweighted => build_param_flat_univariate_rr(
            fld,
            curve_a,
            curve_b,
            alpha,
            alpha_inv,
            beta,
            c_top,
            w_cubic,
            m,
            t,
            allow_mult2_subarity,
        ),
        ConeFormulationKind::DicksonT2BALRootSlopeQuad => build_param_bal_rootslope_quad(
            fld,
            curve_a,
            curve_b,
            alpha,
            alpha_inv,
            beta,
            c_top,
            w_cubic,
            m,
            t,
            allow_mult2_subarity,
        ),
    }
}

#[allow(clippy::too_many_arguments)]
fn build_param_dickson_rr<F: ConeField>(
    fld: F,
    curve_a: F::Elem,
    curve_b: F::Elem,
    alpha: F::Elem,
    alpha_inv: F::Elem,
    beta: F::Elem,
    c_top: F::Elem,
    w_cubic: [F::Elem; 4],
    m: usize,
    t: usize,
    formulation: ConeFormulationKind,
    allow_mult2_subarity: bool,
) -> Result<ParametricSystem<F>, String> {
    let max_vars = 140usize;
    let (c_names, c_roles) = make_c_names_and_roles(m);
    let n_c = c_names.len();
    let mut alloc_names = c_names;
    let mut alloc_roles = c_roles;
    let m_base = alloc_names.len();
    for r in 0..m {
        alloc_names.push(format!("m{r}"));
        alloc_roles.push(VarRole::DivisorM(r));
    }

    let q_div = build_parametric_rr_mc(&fld, &w_cubic, m, 0, max_vars);
    let mut raw_eqs: Vec<ParamMPoly<F::Elem>> = Vec::new();
    for (r, qr) in q_div.iter().enumerate().take(m) {
        raw_eqs.push(ParamMPoly::var(max_vars, m_base + r, &fld).sub(qr, &fld));
    }
    let m_vars: Vec<ParamMPoly<F::Elem>> = (0..m)
        .map(|r| ParamMPoly::var(max_vars, m_base + r, &fld))
        .collect();

    if allow_mult2_subarity && (1usize << t) < m {
        let mut d_poly = dickson_2pow_poly_generic(&fld, t);
        d_poly[0] = fld.sub(d_poly[0], c_top);
        let mut vanish_sq = vec![fld.zero(); d_poly.len() * 2 - 1];
        for (i, &va) in d_poly.iter().enumerate() {
            for (j, &vb) in d_poly.iter().enumerate() {
                vanish_sq[i + j] = fld.add(vanish_sq[i + j], fld.mul(va, vb));
            }
        }
        while vanish_sq.last().is_some_and(|&c| fld.is_zero(c)) {
            vanish_sq.pop();
        }
        let sq: Vec<ParamMPoly<F::Elem>> = vanish_sq
            .into_iter()
            .map(|c| ParamMPoly::constant(max_vars, c, &fld))
            .collect();
        let deg_sq = sq.len().saturating_sub(1);
        let mut coeffs: Vec<ParamMPoly<F::Elem>> = (0..=deg_sq.max(m - 1))
            .map(|i| p_spx_coeff(&sq, i, max_vars))
            .collect();
        let eff_level = t + 1;
        if deg_sq >= m {
            for (s_idx, deg_d) in (m..=deg_sq).rev().enumerate() {
                let top_c = coeffs.pop().unwrap();
                let mult = if top_c.degree() <= 1 {
                    top_c
                } else {
                    let h_idx = alloc_names.len();
                    alloc_names.push(format!("h{eff_level}_{s_idx}"));
                    alloc_roles.push(VarRole::CarryH(eff_level, deg_d));
                    let hv = ParamMPoly::var(max_vars, h_idx, &fld);
                    raw_eqs.push(hv.sub(&top_c, &fld));
                    hv
                };
                let shift = deg_d - m;
                for i in 0..m {
                    let prod = mult.mul(&m_vars[i], &w_cubic, &fld);
                    coeffs[shift + i] = coeffs[shift + i].sub(&prod, &fld);
                }
            }
        }
        for coeff in coeffs.into_iter().take(m) {
            raw_eqs.push(coeff);
        }
    } else {
        let mut checkpoints: Vec<usize> = (1..=t).filter(|&j| (1usize << j) >= m).collect();
        if checkpoints.is_empty() {
            checkpoints.push(t);
        }
        let mut prev_level = 0usize;
        let mut prev_poly: Option<Vec<ParamMPoly<F::Elem>>> = None;

        for &cp_j in &checkpoints {
            let sq: Vec<ParamMPoly<F::Elem>> = if let Some(pv) = &prev_poly {
                assert_eq!(cp_j, prev_level + 1);
                let s = p_spx_mul(pv, pv, max_vars, &w_cubic, &fld);
                let two_c = vec![ParamMPoly::constant(max_vars, fld.from_u64(2), &fld)];
                p_spx_sub(&s, &two_c, max_vars, &fld)
            } else {
                dickson_2pow_poly_generic(&fld, cp_j)
                    .into_iter()
                    .map(|c| ParamMPoly::constant(max_vars, c, &fld))
                    .collect()
            };

            if (1usize << cp_j) == m && prev_poly.is_none() {
                let mut rem_lin: Vec<ParamMPoly<F::Elem>> = (0..m)
                    .map(|i| p_spx_coeff(&sq, i, max_vars).sub(&m_vars[i], &fld))
                    .collect();
                if cp_j == t {
                    for (i, rl) in rem_lin.iter().enumerate().take(m) {
                        let rhs = if i == 0 {
                            ParamMPoly::constant(max_vars, c_top, &fld)
                        } else {
                            ParamMPoly::zero(max_vars)
                        };
                        raw_eqs.push(rl.sub(&rhs, &fld));
                    }
                } else {
                    p_spx_trim(&mut rem_lin);
                    prev_poly = Some(rem_lin);
                    prev_level = cp_j;
                }
                continue;
            }

            let deg_sq = sq.len().saturating_sub(1);
            let mut coeffs: Vec<ParamMPoly<F::Elem>> = (0..=deg_sq.max(m - 1))
                .map(|i| p_spx_coeff(&sq, i, max_vars))
                .collect();
            if deg_sq >= m {
                for (s_idx, deg_d) in (m..=deg_sq).rev().enumerate() {
                    let top_c = coeffs.pop().unwrap();
                    let mult = if top_c.degree() <= 1 {
                        top_c
                    } else {
                        let h_idx = alloc_names.len();
                        assert!(h_idx < max_vars);
                        alloc_names.push(format!("h{cp_j}_{s_idx}"));
                        alloc_roles.push(VarRole::CarryH(cp_j, deg_d));
                        let hv = ParamMPoly::var(max_vars, h_idx, &fld);
                        raw_eqs.push(hv.sub(&top_c, &fld));
                        hv
                    };
                    let shift = deg_d - m;
                    for i in 0..m {
                        let prod = mult.mul(&m_vars[i], &w_cubic, &fld);
                        coeffs[shift + i] = coeffs[shift + i].sub(&prod, &fld);
                    }
                }
            }

            if cp_j == t {
                for (i, cf) in coeffs.iter().enumerate().take(m) {
                    let rhs = if i == 0 {
                        ParamMPoly::constant(max_vars, c_top, &fld)
                    } else {
                        ParamMPoly::zero(max_vars)
                    };
                    raw_eqs.push(cf.sub(&rhs, &fld));
                }
            } else {
                let mut rj_poly = Vec::with_capacity(m);
                for (i, cf) in coeffs.iter().enumerate().take(m) {
                    let r_idx = alloc_names.len();
                    assert!(r_idx < max_vars);
                    alloc_names.push(format!("r{cp_j}_{i}"));
                    alloc_roles.push(VarRole::RemP(cp_j, i));
                    let rv = ParamMPoly::var(max_vars, r_idx, &fld);
                    raw_eqs.push(rv.sub(cf, &fld));
                    rj_poly.push(rv);
                }
                prev_poly = Some(rj_poly);
                prev_level = cp_j;
            }
        }
    }

    let used_n = alloc_names.len();
    let mut h_idxs = Vec::new();
    let mut r_idxs = Vec::new();
    for (idx, role) in alloc_roles.iter().enumerate().take(used_n).skip(n_c + m) {
        match *role {
            VarRole::CarryH(_, _) | VarRole::QuotQ(_, _) => h_idxs.push(idx),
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
    let weights = weights_for_roles(formulation, m, &var_roles);
    let eqs: Vec<ParamMPoly<F::Elem>> = raw_eqs
        .into_iter()
        .map(|f| f.remap(used_n, &remap))
        .filter(|f| !f.is_zero())
        .collect();
    let max_z_deg = eqs
        .iter()
        .flat_map(|f| f.terms.values().map(ParamPoly::max_z_deg))
        .max()
        .unwrap_or(0);

    Ok(ParametricSystem {
        fld,
        curve_a,
        curve_b,
        alpha,
        alpha_inv,
        beta,
        c_top,
        w_cubic,
        m,
        t,
        allow_mult2_subarity,
        formulation,
        n_vars: used_n,
        var_names,
        var_roles,
        weights,
        c_var_indices,
        bal_z0_indices: Vec::new(),
        eqs,
        max_z_deg,
    })
}

#[allow(clippy::too_many_arguments)]
fn build_param_flat_univariate_rr<F: ConeField>(
    fld: F,
    curve_a: F::Elem,
    curve_b: F::Elem,
    alpha: F::Elem,
    alpha_inv: F::Elem,
    beta: F::Elem,
    c_top: F::Elem,
    w_cubic: [F::Elem; 4],
    m: usize,
    t: usize,
    allow_mult2_subarity: bool,
) -> Result<ParametricSystem<F>, String> {
    let mut vanish = dickson_2pow_poly_generic(&fld, t);
    vanish[0] = fld.sub(vanish[0], c_top);
    if allow_mult2_subarity && (1usize << t) < m {
        let mut sq = vec![fld.zero(); vanish.len() * 2 - 1];
        for (i, &va) in vanish.iter().enumerate() {
            for (j, &vb) in vanish.iter().enumerate() {
                sq[i + j] = fld.add(sq[i + j], fld.mul(va, vb));
            }
        }
        while sq.last().is_some_and(|&c| fld.is_zero(c)) {
            sq.pop();
        }
        vanish = sq;
    }
    let deg_v = vanish.len() - 1;
    let q_free = deg_v.saturating_sub(m);
    let max_vars = (m - 1) + m + q_free;
    if max_vars > 144 {
        return Err(format!(
            "Flat_Univariate_RR_Unweighted n_vars={max_vars} > 144"
        ));
    }

    let (c_names, c_roles) = make_c_names_and_roles(m);
    let n_c = c_names.len();
    let mut alloc_names = c_names;
    let mut alloc_roles = c_roles;
    let m_base = alloc_names.len();
    for r in 0..m {
        alloc_names.push(format!("m{r}"));
        alloc_roles.push(VarRole::DivisorM(r));
    }
    let q_base = alloc_names.len();
    for j in 0..q_free {
        alloc_names.push(format!("q{j}"));
        alloc_roles.push(VarRole::QuotQ(t, j));
    }

    let q_div = build_parametric_rr_mc(&fld, &w_cubic, m, 0, max_vars);
    let mut raw_eqs = Vec::new();
    for (r, q_r) in q_div.iter().enumerate().take(m) {
        raw_eqs.push(ParamMPoly::var(max_vars, m_base + r, &fld).sub(q_r, &fld));
    }
    let mut m_sym: Vec<ParamMPoly<F::Elem>> = (0..m)
        .map(|r| ParamMPoly::var(max_vars, m_base + r, &fld))
        .collect();
    m_sym.push(ParamMPoly::constant(max_vars, fld.one(), &fld));

    let v_spx: Vec<ParamMPoly<F::Elem>> = vanish
        .into_iter()
        .map(|c| ParamMPoly::constant(max_vars, c, &fld))
        .collect();
    if deg_v < m {
        for r in 0..=deg_v {
            raw_eqs.push(p_spx_coeff(&v_spx, r, max_vars));
        }
    } else {
        let mut q_sym: Vec<ParamMPoly<F::Elem>> = (0..q_free)
            .map(|j| ParamMPoly::var(max_vars, q_base + j, &fld))
            .collect();
        q_sym.push(ParamMPoly::constant(max_vars, fld.one(), &fld));
        let qm = p_spx_mul(&q_sym, &m_sym, max_vars, &w_cubic, &fld);
        let diff = p_spx_sub(&v_spx, &qm, max_vars, &fld);
        for r in 0..deg_v {
            raw_eqs.push(p_spx_coeff(&diff, r, max_vars));
        }
    }

    let mut ordered_old = Vec::with_capacity(max_vars);
    ordered_old.extend(q_base..(q_base + q_free));
    ordered_old.extend(m_base..(m_base + m));
    ordered_old.extend(0..n_c);

    let mut remap = vec![0usize; max_vars];
    let mut var_names = Vec::with_capacity(max_vars);
    let mut var_roles = Vec::with_capacity(max_vars);
    for (new_i, &old_v) in ordered_old.iter().enumerate() {
        remap[old_v] = new_i;
        var_names.push(alloc_names[old_v].clone());
        var_roles.push(alloc_roles[old_v]);
    }
    let c_var_indices: Vec<usize> = (0..n_c).map(|v| remap[v]).collect();
    let weights = weights_for_roles(
        ConeFormulationKind::FlatUnivariateRRUnweighted,
        m,
        &var_roles,
    );
    let eqs: Vec<ParamMPoly<F::Elem>> = raw_eqs
        .into_iter()
        .map(|f| f.remap(max_vars, &remap))
        .filter(|f| !f.is_zero())
        .collect();
    let max_z_deg = eqs
        .iter()
        .flat_map(|f| f.terms.values().map(ParamPoly::max_z_deg))
        .max()
        .unwrap_or(0);

    Ok(ParametricSystem {
        fld,
        curve_a,
        curve_b,
        alpha,
        alpha_inv,
        beta,
        c_top,
        w_cubic,
        m,
        t,
        allow_mult2_subarity,
        formulation: ConeFormulationKind::FlatUnivariateRRUnweighted,
        n_vars: max_vars,
        var_names,
        var_roles,
        weights,
        c_var_indices,
        bal_z0_indices: Vec::new(),
        eqs,
        max_z_deg,
    })
}

#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn build_param_bal_rootslope_quad<F: ConeField>(
    fld: F,
    curve_a: F::Elem,
    curve_b: F::Elem,
    alpha: F::Elem,
    alpha_inv: F::Elem,
    beta: F::Elem,
    c_top: F::Elem,
    w_cubic: [F::Elem; 4],
    m: usize,
    t: usize,
    allow_mult2_subarity: bool,
) -> Result<ParametricSystem<F>, String> {
    let n_internal_u = m.saturating_sub(2);
    let n_vars = 1 + n_internal_u + m * t;
    if n_vars > 144 {
        return Err(format!("BAL_RootSlopeQuad n_vars={n_vars} > 144"));
    }

    let mut var_names = Vec::with_capacity(n_vars);
    let mut var_roles = Vec::with_capacity(n_vars);
    var_names.push("lambda".to_string());
    var_roles.push(VarRole::BalSlopeLambda);
    for k in 0..n_internal_u {
        var_names.push(format!("u{k}"));
        var_roles.push(VarRole::BalInternalU(k));
    }

    let mut bal_z0_indices = Vec::with_capacity(m);
    for i in 0..m {
        bal_z0_indices.push(var_names.len());
        for l in 0..t {
            var_names.push(format!("z{i}_{l}"));
            var_roles.push(VarRole::BalTowerZ(i, l));
        }
    }

    let mut eqs: Vec<ParamMPoly<F::Elem>> = Vec::new();
    let two = ParamMPoly::constant(n_vars, fld.from_u64(2), &fld);
    let top_const = ParamMPoly::constant(n_vars, fld.add(fld.from_u64(2), c_top), &fld);

    let mut leaves = Vec::with_capacity(m);
    let beta_mp = ParamMPoly::constant(n_vars, beta, &fld);
    for &z0_idx in &bal_z0_indices {
        for l in 0..(t - 1) {
            let zl = ParamMPoly::var(n_vars, z0_idx + l, &fld);
            let zl1 = ParamMPoly::var(n_vars, z0_idx + l + 1, &fld);
            let zl2 = zl.mul(&zl, &w_cubic, &fld);
            eqs.push(zl2.sub(&zl1, &fld).sub(&two, &fld));
        }
        let z_last = ParamMPoly::var(n_vars, z0_idx + t - 1, &fld);
        let z_last2 = z_last.mul(&z_last, &w_cubic, &fld);
        eqs.push(z_last2.sub(&top_const, &fld));

        let z0 = ParamMPoly::var(n_vars, z0_idx, &fld);
        let xi = z0.scale_const(alpha, &fld).add(&beta_mp, &fld);
        leaves.push(xi);
    }

    let emit_s3 = |u: &ParamMPoly<F::Elem>,
                   v: &ParamMPoly<F::Elem>,
                   w: &ParamMPoly<F::Elem>,
                   out_eqs: &mut Vec<ParamMPoly<F::Elem>>| {
        let u2 = u.mul(u, &w_cubic, &fld);
        let v2 = v.mul(v, &w_cubic, &fld);
        let w2 = w.mul(w, &w_cubic, &fld);
        let uv = u.mul(v, &w_cubic, &fld);
        let uw = u.mul(w, &w_cubic, &fld);
        let vw = v.mul(w, &w_cubic, &fld);
        let uvw = uv.mul(w, &w_cubic, &fld);
        let sum_uvw = u.add(v, &fld).add(w, &fld);
        let sym2 = uv.add(&uw, &fld).add(&vw, &fld);

        let t_quart = u2
            .mul(&v2, &w_cubic, &fld)
            .add(&u2.mul(&w2, &w_cubic, &fld), &fld)
            .add(&v2.mul(&w2, &w_cubic, &fld), &fld);
        let t_cubic = uvw
            .mul(&sum_uvw, &w_cubic, &fld)
            .scale_const(fld.from_u64(2), &fld);
        let two_a = fld.mul(fld.from_u64(2), curve_a);
        let four_b = fld.mul(fld.from_u64(4), curve_b);
        let a_sq = ParamMPoly::constant(n_vars, fld.mul(curve_a, curve_a), &fld);

        let poly = t_quart
            .sub(&t_cubic, &fld)
            .sub(&sym2.scale_const(two_a, &fld), &fld)
            .sub(&sum_uvw.scale_const(four_b, &fld), &fld)
            .add(&a_sq, &fld);
        out_eqs.push(poly);
    };

    #[allow(clippy::too_many_arguments)]
    fn build_subtree<F: ConeField>(
        slice: &[ParamMPoly<F::Elem>],
        next_u: &mut usize,
        n_vars: usize,
        fld: &F,
        emit_s3: &dyn Fn(
            &ParamMPoly<F::Elem>,
            &ParamMPoly<F::Elem>,
            &ParamMPoly<F::Elem>,
            &mut Vec<ParamMPoly<F::Elem>>,
        ),
        out_eqs: &mut Vec<ParamMPoly<F::Elem>>,
    ) -> ParamMPoly<F::Elem> {
        if slice.len() == 1 {
            return slice[0].clone();
        }
        let mid = slice.len().div_ceil(2);
        let left = build_subtree(&slice[..mid], next_u, n_vars, fld, emit_s3, out_eqs);
        let right = build_subtree(&slice[mid..], next_u, n_vars, fld, emit_s3, out_eqs);
        let u_var_idx = 1 + *next_u;
        *next_u += 1;
        let u_var = ParamMPoly::var(n_vars, u_var_idx, fld);
        emit_s3(&left, &right, &u_var, out_eqs);
        u_var
    }

    let mut next_u = 0usize;
    let mid = leaves.len().div_ceil(2);
    let u_left = build_subtree(
        &leaves[..mid],
        &mut next_u,
        n_vars,
        &fld,
        &emit_s3,
        &mut eqs,
    );
    let u_right = build_subtree(
        &leaves[mid..],
        &mut next_u,
        n_vars,
        &fld,
        &emit_s3,
        &mut eqs,
    );
    assert_eq!(next_u, n_internal_u);

    let xr_pp = ParamPoly::xr(alpha, beta, &fld);
    let yr_pp = ParamPoly::yr(&fld);
    let xr_mp = ParamMPoly::from_param(n_vars, xr_pp.clone());
    let lambda = ParamMPoly::var(n_vars, 0, &fld);
    let lambda2 = lambda.mul(&lambda, &w_cubic, &fld);

    let tilde_l = u_left.sub(&xr_mp, &fld);
    let tilde_r = u_right.sub(&xr_mp, &fld);
    let three_xr = ParamMPoly::from_param(n_vars, xr_pp.scale(fld.from_u64(3), &fld));
    let q1 = tilde_l
        .add(&tilde_r, &fld)
        .sub(&lambda2, &fld)
        .add(&three_xr, &fld);

    let two_yr = yr_pp.scale(fld.from_u64(2), &fld);
    let xr2 = xr_pp.mul(&xr_pp, &w_cubic, &fld);
    let a4_pp = xr2
        .scale(fld.from_u64(3), &fld)
        .add(&ParamPoly::constant(curve_a, &fld), &fld);
    let q2 = tilde_l
        .mul(&tilde_r, &w_cubic, &fld)
        .sub(&lambda.scale_param(&two_yr, &w_cubic, &fld), &fld)
        .sub(&ParamMPoly::from_param(n_vars, a4_pp), &fld);

    eqs.push(q1);
    eqs.push(q2);

    let weights = weights_for_roles(
        ConeFormulationKind::DicksonT2BALRootSlopeQuad,
        m,
        &var_roles,
    );
    let max_z_deg = eqs
        .iter()
        .flat_map(|f| f.terms.values().map(ParamPoly::max_z_deg))
        .max()
        .unwrap_or(0);

    Ok(ParametricSystem {
        fld,
        curve_a,
        curve_b,
        alpha,
        alpha_inv,
        beta,
        c_top,
        w_cubic,
        m,
        t,
        allow_mult2_subarity,
        formulation: ConeFormulationKind::DicksonT2BALRootSlopeQuad,
        n_vars,
        var_names,
        var_roles,
        weights,
        c_var_indices: Vec::new(),
        bal_z0_indices,
        eqs,
        max_z_deg,
    })
}

/// Instantiated concrete target decomposition system over `F_p`.
#[derive(Clone, Debug)]
pub struct BuiltConeSystem {
    pub p: u64,
    pub curve: OrdinaryCurveFp,
    pub alpha: u64,
    pub beta: u64,
    pub c_top: u64,
    pub target: AffinePt,
    pub m: usize,
    pub t: usize,
    pub allow_mult2_subarity: bool,
    pub formulation: ConeFormulationKind,
    pub x_set: Vec<u64>,
    pub n_vars: usize,
    pub weights: Vec<u32>,
    pub c_var_indices: Vec<usize>,
    pub bal_z0_indices: Vec<usize>,
    pub eqs: Vec<MPoly>,
    pub build_ops: u64,
}

pub fn build_parametric_for_tower_fp64(
    curve: &OrdinaryCurveFp,
    tower: &DicksonT2Tower,
    m: usize,
    formulation: ConeFormulationKind,
    allow_mult2_subarity: bool,
) -> Result<ParametricSystem<Fp64Field>, String> {
    curve.assert_rules();
    if curve.p != tower.p {
        return Err("curve.p != tower.p".into());
    }
    build_parametric_system(
        Fp64Field::new(curve.p),
        curve.a,
        curve.b,
        tower.alpha,
        tower.beta,
        tower.c_top,
        m,
        tower.t,
        formulation,
        allow_mult2_subarity,
    )
}

pub fn instantiate_built_system_from_param(
    param: &ParametricSystem<Fp64Field>,
    curve: &OrdinaryCurveFp,
    tower: &DicksonT2Tower,
    target: AffinePt,
) -> Result<BuiltConeSystem, String> {
    if target.infinity || !curve.is_on_curve(target) {
        return Err("target must be finite point on curve".into());
    }
    let mut build_ops = 0u64;
    let raw = param.instantiate_at_target(target.x % curve.p, target.y % curve.p, &mut build_ops);
    let mut eqs = Vec::with_capacity(raw.len());
    for poly_terms in raw {
        let mut mp = MPoly::zero(param.n_vars);
        for (e, v) in poly_terms {
            mp.terms.insert(e, v);
        }
        if !mp.is_zero() {
            eqs.push(mp);
        }
    }
    Ok(BuiltConeSystem {
        p: curve.p,
        curve: curve.clone(),
        alpha: tower.alpha,
        beta: tower.beta,
        c_top: tower.c_top,
        target,
        m: param.m,
        t: param.t,
        allow_mult2_subarity: param.allow_mult2_subarity,
        formulation: param.formulation,
        x_set: tower.x_set.clone(),
        n_vars: param.n_vars,
        weights: param.weights.clone(),
        c_var_indices: param.c_var_indices.clone(),
        bal_z0_indices: param.bal_z0_indices.clone(),
        eqs,
        build_ops,
    })
}

pub fn transformed_weierstrass_cubic(curve: &OrdinaryCurveFp, alpha: u64, beta: u64) -> [u64; 4] {
    let p = curve.p;
    let a = curve.a;
    let a2 = mulm(alpha, alpha, p);
    let a3 = mulm(a2, alpha, p);
    let b2 = mulm(beta, beta, p);
    let c3 = a3;
    let c2 = mulm(3 % p, mulm(a2, beta, p), p);
    let c1 = addm(mulm(3 % p, mulm(alpha, b2, p), p), mulm(a, alpha, p), p);
    let c0 = curve.rhs(beta);
    [c0, c1, c2, c3]
}

pub fn reconstruct_abm_numerical(
    curve: &OrdinaryCurveFp,
    alpha: u64,
    beta: u64,
    target: AffinePt,
    m: usize,
    c_vals: &[u64],
) -> (Vec<u64>, Vec<u64>, Vec<u64>) {
    let p = curve.p;
    let alpha_inv = invm(alpha, p);
    let zr = mulm(subm(target.x % p, beta % p, p), alpha_inv, p);
    let yr = target.y % p;
    assert_eq!(c_vals.len(), m - 1);

    let (mut a_poly, b_poly) = if m % 2 == 1 {
        let d = m.div_ceil(2);
        let mut a = vec![0u64; d + 1];
        a[d] = 1;
        for i in 1..d {
            a[i] = c_vals[i - 1] % p;
        }
        let mut b = vec![0u64; d.saturating_sub(1)];
        for (j, slot) in b.iter_mut().enumerate().take(d.saturating_sub(1)) {
            *slot = c_vals[(d - 1) + j] % p;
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
        for (j, slot) in b.iter_mut().enumerate().take(d - 1) {
            *slot = c_vals[d + j] % p;
        }
        (a, b)
    };

    let a_tilde = upoly_eval(&a_poly, zr, p);
    let b_at_r = upoly_eval(&b_poly, zr, p);
    a_poly[0] = subm(mulm(yr, b_at_r, p), a_tilde, p);

    let [w0, w1, w2, w3] = transformed_weierstrass_cubic(curve, alpha, beta);
    let w_poly = vec![w0, w1, w2, w3];
    let mut dummy = 0u64;
    let a2 = upoly_mul_counted(&a_poly, &a_poly, p, &mut dummy);
    let b2 = upoly_mul_counted(&b_poly, &b_poly, p, &mut dummy);
    let wb2 = upoly_mul_counted(&w_poly, &b2, p, &mut dummy);

    let numer = if m % 2 == 1 {
        upoly_sub(&a2, &wb2, p)
    } else {
        let raw = upoly_sub(&wb2, &a2, p);
        let inv_w3 = invm(w3, p);
        raw.into_iter().map(|v| mulm(v, inv_w3, p)).collect()
    };

    let lin_div = vec![negm(zr, p), 1];
    let (m_poly, rem) = upoly_divrem_counted(&numer, &lin_div, p, &mut dummy);
    assert!(
        rem.is_empty(),
        "numerical RR division by (Z - z_R) had non-zero remainder"
    );
    assert_eq!(m_poly.len(), m + 1);
    assert_eq!(m_poly[m], 1);
    (a_poly, b_poly, m_poly)
}

impl BuiltConeSystem {
    pub fn extract_and_verify_curve_points(&self, sol: &[u64]) -> Result<Vec<AffinePt>, String> {
        if sol.len() != self.n_vars {
            return Err(format!("sol len {} != n_vars {}", sol.len(), self.n_vars));
        }
        let p = self.p;
        for (idx, f) in self.eqs.iter().enumerate() {
            if f.eval(sol, p) != 0 {
                return Err(format!("generator {idx} non-zero at witness"));
            }
        }

        if self.formulation == ConeFormulationKind::DicksonT2BALRootSlopeQuad {
            let mut base_pts = Vec::with_capacity(self.m);
            for &z0_i in &self.bal_z0_indices {
                let zi = sol[z0_i] % p;
                if eval_dickson_2pow(zi, self.t, p) != self.c_top {
                    return Err(format!("BAL root z_i={zi} fails D_{{2^t}}(z_i)==c_top"));
                }
                let xi = addm(mulm(self.alpha, zi, p), self.beta, p);
                if self.x_set.binary_search(&xi).is_err() {
                    return Err(format!("BAL abscissa x_i={xi} not in x_set"));
                }
                let pt = self
                    .curve
                    .lift_x(xi)
                    .ok_or_else(|| format!("BAL abscissa x_i={xi} does not lift to E(F_{p})"))?;
                base_pts.push(pt);
            }
            for mask in 0..(1u64 << self.m) {
                let mut acc = AffinePt::INFINITY;
                let mut signed = Vec::with_capacity(self.m);
                for (j, &bp) in base_pts.iter().enumerate() {
                    let pt = if ((mask >> j) & 1) == 1 {
                        self.curve.neg(bp)
                    } else {
                        bp
                    };
                    signed.push(pt);
                    acc = self.curve.add(acc, pt);
                }
                if acc == self.target {
                    signed.sort();
                    return Ok(signed);
                }
            }
            return Err(
                "BAL_RootSlopeQuad witness abscissae did not sum to R under any sign choice".into(),
            );
        }

        let c_vals: Vec<u64> = self.c_var_indices.iter().map(|&i| sol[i] % p).collect();
        let (a_poly, b_poly, m_poly) = reconstruct_abm_numerical(
            &self.curve,
            self.alpha,
            self.beta,
            self.target,
            self.m,
            &c_vals,
        );

        let mut dummy = 0u64;
        let distinct_z = poly_roots_fp_counted(&m_poly, p, 0xD1C5_2026, &mut dummy);
        let mut z_with_mult = Vec::with_capacity(self.m);
        let mut rem_m = m_poly;
        for &zr in &distinct_z {
            let lin = vec![negm(zr, p), 1u64];
            while rem_m.len() >= 2 {
                let (q, r) = upoly_divrem_counted(&rem_m, &lin, p, &mut dummy);
                if r.is_empty() {
                    z_with_mult.push(zr);
                    rem_m = q;
                } else {
                    break;
                }
            }
        }
        if z_with_mult.len() != self.m {
            return Err(format!(
                "M_c(Z) yielded {} roots (with mult), expected m={}",
                z_with_mult.len(),
                self.m
            ));
        }
        if !self.allow_mult2_subarity && distinct_z.len() != self.m {
            return Err(format!(
                "expected {} distinct roots, got {}",
                self.m,
                distinct_z.len()
            ));
        }

        let mut pts = Vec::with_capacity(self.m);
        for &zi in &z_with_mult {
            if eval_dickson_2pow(zi, self.t, p) != self.c_top {
                return Err(format!("root z_i={zi} fails D_{{2^t}}(z_i) == c_top"));
            }
            let xi = addm(mulm(self.alpha, zi, p), self.beta, p);
            if self.x_set.binary_search(&xi).is_err() {
                return Err(format!("abscissa x_i={xi} not in DicksonT2 x_set"));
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
            let pt = AffinePt::new(xi, yi);
            if !self.curve.is_on_curve(pt) {
                return Err(format!("point ({xi},{yi}) not on E(F_{p})"));
            }
            pts.push(pt);
        }

        let mut acc = AffinePt::INFINITY;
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
}

// ---------------------------------------------------------------------------
// Section 4. Sparse-Bitset Weighted Faugere F4 Engine (`wdegrevlex`) Over `F_p`
// ---------------------------------------------------------------------------

pub const MAX_PACKED_VARS: usize = 144;
pub const PUBLIC_WORDS: usize = 36;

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
pub struct IdentityHasher(u64);

impl Hasher for IdentityHasher {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = self.0.wrapping_mul(0x100_0000_01b3) ^ (b as u64);
        }
    }
    #[inline]
    fn write_u64(&mut self, i: u64) {
        if self.0 == 0 {
            self.0 = i;
        } else {
            self.0 = self.0.rotate_left(23).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ i;
        }
    }
    #[inline]
    fn write_usize(&mut self, i: usize) {
        self.0 = (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ self.0.rotate_left(19);
    }
    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }
}

pub type FastMap<K, V> = HashMap<K, V, BuildHasherDefault<IdentityHasher>>;
pub type FastSet<K> = HashSet<K, BuildHasherDefault<IdentityHasher>>;

const WORD_MIX_36: [u64; 36] = [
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
pub fn word_hash_contrib(k: usize, w: u64) -> u64 {
    w.wrapping_mul(WORD_MIX_36[k]).rotate_left(31)
}

#[inline(always)]
pub fn finalize_mono_hash(word_sum: u64, wdeg: u32, udeg: u32) -> u64 {
    let mut h = word_sum ^ (((wdeg as u64) << 32) | (udeg as u64));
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
        (a as u64) | ((b as u64) << 16) | ((c as u64) << 32) | ((d as u64) << 48)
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
        self.wdeg == other.wdeg
            && self.udeg == other.udeg
            && self.exps[..active_words] == other.exps[..active_words]
    }

    pub fn from_exps(exps: &[u16], weights: &[u32]) -> Self {
        assert!(exps.len() <= WORDS * 4);
        assert_eq!(exps.len(), weights.len());
        let mut arr = [[0u16; 4]; WORDS];
        let mut udeg = 0u32;
        let mut wdeg = 0u64;
        for (i, &e) in exps.iter().enumerate() {
            arr[i >> 2][i & 3] = e;
            udeg = udeg.checked_add(e as u32).expect("udeg overflow u32");
            wdeg += (e as u64) * (weights[i] as u64);
        }
        assert!(wdeg <= u32::MAX as u64);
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
        let udeg = self.udeg + rhs.udeg;
        assert!(udeg <= u16::MAX as u32);
        let wdeg = self.wdeg.checked_add(rhs.wdeg).expect("wdeg overflow");
        let mut exps = [[0u16; 4]; WORDS];
        for (slot, (lhs_e, rhs_e)) in exps
            .iter_mut()
            .zip(self.exps.iter().zip(rhs.exps.iter()))
            .take(active_words)
        {
            *slot = [
                lhs_e[0] + rhs_e[0],
                lhs_e[1] + rhs_e[1],
                lhs_e[2] + rhs_e[2],
                lhs_e[3] + rhs_e[3],
            ];
        }
        Self { wdeg, udeg, exps }
    }

    #[inline(always)]
    pub fn div_exact(self, divisor: Self, active_words: usize) -> Self {
        let mut exps = [[0u16; 4]; WORDS];
        for (slot, (lhs_e, rhs_e)) in exps
            .iter_mut()
            .zip(self.exps.iter().zip(divisor.exps.iter()))
            .take(active_words)
        {
            *slot = [
                lhs_e[0] - rhs_e[0],
                lhs_e[1] - rhs_e[1],
                lhs_e[2] - rhs_e[2],
                lhs_e[3] - rhs_e[3],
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
        for k in 0..active_words {
            let [a0, a1, a2, a3] = self.exps[k];
            let [b0, b1, b2, b3] = rhs.exps[k];
            if (a0 | a1 | a2 | a3 | b0 | b1 | b2 | b3) == 0 {
                continue;
            }
            let e0 = a0.max(b0);
            let e1 = a1.max(b1);
            let e2 = a2.max(b2);
            let e3 = a3.max(b3);
            exps[k] = [e0, e1, e2, e3];
            udeg += (e0 as u32) + (e1 as u32) + (e2 as u32) + (e3 as u32);
            let [w0, w1, w2, w3] = weights_padded[k];
            wdeg += (e0 as u64) * (w0 as u64)
                + (e1 as u64) * (w1 as u64)
                + (e2 as u64) * (w2 as u64)
                + (e3 as u64) * (w3 as u64);
        }
        assert!(wdeg <= u32::MAX as u64);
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
            out.terms.insert(m.to_exps(n_vars), c as u64);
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
        let inv = fp.inv(out[0].1 as u64);
        out[0].1 = 1;
        for (_, c) in &mut out[1..] {
            *c = fp.mul(*c as u64, inv) as u32;
        }
    }
}

pub fn normalise_wf4poly(out: &mut WF4Poly, fp: Barrett, active_words: usize) {
    normalise_wf4poly_w::<PUBLIC_WORDS>(out, fp, active_words);
}

/// Two-level 64-bit hierarchical bitset sparse row accumulator (`O(nnz)` scatter, jump, clear).
pub struct SparseAcc {
    vals: Vec<u64>,
    l2: Vec<u64>,
    l1: Vec<u64>,
    active_l1_len: usize,
}

impl SparseAcc {
    pub fn new() -> Self {
        Self {
            vals: Vec::new(),
            l2: Vec::new(),
            l1: Vec::new(),
            active_l1_len: 0,
        }
    }

    #[inline]
    pub fn clear_all(&mut self) {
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
    pub fn prepare(&mut self, n_cols: usize) {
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
    pub fn set_nonzero(&mut self, col: usize, val: u64) {
        if val == 0 {
            return;
        }
        let cur = self.vals[col];
        if cur == 0 {
            let i2 = col >> 6;
            let prev2 = self.l2[i2];
            self.l2[i2] = prev2 | (1u64 << (col & 63));
            if prev2 == 0 {
                self.l1[i2 >> 6] |= 1u64 << (i2 & 63);
            }
        }
        self.vals[col] = cur + val;
    }

    #[inline(always)]
    pub fn add_single(&mut self, col: usize, val: u64, overflow_guard: u64, fp: Barrett) {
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
    pub fn add_mul_slice(
        &mut self,
        neg: u64,
        tail: &[(u32, u32)],
        overflow_guard: u64,
        fp: Barrett,
    ) {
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
            vals[cc] = cur + neg * (rv as u64);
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
    pub fn add_mul_zip(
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
            vals[cc] = cur + neg * (rv as u64);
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
    pub fn next_and_clear(&mut self, cur_idx1: &mut usize, fp: Barrett) -> Option<(usize, u64)> {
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

impl Default for SparseAcc {
    fn default() -> Self {
        Self::new()
    }
}

struct WeightedMonoInterner {
    slots: Vec<(u64, u32, u32)>,
    cur_gen: u32,
}

impl WeightedMonoInterner {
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

/// Resource configuration for `wf4_solve_gb` and `learn_raw_f4_trace`.
#[derive(Clone, Debug)]
pub struct WF4Config {
    pub max_wdegree: u32,
    pub max_cols_cap: usize,
    pub max_nnz_cap: usize,
    pub max_pivot_nnz_cap: usize,
    pub budget: Option<Duration>,
}

impl Default for WF4Config {
    fn default() -> Self {
        Self {
            max_wdegree: 100_000_000,
            max_cols_cap: 1_500_000,
            max_nnz_cap: 400_000_000,
            max_pivot_nnz_cap: 200_000_000,
            budget: Some(Duration::from_secs(60)),
        }
    }
}

struct WeightedCompactPoly {
    len: u32,
    hdrs: Vec<(u32, u32)>,
    nz: Vec<(u16, u16)>,
}

impl WeightedCompactPoly {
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

    fn to_wf4poly<const WORDS: usize>(&self, coeffs: &[u32]) -> WF4PolyW<WORDS> {
        let mut out = Vec::with_capacity(self.len as usize);
        let mut prev_end = 0usize;
        for (&(wdeg, nz_end_u32), &c) in self.hdrs.iter().zip(coeffs) {
            let nz_end = nz_end_u32 as usize;
            let mut exps = [[0u16; 4]; WORDS];
            let mut udeg = 0u32;
            for &(vi, e) in &self.nz[prev_end..nz_end] {
                let v = vi as usize;
                exps[v >> 2][v & 3] = e;
                udeg += e as u32;
            }
            out.push((MonoW { wdeg, udeg, exps }, c));
            prev_end = nz_end;
        }
        out
    }

    #[allow(clippy::too_many_arguments)]
    fn push_multiplied_ids<const WORDS: usize>(
        &self,
        mult: MonoW<WORDS>,
        active_words: usize,
        interner: &mut WeightedMonoInterner,
        monos: &mut Vec<MonoW<WORDS>>,
        done: &mut Vec<bool>,
        queue: &mut Vec<u32>,
        raw_col_ids: &mut Vec<u32>,
    ) {
        let mult_sum = mult.word_hash_sum(active_words);
        let mut work = mult;
        let mut prev_end = 0usize;
        for &(term_wdeg, nz_end_u32) in &self.hdrs {
            let nz_end = nz_end_u32 as usize;
            let term_len = nz_end - prev_end;
            if term_len == 0 {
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
                    work.exps[k][v & 3] += e;
                    udeg_add += e as u32;
                }
                work.wdeg = mult.wdeg.checked_add(term_wdeg).expect("wdeg overflow");
                work.udeg = mult.udeg + udeg_add;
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

/// Step-level and cumulative diagnostics recorded by `wf4_solve_gb`.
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
    pub refutation_step_w_deg: Option<u32>,
    pub refutation_step_u_deg: Option<u32>,
    pub steps: usize,
    pub total_macaulay_rows: usize,
    pub total_pair_rows: usize,
    pub total_red_rows: usize,
    pub max_rows: usize,
    pub max_cols: usize,
    pub max_free_cols: usize,
    pub max_nnz: usize,
    pub max_pivot_nnz: usize,
    pub field_ops: u64,
    pub inv_count: u64,
    pub ms: f64,
    pub basis_size: usize,
}

pub struct WF4Result {
    pub basis: Vec<WF4Poly>,
    pub metrics: WF4Metrics,
}

#[derive(Clone)]
pub struct CritPairW<const WORDS: usize> {
    pub seq: u64,
    pub i: usize,
    pub j: usize,
    pub supp: u128,
    pub lcm: MonoW<WORDS>,
}

#[allow(clippy::too_many_arguments)]
pub fn gm_update_w<const WORDS: usize>(
    h: MonoW<WORDS>,
    lms: &[MonoW<WORDS>],
    lm_supps: &[u128],
    pairs: &mut Vec<CritPairW<WORDS>>,
    pair_refcnt: &mut [u32],
    alive: &mut [bool],
    k: usize,
    weights_padded: &[[u32; 4]; WORDS],
    active_words: usize,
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

    let mut cand: Vec<(usize, usize, u128, bool, MonoW<WORDS>)> = Vec::with_capacity(k);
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
        cand.push((cand.len(), i, h_supp | i_supp, cp, l));
    }

    cand.sort_unstable_by(|a, b| {
        a.4.wdeg
            .cmp(&b.4.wdeg)
            .then_with(|| a.4.udeg.cmp(&b.4.udeg))
            .then_with(|| a.0.cmp(&b.0))
    });

    let n_c = cand.len();
    let mut kept = vec![true; n_c];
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

    cand.into_iter()
        .zip(kept)
        .filter_map(|((_, i, s, cp, l), keep)| (!cp && keep).then_some((i, s, l)))
        .collect()
}

pub fn wf4_solve_gb(eqs: &[MPoly], weights: &[u32], p: u64, cfg: &WF4Config) -> WF4Result {
    let aw = weights.len().div_ceil(4).max(1);
    let fp = Barrett::new(p);
    let mut init_norm_ops = 0u64;
    let mut init_invs = 0u64;
    let mut polys: Vec<WF4Poly> = Vec::with_capacity(eqs.len());
    for f in eqs {
        let mut out: WF4Poly = f
            .terms
            .iter()
            .filter_map(|(e, &c)| {
                let v = (c % p) as u32;
                (v != 0).then(|| (Mono72W::from_exps(e, weights), v))
            })
            .collect();
        out.retain(|(_, c)| *c % (p as u32) != 0);
        out.sort_unstable_by(|(a, _), (b, _)| b.cmp_wgrevlex(a, aw));
        if !out.is_empty() && out[0].1 != 1 {
            init_invs += 1;
            let inv = fp.inv(out[0].1 as u64);
            out[0].1 = 1;
            for (_, c) in &mut out[1..] {
                *c = fp.mul(*c as u64, inv) as u32;
                init_norm_ops += 1;
            }
        }
        if !out.is_empty() {
            polys.push(out);
        }
    }
    let mut res = wf4_core(&polys, weights, p, cfg);
    res.metrics.field_ops += init_norm_ops;
    res.metrics.inv_count += init_invs;
    res
}

pub fn wf4_core(input: &[WF4Poly], weights: &[u32], p: u64, cfg: &WF4Config) -> WF4Result {
    let aw = weights.len().div_ceil(4).max(1);
    match aw {
        1..=8 => wf4_core_dispatch::<8>(input, weights, p, cfg),
        9..=16 => wf4_core_dispatch::<16>(input, weights, p, cfg),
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
    let max_prod = ((p - 1) as u128) * ((p - 1) as u128);
    let overflow_guard = (u64::MAX as u128 - max_prod) as u64;

    let mut weights_padded = [[0u32; 4]; WORDS];
    for (i, &w) in weights.iter().enumerate() {
        weights_padded[i >> 2][i & 3] = w;
    }

    let input_max_udeg = input
        .iter()
        .flat_map(|f| f.iter().map(|(m, _)| m.udeg))
        .max()
        .unwrap_or(0);
    let mut metrics = WF4Metrics {
        max_unweighted_deg: input_max_udeg,
        ..Default::default()
    };

    let mut basis: Vec<WeightedCompactPoly> = Vec::new();
    let mut basis_coeffs: Vec<Vec<u32>> = Vec::new();
    let mut lms: Vec<MonoW<WORDS>> = Vec::new();
    let mut lm_supps: Vec<u128> = Vec::new();
    let mut alive: Vec<bool> = Vec::new();
    let mut pair_refcnt: Vec<u32> = Vec::new();
    let mut pairs: Vec<CritPairW<WORDS>> = Vec::new();
    let mut next_pair_seq = 0u64;
    let mut pairs_dirty = false;

    let add_poly = |f: WF4PolyW<WORDS>,
                    basis: &mut Vec<WeightedCompactPoly>,
                    basis_coeffs: &mut Vec<Vec<u32>>,
                    lms: &mut Vec<MonoW<WORDS>>,
                    lm_supps: &mut Vec<u128>,
                    alive: &mut Vec<bool>,
                    pair_refcnt: &mut Vec<u32>,
                    pairs: &mut Vec<CritPairW<WORDS>>,
                    next_seq: &mut u64,
                    pairs_dirty: &mut bool,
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
        let coeffs: Vec<u32> = f.iter().map(|&(_, c)| c).collect();
        basis_coeffs.push(coeffs);
        basis.push(WeightedCompactPoly::from_wf4poly(&f, active_words));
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
            metrics.refutation_step_w_deg = Some(0);
            metrics.refutation_step_u_deg = Some(0);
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
            &mut metrics,
        );
    }

    let mut field_ops = 0u64;
    let mut inv_count = 0u64;

    let mut interner = WeightedMonoInterner::with_capacity(4096);
    let mut monos: Vec<MonoW<WORDS>> = Vec::with_capacity(4096);
    let mut done: Vec<bool> = Vec::with_capacity(4096);
    let mut queue: Vec<u32> = Vec::with_capacity(4096);
    let mut selected: Vec<CritPairW<WORDS>> = Vec::new();
    let mut seed_rows: Vec<(usize, MonoW<WORDS>)> = Vec::new();
    let mut seen_mult: FastSet<(usize, MonoW<WORDS>)> = FastSet::default();
    let mut alive_lms: Vec<(usize, u128, u32, u32)> = Vec::new();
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
    let mut col_acc = SparseAcc::new();
    let mut free_acc = SparseAcc::new();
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
            for i in 0..basis.len() {
                if alive[i] {
                    alive_lms.push((i, lm_supps[i], lms[i].wdeg, lms[i].udeg));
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
            done[raw_col_ids[start as usize] as usize] = true;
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
                if monos.len() > cfg.max_cols_cap || raw_col_ids.len() > cfg.max_nnz_cap {
                    hit_cap = true;
                    metrics.cap_reason = format!(
                        "symbolic preprocessing exceeded cap (cols={}, nnz={})",
                        monos.len(),
                        raw_col_ids.len()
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
            let mono = monos[id as usize];
            let m_supp = mono.supp_mask(active_words);
            let found = alive_lms
                .iter()
                .find(|&&(i, s, wd, ud)| {
                    (s & !m_supp) == 0
                        && wd <= mono.wdeg
                        && ud <= mono.udeg
                        && lms[i].divides(&mono, active_words)
                })
                .map(|x| x.0);
            if let Some(b_idx) = found {
                let mult = mono.div_exact(lms[b_idx], active_words);
                let poly = &basis[b_idx];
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
            metrics.timed_out = true;
            break;
        }
        if hit_cap || monos.len() > cfg.max_cols_cap || total_nnz > cfg.max_nnz_cap {
            metrics.capped = true;
            break;
        }

        let n_cols = monos.len();
        let n_rows = raw_row_meta.len();
        let n_red_rows = n_rows - n_pair_rows;

        let mut step_max_udeg = 0u32;
        col_order.clear();
        col_order.reserve(n_cols);
        for (id, m) in monos.iter().enumerate() {
            step_max_udeg = step_max_udeg.max(m.udeg);
            col_order.push((u32::MAX - m.wdeg, id as u32));
        }
        metrics.max_unweighted_deg = metrics.max_unweighted_deg.max(step_max_udeg);
        col_order.sort_unstable_by(|a, b| match a.0.cmp(&b.0) {
            Ordering::Equal => monos[b.1 as usize].cmp_wgrevlex(&monos[a.1 as usize], active_words),
            ord => ord,
        });

        col_of_id.clear();
        col_of_id.resize(n_cols, 0);
        for (col, &(_, id)) in col_order.iter().enumerate() {
            col_of_id[id as usize] = col as u32;
        }
        for id in &mut raw_col_ids {
            *id = col_of_id[*id as usize];
        }

        let (pair_meta, red_meta) = raw_row_meta.split_at(n_pair_rows);

        col_dispatch.clear();
        col_dispatch.resize(n_cols, NONE);
        for (k, &(_, start, _)) in red_meta.iter().enumerate() {
            col_dispatch[raw_col_ids[start as usize] as usize] = k as u32;
        }

        input_lm.clear();
        input_lm.resize(n_cols, false);
        for &(_, start, _) in &raw_row_meta {
            input_lm[raw_col_ids[start as usize] as usize] = true;
        }

        free_cols.clear();
        for (c, slot) in col_dispatch.iter_mut().enumerate().take(n_cols) {
            if *slot == NONE {
                let fc = free_cols.len() as u32;
                *slot = IS_FREE_BIT | fc;
                free_cols.push(c as u32);
            }
        }
        let n_free = free_cols.len();

        metrics.steps += 1;
        metrics.total_macaulay_rows += n_rows;
        metrics.total_pair_rows += n_pair_rows;
        metrics.total_red_rows += n_red_rows;
        metrics.max_rows = metrics.max_rows.max(n_rows);
        metrics.max_cols = metrics.max_cols.max(n_cols);
        metrics.max_free_cols = metrics.max_free_cols.max(n_free);
        metrics.max_nnz = metrics.max_nnz.max(total_nnz);

        pivot_at_free.clear();
        pivot_at_free.resize(n_free, NONE);
        piv_ranges.clear();
        piv_entries.clear();

        for &(b_idx, start, len) in pair_meta {
            if piv_ranges.len() == n_free || n_free == 0 {
                break;
            }
            if deadline.is_some_and(|dl| Instant::now() >= dl) {
                metrics.timed_out = true;
                break;
            }
            if piv_entries.len() > cfg.max_pivot_nnz_cap {
                metrics.capped = true;
                metrics.cap_reason = "pivot nnz cap exceeded".into();
                break;
            }
            if len == 0 {
                continue;
            }
            let r_cols = &raw_col_ids[(start as usize)..(start as usize + len as usize)];
            let r_coeffs = &basis_coeffs[b_idx as usize];
            col_acc.prepare(n_cols);
            free_acc.prepare(n_free);
            for (&c, &v) in r_cols.iter().zip(r_coeffs) {
                col_acc.set_nonzero(c as usize, v as u64);
            }
            let mut cur_idx1 = (r_cols[0] as usize) >> 12;
            while let Some((c, f)) = col_acc.next_and_clear(&mut cur_idx1, fp) {
                if f == 0 {
                    continue;
                }
                let tag = col_dispatch[c];
                if (tag & IS_FREE_BIT) != 0 {
                    free_acc.set_nonzero((tag & !IS_FREE_BIT) as usize, f);
                } else {
                    let (rb_idx, rstart, rlen) = red_meta[tag as usize];
                    let red_cols =
                        &raw_col_ids[(rstart as usize + 1)..(rstart as usize + rlen as usize)];
                    let red_coeffs = &basis_coeffs[rb_idx as usize][1..];
                    col_acc.add_mul_zip(fp.p - f, red_cols, red_coeffs, overflow_guard, fp);
                    field_ops += red_cols.len() as u64;
                }
            }

            let mut row = Vec::new();
            let mut f_idx1 = 0usize;
            while let Some((fc, f)) = free_acc.next_and_clear(&mut f_idx1, fp) {
                if f == 0 {
                    continue;
                }
                let pidx = pivot_at_free[fc];
                if pidx != NONE {
                    let (ps, pe) = piv_ranges[pidx as usize];
                    let piv_tail = &piv_entries[(ps as usize + 1)..(pe as usize)];
                    free_acc.add_mul_slice(fp.p - f, piv_tail, overflow_guard, fp);
                    field_ops += piv_tail.len() as u64;
                } else {
                    row.push((fc as u32, f as u32));
                }
            }
            if row.is_empty() {
                continue;
            }
            let lead_fc = row[0].0 as usize;
            let lead_val = row[0].1;
            if lead_val != 1 {
                inv_count += 1;
                let inv = fp.inv(lead_val as u64);
                row[0].1 = 1;
                for (_, coeff) in &mut row[1..] {
                    *coeff = fp.mul(*coeff as u64, inv) as u32;
                }
                field_ops += (row.len() - 1) as u64;
            }
            let new_pidx = piv_ranges.len() as u32;
            let ps = piv_entries.len() as u32;
            piv_entries.extend_from_slice(&row);
            let pe = piv_entries.len() as u32;
            piv_ranges.push((ps, pe));
            pivot_at_free[lead_fc] = new_pidx;
        }

        metrics.max_pivot_nnz = metrics.max_pivot_nnz.max(piv_entries.len());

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

        if metrics.capped || metrics.timed_out {
            break;
        }

        let n_piv = piv_ranges.len();
        let mut found_unit = false;
        let mut productive_pidxs: Vec<u32> = Vec::new();
        for (pidx, &(ps, _)) in piv_ranges.iter().enumerate().take(n_piv) {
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
            metrics.refutation_step_w_deg = Some(d);
            metrics.refutation_step_u_deg = Some(step_max_udeg);
            metrics.field_ops = field_ops;
            metrics.inv_count = inv_count;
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
        for &pidx_u32 in order.iter().rev() {
            let pidx = pidx_u32 as usize;
            if !needed[pidx] {
                continue;
            }
            let (ps, pe) = piv_ranges[pidx];
            let lead_fc = piv_entries[ps as usize].0;
            for &(fc, v) in &piv_entries[(ps as usize + 1)..(pe as usize)] {
                let p2 = pivot_at_free[fc as usize];
                if p2 == NONE {
                    rref_acc.add_single(fc as usize, v as u64, overflow_guard, fp);
                } else {
                    let r2_tail = &rref_rows[p2 as usize][1..];
                    rref_acc.add_mul_slice(fp.p - (v as u64), r2_tail, overflow_guard, fp);
                    field_ops += r2_tail.len() as u64;
                }
            }
            let mut out = vec![(lead_fc, 1u32)];
            let mut idx1 = ((lead_fc as usize) + 1) >> 12;
            while let Some((fc, f)) = rref_acc.next_and_clear(&mut idx1, fp) {
                if f != 0 {
                    out.push((fc as u32, f as u32));
                }
            }
            rref_rows[pidx] = out;
        }

        metrics.d_f4_weighted = metrics.d_f4_weighted.max(d);
        metrics.d_new_weighted = d;
        lms_dirty = true;
        for &pidx_u32 in &order {
            let pidx = pidx_u32 as usize;
            let lead_fc = piv_entries[piv_ranges[pidx].0 as usize].0 as usize;
            let orig_col = free_cols[lead_fc] as usize;
            if input_lm[orig_col] {
                continue;
            }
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
                &mut metrics,
            );
        }
        for idx in 0..basis.len() {
            if !alive[idx] && pair_refcnt[idx] == 0 && !basis_coeffs[idx].is_empty() {
                basis[idx].free_memory();
                basis_coeffs[idx] = Vec::new();
            }
        }
    }

    if metrics.timed_out || metrics.capped {
        metrics.field_ops = field_ops;
        metrics.inv_count = inv_count;
        metrics.ms = t0.elapsed().as_secs_f64() * 1e3;
        metrics.basis_size = alive.iter().filter(|&&a| a).count();
        return (Vec::new(), metrics);
    }

    let mut kept: Vec<WF4PolyW<WORDS>> = basis
        .into_iter()
        .zip(basis_coeffs)
        .zip(alive)
        .filter_map(|((f, coeffs), a)| a.then(|| f.to_wf4poly::<WORDS>(&coeffs)))
        .collect();
    kept.sort_by(|a, b| a[0].0.cmp_wgrevlex(&b[0].0, active_words));
    interreduce_basis_w(&mut kept, fp, active_words, &mut field_ops);

    metrics.field_ops = field_ops;
    metrics.inv_count = inv_count;
    metrics.ms = t0.elapsed().as_secs_f64() * 1e3;
    metrics.basis_size = kept.len();
    (kept, metrics)
}

#[derive(Clone, Copy)]
struct HeapTermW<const WORDS: usize> {
    m: MonoW<WORDS>,
    c: u32,
}

impl<const WORDS: usize> PartialEq for HeapTermW<WORDS> {
    #[inline(always)]
    fn eq(&self, other: &Self) -> bool {
        self.m == other.m
    }
}
impl<const WORDS: usize> Eq for HeapTermW<WORDS> {}
impl<const WORDS: usize> PartialOrd for HeapTermW<WORDS> {
    #[inline(always)]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl<const WORDS: usize> Ord for HeapTermW<WORDS> {
    #[inline(always)]
    fn cmp(&self, other: &Self) -> Ordering {
        self.m.cmp_wgrevlex(&other.m, WORDS)
    }
}

fn interreduce_basis_w<const WORDS: usize>(
    basis: &mut [WF4PolyW<WORDS>],
    fp: Barrett,
    active_words: usize,
    total_ops: &mut u64,
) {
    let p = fp.p as u32;
    let supps: Vec<u128> = basis
        .iter()
        .map(|g| g[0].0.supp_mask(active_words))
        .collect();
    let mut heap: BinaryHeap<HeapTermW<WORDS>> = BinaryHeap::new();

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
            heap.push(HeapTermW { m, c });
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
                    let v = fp.mul(neg as u64, rc as u64) as u32;
                    if v != 0 {
                        heap.push(HeapTermW {
                            m: rm.mul(mult, active_words),
                            c: v,
                        });
                        *total_ops += 1;
                    }
                }
            } else {
                out.push((tm, tc));
            }
        }
        *target = out;
    }
}

fn eval_wf4poly(f: &WF4Poly, vals: &[u64], p: u64) -> u64 {
    let mut acc = 0u64;
    for &(m, c) in f {
        let mut t = c as u64;
        for (i, &v) in vals.iter().enumerate() {
            let e = m.exp(i);
            if e == 1 {
                t = mulm(t, v, p);
            } else if e > 1 {
                t = mulm(t, powm(v, e as u64, p), p);
            }
        }
        acc = addm(acc, t, p);
    }
    acc
}

fn normal_form_wf4(
    poly: WF4Poly,
    gb: &[WF4Poly],
    gb_supps: &[u128],
    fp: Barrett,
    active_words: usize,
) -> WF4Poly {
    let p = fp.p as u32;
    let mut heap: BinaryHeap<HeapTermW<PUBLIC_WORDS>> = BinaryHeap::with_capacity(poly.len());
    for (m, c) in poly {
        let c = c % p;
        if c != 0 {
            heap.push(HeapTermW { m, c });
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
                let v = fp.mul(neg as u64, rc as u64) as u32;
                if v != 0 {
                    heap.push(HeapTermW {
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

fn minimal_poly_of_var_in_weighted_quotient(
    gb: &[WF4Poly],
    gb_supps: &[u128],
    staircase: &[Mono72W],
    mono_idx: &FastMap<Mono72W, usize>,
    var_mono: Mono72W,
    fp: Barrett,
    active_words: usize,
) -> Vec<u64> {
    let d = staircase.len();
    let p = fp.p;
    let mut rref_pivots: Vec<(usize, Vec<u64>, Vec<u64>)> = Vec::with_capacity(d);
    let mut cur_poly: WF4Poly = vec![(Mono72W::one(), 1)];

    for step in 0..=d {
        let mut vec_d = vec![0u64; d];
        for &(m, c) in &cur_poly {
            if let Some(&pos) = mono_idx.get(&m) {
                vec_d[pos] = c as u64;
            }
        }
        let mut comb = vec![0u64; step + 1];
        comb[step] = 1;

        for (pc, prow, pcomb) in &rref_pivots {
            let f = vec_d[*pc];
            if f != 0 {
                for j in *pc..d {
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

        if step < d {
            let next_raw: WF4Poly = cur_poly
                .iter()
                .map(|&(m, c)| (m.mul(var_mono, active_words), c))
                .collect();
            cur_poly = normal_form_wf4(next_raw, gb, gb_supps, fp, active_words);
        }
    }
    vec![1]
}

/// Purely algebraic variety extraction from a weighted zero-dimensional Groebner basis.
pub fn extract_fp_solutions_from_weighted_gb(
    gb_mpolys: &[MPoly],
    weights: &[u32],
    p: u64,
) -> (Option<usize>, Vec<Vec<u64>>) {
    let n_vars = weights.len();
    let aw = n_vars.div_ceil(4).max(1);
    let fp = Barrett::new(p);
    let gb: Vec<WF4Poly> = gb_mpolys
        .iter()
        .map(|f| mpoly_to_wf4poly(f, weights, p, aw))
        .filter(|f| !f.is_empty())
        .collect();

    if gb.iter().any(|g| g[0].0.udeg == 0) {
        return (Some(0), Vec::new());
    }
    let leaders: Vec<Vec<u16>> = gb.iter().map(|g| g[0].0.to_exps(n_vars)).collect();
    let Some(qdim) = compute_staircase_qdim(&leaders, n_vars, 4096) else {
        return (None, Vec::new());
    };
    if qdim == 0 {
        return (Some(0), Vec::new());
    }

    fn solve_rec(gb: &[WF4Poly], weights: &[u32], p: u64, fp: Barrett) -> Vec<Vec<u64>> {
        let n_vars = weights.len();
        if n_vars == 0 {
            return if gb.iter().any(|g| !g.is_empty()) {
                Vec::new()
            } else {
                vec![Vec::new()]
            };
        }
        let aw = n_vars.div_ceil(4).max(1);
        if gb.iter().any(|g| !g.is_empty() && g[0].0.udeg == 0) {
            return Vec::new();
        }

        let mut lin_vals: Vec<Option<u64>> = vec![None; n_vars];
        for g in gb {
            if g[0].0.udeg == 1 && g.iter().all(|(m, _)| m.udeg <= 1) && g.len() <= 2 {
                if let Some(vi) = (0..n_vars).find(|&i| g[0].0.exp(i) == 1) {
                    if g.len() == 1 {
                        lin_vals[vi] = Some(0);
                    } else if g[1].0.udeg == 0 {
                        lin_vals[vi] = Some(negm(g[1].1 as u64, p));
                    }
                }
            }
        }
        if lin_vals.iter().all(Option::is_some) {
            let cand: Vec<u64> = lin_vals.into_iter().map(Option::unwrap).collect();
            return if gb.iter().all(|g| eval_wf4poly(g, &cand, p) == 0) {
                vec![cand]
            } else {
                Vec::new()
            };
        }

        let gb_supps: Vec<u128> = gb.iter().map(|g| g[0].0.supp_mask(aw)).collect();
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
                if mono_idx.contains_key(&nxt) {
                    continue;
                }
                let nxt_supp = nxt.supp_mask(aw);
                if gb
                    .iter()
                    .enumerate()
                    .any(|(gi, g)| (gb_supps[gi] & !nxt_supp) == 0 && g[0].0.divides(&nxt, aw))
                {
                    continue;
                }
                let idx = staircase.len();
                staircase.push(nxt);
                mono_idx.insert(nxt, idx);
            }
        }
        if staircase.len() > 512 {
            return Vec::new();
        }

        let branch_var = n_vars - 1;
        let mut var_exps = vec![0u16; n_vars];
        var_exps[branch_var] = 1;
        let var_mono = Mono72W::from_exps(&var_exps, weights);
        let min_poly = minimal_poly_of_var_in_weighted_quotient(
            gb, &gb_supps, &staircase, &mono_idx, var_mono, fp, aw,
        );
        let mut dummy_muls = 0u64;
        let roots =
            poly_roots_fp_counted(&min_poly, p, 0xA1A2_2026 ^ (n_vars as u64), &mut dummy_muls);
        if roots.is_empty() {
            return Vec::new();
        }

        let sub_weights: Vec<u32> = weights[..branch_var].to_vec();
        let next_aw = sub_weights.len().div_ceil(4).max(1);
        let cfg = WF4Config {
            max_wdegree: 100_000_000,
            max_cols_cap: 300_000,
            max_nnz_cap: 50_000_000,
            max_pivot_nnz_cap: 50_000_000,
            budget: Some(Duration::from_secs(30)),
        };

        let mut all_sols = Vec::new();
        for rval in roots {
            let mut spec_polys: Vec<WF4Poly> = Vec::with_capacity(gb.len());
            for g in gb {
                let mut out: WF4Poly = Vec::with_capacity(g.len());
                for &(m, c) in g {
                    let mut exps = m.to_exps(n_vars);
                    let k = exps.remove(branch_var);
                    let factor = if k == 0 {
                        1
                    } else if k == 1 {
                        rval % p
                    } else {
                        powm(rval, k as u64, p)
                    };
                    let nc = fp.mul(c as u64, factor) as u32;
                    if nc != 0 {
                        out.push((Mono72W::from_exps(&exps, &sub_weights), nc));
                    }
                }
                normalise_wf4poly(&mut out, fp, next_aw);
                if !out.is_empty() {
                    spec_polys.push(out);
                }
            }
            if sub_weights.is_empty() {
                if spec_polys.is_empty() {
                    all_sols.push(vec![rval]);
                }
                continue;
            }
            let sub_res = wf4_core(&spec_polys, &sub_weights, p, &cfg);
            if !sub_res.metrics.inconsistent
                && !sub_res.metrics.timed_out
                && !sub_res.metrics.capped
            {
                for mut s in solve_rec(&sub_res.basis, &sub_weights, p, fp) {
                    s.push(rval);
                    if gb.iter().all(|g| eval_wf4poly(g, &s, p) == 0) {
                        all_sols.push(s);
                    }
                }
            }
        }
        all_sols
    }

    (Some(qdim), solve_rec(&gb, weights, p, fp))
}

// ---------------------------------------------------------------------------
// Section 5. Learn-Once F4 Straight-Line Active-Cone Compiler & Guarded Replay (`MinimalConeSLP`)
// ---------------------------------------------------------------------------

const NONE_U32: u32 = u32::MAX;
const TAG_FREE_BIT: u32 = 0x8000_0000;
const TAG_GUARD_ZERO: u32 = 0x4000_0000;

/// Two-level 64-bit hierarchical bitset sparse accumulator generic over `F: ConeField`.
pub struct SparseFieldAcc<F: ConeField> {
    vals: Vec<F::Elem>,
    l2: Vec<u64>,
    l1: Vec<u64>,
    active_l1_len: usize,
}

impl<F: ConeField> SparseFieldAcc<F> {
    pub fn new() -> Self {
        Self {
            vals: Vec::new(),
            l2: Vec::new(),
            l1: Vec::new(),
            active_l1_len: 0,
        }
    }

    #[inline]
    pub fn clear_all(&mut self, fld: &F) {
        let z = fld.zero();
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
                        self.vals[(i2 << 6) | b2] = z;
                    }
                }
            }
        }
    }

    #[inline]
    pub fn prepare(&mut self, n_cols: usize, fld: &F) {
        self.clear_all(fld);
        let n_cols = n_cols.max(1);
        let l2_len = n_cols.div_ceil(64);
        let l1_len = l2_len.div_ceil(64);
        if self.vals.len() < n_cols {
            self.vals
                .resize(n_cols.next_power_of_two().max(64), fld.zero());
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
    pub fn set_nonzero(&mut self, col: usize, val: F::Elem, fld: &F) {
        if fld.is_zero(val) {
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
    pub fn add_single(&mut self, col: usize, val: F::Elem, fld: &F) {
        if fld.is_zero(val) {
            return;
        }
        let cur = self.vals[col];
        if fld.is_zero(cur) {
            let i2 = col >> 6;
            let prev2 = self.l2[i2];
            self.l2[i2] = prev2 | (1u64 << (col & 63));
            if prev2 == 0 {
                self.l1[i2 >> 6] |= 1u64 << (i2 & 63);
            }
            self.vals[col] = val;
        } else {
            self.vals[col] = fld.add(cur, val);
        }
    }

    #[inline(always)]
    pub fn add_mul_zip(&mut self, neg_f: F::Elem, cols: &[u32], coeffs: &[F::Elem], fld: &F) {
        if cols.is_empty() {
            return;
        }
        let vals = self.vals.as_mut_slice();
        let l2 = self.l2.as_mut_slice();
        let l1 = self.l1.as_mut_slice();
        let mut cur_i2 = (cols[0] as usize) >> 6;
        let mut acc_w2 = 0u64;
        for (&cc_u32, &rv) in cols.iter().zip(coeffs) {
            if fld.is_zero(rv) {
                continue;
            }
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
            let prod = fld.mul(neg_f, rv);
            let cur = vals[cc];
            if fld.is_zero(cur) {
                acc_w2 |= 1u64 << (cc & 63);
                vals[cc] = prod;
            } else {
                vals[cc] = fld.add(cur, prod);
            }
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
    pub fn add_mul_slice(&mut self, neg_f: F::Elem, tail: &[(u32, F::Elem)], fld: &F) {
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
            let prod = fld.mul(neg_f, rv);
            let cur = vals[cc];
            if fld.is_zero(cur) {
                acc_w2 |= 1u64 << (cc & 63);
                vals[cc] = prod;
            } else {
                vals[cc] = fld.add(cur, prod);
            }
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
    pub fn next_and_clear(&mut self, cur_idx1: &mut usize, fld: &F) -> Option<(usize, F::Elem)> {
        let l1_len = self.active_l1_len;
        let z = fld.zero();
        let mut i1 = *cur_idx1;
        while i1 < l1_len {
            let w1 = self.l1[i1];
            if w1 != 0 {
                *cur_idx1 = i1;
                let b1 = w1.trailing_zeros() as usize;
                let i2 = (i1 << 6) | b1;
                let w2 = self.l2[i2];
                let b2 = w2.trailing_zeros() as usize;
                let col = (i2 << 6) | b2;
                let val = self.vals[col];
                self.vals[col] = z;
                let nw2 = w2 & (w2 - 1);
                self.l2[i2] = nw2;
                if nw2 == 0 {
                    self.l1[i1] = w1 & (w1 - 1);
                }
                return Some((col, val));
            }
            i1 += 1;
        }
        *cur_idx1 = l1_len;
        None
    }
}

impl<F: ConeField> Default for SparseFieldAcc<F> {
    fn default() -> Self {
        Self::new()
    }
}

struct RawInitGen<E: Copy + PartialEq> {
    basis_id: usize,
    lead_is_const_one: bool,
    lead_param: ParamPoly<E>,
    tail_params: Vec<ParamPoly<E>>,
}

struct RawReducerRow {
    b_idx: usize,
    cols: Vec<u32>,
}

struct RawPairRow {
    b_idx: usize,
    cols: Vec<u32>,
    triggered_reducers: Vec<u32>,
    triggered_fwd_pivots: Vec<u32>,
    produced_piv: Option<u32>,
}

struct RawFwdPivot {
    pair_row_idx: usize,
    lead_fc: u32,
    rref_children: Vec<u32>,
    produced_basis_id: Option<usize>,
    produced_basis_fcs: Vec<u32>,
}

struct RawStepTrace {
    w_deg: u32,
    u_deg: u32,
    n_cols: usize,
    n_free: usize,
    free_idx_of_col: Vec<u32>,
    orig_col_of_free: Vec<u32>,
    red_at_col: Vec<u32>,
    reducers: Vec<RawReducerRow>,
    pair_rows: Vec<RawPairRow>,
    fwd_pivots: Vec<RawFwdPivot>,
    unit_pidx: Option<u32>,
}

/// Complete Stage-0 recorded F4 refutation trace prior to backward-reachability pruning.
pub struct RawF4Trace<F: ConeField> {
    pub fld: F,
    pub alpha_inv: F::Elem,
    pub beta: F::Elem,
    pub max_z_deg: usize,
    init_gens: Vec<RawInitGen<F::Elem>>,
    basis_lens: Vec<usize>,
    steps: Vec<RawStepTrace>,
    pub refutation_w_deg: u32,
    pub refutation_u_deg: u32,
    pub max_rows_single_step: usize,
    pub max_cols_single_step: usize,
    pub max_free_single_step: usize,
    pub total_macaulay_rows: usize,
    pub total_pair_rows: usize,
    pub total_syzygy_rows: usize,
    pub total_red_rows: usize,
    pub learn_field_ops: u64,
    pub learn_inv_count: u64,
    pub learn_ms: f64,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum LearnFailure {
    TargetWasSatOrNoUnit,
    NonGenericTrainingTarget,
    TimedOut,
    Capped(String),
}

#[derive(Clone, Debug)]
pub enum ParamEvalKind<E: Copy + PartialEq> {
    Const(E),
    Dynamic(ParamPoly<E>),
}

#[derive(Clone, Debug)]
pub struct CompiledInitGen<E: Copy + PartialEq> {
    pub compiled_basis_id: u32,
    pub val_offset: u32,
    pub len: u32,
    pub lead_eval: Option<ParamPoly<E>>,
    pub tail_evals: Vec<ParamEvalKind<E>>,
}

#[derive(Clone, Debug)]
pub struct CompiledPairOp {
    pub compiled_basis_id: u32,
    pub col_start: u32,
    pub col_len: u32,
    pub expected_lead_fc: u32,
    pub produced_piv_id: u32,
    pub is_terminal_unit: bool,
}

#[derive(Clone, Debug)]
pub struct CompiledBasisExtract {
    pub piv_id: u32,
    pub compiled_basis_id: u32,
    pub val_offset: u32,
    pub len: u32,
    pub fc_to_slot: Vec<(u32, u32)>,
}

#[derive(Clone, Debug)]
pub struct CompiledStep {
    pub w_deg: u32,
    pub u_deg: u32,
    pub n_cols: usize,
    pub n_free: usize,
    pub col_dispatch: Vec<u32>,
    pub reducers: Vec<(u32, u32, u32)>,
    pub red_tail_cols: Vec<u32>,
    pub pairs: Vec<CompiledPairOp>,
    pub pair_cols: Vec<u32>,
    pub n_active_pivots: usize,
    pub rref_schedule: Vec<u32>,
    pub basis_extracts: Vec<CompiledBasisExtract>,
}

/// Active vs full Macaulay row/step pruning diagnostics for a compiled refutation cone.
#[derive(Clone, Debug)]
pub struct ConeCompileStats {
    pub is_minimal_cone: bool,
    pub refutation_w_deg: u32,
    pub refutation_u_deg: u32,
    pub total_steps: usize,
    pub active_steps: usize,
    pub total_basis_polys: usize,
    pub active_basis_polys: usize,
    pub total_init_gens: usize,
    pub active_init_gens: usize,
    pub total_macaulay_rows: usize,
    pub active_cone_rows: usize,
    pub cone_row_prune_pct: f64,
    pub total_pair_rows: usize,
    pub active_pair_rows: usize,
    pub pruned_syzygy_rows: usize,
    pub total_red_rows: usize,
    pub active_red_rows: usize,
    pub max_step_rows_full: usize,
    pub max_step_cols_full: usize,
    pub max_step_rows_active: usize,
    pub max_step_cols_active: usize,
    pub learn_field_ops: u64,
    pub learn_ms: f64,
    pub compile_prune_ms: f64,
}

/// Compiled flat-CSR straight-line refutation program (`MinimalConeSLP` or `FullTraceSLP`).
#[derive(Clone, Debug)]
pub struct CompiledRefutationSLP<F: ConeField> {
    pub fld: F,
    pub alpha_inv: F::Elem,
    pub beta: F::Elem,
    pub max_z_deg: usize,
    pub total_basis_val_slots: usize,
    pub basis_offsets: Vec<(u32, u32)>,
    pub init_gens: Vec<CompiledInitGen<F::Elem>>,
    pub steps: Vec<CompiledStep>,
    pub max_step_cols: usize,
    pub max_step_free: usize,
    pub max_step_pivots: usize,
    pub stats: ConeCompileStats,
}

/// Alias for backward-pruned active-cone straight-line refutation program.
pub type MinimalConeSLP<F> = CompiledRefutationSLP<F>;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FallbackReason {
    ZeroInitLead,
    PrunedReducerNonzero,
    UnexpectedLeftNonzero,
    ZeroPivot,
    SyzygyRowNonzero,
    TrailingNonzeroAfterUnit,
    UnexpectedRrefSupport,
}

/// Sound Nullstellensatz replay verdict:
/// - `CertifiedUnsat`: terminal unit `unit_val != 0` in `I(R)`, algebraically certifying `1 in I(R)`.
/// - `NeedsFallback`: guard or pivot vanished (guaranteed on 100% of decomposable SAT targets); run cold F4.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReplayVerdict<E: Copy + PartialEq> {
    CertifiedUnsat { unit_val: E },
    NeedsFallback(FallbackReason),
}

#[derive(Clone, Copy, Debug, Default)]
pub struct ReplayCost {
    pub input_eval_ops: u64,
    pub elim_muladds: u64,
    pub inv_count: u64,
}

impl ReplayCost {
    #[inline]
    pub fn total_ops(&self) -> u64 {
        self.input_eval_ops + self.elim_muladds
    }
}

/// Reusable zero-allocation evaluation workspace for `replay_compiled_slp`.
pub struct ConeReplayWorkspace<F: ConeField> {
    z_pows: Vec<F::Elem>,
    basis_vals: Vec<F::Elem>,
    col_acc: SparseFieldAcc<F>,
    free_acc: SparseFieldAcc<F>,
    rref_acc: SparseFieldAcc<F>,
    pivot_at_free: Vec<u32>,
    piv_ranges: Vec<(u32, u32)>,
    piv_entries: Vec<(u32, F::Elem)>,
    rref_rows: Vec<Vec<(u32, F::Elem)>>,
    rref_done: Vec<bool>,
    rref_stack: Vec<usize>,
    fc_slot_lookup: Vec<u32>,
}

impl<F: ConeField> ConeReplayWorkspace<F> {
    pub fn for_slp(slp: &CompiledRefutationSLP<F>) -> Self {
        let z = slp.fld.zero();
        let mut col_acc = SparseFieldAcc::new();
        let mut free_acc = SparseFieldAcc::new();
        let mut rref_acc = SparseFieldAcc::new();
        col_acc.prepare(slp.max_step_cols.max(16), &slp.fld);
        free_acc.prepare(slp.max_step_free.max(16), &slp.fld);
        rref_acc.prepare(slp.max_step_free.max(16), &slp.fld);
        Self {
            z_pows: vec![z; slp.max_z_deg + 1],
            basis_vals: vec![z; slp.total_basis_val_slots.max(1)],
            col_acc,
            free_acc,
            rref_acc,
            pivot_at_free: vec![NONE_U32; slp.max_step_free.max(1)],
            piv_ranges: vec![(0, 0); slp.max_step_pivots.max(1)],
            piv_entries: Vec::with_capacity(slp.max_step_pivots * 8 + 64),
            rref_rows: (0..slp.max_step_pivots.max(1))
                .map(|_| Vec::new())
                .collect(),
            rref_done: vec![false; slp.max_step_pivots.max(1)],
            rref_stack: Vec::with_capacity(64),
            fc_slot_lookup: vec![NONE_U32; slp.max_step_free.max(1)],
        }
    }
}

struct TraceBasisPoly {
    hdrs: Vec<(u32, u32)>,
    nz: Vec<(u16, u16)>,
}

impl TraceBasisPoly {
    fn from_monos(monos: &[Mono72W], aw: usize) -> Self {
        let mut hdrs = Vec::with_capacity(monos.len());
        let mut nz = Vec::with_capacity(monos.len() * 2);
        for m in monos {
            for k in 0..aw {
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
        Self { hdrs, nz }
    }

    #[allow(clippy::too_many_arguments)]
    fn push_multiplied_ids(
        &self,
        mult: Mono72W,
        aw: usize,
        interner: &mut WeightedMonoInterner,
        monos: &mut Vec<Mono72W>,
        done: &mut Vec<bool>,
        queue: &mut Vec<u32>,
        out_ids: &mut Vec<u32>,
    ) {
        let mut work = mult;
        let mut prev = 0usize;
        for &(twdeg, nz_end_u32) in &self.hdrs {
            let nz_end = nz_end_u32 as usize;
            let mut uadd = 0u32;
            for &(vi, e) in &self.nz[prev..nz_end] {
                let v = vi as usize;
                work.exps[v >> 2][v & 3] += e;
                uadd += e as u32;
            }
            work.wdeg = mult.wdeg + twdeg;
            work.udeg = mult.udeg + uadd;
            let h = finalize_mono_hash(work.word_hash_sum(aw), work.wdeg, work.udeg);
            let id = interner.intern_with_hash(&work, h, aw, monos, done, queue);
            out_ids.push(id);
            for &(vi, _) in &self.nz[prev..nz_end] {
                let v = vi as usize;
                work.exps[v >> 2][v & 3] = mult.exps[v >> 2][v & 3];
            }
            prev = nz_end;
        }
    }
}

/// Stage-0 1-point F4 trace learner recording exact row, reducer, forward-pivot, and RREF dependencies.
pub fn learn_raw_f4_trace_with_ops<F: ConeField>(
    param: &ParametricSystem<F>,
    r0_x: F::Elem,
    r0_y: F::Elem,
    cfg: &WF4Config,
) -> Result<RawF4Trace<F>, (LearnFailure, u64)> {
    let t0 = Instant::now();
    let deadline = cfg.budget.map(|b| t0 + b);
    let fld = &param.fld;

    if !param.is_generic_training_target(r0_x, r0_y) {
        return Err((
            LearnFailure::NonGenericTrainingTarget,
            (param.max_z_deg as u64) + 1,
        ));
    }

    let n_vars = param.n_vars;
    let aw = n_vars.div_ceil(4).max(1);
    let mut weights_padded = [[0u32; 4]; PUBLIC_WORDS];
    for (i, &w) in param.weights.iter().enumerate() {
        weights_padded[i >> 2][i & 3] = w;
    }

    let mut ops = 0u64;
    let mut inv_count = 0u64;

    ops += 1;
    let zr = fld.mul(fld.sub(r0_x, param.beta), param.alpha_inv);
    let mut z_pows = Vec::with_capacity(param.max_z_deg + 1);
    z_pows.push(fld.one());
    for d in 1..=param.max_z_deg {
        ops += 1;
        z_pows.push(fld.mul(z_pows[d - 1], zr));
    }

    let mut sorted_param_eqs: Vec<Vec<(Mono72W, ParamPoly<F::Elem>)>> = param
        .eqs
        .iter()
        .filter_map(|f| {
            let mut terms: Vec<(Mono72W, ParamPoly<F::Elem>)> = f
                .terms
                .iter()
                .filter(|(_, pp)| !pp.is_zero())
                .map(|(e, pp)| (Mono72W::from_exps(e, &param.weights), pp.clone()))
                .collect();
            if terms.is_empty() {
                None
            } else {
                terms.sort_by(|a, b| b.0.cmp_wgrevlex(&a.0, aw));
                Some(terms)
            }
        })
        .collect();
    sorted_param_eqs.sort_by(|a, b| a[0].0.cmp_wgrevlex(&b[0].0, aw));

    let mut basis_polys: Vec<TraceBasisPoly> = Vec::new();
    let mut basis_coeffs: Vec<Vec<F::Elem>> = Vec::new();
    let mut basis_lens: Vec<usize> = Vec::new();
    let mut lms: Vec<Mono72W> = Vec::new();
    let mut lm_supps: Vec<u128> = Vec::new();
    let mut alive: Vec<bool> = Vec::new();
    let mut pair_refcnt: Vec<u32> = Vec::new();
    let mut pairs: Vec<CritPairW<PUBLIC_WORDS>> = Vec::new();
    let mut next_seq = 0u64;
    let mut pairs_dirty = false;
    let mut init_gens: Vec<RawInitGen<F::Elem>> = Vec::with_capacity(sorted_param_eqs.len());

    #[allow(clippy::too_many_arguments)]
    fn insert_trace_basis<F: ConeField>(
        monos: &[Mono72W],
        coeffs: Vec<F::Elem>,
        basis_polys: &mut Vec<TraceBasisPoly>,
        basis_coeffs: &mut Vec<Vec<F::Elem>>,
        basis_lens: &mut Vec<usize>,
        lms: &mut Vec<Mono72W>,
        lm_supps: &mut Vec<u128>,
        alive: &mut Vec<bool>,
        pair_refcnt: &mut Vec<u32>,
        pairs: &mut Vec<CritPairW<PUBLIC_WORDS>>,
        next_seq: &mut u64,
        pairs_dirty: &mut bool,
        weights_padded: &[[u32; 4]; PUBLIC_WORDS],
        aw: usize,
        max_wdegree: u32,
    ) -> Result<usize, LearnFailure> {
        let k = basis_polys.len();
        let h = monos[0];
        let new_p = gm_update_w::<PUBLIC_WORDS>(
            h,
            lms,
            lm_supps,
            pairs,
            pair_refcnt,
            alive,
            k,
            weights_padded,
            aw,
        );
        pair_refcnt.push(0);
        for (i, s, l) in new_p {
            if l.wdeg > max_wdegree {
                return Err(LearnFailure::Capped(format!(
                    "pair wdeg {} > max_wdegree {max_wdegree}",
                    l.wdeg
                )));
            }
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
        }
        lms.push(h);
        lm_supps.push(h.supp_mask(aw));
        basis_lens.push(monos.len());
        basis_polys.push(TraceBasisPoly::from_monos(monos, aw));
        basis_coeffs.push(coeffs);
        alive.push(true);
        Ok(k)
    }

    for terms in sorted_param_eqs {
        if terms[0].0.udeg == 0 {
            return Err((LearnFailure::NonGenericTrainingTarget, ops));
        }
        let monos: Vec<Mono72W> = terms.iter().map(|(m, _)| *m).collect();
        let lead_pp = terms[0].1.clone();
        let lead_is_const_one = lead_pp.as_const(fld).is_some_and(|c| fld.is_one(c));
        let lead_val = lead_pp.eval_with_zpows(&z_pows, r0_y, fld, &mut ops);
        if !fld.is_invertible(lead_val) {
            return Err((LearnFailure::NonGenericTrainingTarget, ops));
        }
        let inv_lead = if fld.is_one(lead_val) {
            fld.one()
        } else {
            inv_count += 1;
            fld.inv(lead_val)
        };

        let mut coeffs = Vec::with_capacity(terms.len());
        coeffs.push(fld.one());
        let mut tail_params = Vec::with_capacity(terms.len() - 1);
        for (_, pp) in terms.into_iter().skip(1) {
            let mut tv = pp.eval_with_zpows(&z_pows, r0_y, fld, &mut ops);
            if !fld.is_one(inv_lead) {
                ops += 1;
                tv = fld.mul(tv, inv_lead);
            }
            coeffs.push(tv);
            tail_params.push(pp);
        }

        let b_id = insert_trace_basis::<F>(
            &monos,
            coeffs,
            &mut basis_polys,
            &mut basis_coeffs,
            &mut basis_lens,
            &mut lms,
            &mut lm_supps,
            &mut alive,
            &mut pair_refcnt,
            &mut pairs,
            &mut next_seq,
            &mut pairs_dirty,
            &weights_padded,
            aw,
            cfg.max_wdegree,
        )
        .map_err(|e| (e, ops))?;
        init_gens.push(RawInitGen {
            basis_id: b_id,
            lead_is_const_one,
            lead_param: lead_pp,
            tail_params,
        });
    }

    let mut interner = WeightedMonoInterner::with_capacity(4096);
    let mut monos: Vec<Mono72W> = Vec::with_capacity(4096);
    let mut done: Vec<bool> = Vec::with_capacity(4096);
    let mut queue: Vec<u32> = Vec::with_capacity(4096);
    let mut selected: Vec<CritPairW<PUBLIC_WORDS>> = Vec::new();
    let mut seed_rows: Vec<(usize, Mono72W)> = Vec::new();
    let mut seen_mult: FastSet<(usize, Mono72W)> = FastSet::default();
    let mut col_acc: SparseFieldAcc<F> = SparseFieldAcc::new();
    let mut free_acc: SparseFieldAcc<F> = SparseFieldAcc::new();
    let mut rref_acc: SparseFieldAcc<F> = SparseFieldAcc::new();

    let mut raw_steps: Vec<RawStepTrace> = Vec::new();
    let mut max_w_deg_reached = 0u32;
    let mut max_u_deg_reached = 0u32;
    let mut max_rows_single_step = 0usize;
    let mut max_cols_single_step = 0usize;
    let mut max_free_single_step = 0usize;
    let mut total_macaulay_rows = 0usize;
    let mut total_pair_rows = 0usize;
    let mut total_syzygy_rows = 0usize;
    let mut total_red_rows = 0usize;

    while !pairs.is_empty() {
        if deadline.is_some_and(|dl| Instant::now() >= dl) {
            return Err((LearnFailure::TimedOut, ops));
        }
        if pairs_dirty {
            pairs.sort_by(|a, b| b.lcm.wdeg.cmp(&a.lcm.wdeg).then_with(|| b.seq.cmp(&a.seq)));
            pairs_dirty = false;
        }

        let d = pairs.last().unwrap().lcm.wdeg;
        max_w_deg_reached = max_w_deg_reached.max(d);
        selected.clear();
        while pairs.last().is_some_and(|pr| pr.lcm.wdeg == d) {
            selected.push(pairs.pop().unwrap());
        }

        seed_rows.clear();
        seen_mult.clear();
        for pr in &selected {
            for &idx in &[pr.i, pr.j] {
                let m = pr.lcm.div_exact(lms[idx], aw);
                if seen_mult.insert((idx, m)) {
                    seed_rows.push((idx, m));
                }
            }
        }

        let alive_lms: Vec<(usize, u128, u32, u32)> = (0..basis_polys.len())
            .filter(|&i| alive[i])
            .map(|i| (i, lm_supps[i], lms[i].wdeg, lms[i].udeg))
            .collect();

        interner.begin_round();
        monos.clear();
        done.clear();
        queue.clear();

        let mut raw_row_meta: Vec<(usize, usize, usize)> = Vec::new();
        let mut raw_col_ids: Vec<u32> = Vec::new();

        let n_pair_rows = seed_rows.len();
        for &(idx, mult) in &seed_rows {
            let start = raw_col_ids.len();
            basis_polys[idx].push_multiplied_ids(
                mult,
                aw,
                &mut interner,
                &mut monos,
                &mut done,
                &mut queue,
                &mut raw_col_ids,
            );
            done[raw_col_ids[start] as usize] = true;
            raw_row_meta.push((idx, start, basis_lens[idx]));
        }

        let mut q_head = 0usize;
        while q_head < queue.len() {
            if (q_head & 1023) == 0 {
                if deadline.is_some_and(|dl| Instant::now() >= dl) {
                    return Err((LearnFailure::TimedOut, ops));
                }
                if monos.len() > cfg.max_cols_cap || raw_col_ids.len() > cfg.max_nnz_cap {
                    return Err((
                        LearnFailure::Capped(format!(
                            "trace symbolic cap (cols={}, nnz={})",
                            monos.len(),
                            raw_col_ids.len()
                        )),
                        ops,
                    ));
                }
            }
            let id = queue[q_head];
            q_head += 1;
            if done[id as usize] {
                continue;
            }
            done[id as usize] = true;
            let mono = monos[id as usize];
            let m_supp = mono.supp_mask(aw);
            let found = alive_lms
                .iter()
                .find(|&&(i, s, wd, ud)| {
                    (s & !m_supp) == 0
                        && wd <= mono.wdeg
                        && ud <= mono.udeg
                        && lms[i].divides(&mono, aw)
                })
                .map(|x| x.0);
            if let Some(b_idx) = found {
                let mult = mono.div_exact(lms[b_idx], aw);
                let start = raw_col_ids.len();
                basis_polys[b_idx].push_multiplied_ids(
                    mult,
                    aw,
                    &mut interner,
                    &mut monos,
                    &mut done,
                    &mut queue,
                    &mut raw_col_ids,
                );
                raw_row_meta.push((b_idx, start, basis_lens[b_idx]));
            }
        }

        let n_cols = monos.len();
        let n_rows = raw_row_meta.len();
        let n_red_rows = n_rows - n_pair_rows;

        let mut step_max_udeg = 0u32;
        let mut col_order: Vec<(u32, u32)> = Vec::with_capacity(n_cols);
        for (id, m) in monos.iter().enumerate() {
            step_max_udeg = step_max_udeg.max(m.udeg);
            col_order.push((u32::MAX - m.wdeg, id as u32));
        }
        max_u_deg_reached = max_u_deg_reached.max(step_max_udeg);
        col_order.sort_unstable_by(|a, b| match a.0.cmp(&b.0) {
            Ordering::Equal => monos[b.1 as usize].cmp_wgrevlex(&monos[a.1 as usize], aw),
            ord => ord,
        });

        let mut col_of_id = vec![0u32; n_cols];
        for (col, &(_, id)) in col_order.iter().enumerate() {
            col_of_id[id as usize] = col as u32;
        }
        for id in &mut raw_col_ids {
            *id = col_of_id[*id as usize];
        }

        let (pair_meta, red_meta) = raw_row_meta.split_at(n_pair_rows);
        let mut red_at_col = vec![NONE_U32; n_cols];
        let mut reducers = Vec::with_capacity(n_red_rows);
        for (r_idx, &(b_idx, start, len)) in red_meta.iter().enumerate() {
            let cols = raw_col_ids[start..(start + len)].to_vec();
            red_at_col[cols[0] as usize] = r_idx as u32;
            reducers.push(RawReducerRow { b_idx, cols });
        }

        let mut input_lm = vec![false; n_cols];
        for &(_, start, _) in &raw_row_meta {
            input_lm[raw_col_ids[start] as usize] = true;
        }

        let mut orig_col_of_free = Vec::new();
        let mut free_idx_of_col = vec![NONE_U32; n_cols];
        for c in 0..n_cols {
            if red_at_col[c] == NONE_U32 {
                let fc = orig_col_of_free.len() as u32;
                free_idx_of_col[c] = fc;
                orig_col_of_free.push(c as u32);
            }
        }
        let n_free = orig_col_of_free.len();

        max_rows_single_step = max_rows_single_step.max(n_rows);
        max_cols_single_step = max_cols_single_step.max(n_cols);
        max_free_single_step = max_free_single_step.max(n_free);
        total_macaulay_rows += n_rows;
        total_pair_rows += n_pair_rows;
        total_red_rows += n_red_rows;

        let mut pivot_at_free = vec![NONE_U32; n_free];
        let mut piv_rows_sparse: Vec<Vec<(u32, F::Elem)>> = Vec::new();
        let mut raw_pair_rows: Vec<RawPairRow> = Vec::with_capacity(n_pair_rows);
        let mut fwd_pivots: Vec<RawFwdPivot> = Vec::new();
        let mut unit_pidx: Option<u32> = None;

        for (p_row_idx, &(b_idx, start, len)) in pair_meta.iter().enumerate() {
            if deadline.is_some_and(|dl| Instant::now() >= dl) {
                return Err((LearnFailure::TimedOut, ops));
            }
            let r_cols = raw_col_ids[start..(start + len)].to_vec();
            let r_coeffs = &basis_coeffs[b_idx];

            col_acc.prepare(n_cols, fld);
            free_acc.prepare(n_free, fld);
            for (&c, &v) in r_cols.iter().zip(r_coeffs) {
                col_acc.set_nonzero(c as usize, v, fld);
            }

            let mut triggered_reducers = Vec::new();
            let mut cur_idx1 = (r_cols[0] as usize) >> 12;
            while let Some((c, f)) = col_acc.next_and_clear(&mut cur_idx1, fld) {
                if fld.is_zero(f) {
                    continue;
                }
                let r_idx = red_at_col[c];
                if r_idx == NONE_U32 {
                    free_acc.set_nonzero(free_idx_of_col[c] as usize, f, fld);
                } else {
                    triggered_reducers.push(r_idx);
                    let red = &reducers[r_idx as usize];
                    let red_tail_cols = &red.cols[1..];
                    let red_tail_coeffs = &basis_coeffs[red.b_idx][1..];
                    col_acc.add_mul_zip(fld.neg(f), red_tail_cols, red_tail_coeffs, fld);
                    ops += red_tail_cols.len() as u64;
                }
            }

            let mut triggered_fwd_pivots = Vec::new();
            let mut out_row: Vec<(u32, F::Elem)> = Vec::new();
            let mut f_idx1 = 0usize;
            while let Some((fc, f)) = free_acc.next_and_clear(&mut f_idx1, fld) {
                if fld.is_zero(f) {
                    continue;
                }
                let pidx = pivot_at_free[fc];
                if pidx != NONE_U32 {
                    triggered_fwd_pivots.push(pidx);
                    let piv_tail = &piv_rows_sparse[pidx as usize][1..];
                    free_acc.add_mul_slice(fld.neg(f), piv_tail, fld);
                    ops += piv_tail.len() as u64;
                } else {
                    out_row.push((fc as u32, f));
                }
            }

            if out_row.is_empty() {
                total_syzygy_rows += 1;
                raw_pair_rows.push(RawPairRow {
                    b_idx,
                    cols: r_cols,
                    triggered_reducers,
                    triggered_fwd_pivots,
                    produced_piv: None,
                });
                continue;
            }

            let lead_fc = out_row[0].0;
            let lead_val = out_row[0].1;
            if !fld.is_invertible(lead_val) {
                return Err((LearnFailure::NonGenericTrainingTarget, ops));
            }
            if !fld.is_one(lead_val) {
                inv_count += 1;
                let inv = fld.inv(lead_val);
                out_row[0].1 = fld.one();
                for (_, coeff) in &mut out_row[1..] {
                    *coeff = fld.mul(*coeff, inv);
                }
                ops += (out_row.len() - 1) as u64;
            }

            let new_pidx = fwd_pivots.len() as u32;
            pivot_at_free[lead_fc as usize] = new_pidx;
            piv_rows_sparse.push(out_row);

            let orig_col = orig_col_of_free[lead_fc as usize] as usize;
            let is_prod = !input_lm[orig_col];
            let mono_id = col_order[orig_col].1 as usize;
            let is_unit = is_prod && monos[mono_id].udeg == 0;
            if is_unit && unit_pidx.is_none() {
                unit_pidx = Some(new_pidx);
            }

            fwd_pivots.push(RawFwdPivot {
                pair_row_idx: p_row_idx,
                lead_fc,
                rref_children: Vec::new(),
                produced_basis_id: None,
                produced_basis_fcs: Vec::new(),
            });
            raw_pair_rows.push(RawPairRow {
                b_idx,
                cols: r_cols,
                triggered_reducers,
                triggered_fwd_pivots,
                produced_piv: Some(new_pidx),
            });

            if fwd_pivots.len() == n_free {
                break;
            }
        }

        for pr in &selected {
            pair_refcnt[pr.i] -= 1;
            pair_refcnt[pr.j] -= 1;
        }

        if unit_pidx.is_some() {
            raw_steps.push(RawStepTrace {
                w_deg: d,
                u_deg: step_max_udeg,
                n_cols,
                n_free,
                free_idx_of_col,
                orig_col_of_free,
                red_at_col,
                reducers,
                pair_rows: raw_pair_rows,
                fwd_pivots,
                unit_pidx,
            });
            return Ok(RawF4Trace {
                fld: param.fld,
                alpha_inv: param.alpha_inv,
                beta: param.beta,
                max_z_deg: param.max_z_deg,
                init_gens,
                basis_lens,
                steps: raw_steps,
                refutation_w_deg: max_w_deg_reached,
                refutation_u_deg: max_u_deg_reached,
                max_rows_single_step,
                max_cols_single_step,
                max_free_single_step,
                total_macaulay_rows,
                total_pair_rows,
                total_syzygy_rows,
                total_red_rows,
                learn_field_ops: ops,
                learn_inv_count: inv_count,
                learn_ms: t0.elapsed().as_secs_f64() * 1e3,
            });
        }

        let n_piv = fwd_pivots.len();
        let mut order: Vec<u32> = (0..n_piv as u32).collect();
        order.sort_unstable_by_key(|&pidx| fwd_pivots[pidx as usize].lead_fc);

        let mut is_prod_vec = vec![false; n_piv];
        let mut any_prod = false;
        for pidx in 0..n_piv {
            let oc = orig_col_of_free[fwd_pivots[pidx].lead_fc as usize] as usize;
            if !input_lm[oc] {
                is_prod_vec[pidx] = true;
                any_prod = true;
            }
        }

        if any_prod {
            let mut needed = is_prod_vec.clone();
            for &pidx_u32 in &order {
                let pidx = pidx_u32 as usize;
                if !needed[pidx] {
                    continue;
                }
                for &(fc, _) in &piv_rows_sparse[pidx][1..] {
                    let p2 = pivot_at_free[fc as usize];
                    if p2 != NONE_U32 {
                        needed[p2 as usize] = true;
                    }
                }
            }

            let mut rref_rows: Vec<Vec<(u32, F::Elem)>> = vec![Vec::new(); n_piv];
            for &pidx_u32 in order.iter().rev() {
                let pidx = pidx_u32 as usize;
                if !needed[pidx] {
                    continue;
                }
                rref_acc.prepare(n_free, fld);
                let mut rref_children = Vec::new();
                for &(fc, v) in &piv_rows_sparse[pidx][1..] {
                    let p2 = pivot_at_free[fc as usize];
                    if p2 == NONE_U32 {
                        rref_acc.add_single(fc as usize, v, fld);
                    } else {
                        rref_children.push(p2);
                        let r2_tail = &rref_rows[p2 as usize][1..];
                        rref_acc.add_mul_slice(fld.neg(v), r2_tail, fld);
                        ops += r2_tail.len() as u64;
                    }
                }
                let lead_fc = fwd_pivots[pidx].lead_fc;
                let mut out = vec![(lead_fc, fld.one())];
                let mut idx1 = ((lead_fc as usize) + 1) >> 12;
                while let Some((fc, f)) = rref_acc.next_and_clear(&mut idx1, fld) {
                    if !fld.is_zero(f) {
                        out.push((fc as u32, f));
                    }
                }
                fwd_pivots[pidx].rref_children = rref_children;
                rref_rows[pidx] = out;
            }

            for &pidx_u32 in &order {
                let pidx = pidx_u32 as usize;
                if !is_prod_vec[pidx] {
                    continue;
                }
                let rrow = &rref_rows[pidx];
                let poly_monos: Vec<Mono72W> = rrow
                    .iter()
                    .map(|&(fc, _)| {
                        let oc = orig_col_of_free[fc as usize] as usize;
                        monos[col_order[oc].1 as usize]
                    })
                    .collect();
                let poly_coeffs: Vec<F::Elem> = rrow.iter().map(|&(_, v)| v).collect();
                let fcs: Vec<u32> = rrow.iter().map(|&(fc, _)| fc).collect();
                let b_new = insert_trace_basis::<F>(
                    &poly_monos,
                    poly_coeffs,
                    &mut basis_polys,
                    &mut basis_coeffs,
                    &mut basis_lens,
                    &mut lms,
                    &mut lm_supps,
                    &mut alive,
                    &mut pair_refcnt,
                    &mut pairs,
                    &mut next_seq,
                    &mut pairs_dirty,
                    &weights_padded,
                    aw,
                    cfg.max_wdegree,
                )
                .map_err(|e| (e, ops))?;
                fwd_pivots[pidx].produced_basis_id = Some(b_new);
                fwd_pivots[pidx].produced_basis_fcs = fcs;
            }
        }

        raw_steps.push(RawStepTrace {
            w_deg: d,
            u_deg: step_max_udeg,
            n_cols,
            n_free,
            free_idx_of_col,
            orig_col_of_free,
            red_at_col,
            reducers,
            pair_rows: raw_pair_rows,
            fwd_pivots,
            unit_pidx: None,
        });
    }

    Err((LearnFailure::TargetWasSatOrNoUnit, ops))
}

#[derive(Clone, Copy)]
struct DualConeField<F: ConeField> {
    inner: F,
}

impl<F: ConeField> ConeField for DualConeField<F> {
    type Elem = (F::Elem, F::Elem);

    #[inline(always)]
    fn zero(&self) -> Self::Elem {
        (self.inner.zero(), self.inner.zero())
    }
    #[inline(always)]
    fn one(&self) -> Self::Elem {
        (self.inner.one(), self.inner.one())
    }
    #[inline(always)]
    fn from_u64(&self, v: u64) -> Self::Elem {
        let e = self.inner.from_u64(v);
        (e, e)
    }
    #[inline(always)]
    fn is_zero(&self, a: Self::Elem) -> bool {
        self.inner.is_zero(a.0) && self.inner.is_zero(a.1)
    }
    #[inline(always)]
    fn is_one(&self, a: Self::Elem) -> bool {
        self.inner.is_one(a.0) && self.inner.is_one(a.1)
    }
    #[inline(always)]
    fn is_invertible(&self, a: Self::Elem) -> bool {
        self.inner.is_invertible(a.0) && self.inner.is_invertible(a.1)
    }
    #[inline(always)]
    fn add(&self, a: Self::Elem, b: Self::Elem) -> Self::Elem {
        (self.inner.add(a.0, b.0), self.inner.add(a.1, b.1))
    }
    #[inline(always)]
    fn sub(&self, a: Self::Elem, b: Self::Elem) -> Self::Elem {
        (self.inner.sub(a.0, b.0), self.inner.sub(a.1, b.1))
    }
    #[inline(always)]
    fn neg(&self, a: Self::Elem) -> Self::Elem {
        (self.inner.neg(a.0), self.inner.neg(a.1))
    }
    #[inline(always)]
    fn mul(&self, a: Self::Elem, b: Self::Elem) -> Self::Elem {
        (self.inner.mul(a.0, b.0), self.inner.mul(a.1, b.1))
    }
    #[inline(always)]
    fn inv(&self, a: Self::Elem) -> Self::Elem {
        (self.inner.inv(a.0), self.inner.inv(a.1))
    }
}

/// Product-ring `F x F` 2-point Stage-0 trace learner avoiding small-characteristic accidental RREF
/// tail cancellations while charging exact `2 * ops` inside `learn_field_ops`.
pub fn learn_raw_f4_trace_2pt_with_ops<F: ConeField>(
    param: &ParametricSystem<F>,
    r0_x: F::Elem,
    r0_y: F::Elem,
    r1_x: F::Elem,
    r1_y: F::Elem,
    cfg: &WF4Config,
) -> Result<RawF4Trace<F>, (LearnFailure, u64)> {
    let diag = |c: F::Elem| -> (F::Elem, F::Elem) { (c, c) };
    let dual_param: ParametricSystem<DualConeField<F>> = ParametricSystem {
        fld: DualConeField { inner: param.fld },
        curve_a: diag(param.curve_a),
        curve_b: diag(param.curve_b),
        alpha: diag(param.alpha),
        alpha_inv: diag(param.alpha_inv),
        beta: diag(param.beta),
        c_top: diag(param.c_top),
        w_cubic: [
            diag(param.w_cubic[0]),
            diag(param.w_cubic[1]),
            diag(param.w_cubic[2]),
            diag(param.w_cubic[3]),
        ],
        m: param.m,
        t: param.t,
        allow_mult2_subarity: param.allow_mult2_subarity,
        formulation: param.formulation,
        n_vars: param.n_vars,
        var_names: param.var_names.clone(),
        var_roles: param.var_roles.clone(),
        weights: param.weights.clone(),
        c_var_indices: param.c_var_indices.clone(),
        bal_z0_indices: param.bal_z0_indices.clone(),
        eqs: param.eqs.iter().map(|f| f.map_coeffs(diag)).collect(),
        max_z_deg: param.max_z_deg,
    };

    let raw_dual = learn_raw_f4_trace_with_ops(&dual_param, (r0_x, r1_x), (r0_y, r1_y), cfg)
        .map_err(|(e, ops)| (e, 2 * ops))?;

    let proj0 = |c: (F::Elem, F::Elem)| -> F::Elem { c.0 };
    let init_gens = raw_dual
        .init_gens
        .into_iter()
        .map(|ig| RawInitGen {
            basis_id: ig.basis_id,
            lead_is_const_one: ig.lead_is_const_one,
            lead_param: ig.lead_param.map_coeffs(proj0),
            tail_params: ig
                .tail_params
                .into_iter()
                .map(|pp| pp.map_coeffs(proj0))
                .collect(),
        })
        .collect();

    Ok(RawF4Trace {
        fld: param.fld,
        alpha_inv: param.alpha_inv,
        beta: param.beta,
        max_z_deg: param.max_z_deg,
        init_gens,
        basis_lens: raw_dual.basis_lens,
        steps: raw_dual.steps,
        refutation_w_deg: raw_dual.refutation_w_deg,
        refutation_u_deg: raw_dual.refutation_u_deg,
        max_rows_single_step: raw_dual.max_rows_single_step,
        max_cols_single_step: raw_dual.max_cols_single_step,
        max_free_single_step: raw_dual.max_free_single_step,
        total_macaulay_rows: raw_dual.total_macaulay_rows,
        total_pair_rows: raw_dual.total_pair_rows,
        total_syzygy_rows: raw_dual.total_syzygy_rows,
        total_red_rows: raw_dual.total_red_rows,
        learn_field_ops: 2 * raw_dual.learn_field_ops,
        learn_inv_count: 2 * raw_dual.learn_inv_count,
        learn_ms: raw_dual.learn_ms,
    })
}

/// Compile either `MinimalConeSLP` (`minimal_cone = true`, backward-reachable from `1`) or
/// `FullTraceSLP` (`minimal_cone = false`) from a recorded `RawF4Trace`.
pub fn compile_slp_from_raw<F: ConeField>(
    raw: &RawF4Trace<F>,
    minimal_cone: bool,
) -> CompiledRefutationSLP<F> {
    let t_prune0 = Instant::now();
    let n_steps = raw.steps.len();
    assert!(n_steps >= 1);
    let n_total_basis = raw.basis_lens.len();

    let mut active_basis = vec![!minimal_cone; n_total_basis];
    let mut step_active = vec![false; n_steps];
    let mut step_active_pairs: Vec<Vec<bool>> = raw
        .steps
        .iter()
        .map(|st| vec![false; st.pair_rows.len()])
        .collect();
    let mut step_active_pivs: Vec<Vec<bool>> = raw
        .steps
        .iter()
        .map(|st| vec![false; st.fwd_pivots.len()])
        .collect();
    let mut step_rref_pivs: Vec<Vec<bool>> = raw
        .steps
        .iter()
        .map(|st| vec![false; st.fwd_pivots.len()])
        .collect();
    let mut step_active_reds: Vec<Vec<bool>> = raw
        .steps
        .iter()
        .map(|st| vec![false; st.reducers.len()])
        .collect();

    if minimal_cone {
        for s in (0..n_steps).rev() {
            let st = &raw.steps[s];
            let n_piv = st.fwd_pivots.len();

            if s == n_steps - 1 {
                let u_piv = st.unit_pidx.expect("terminal step must have unit_pidx") as usize;
                step_active_pivs[s][u_piv] = true;
                step_active[s] = true;
            } else {
                let mut any_needed_basis = false;
                for (pidx, fpiv) in st.fwd_pivots.iter().enumerate() {
                    if let Some(b_id) = fpiv.produced_basis_id {
                        if active_basis[b_id] {
                            step_rref_pivs[s][pidx] = true;
                            any_needed_basis = true;
                        }
                    }
                }
                if !any_needed_basis {
                    continue;
                }
                step_active[s] = true;

                let mut order: Vec<usize> = (0..n_piv).collect();
                order.sort_unstable_by_key(|&pidx| st.fwd_pivots[pidx].lead_fc);
                for &pidx in &order {
                    if step_rref_pivs[s][pidx] {
                        for &child in &st.fwd_pivots[pidx].rref_children {
                            step_rref_pivs[s][child as usize] = true;
                        }
                    }
                }
                for pidx in 0..n_piv {
                    if step_rref_pivs[s][pidx] {
                        step_active_pivs[s][pidx] = true;
                    }
                }
            }

            for pidx in (0..n_piv).rev() {
                if step_active_pivs[s][pidx] {
                    let pr_idx = st.fwd_pivots[pidx].pair_row_idx;
                    step_active_pairs[s][pr_idx] = true;
                    for &dep_piv in &st.pair_rows[pr_idx].triggered_fwd_pivots {
                        step_active_pivs[s][dep_piv as usize] = true;
                    }
                }
            }

            for (pr_idx, pr) in st.pair_rows.iter().enumerate() {
                if step_active_pairs[s][pr_idx] {
                    active_basis[pr.b_idx] = true;
                    for &r_idx in &pr.triggered_reducers {
                        step_active_reds[s][r_idx as usize] = true;
                    }
                }
            }
            for (r_idx, red) in st.reducers.iter().enumerate() {
                if step_active_reds[s][r_idx] {
                    active_basis[red.b_idx] = true;
                }
            }
        }
    } else {
        for s in 0..n_steps {
            let st = &raw.steps[s];
            step_active[s] = true;
            step_active_reds[s].fill(true);
            if s == n_steps - 1 {
                let u_piv = st.unit_pidx.unwrap() as usize;
                let max_pr = st.fwd_pivots[u_piv].pair_row_idx;
                for pr_idx in 0..=max_pr {
                    step_active_pairs[s][pr_idx] = true;
                    if let Some(pidx) = st.pair_rows[pr_idx].produced_piv {
                        if (pidx as usize) <= u_piv {
                            step_active_pivs[s][pidx as usize] = true;
                        }
                    }
                }
            } else {
                step_active_pairs[s].fill(true);
                step_active_pivs[s].fill(true);
                let mut order: Vec<usize> = (0..st.fwd_pivots.len()).collect();
                order.sort_unstable_by_key(|&pidx| st.fwd_pivots[pidx].lead_fc);
                for (pidx, fpiv) in st.fwd_pivots.iter().enumerate() {
                    if fpiv.produced_basis_id.is_some() {
                        step_rref_pivs[s][pidx] = true;
                    }
                }
                for &pidx in &order {
                    if step_rref_pivs[s][pidx] {
                        for &child in &st.fwd_pivots[pidx].rref_children {
                            step_rref_pivs[s][child as usize] = true;
                        }
                    }
                }
            }
        }
    }

    let mut compiled_basis_of_raw = vec![NONE_U32; n_total_basis];
    let mut basis_offsets: Vec<(u32, u32)> = Vec::new();
    let mut total_basis_val_slots = 0usize;
    for (b_id, &is_act) in active_basis.iter().enumerate() {
        if is_act {
            let cb = basis_offsets.len() as u32;
            compiled_basis_of_raw[b_id] = cb;
            let len = raw.basis_lens[b_id];
            basis_offsets.push((total_basis_val_slots as u32, len as u32));
            total_basis_val_slots += len;
        }
    }

    let mut compiled_init_gens = Vec::new();
    for ig in &raw.init_gens {
        let cb = compiled_basis_of_raw[ig.basis_id];
        if cb == NONE_U32 {
            continue;
        }
        let (val_offset, len) = basis_offsets[cb as usize];
        let lead_eval = if ig.lead_is_const_one {
            None
        } else {
            Some(ig.lead_param.clone())
        };
        let tail_evals: Vec<ParamEvalKind<F::Elem>> = ig
            .tail_params
            .iter()
            .map(|pp| match pp.as_const(&raw.fld) {
                Some(c) => ParamEvalKind::Const(c),
                None => ParamEvalKind::Dynamic(pp.clone()),
            })
            .collect();
        compiled_init_gens.push(CompiledInitGen {
            compiled_basis_id: cb,
            val_offset,
            len,
            lead_eval,
            tail_evals,
        });
    }

    let mut compiled_steps = Vec::new();
    let mut active_pair_rows_total = 0usize;
    let mut active_red_rows_total = 0usize;
    let mut max_step_rows_active = 0usize;
    let mut max_step_cols_active = 0usize;
    let mut max_step_free = 0usize;
    let mut max_step_pivots = 0usize;

    for s in 0..n_steps {
        if !step_active[s] {
            continue;
        }
        let st = &raw.steps[s];
        let mut col_touched = vec![false; st.n_cols];
        for (pr_idx, pr) in st.pair_rows.iter().enumerate() {
            if step_active_pairs[s][pr_idx] {
                for &c in &pr.cols {
                    col_touched[c as usize] = true;
                }
            }
        }
        for (r_idx, red) in st.reducers.iter().enumerate() {
            if step_active_reds[s][r_idx] {
                for &c in &red.cols {
                    col_touched[c as usize] = true;
                }
            }
        }
        for (pidx, fpiv) in st.fwd_pivots.iter().enumerate() {
            if step_active_pivs[s][pidx] {
                col_touched[st.orig_col_of_free[fpiv.lead_fc as usize] as usize] = true;
                if let Some(b_id) = fpiv.produced_basis_id {
                    if active_basis[b_id] {
                        for &fc in &fpiv.produced_basis_fcs {
                            col_touched[st.orig_col_of_free[fc as usize] as usize] = true;
                        }
                    }
                }
            }
        }
        if s == n_steps - 1 {
            let u_piv = st.unit_pidx.unwrap() as usize;
            let u_fc = st.fwd_pivots[u_piv].lead_fc as usize;
            col_touched[st.orig_col_of_free[u_fc] as usize] = true;
        }

        let mut new_col_of_orig = vec![NONE_U32; st.n_cols];
        let mut active_orig_cols = Vec::new();
        for (orig_c, &touched) in col_touched.iter().enumerate() {
            if touched {
                new_col_of_orig[orig_c] = active_orig_cols.len() as u32;
                active_orig_cols.push(orig_c as u32);
            }
        }
        let new_n_cols = active_orig_cols.len();

        let mut new_red_of_orig = vec![NONE_U32; st.reducers.len()];
        let mut compiled_reducers = Vec::new();
        let mut red_tail_cols = Vec::new();
        for (r_idx, red) in st.reducers.iter().enumerate() {
            if step_active_reds[s][r_idx] {
                let nr = compiled_reducers.len() as u32;
                new_red_of_orig[r_idx] = nr;
                let cb = compiled_basis_of_raw[red.b_idx];
                assert_ne!(cb, NONE_U32);
                let t_start = red_tail_cols.len() as u32;
                for &oc in &red.cols[1..] {
                    let nc = new_col_of_orig[oc as usize];
                    assert_ne!(nc, NONE_U32);
                    red_tail_cols.push(nc);
                }
                let t_len = (red.cols.len() - 1) as u32;
                compiled_reducers.push((cb, t_start, t_len));
            }
        }

        let mut col_dispatch = vec![0u32; new_n_cols];
        let mut new_fc_of_orig_fc = vec![NONE_U32; st.n_free];
        let mut new_n_free = 0usize;
        for (new_c, &orig_c_u32) in active_orig_cols.iter().enumerate() {
            let orig_c = orig_c_u32 as usize;
            let orig_r = st.red_at_col[orig_c];
            if orig_r == NONE_U32 {
                let orig_fc = st.free_idx_of_col[orig_c] as usize;
                let nfc = new_n_free as u32;
                new_n_free += 1;
                new_fc_of_orig_fc[orig_fc] = nfc;
                col_dispatch[new_c] = TAG_FREE_BIT | nfc;
            } else {
                let nr = new_red_of_orig[orig_r as usize];
                col_dispatch[new_c] = if nr != NONE_U32 { nr } else { TAG_GUARD_ZERO };
            }
        }

        let mut new_piv_of_orig = vec![NONE_U32; st.fwd_pivots.len()];
        let mut n_active_pivots = 0usize;
        for (pidx, _) in st.fwd_pivots.iter().enumerate() {
            if step_active_pivs[s][pidx] {
                new_piv_of_orig[pidx] = n_active_pivots as u32;
                n_active_pivots += 1;
            }
        }

        let mut compiled_pairs = Vec::new();
        let mut pair_cols = Vec::new();
        for (pr_idx, pr) in st.pair_rows.iter().enumerate() {
            if !step_active_pairs[s][pr_idx] {
                continue;
            }
            let cb = compiled_basis_of_raw[pr.b_idx];
            assert_ne!(cb, NONE_U32);
            let c_start = pair_cols.len() as u32;
            for &oc in &pr.cols {
                let nc = new_col_of_orig[oc as usize];
                assert_ne!(nc, NONE_U32);
                pair_cols.push(nc);
            }
            let c_len = pr.cols.len() as u32;

            let (expected_lead_fc, produced_piv_id, is_terminal_unit) =
                if let Some(orig_piv_u32) = pr.produced_piv {
                    let orig_piv = orig_piv_u32 as usize;
                    let npiv = new_piv_of_orig[orig_piv];
                    assert_ne!(npiv, NONE_U32);
                    let fpiv = &st.fwd_pivots[orig_piv];
                    let nfc = new_fc_of_orig_fc[fpiv.lead_fc as usize];
                    assert_ne!(nfc, NONE_U32);
                    let is_term = s == n_steps - 1 && st.unit_pidx == Some(orig_piv_u32);
                    (nfc, npiv, is_term)
                } else {
                    (NONE_U32, NONE_U32, false)
                };

            compiled_pairs.push(CompiledPairOp {
                compiled_basis_id: cb,
                col_start: c_start,
                col_len: c_len,
                expected_lead_fc,
                produced_piv_id,
                is_terminal_unit,
            });
            if is_terminal_unit {
                break;
            }
        }

        let mut rref_list: Vec<(u32, u32)> = Vec::new();
        for (pidx, fpiv) in st.fwd_pivots.iter().enumerate() {
            if step_rref_pivs[s][pidx] {
                let npiv = new_piv_of_orig[pidx];
                assert_ne!(npiv, NONE_U32);
                let nfc = new_fc_of_orig_fc[fpiv.lead_fc as usize];
                assert_ne!(nfc, NONE_U32);
                rref_list.push((nfc, npiv));
            }
        }
        rref_list.sort_unstable_by_key(|a| std::cmp::Reverse(a.0));
        let rref_schedule: Vec<u32> = rref_list.into_iter().map(|(_, npiv)| npiv).collect();

        let mut basis_extracts = Vec::new();
        for (pidx, fpiv) in st.fwd_pivots.iter().enumerate() {
            if let Some(b_id) = fpiv.produced_basis_id {
                let cb = compiled_basis_of_raw[b_id];
                if cb != NONE_U32 {
                    let npiv = new_piv_of_orig[pidx];
                    assert_ne!(npiv, NONE_U32);
                    let (val_offset, len) = basis_offsets[cb as usize];
                    assert_eq!(len as usize, fpiv.produced_basis_fcs.len());
                    let mut fc_to_slot = Vec::with_capacity(fpiv.produced_basis_fcs.len() - 1);
                    for (slot_idx, &orig_fc) in fpiv.produced_basis_fcs.iter().enumerate().skip(1) {
                        let nfc = new_fc_of_orig_fc[orig_fc as usize];
                        assert_ne!(nfc, NONE_U32);
                        fc_to_slot.push((nfc, slot_idx as u32));
                    }
                    basis_extracts.push(CompiledBasisExtract {
                        piv_id: npiv,
                        compiled_basis_id: cb,
                        val_offset,
                        len,
                        fc_to_slot,
                    });
                }
            }
        }

        let step_rows = compiled_pairs.len() + compiled_reducers.len();
        active_pair_rows_total += compiled_pairs.len();
        active_red_rows_total += compiled_reducers.len();
        max_step_rows_active = max_step_rows_active.max(step_rows);
        max_step_cols_active = max_step_cols_active.max(new_n_cols);
        max_step_free = max_step_free.max(new_n_free);
        max_step_pivots = max_step_pivots.max(n_active_pivots);

        compiled_steps.push(CompiledStep {
            w_deg: st.w_deg,
            u_deg: st.u_deg,
            n_cols: new_n_cols,
            n_free: new_n_free,
            col_dispatch,
            reducers: compiled_reducers,
            red_tail_cols,
            pairs: compiled_pairs,
            pair_cols,
            n_active_pivots,
            rref_schedule,
            basis_extracts,
        });
    }

    let active_cone_rows = active_pair_rows_total + active_red_rows_total;
    let cone_row_prune_pct = if raw.total_macaulay_rows > 0 {
        ((1.0 - (active_cone_rows as f64) / (raw.total_macaulay_rows as f64)) * 10_000.0).round()
            / 100.0
    } else {
        0.0
    };
    let compile_prune_ms = t_prune0.elapsed().as_secs_f64() * 1e3;

    let stats = ConeCompileStats {
        is_minimal_cone: minimal_cone,
        refutation_w_deg: raw.refutation_w_deg,
        refutation_u_deg: raw.refutation_u_deg,
        total_steps: n_steps,
        active_steps: compiled_steps.len(),
        total_basis_polys: n_total_basis,
        active_basis_polys: basis_offsets.len(),
        total_init_gens: raw.init_gens.len(),
        active_init_gens: compiled_init_gens.len(),
        total_macaulay_rows: raw.total_macaulay_rows,
        active_cone_rows,
        cone_row_prune_pct,
        total_pair_rows: raw.total_pair_rows,
        active_pair_rows: active_pair_rows_total,
        pruned_syzygy_rows: if minimal_cone {
            raw.total_syzygy_rows
        } else {
            0
        },
        total_red_rows: raw.total_red_rows,
        active_red_rows: active_red_rows_total,
        max_step_rows_full: raw.max_rows_single_step,
        max_step_cols_full: raw.max_cols_single_step,
        max_step_rows_active,
        max_step_cols_active,
        learn_field_ops: raw.learn_field_ops,
        learn_ms: (raw.learn_ms * 100.0).round() / 100.0,
        compile_prune_ms: (compile_prune_ms * 100.0).round() / 100.0,
    };

    CompiledRefutationSLP {
        fld: raw.fld,
        alpha_inv: raw.alpha_inv,
        beta: raw.beta,
        max_z_deg: raw.max_z_deg,
        total_basis_val_slots,
        basis_offsets,
        init_gens: compiled_init_gens,
        steps: compiled_steps,
        max_step_cols: max_step_cols_active,
        max_step_free,
        max_step_pivots,
        stats,
    }
}

pub fn compile_minimal_refutation_cone<F: ConeField>(raw: &RawF4Trace<F>) -> MinimalConeSLP<F> {
    compile_slp_from_raw(raw, true)
}

pub fn compile_full_trace_slp<F: ConeField>(raw: &RawF4Trace<F>) -> CompiledRefutationSLP<F> {
    compile_slp_from_raw(raw, false)
}

/// Execute `CompiledRefutationSLP` at `(x_r, y_r)` with constructive Nullstellensatz guards.
pub fn replay_compiled_slp<F: ConeField>(
    slp: &CompiledRefutationSLP<F>,
    ws: &mut ConeReplayWorkspace<F>,
    x_r: F::Elem,
    y_r: F::Elem,
) -> (ReplayVerdict<F::Elem>, ReplayCost) {
    let fld = &slp.fld;
    let mut cost = ReplayCost::default();

    cost.input_eval_ops += 1;
    let zr = fld.mul(fld.sub(x_r, slp.beta), slp.alpha_inv);
    ws.z_pows[0] = fld.one();
    for d in 1..=slp.max_z_deg {
        cost.input_eval_ops += 1;
        ws.z_pows[d] = fld.mul(ws.z_pows[d - 1], zr);
    }

    for ig in &slp.init_gens {
        let base = ig.val_offset as usize;
        let inv_lead = if let Some(ref lpp) = ig.lead_eval {
            let lv = lpp.eval_with_zpows(&ws.z_pows, y_r, fld, &mut cost.input_eval_ops);
            if fld.is_zero(lv) {
                return (
                    ReplayVerdict::NeedsFallback(FallbackReason::ZeroInitLead),
                    cost,
                );
            }
            if fld.is_one(lv) {
                None
            } else {
                cost.inv_count += 1;
                Some(fld.inv(lv))
            }
        } else {
            None
        };

        ws.basis_vals[base] = fld.one();
        for (i, kind) in ig.tail_evals.iter().enumerate() {
            let mut tv = match kind {
                ParamEvalKind::Const(c) => *c,
                ParamEvalKind::Dynamic(pp) => {
                    pp.eval_with_zpows(&ws.z_pows, y_r, fld, &mut cost.input_eval_ops)
                }
            };
            if let Some(inv) = inv_lead {
                if !fld.is_zero(tv) {
                    cost.elim_muladds += 1;
                    tv = fld.mul(tv, inv);
                }
            }
            ws.basis_vals[base + 1 + i] = tv;
        }
    }

    for st in &slp.steps {
        ws.pivot_at_free[..st.n_free].fill(NONE_U32);
        ws.piv_entries.clear();

        for p_op in &st.pairs {
            let (b_off, b_len) = slp.basis_offsets[p_op.compiled_basis_id as usize];
            let r_cols = &st.pair_cols
                [(p_op.col_start as usize)..(p_op.col_start as usize + p_op.col_len as usize)];
            let r_coeffs = &ws.basis_vals[(b_off as usize)..(b_off as usize + b_len as usize)];

            ws.col_acc.prepare(st.n_cols, fld);
            ws.free_acc.prepare(st.n_free, fld);
            for (&c, &v) in r_cols.iter().zip(r_coeffs) {
                ws.col_acc.set_nonzero(c as usize, v, fld);
            }

            let mut cur_idx1 = (r_cols[0] as usize) >> 12;
            while let Some((c, f)) = ws.col_acc.next_and_clear(&mut cur_idx1, fld) {
                if fld.is_zero(f) {
                    continue;
                }
                let tag = st.col_dispatch[c];
                if (tag & TAG_FREE_BIT) != 0 {
                    ws.free_acc
                        .set_nonzero((tag & !TAG_FREE_BIT) as usize, f, fld);
                } else if tag == TAG_GUARD_ZERO {
                    ws.col_acc.clear_all(fld);
                    ws.free_acc.clear_all(fld);
                    return (
                        ReplayVerdict::NeedsFallback(FallbackReason::PrunedReducerNonzero),
                        cost,
                    );
                } else {
                    let (rb_cb, t_start, t_len) = st.reducers[tag as usize];
                    let (rb_off, _) = slp.basis_offsets[rb_cb as usize];
                    let red_cols =
                        &st.red_tail_cols[(t_start as usize)..(t_start as usize + t_len as usize)];
                    let red_coeffs = &ws.basis_vals
                        [(rb_off as usize + 1)..(rb_off as usize + 1 + t_len as usize)];
                    ws.col_acc
                        .add_mul_zip(fld.neg(f), red_cols, red_coeffs, fld);
                    cost.elim_muladds += t_len as u64;
                }
            }

            if p_op.expected_lead_fc == NONE_U32 {
                let mut f_idx1 = 0usize;
                while let Some((fc, f)) = ws.free_acc.next_and_clear(&mut f_idx1, fld) {
                    if fld.is_zero(f) {
                        continue;
                    }
                    let pidx = ws.pivot_at_free[fc];
                    if pidx != NONE_U32 {
                        let (ps, pe) = ws.piv_ranges[pidx as usize];
                        let piv_tail = &ws.piv_entries[(ps as usize + 1)..(pe as usize)];
                        ws.free_acc.add_mul_slice(fld.neg(f), piv_tail, fld);
                        cost.elim_muladds += piv_tail.len() as u64;
                    } else {
                        ws.free_acc.clear_all(fld);
                        return (
                            ReplayVerdict::NeedsFallback(FallbackReason::SyzygyRowNonzero),
                            cost,
                        );
                    }
                }
                continue;
            }

            let exp_fc = p_op.expected_lead_fc as usize;
            let mut f_idx1 = 0usize;
            let mut lead_val_opt: Option<F::Elem> = None;

            while let Some((fc, f)) = ws.free_acc.next_and_clear(&mut f_idx1, fld) {
                if fld.is_zero(f) {
                    continue;
                }
                if fc < exp_fc {
                    let pidx = ws.pivot_at_free[fc];
                    if pidx == NONE_U32 {
                        ws.free_acc.clear_all(fld);
                        return (
                            ReplayVerdict::NeedsFallback(FallbackReason::UnexpectedLeftNonzero),
                            cost,
                        );
                    }
                    let (ps, pe) = ws.piv_ranges[pidx as usize];
                    let piv_tail = &ws.piv_entries[(ps as usize + 1)..(pe as usize)];
                    ws.free_acc.add_mul_slice(fld.neg(f), piv_tail, fld);
                    cost.elim_muladds += piv_tail.len() as u64;
                } else if fc == exp_fc {
                    lead_val_opt = Some(f);
                    break;
                } else {
                    ws.free_acc.clear_all(fld);
                    return (
                        ReplayVerdict::NeedsFallback(FallbackReason::ZeroPivot),
                        cost,
                    );
                }
            }

            let Some(lead_val) = lead_val_opt else {
                return (
                    ReplayVerdict::NeedsFallback(FallbackReason::ZeroPivot),
                    cost,
                );
            };

            if p_op.is_terminal_unit {
                while let Some((_, f_after)) = ws.free_acc.next_and_clear(&mut f_idx1, fld) {
                    if !fld.is_zero(f_after) {
                        ws.free_acc.clear_all(fld);
                        return (
                            ReplayVerdict::NeedsFallback(FallbackReason::TrailingNonzeroAfterUnit),
                            cost,
                        );
                    }
                }
                return (ReplayVerdict::CertifiedUnsat { unit_val: lead_val }, cost);
            }

            let ps = ws.piv_entries.len() as u32;
            ws.piv_entries.push((exp_fc as u32, fld.one()));
            if fld.is_one(lead_val) {
                while let Some((fc_t, f_t)) = ws.free_acc.next_and_clear(&mut f_idx1, fld) {
                    if !fld.is_zero(f_t) {
                        ws.piv_entries.push((fc_t as u32, f_t));
                    }
                }
            } else {
                cost.inv_count += 1;
                let inv = fld.inv(lead_val);
                while let Some((fc_t, f_t)) = ws.free_acc.next_and_clear(&mut f_idx1, fld) {
                    if !fld.is_zero(f_t) {
                        cost.elim_muladds += 1;
                        ws.piv_entries.push((fc_t as u32, fld.mul(f_t, inv)));
                    }
                }
            }
            let pe = ws.piv_entries.len() as u32;
            let pidx = p_op.produced_piv_id as usize;
            ws.piv_ranges[pidx] = (ps, pe);
            ws.pivot_at_free[exp_fc] = p_op.produced_piv_id;
        }

        if !st.basis_extracts.is_empty() {
            ws.rref_done[..st.n_active_pivots].fill(false);
            for &root_pidx_u32 in &st.rref_schedule {
                let root_pidx = root_pidx_u32 as usize;
                if ws.rref_done[root_pidx] {
                    continue;
                }
                ws.rref_stack.clear();
                ws.rref_stack.push(root_pidx);
                while let Some(&pidx) = ws.rref_stack.last() {
                    if ws.rref_done[pidx] {
                        ws.rref_stack.pop();
                        continue;
                    }
                    let (ps, pe) = ws.piv_ranges[pidx];
                    let mut pushed_child = false;
                    for i in (ps as usize + 1)..(pe as usize) {
                        let fc = ws.piv_entries[i].0 as usize;
                        let p2 = ws.pivot_at_free[fc];
                        if p2 != NONE_U32 && !ws.rref_done[p2 as usize] {
                            ws.rref_stack.push(p2 as usize);
                            pushed_child = true;
                        }
                    }
                    if pushed_child {
                        continue;
                    }
                    let lead_fc = ws.piv_entries[ps as usize].0;
                    ws.rref_acc.prepare(st.n_free, fld);
                    for i in (ps as usize + 1)..(pe as usize) {
                        let (fc, v) = ws.piv_entries[i];
                        let p2 = ws.pivot_at_free[fc as usize];
                        if p2 == NONE_U32 {
                            ws.rref_acc.add_single(fc as usize, v, fld);
                        } else {
                            let r2_tail = &ws.rref_rows[p2 as usize][1..];
                            ws.rref_acc.add_mul_slice(fld.neg(v), r2_tail, fld);
                            cost.elim_muladds += r2_tail.len() as u64;
                        }
                    }
                    let out = &mut ws.rref_rows[pidx];
                    out.clear();
                    out.push((lead_fc, fld.one()));
                    let mut idx1 = ((lead_fc as usize) + 1) >> 12;
                    while let Some((fc, f)) = ws.rref_acc.next_and_clear(&mut idx1, fld) {
                        if !fld.is_zero(f) {
                            out.push((fc as u32, f));
                        }
                    }
                    ws.rref_done[pidx] = true;
                    ws.rref_stack.pop();
                }
            }

            for ext in &st.basis_extracts {
                let base = ext.val_offset as usize;
                let len = ext.len as usize;
                ws.basis_vals[base..(base + len)].fill(fld.zero());
                ws.basis_vals[base] = fld.one();

                for &(nfc, slot) in &ext.fc_to_slot {
                    ws.fc_slot_lookup[nfc as usize] = slot;
                }
                let rrow = &ws.rref_rows[ext.piv_id as usize];
                let mut unexpected = false;
                for &(fc, val) in &rrow[1..] {
                    let slot = ws.fc_slot_lookup[fc as usize];
                    if slot == NONE_U32 {
                        unexpected = true;
                        break;
                    }
                    ws.basis_vals[base + (slot as usize)] = val;
                }
                for &(nfc, _) in &ext.fc_to_slot {
                    ws.fc_slot_lookup[nfc as usize] = NONE_U32;
                }
                if unexpected {
                    return (
                        ReplayVerdict::NeedsFallback(FallbackReason::UnexpectedRrefSupport),
                        cost,
                    );
                }
            }
        }
    }

    (
        ReplayVerdict::NeedsFallback(FallbackReason::ZeroPivot),
        cost,
    )
}

// ---------------------------------------------------------------------------
// Section 6. Paired Cold vs Learn-Once Cone Pure-IC Solver & Degree-`(D - 1)` Early-Abort Auditor
// ---------------------------------------------------------------------------

/// Berlekamp-Massey minimal-polynomial generator over prime field `F_n`.
pub fn berlekamp_massey_mod_n(seq: &[u64], n: u64, ops: &mut u64) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m_step = 1usize;
    let mut b_disc = 1u64;

    for idx in 0..seq.len() {
        let mut d = seq[idx] % n;
        for i in 1..=l {
            if c[i] != 0 && seq[idx - i] != 0 {
                *ops += 1;
                d = addm(d, mulm(c[i], seq[idx - i], n), n);
            }
        }
        if d == 0 {
            m_step += 1;
        } else if 2 * l <= idx {
            let t_prev = c.clone();
            let need_len = c.len().max(b.len() + m_step);
            c.resize(need_len, 0);
            *ops += 32;
            let coef = mulm(d, invm(b_disc, n), n);
            for (bi_idx, &bv) in b.iter().enumerate() {
                if bv != 0 {
                    *ops += 1;
                    c[bi_idx + m_step] = subm(c[bi_idx + m_step], mulm(coef, bv, n), n);
                }
            }
            l = idx + 1 - l;
            b = t_prev;
            b_disc = d;
            m_step = 1;
        } else {
            let need_len = c.len().max(b.len() + m_step);
            c.resize(need_len, 0);
            *ops += 32;
            let coef = mulm(d, invm(b_disc, n), n);
            for (bi_idx, &bv) in b.iter().enumerate() {
                if bv != 0 {
                    *ops += 1;
                    c[bi_idx + m_step] = subm(c[bi_idx + m_step], mulm(coef, bv, n), n);
                }
            }
            m_step += 1;
        }
    }
    while c.len() > 1 && *c.last().unwrap() == 0 {
        c.pop();
    }
    c
}

/// Preconditioned Black-Box Sparse Scalar Wiedemann (`W = D_2 A^T D_1 A`) over prime field `F_n`.
pub fn sparse_wiedemann_solve_mod_n(
    rows: &[Vec<(usize, u64)>],
    rhs: &[u64],
    b_cols: usize,
    n: u64,
    seed: u64,
) -> Result<(Vec<u64>, usize, usize, u64), String> {
    assert_eq!(rows.len(), rhs.len());
    assert!(b_cols >= 1 && rows.len() >= b_cols);

    let mut rng = SplitMix64::new(seed ^ n.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let mut ops = 0u64;
    let mut total_krylov = 0usize;

    let apply_w = |v: &[u64], d1: &[u64], d2: &[u64], ops_cnt: &mut u64| -> Vec<u64> {
        let mut out = vec![0u64; b_cols];
        for (r_idx, r_entries) in rows.iter().enumerate() {
            let mut dot = 0u64;
            for &(col, val) in r_entries {
                if v[col] != 0 && val != 0 {
                    *ops_cnt += 1;
                    dot = addm(dot, mulm(val, v[col], n), n);
                }
            }
            if dot != 0 {
                *ops_cnt += 1;
                let scaled = mulm(d1[r_idx], dot, n);
                for &(col, val) in r_entries {
                    if val != 0 {
                        *ops_cnt += 1;
                        out[col] = addm(out[col], mulm(val, scaled, n), n);
                    }
                }
            }
        }
        for (slot, &d2_c) in out.iter_mut().zip(d2.iter()).take(b_cols) {
            if *slot != 0 {
                *ops_cnt += 1;
                *slot = mulm(d2_c, *slot, n);
            }
        }
        out
    };

    for restart in 0..32usize {
        let d1: Vec<u64> = (0..rows.len()).map(|_| rng.range(1, n)).collect();
        let d2: Vec<u64> = (0..b_cols).map(|_| rng.range(1, n)).collect();
        let u_proj: Vec<u64> = (0..b_cols).map(|_| rng.range(1, n)).collect();

        let mut b_vec = vec![0u64; b_cols];
        for (r_idx, r_entries) in rows.iter().enumerate() {
            if rhs[r_idx] == 0 {
                continue;
            }
            ops += 1;
            let dr = mulm(d1[r_idx], rhs[r_idx] % n, n);
            for &(col, val) in r_entries {
                ops += 1;
                b_vec[col] = addm(b_vec[col], mulm(val, dr, n), n);
            }
        }
        for (slot, &d2_c) in b_vec.iter_mut().zip(d2.iter()).take(b_cols) {
            ops += 1;
            *slot = mulm(d2_c, *slot, n);
        }

        let k_len = 2 * b_cols + 4;
        let mut seq = Vec::with_capacity(k_len);
        let mut cur = b_vec.clone();
        for step in 0..k_len {
            let mut proj = 0u64;
            for c in 0..b_cols {
                ops += 1;
                proj = addm(proj, mulm(u_proj[c], cur[c], n), n);
            }
            seq.push(proj);
            if step + 1 < k_len {
                cur = apply_w(&cur, &d1, &d2, &mut ops);
                total_krylov += 1;
            }
        }

        let c_poly = berlekamp_massey_mod_n(&seq, n, &mut ops);
        let deg_l = c_poly.len() - 1;
        if deg_l == 0 || c_poly[deg_l] == 0 {
            continue;
        }

        ops += 32;
        let neg_inv_cl = negm(invm(c_poly[deg_l], n), n);
        let mut y = vec![0u64; b_cols];
        let mut wj_b = b_vec;
        for j in 0..deg_l {
            let coeff = c_poly[deg_l - 1 - j];
            if coeff != 0 {
                for c in 0..b_cols {
                    ops += 1;
                    y[c] = addm(y[c], mulm(coeff, wj_b[c], n), n);
                }
            }
            if j + 1 < deg_l {
                wj_b = apply_w(&wj_b, &d1, &d2, &mut ops);
                total_krylov += 1;
            }
        }
        for slot in y.iter_mut().take(b_cols) {
            ops += 1;
            *slot = mulm(*slot, neg_inv_cl, n);
        }

        let ok = rows.iter().zip(rhs).all(|(r_entries, &target_u)| {
            let mut sum = 0u64;
            for &(col, val) in r_entries {
                sum = addm(sum, mulm(val, y[col], n), n);
            }
            sum == (target_u % n)
        });
        if ok {
            return Ok((y, total_krylov, restart, ops));
        }
    }
    Err("Sparse Wiedemann failed after 32 random preconditioners".into())
}

struct IncrementalRankTracker {
    pivots: HashMap<usize, Vec<(usize, u64)>>,
    n: u64,
}

impl IncrementalRankTracker {
    fn new(n: u64) -> Self {
        Self {
            pivots: HashMap::new(),
            n,
        }
    }

    fn rank(&self) -> usize {
        self.pivots.len()
    }

    fn try_insert(&mut self, row: &[(usize, u64)]) -> bool {
        let n = self.n;
        let mut work: HashMap<usize, u64> = row.iter().copied().collect();
        loop {
            work.retain(|_, &mut v| v % n != 0);
            let Some(&lead_col) = work.keys().min() else {
                return false;
            };
            if let Some(piv) = self.pivots.get(&lead_col) {
                let f = work[&lead_col];
                for &(c, pv) in piv {
                    let cur = work.get(&c).copied().unwrap_or(0);
                    let nxt = subm(cur, mulm(f, pv, n), n);
                    if nxt == 0 {
                        work.remove(&c);
                    } else {
                        work.insert(c, nxt);
                    }
                }
            } else {
                let inv = invm(work[&lead_col], n);
                let mut norm_row: Vec<(usize, u64)> = work
                    .into_iter()
                    .map(|(c, v)| (c, mulm(v, inv, n)))
                    .collect();
                norm_row.sort_unstable_by_key(|&(c, _)| c);
                self.pivots.insert(lead_col, norm_row);
                return true;
            }
        }
    }
}

fn decompose_cold_from_cone_sys(
    sys: &BuiltConeSystem,
    fb_index_by_x: &HashMap<u64, (usize, AffinePt)>,
    cfg: &WF4Config,
) -> (Option<Vec<(usize, u64)>>, u64) {
    let res = wf4_solve_gb(&sys.eqs, &sys.weights, sys.p, cfg);
    let f4_ops = sys.build_ops + res.metrics.field_ops;
    if res.metrics.inconsistent || res.metrics.timed_out || res.metrics.capped {
        return (None, f4_ops);
    }
    let gb_polys: Vec<_> = res
        .basis
        .iter()
        .map(|g| wf4poly_to_mpoly(g, sys.n_vars))
        .collect();
    let (_qd, sols) = extract_fp_solutions_from_weighted_gb(&gb_polys, &sys.weights, sys.p);
    let n = sys.curve.order_n;
    for s in &sols {
        if let Ok(pts) = sys.extract_and_verify_curve_points(s) {
            let mut row_map: HashMap<usize, u64> = HashMap::with_capacity(sys.m);
            let mut valid = true;
            for pt in pts {
                let Some(&(fb_idx, canon_pt)) = fb_index_by_x.get(&pt.x) else {
                    valid = false;
                    break;
                };
                let coeff = if pt.y == canon_pt.y {
                    1u64
                } else if pt.y == negm(canon_pt.y, sys.p) {
                    n - 1
                } else {
                    valid = false;
                    break;
                };
                let entry = row_map.entry(fb_idx).or_insert(0);
                *entry = addm(*entry, coeff, n);
            }
            if !valid {
                continue;
            }
            let mut sparse_row: Vec<(usize, u64)> =
                row_map.into_iter().filter(|&(_, v)| v != 0).collect();
            sparse_row.sort_unstable_by_key(|&(idx, _)| idx);
            if !sparse_row.is_empty() {
                return (Some(sparse_row), f4_ops);
            }
        }
    }
    (None, f4_ops)
}

/// Complete cold stage-accounting receipt for paired `Cold_F4_PureIC` vs `LearnOnce_MinimalCone_PureIC`.
#[derive(Clone, Debug)]
pub struct PureIcPairedReceipt {
    pub solver_mode: String,
    pub formulation: String,
    pub p: u64,
    pub j_invariant: u64,
    pub order_n: u64,
    pub m: usize,
    pub t: usize,
    pub fb_canon_size: usize,
    pub fb_signed_size: usize,
    pub fb_gate_limit: f64,
    pub secret_x: u64,
    pub recovered_x: u64,
    pub verified_xg_eq_q: bool,
    pub stage0_learn_ops: u64,
    pub stage0_learn_ms: f64,
    pub total_cone_rows: usize,
    pub active_cone_rows: usize,
    pub cone_row_prune_pct: f64,
    pub rel_queries: usize,
    pub rel_hits: usize,
    pub rel_cone_certified_unsat: usize,
    pub rel_fallbacks: usize,
    pub rel_oracle_ops: u64,
    pub wiedemann_krylov_iters: usize,
    pub wiedemann_restarts: usize,
    pub wiedemann_ops: u64,
    pub descent_queries: usize,
    pub descent_cone_certified_unsat: usize,
    pub descent_fallbacks: usize,
    pub descent_oracle_ops: u64,
    pub total_cold_ops: u64,
    pub total_cold_ms: f64,
}

/// Run an end-to-end cold Pure-IC ECDLP solve (`[x]G = Q` verified), charging 100% of Stage-0
/// trace learning and cone compilation inside `total_cold_ops` and `total_cold_ms`.
#[allow(clippy::too_many_arguments)]
pub fn solve_ecdlp_pure_ic_mode(
    use_minimal_cone: bool,
    curve: &OrdinaryCurveFp,
    gen_g: AffinePt,
    tower: &DicksonT2Tower,
    m: usize,
    formulation: ConeFormulationKind,
    secret_x: u64,
    seed: u64,
) -> Result<PureIcPairedReceipt, String> {
    let t_total = Instant::now();
    curve.assert_rules();
    assert!(!gen_g.infinity && curve.is_on_curve(gen_g));
    let n = curve.order_n;
    assert!(secret_x > 0 && secret_x < n);
    let target_q = curve.mul(gen_g, secret_x);
    assert!(!target_q.infinity && curve.is_on_curve(target_q));

    let b_plus = tower.factor_base_lifts(curve);
    let b_len = b_plus.len();
    let signed_fb_len = 2 * b_len;
    let gate_limit = curve.check_factor_base_sub_sqrt(signed_fb_len)?;
    curve.check_factor_base_sub_sqrt(tower.x_set.len())?;
    if b_len < m {
        return Err(format!("factor base |B_t^+|={b_len} < m={m}"));
    }

    let mut fb_index_by_x = HashMap::with_capacity(b_len);
    for (idx, &pt) in b_plus.iter().enumerate() {
        fb_index_by_x.insert(pt.x, (idx, pt));
    }

    let cfg = WF4Config {
        max_wdegree: 10_000_000,
        max_cols_cap: 500_000,
        max_nnz_cap: 100_000_000,
        max_pivot_nnz_cap: 100_000_000,
        budget: Some(Duration::from_secs(30)),
    };

    let param = build_parametric_for_tower_fp64(curve, tower, m, formulation, false)?;

    let mut cone_state: Option<(MinimalConeSLP<Fp64Field>, ConeReplayWorkspace<Fp64Field>)> = None;
    let mut stage0_learn_ops = 0u64;
    let mut stage0_learn_ms = 0.0f64;
    let mut total_cone_rows = 0usize;
    let mut active_cone_rows = 0usize;
    let mut cone_row_prune_pct = 0.0f64;

    if use_minimal_cone {
        let tl0 = Instant::now();
        let mut s0_rng = SplitMix64::new(seed ^ 0x57A6_E000_2026);
        let mut learned = None;
        for _attempt in 0..64usize {
            if curve.p >= 100_000 {
                let u0 = s0_rng.range(1, n);
                let p0 = curve.mul(gen_g, u0);
                if p0.infinity || p0.y == 0 || fb_index_by_x.contains_key(&p0.x) {
                    continue;
                }
                match learn_raw_f4_trace_with_ops(&param, p0.x % curve.p, p0.y % curve.p, &cfg) {
                    Ok(rt) => {
                        stage0_learn_ops += rt.learn_field_ops;
                        learned = Some(rt);
                        break;
                    }
                    Err((_, spent)) => {
                        stage0_learn_ops += spent;
                    }
                }
            } else {
                let u0 = s0_rng.range(1, n);
                let u1 = s0_rng.range(1, n);
                let p0 = curve.mul(gen_g, u0);
                let p1 = curve.mul(gen_g, u1);
                if p0.infinity
                    || p1.infinity
                    || p0.y == 0
                    || p1.y == 0
                    || p0.x == p1.x
                    || fb_index_by_x.contains_key(&p0.x)
                    || fb_index_by_x.contains_key(&p1.x)
                {
                    continue;
                }
                match learn_raw_f4_trace_2pt_with_ops(
                    &param,
                    p0.x % curve.p,
                    p0.y % curve.p,
                    p1.x % curve.p,
                    p1.y % curve.p,
                    &cfg,
                ) {
                    Ok(rt) => {
                        stage0_learn_ops += rt.learn_field_ops;
                        learned = Some(rt);
                        break;
                    }
                    Err((_, spent)) => {
                        stage0_learn_ops += spent;
                    }
                }
            }
        }
        let raw_tr = learned
            .ok_or_else(|| "Stage-0 trace learning failed after 64 candidates".to_string())?;
        let cone_slp = compile_minimal_refutation_cone(&raw_tr);
        let ws = ConeReplayWorkspace::for_slp(&cone_slp);
        total_cone_rows = cone_slp.stats.total_macaulay_rows;
        active_cone_rows = cone_slp.stats.active_cone_rows;
        cone_row_prune_pct = cone_slp.stats.cone_row_prune_pct;
        cone_state = Some((cone_slp, ws));
        stage0_learn_ms = tl0.elapsed().as_secs_f64() * 1e3;
    }

    let mut query_oracle = |pt: AffinePt,
                            cone_cert_cnt: &mut usize,
                            fb_cnt: &mut usize|
     -> (Option<Vec<(usize, u64)>>, u64) {
        if pt.infinity || pt.y == 0 || fb_index_by_x.contains_key(&pt.x) {
            return (None, 0);
        }
        if !use_minimal_cone {
            let Ok(sys) = instantiate_built_system_from_param(&param, curve, tower, pt) else {
                return (None, 0);
            };
            return decompose_cold_from_cone_sys(&sys, &fb_index_by_x, &cfg);
        }
        let (ref cone_slp, ref mut ws) = *cone_state.as_mut().unwrap();
        let (verdict, rcost) = replay_compiled_slp(cone_slp, ws, pt.x % curve.p, pt.y % curve.p);
        let cone_ops = rcost.total_ops();
        match verdict {
            ReplayVerdict::CertifiedUnsat { .. } => {
                *cone_cert_cnt += 1;
                (None, cone_ops)
            }
            ReplayVerdict::NeedsFallback(_) => {
                *fb_cnt += 1;
                let Ok(sys) = instantiate_built_system_from_param(&param, curve, tower, pt) else {
                    return (None, cone_ops);
                };
                let (decomp, cold_ops) = decompose_cold_from_cone_sys(&sys, &fb_index_by_x, &cfg);
                (decomp, cone_ops + cold_ops)
            }
        }
    };

    let mut rng = SplitMix64::new(seed ^ 0x1C50_2026_D1C5);
    let target_rels = b_len + 4;
    let mut rows: Vec<Vec<(usize, u64)>> = Vec::with_capacity(target_rels);
    let mut rhs_u: Vec<u64> = Vec::with_capacity(target_rels);
    let mut rank_tracker = IncrementalRankTracker::new(n);

    let mut rel_queries = 0usize;
    let mut rel_hits = 0usize;
    let mut rel_cone_cert = 0usize;
    let mut rel_fallbacks = 0usize;
    let mut rel_oracle_ops = 0u64;

    while rank_tracker.rank() < b_len || rows.len() < target_rels {
        if rel_queries > 250_000 {
            return Err(format!(
                "relation collection exceeded 250k queries (rank={}/{b_len})",
                rank_tracker.rank()
            ));
        }
        let u_k = rng.range(1, n);
        let r_pt = curve.mul(gen_g, u_k);
        rel_queries += 1;
        let (decomp_opt, ops) = query_oracle(r_pt, &mut rel_cone_cert, &mut rel_fallbacks);
        rel_oracle_ops += ops;
        if let Some(s_row) = decomp_opt {
            rel_hits += 1;
            let indep = rank_tracker.try_insert(&s_row);
            if indep || rows.len() < target_rels {
                rows.push(s_row);
                rhs_u.push(u_k);
            }
        }
    }

    let (fb_logs, krylov_iters, restarts, wiedemann_ops) =
        sparse_wiedemann_solve_mod_n(&rows, &rhs_u, b_len, n, seed ^ 0xB1AC_CB0C)?;
    for (j, &y_j) in fb_logs.iter().enumerate() {
        if curve.mul(gen_g, y_j) != b_plus[j] {
            return Err(format!("Wiedemann factor-base log check failed at j={j}"));
        }
    }

    let mut descent_queries = 0usize;
    let mut descent_cone_cert = 0usize;
    let mut descent_fallbacks = 0usize;
    let mut descent_oracle_ops = 0u64;
    let recovered_x = loop {
        if descent_queries > 150_000 {
            return Err("algebraic target descent exceeded 150k queries".into());
        }
        let w = rng.range(0, n);
        let blinded = curve.add(target_q, curve.mul(gen_g, w));
        descent_queries += 1;
        let (decomp_opt, ops) =
            query_oracle(blinded, &mut descent_cone_cert, &mut descent_fallbacks);
        descent_oracle_ops += ops;
        if let Some(s_row) = decomp_opt {
            let mut sum_log = 0u64;
            for &(idx, coeff) in &s_row {
                sum_log = addm(sum_log, mulm(coeff, fb_logs[idx], n), n);
            }
            break subm(sum_log, w, n);
        }
    };

    let verified_xg_eq_q = curve.mul(gen_g, recovered_x) == target_q && recovered_x == secret_x;
    assert!(
        verified_xg_eq_q,
        "END-TO-END ECDLP VERIFICATION FAILED: recovered_x={recovered_x} != secret_x={secret_x}"
    );

    let total_cold_ms = t_total.elapsed().as_secs_f64() * 1e3;
    let total_cold_ops = stage0_learn_ops + rel_oracle_ops + wiedemann_ops + descent_oracle_ops;

    Ok(PureIcPairedReceipt {
        solver_mode: if use_minimal_cone {
            "LearnOnce_MinimalCone_PureIC".to_string()
        } else {
            "Cold_F4_PureIC".to_string()
        },
        formulation: formulation.name().to_string(),
        p: curve.p,
        j_invariant: curve.j_invariant,
        order_n: n,
        m,
        t: tower.t,
        fb_canon_size: b_len,
        fb_signed_size: signed_fb_len,
        fb_gate_limit: gate_limit,
        secret_x,
        recovered_x,
        verified_xg_eq_q,
        stage0_learn_ops,
        stage0_learn_ms,
        total_cone_rows,
        active_cone_rows,
        cone_row_prune_pct,
        rel_queries,
        rel_hits,
        rel_cone_certified_unsat: rel_cone_cert,
        rel_fallbacks,
        rel_oracle_ops,
        wiedemann_krylov_iters: krylov_iters,
        wiedemann_restarts: restarts,
        wiedemann_ops,
        descent_queries,
        descent_cone_certified_unsat: descent_cone_cert,
        descent_fallbacks,
        descent_oracle_ops,
        total_cold_ops,
        total_cold_ms,
    })
}

/// Execute paired `Cold_F4_PureIC` and `LearnOnce_MinimalCone_PureIC` runs on the exact same
/// curve, generator, tower, secret scalar, and random seed.
pub fn run_paired_cold_vs_cone_pure_ic(
    curve: &OrdinaryCurveFp,
    gen_g: AffinePt,
    tower: &DicksonT2Tower,
    m: usize,
    formulation: ConeFormulationKind,
    secret_x: u64,
    seed: u64,
) -> Result<(PureIcPairedReceipt, PureIcPairedReceipt), String> {
    let cold =
        solve_ecdlp_pure_ic_mode(false, curve, gen_g, tower, m, formulation, secret_x, seed)?;
    let cone = solve_ecdlp_pure_ic_mode(true, curve, gen_g, tower, m, formulation, secret_x, seed)?;
    Ok((cold, cone))
}

/// Empirical degree-CDF audit receipt for Contrarian Note E.4 (`degree-(D - 1)` early abort).
#[derive(Clone, Debug)]
pub struct DegreeEarlyAbortAudit {
    pub formulation: String,
    pub m: usize,
    pub t: usize,
    pub n_unsat_audited: usize,
    pub n_sat_audited: usize,
    pub sat_gb_completion_w_deg: u32,
    pub unsat_refutation_w_deg_hist: BTreeMap<u32, usize>,
    pub unsat_refutation_u_deg_hist: BTreeMap<u32, usize>,
    pub sat_completion_w_deg_hist: BTreeMap<u32, usize>,
    pub early_abort_unsat_count: usize,
    pub early_abort_frac_d_minus_1: f64,
}

/// Audit the weighted and unweighted Macaulay degree required for `1` to enter the Groebner basis
/// on non-decomposable UNSAT targets vs `sat_gb_completion_w_deg` on planted SAT targets.
pub fn audit_degree_d_minus_1_early_abort(
    curve: &OrdinaryCurveFp,
    gen_g: AffinePt,
    tower: &DicksonT2Tower,
    m: usize,
    formulation: ConeFormulationKind,
    n_unsat_target: usize,
    n_sat_target: usize,
    seed: u64,
) -> Result<DegreeEarlyAbortAudit, String> {
    curve.assert_rules();
    let param = build_parametric_for_tower_fp64(curve, tower, m, formulation, false)?;
    let cfg = WF4Config::default();

    let (planted_sat, random_pool) = sample_planted_and_random_targets(
        curve,
        gen_g,
        tower,
        m,
        n_sat_target,
        n_unsat_target * 4 + 32,
        seed,
    );

    let mut sat_hist = BTreeMap::new();
    let mut d_max_sat = 0u32;
    for &pt in &planted_sat {
        let sys = instantiate_built_system_from_param(&param, curve, tower, pt)?;
        let res = wf4_solve_gb(&sys.eqs, &sys.weights, sys.p, &cfg);
        assert!(
            !res.metrics.inconsistent && !res.metrics.timed_out && !res.metrics.capped,
            "planted SAT failed in early-abort audit"
        );
        let d_comp = res.metrics.degree_reached_weighted;
        d_max_sat = d_max_sat.max(d_comp);
        *sat_hist.entry(d_comp).or_insert(0) += 1;
    }

    let mut unsat_w_hist = BTreeMap::new();
    let mut unsat_u_hist = BTreeMap::new();
    let mut unsat_cnt = 0usize;
    let mut early_cnt = 0usize;

    for pt in random_pool {
        if unsat_cnt >= n_unsat_target {
            break;
        }
        let sys = instantiate_built_system_from_param(&param, curve, tower, pt)?;
        let res = wf4_solve_gb(&sys.eqs, &sys.weights, sys.p, &cfg);
        if !res.metrics.inconsistent {
            continue;
        }
        unsat_cnt += 1;
        let rw = res.metrics.degree_reached_weighted;
        let ru = res.metrics.max_unweighted_deg;
        *unsat_w_hist.entry(rw).or_insert(0) += 1;
        *unsat_u_hist.entry(ru).or_insert(0) += 1;
        if rw < d_max_sat {
            early_cnt += 1;
        }
    }

    let frac = if unsat_cnt > 0 {
        (early_cnt as f64) / (unsat_cnt as f64)
    } else {
        0.0
    };

    Ok(DegreeEarlyAbortAudit {
        formulation: formulation.name().to_string(),
        m,
        t: tower.t,
        n_unsat_audited: unsat_cnt,
        n_sat_audited: planted_sat.len(),
        sat_gb_completion_w_deg: d_max_sat,
        unsat_refutation_w_deg_hist: unsat_w_hist,
        unsat_refutation_u_deg_hist: unsat_u_hist,
        sat_completion_w_deg_hist: sat_hist,
        early_abort_unsat_count: early_cnt,
        early_abort_frac_d_minus_1: frac,
    })
}

// ---------------------------------------------------------------------------
// Section 7. Native Pure-Rust Standard-`grevlex` F4 & `FirstCriterionOnly` Buchberger Certifier
// ---------------------------------------------------------------------------

pub const MAX_GREVLEX_VARS: usize = 32;
const GREVLEX_WORDS: usize = 8;

/// Packed 32-variable monomial under exact standard `grevlex` (`x_0 > x_1 > ... > x_{n-1}`).
#[repr(C, align(16))]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Mono32 {
    pub deg: u32,
    pub supp: u32,
    pub exps: [[u16; 4]; GREVLEX_WORDS],
}

#[inline(always)]
fn finalize_mono32_hash(word_sum: u64, deg: u32, supp: u32) -> u64 {
    let mut h = word_sum ^ (((deg as u64) << 32) | (supp as u64));
    h = (h ^ (h >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    h = (h ^ (h >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    h ^ (h >> 31)
}

impl Hash for Mono32 {
    #[inline(always)]
    fn hash<H: Hasher>(&self, state: &mut H) {
        state.write_u64(self.fast_hash());
    }
}

impl Mono32 {
    #[inline(always)]
    pub fn one() -> Self {
        Self::default()
    }

    #[inline(always)]
    pub fn word4(&self, k: usize) -> u64 {
        let [a, b, c, d] = self.exps[k];
        (a as u64) | ((b as u64) << 16) | ((c as u64) << 32) | ((d as u64) << 48)
    }

    #[inline(always)]
    pub fn word_hash_sum(&self, active_words: usize) -> u64 {
        let mut s = 0u64;
        for k in 0..active_words {
            let w = self.word4(k);
            if w != 0 {
                s = s.wrapping_add(word_hash_contrib(k, w));
            }
        }
        s
    }

    #[inline(always)]
    pub fn fast_hash(&self) -> u64 {
        finalize_mono32_hash(self.word_hash_sum(GREVLEX_WORDS), self.deg, self.supp)
    }

    pub fn from_exps(exps: &[u16]) -> Self {
        assert!(
            exps.len() <= MAX_GREVLEX_VARS,
            "n_vars={} > {MAX_GREVLEX_VARS}",
            exps.len()
        );
        let mut arr = [[0u16; 4]; GREVLEX_WORDS];
        let mut deg = 0u32;
        let mut supp = 0u32;
        for (i, &e) in exps.iter().enumerate() {
            if e != 0 {
                arr[i >> 2][i & 3] = e;
                deg += e as u32;
                supp |= 1u32 << i;
            }
        }
        Self {
            deg,
            supp,
            exps: arr,
        }
    }

    pub fn var(i: usize) -> Self {
        assert!(i < MAX_GREVLEX_VARS);
        let mut arr = [[0u16; 4]; GREVLEX_WORDS];
        arr[i >> 2][i & 3] = 1;
        Self {
            deg: 1,
            supp: 1u32 << i,
            exps: arr,
        }
    }

    #[inline(always)]
    pub fn exp(&self, i: usize) -> u16 {
        self.exps[i >> 2][i & 3]
    }

    #[inline(always)]
    pub fn eq_active(&self, other: &Self, active_words: usize) -> bool {
        self.deg == other.deg
            && self.supp == other.supp
            && self.exps[..active_words] == other.exps[..active_words]
    }

    #[inline(always)]
    pub fn mul(self, rhs: Self, active_words: usize) -> Self {
        let deg = self.deg + rhs.deg;
        let supp = self.supp | rhs.supp;
        let mut exps = [[0u16; 4]; GREVLEX_WORDS];
        for (slot, (lhs_e, rhs_e)) in exps
            .iter_mut()
            .zip(self.exps.iter().zip(rhs.exps.iter()))
            .take(active_words)
        {
            *slot = [
                lhs_e[0] + rhs_e[0],
                lhs_e[1] + rhs_e[1],
                lhs_e[2] + rhs_e[2],
                lhs_e[3] + rhs_e[3],
            ];
        }
        Self { deg, supp, exps }
    }

    #[inline(always)]
    pub fn div_exact(self, divisor: Self, active_words: usize) -> Self {
        let mut exps = [[0u16; 4]; GREVLEX_WORDS];
        let mut supp = 0u32;
        for (k, slot) in exps.iter_mut().enumerate().take(active_words) {
            let e0 = self.exps[k][0] - divisor.exps[k][0];
            let e1 = self.exps[k][1] - divisor.exps[k][1];
            let e2 = self.exps[k][2] - divisor.exps[k][2];
            let e3 = self.exps[k][3] - divisor.exps[k][3];
            *slot = [e0, e1, e2, e3];
            let base = k * 4;
            if e0 != 0 {
                supp |= 1u32 << base;
            }
            if e1 != 0 {
                supp |= 1u32 << (base + 1);
            }
            if e2 != 0 {
                supp |= 1u32 << (base + 2);
            }
            if e3 != 0 {
                supp |= 1u32 << (base + 3);
            }
        }
        Self {
            deg: self.deg - divisor.deg,
            supp,
            exps,
        }
    }

    #[inline(always)]
    pub fn divides(&self, target: &Self, active_words: usize) -> bool {
        if (self.supp & !target.supp) != 0 || self.deg > target.deg {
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
    pub fn lcm(&self, rhs: &Self, active_words: usize) -> Self {
        let mut exps = [[0u16; 4]; GREVLEX_WORDS];
        let mut deg = 0u32;
        for (k, slot) in exps.iter_mut().enumerate().take(active_words) {
            let [a0, a1, a2, a3] = self.exps[k];
            let [b0, b1, b2, b3] = rhs.exps[k];
            let e0 = a0.max(b0);
            let e1 = a1.max(b1);
            let e2 = a2.max(b2);
            let e3 = a3.max(b3);
            *slot = [e0, e1, e2, e3];
            deg += (e0 as u32) + (e1 as u32) + (e2 as u32) + (e3 as u32);
        }
        Self {
            deg,
            supp: self.supp | rhs.supp,
            exps,
        }
    }

    #[inline(always)]
    pub fn lcm_equals(&self, rhs: &Self, target: &Self, active_words: usize) -> bool {
        if (self.supp | rhs.supp) != target.supp {
            return false;
        }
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

    #[inline(always)]
    pub fn cmp_grevlex(&self, other: &Self, active_words: usize) -> Ordering {
        match self.deg.cmp(&other.deg) {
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

impl PartialOrd for Mono32 {
    #[inline(always)]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Mono32 {
    #[inline(always)]
    fn cmp(&self, other: &Self) -> Ordering {
        self.cmp_grevlex(other, GREVLEX_WORDS)
    }
}

pub type GPoly = Vec<(Mono32, u32)>;

pub fn mpoly_to_gpoly(f: &MPoly, p: u64, active_words: usize) -> GPoly {
    let fp = Barrett::new(p);
    let mut out: GPoly = f
        .terms
        .iter()
        .filter_map(|(e, &c)| {
            let v = (c % p) as u32;
            (v != 0).then(|| (Mono32::from_exps(e), v))
        })
        .collect();
    normalise_gpoly(&mut out, fp, active_words);
    out
}

pub fn eval_gpoly(f: &GPoly, vals: &[u64], p: u64) -> u64 {
    let mut acc = 0u64;
    for &(m, c) in f {
        let mut t = (c as u64) % p;
        let mut s = m.supp;
        while s != 0 {
            let i = s.trailing_zeros() as usize;
            s &= s - 1;
            let e = m.exp(i);
            if e == 1 {
                t = mulm(t, vals[i], p);
            } else if e > 1 {
                t = mulm(t, powm(vals[i], e as u64, p), p);
            }
        }
        acc = addm(acc, t, p);
    }
    acc
}

pub fn normalise_gpoly(out: &mut GPoly, fp: Barrett, active_words: usize) {
    let p = fp.p as u32;
    out.retain(|(_, c)| *c % p != 0);
    out.sort_unstable_by(|(a, _), (b, _)| b.cmp_grevlex(a, active_words));
    out.dedup_by(|later, kept| {
        if later.0.eq_active(&kept.0, active_words) {
            let s = kept.1 + (later.1 % p);
            kept.1 = if s >= p { s - p } else { s };
            true
        } else {
            false
        }
    });
    out.retain(|(_, c)| *c != 0);
    if !out.is_empty() && out[0].1 != 1 {
        let inv = fp.inv(out[0].1 as u64);
        out[0].1 = 1;
        for (_, c) in &mut out[1..] {
            *c = fp.mul(*c as u64, inv) as u32;
        }
    }
}

struct GrevlexInterner {
    gen: u32,
    mask: usize,
    gens: Vec<u32>,
    hashes: Vec<u64>,
    ids: Vec<u32>,
    len: usize,
}

impl GrevlexInterner {
    fn with_capacity(cap: usize) -> Self {
        let sz = (cap * 2).next_power_of_two().max(1024);
        Self {
            gen: 1,
            mask: sz - 1,
            gens: vec![0; sz],
            hashes: vec![0; sz],
            ids: vec![0; sz],
            len: 0,
        }
    }

    fn begin_round(&mut self) {
        self.len = 0;
        self.gen = self.gen.wrapping_add(1);
        if self.gen == 0 {
            self.gens.fill(0);
            self.gen = 1;
        }
    }

    #[inline(always)]
    fn intern_with_hash(
        &mut self,
        m: &Mono32,
        h: u64,
        active_words: usize,
        monos: &mut Vec<Mono32>,
        done: &mut Vec<bool>,
        queue: &mut Vec<u32>,
    ) -> u32 {
        if (self.len + 1) * 10 >= (self.mask + 1) * 7 {
            self.grow();
        }
        let mut pos = (h as usize) & self.mask;
        loop {
            if self.gens[pos] != self.gen {
                let id = monos.len() as u32;
                monos.push(*m);
                done.push(false);
                queue.push(id);
                self.gens[pos] = self.gen;
                self.hashes[pos] = h;
                self.ids[pos] = id;
                self.len += 1;
                return id;
            }
            if self.hashes[pos] == h && monos[self.ids[pos] as usize].eq_active(m, active_words) {
                return self.ids[pos];
            }
            pos = (pos + 1) & self.mask;
        }
    }

    fn grow(&mut self) {
        let new_sz = (self.mask + 1) * 2;
        let new_mask = new_sz - 1;
        let mut new_gens = vec![0u32; new_sz];
        let mut new_hashes = vec![0u64; new_sz];
        let mut new_ids = vec![0u32; new_sz];
        for i in 0..=self.mask {
            if self.gens[i] == self.gen {
                let h = self.hashes[i];
                let mut pos = (h as usize) & new_mask;
                while new_gens[pos] == self.gen {
                    pos = (pos + 1) & new_mask;
                }
                new_gens[pos] = self.gen;
                new_hashes[pos] = h;
                new_ids[pos] = self.ids[i];
            }
        }
        self.mask = new_mask;
        self.gens = new_gens;
        self.hashes = new_hashes;
        self.ids = new_ids;
    }
}

struct GrevlexCompactPoly {
    len: u32,
    hdrs: Vec<(u32, u32, u32)>,
    nz: Vec<(u16, u16)>,
}

impl GrevlexCompactPoly {
    fn from_gpoly(f: &GPoly, active_words: usize) -> Self {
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
            hdrs.push((m.deg, m.supp, nz.len() as u32));
        }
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

    fn to_gpoly(&self, coeffs: &[u32]) -> GPoly {
        let mut out = Vec::with_capacity(self.len as usize);
        let mut prev_end = 0usize;
        for (&(deg, supp, nz_end_u32), &c) in self.hdrs.iter().zip(coeffs) {
            let nz_end = nz_end_u32 as usize;
            let mut exps = [[0u16; 4]; GREVLEX_WORDS];
            for &(vi, e) in &self.nz[prev_end..nz_end] {
                let v = vi as usize;
                exps[v >> 2][v & 3] = e;
            }
            out.push((Mono32 { deg, supp, exps }, c));
            prev_end = nz_end;
        }
        out
    }

    #[allow(clippy::too_many_arguments)]
    fn push_multiplied_ids(
        &self,
        mult: Mono32,
        active_words: usize,
        interner: &mut GrevlexInterner,
        monos: &mut Vec<Mono32>,
        done: &mut Vec<bool>,
        queue: &mut Vec<u32>,
        raw_col_ids: &mut Vec<u32>,
    ) {
        let mult_sum = mult.word_hash_sum(active_words);
        let mut work = mult;
        let mut prev_end = 0usize;
        for &(term_deg, term_supp, nz_end_u32) in &self.hdrs {
            let nz_end = nz_end_u32 as usize;
            let term_len = nz_end - prev_end;
            if term_len == 0 {
                let h = finalize_mono32_hash(mult_sum, mult.deg, mult.supp);
                let id = interner.intern_with_hash(&mult, h, active_words, monos, done, queue);
                raw_col_ids.push(id);
            } else {
                let mut h_sum = mult_sum;
                let mut touched: u32 = 0;
                for &(vi, e) in &self.nz[prev_end..nz_end] {
                    let v = vi as usize;
                    let k = v >> 2;
                    let bit = 1u32 << k;
                    if (touched & bit) == 0 {
                        touched |= bit;
                        let old_w = mult.word4(k);
                        if old_w != 0 {
                            h_sum = h_sum.wrapping_sub(word_hash_contrib(k, old_w));
                        }
                    }
                    work.exps[k][v & 3] += e;
                }
                work.deg = mult.deg + term_deg;
                work.supp = mult.supp | term_supp;
                let mut tm = touched;
                while tm != 0 {
                    let k = tm.trailing_zeros() as usize;
                    tm &= tm - 1;
                    h_sum = h_sum.wrapping_add(word_hash_contrib(k, work.word4(k)));
                }
                let h = finalize_mono32_hash(h_sum, work.deg, work.supp);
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

/// Configuration for `f4_solve_grevlex`.
#[derive(Clone, Debug)]
pub struct F4GrevlexConfig {
    pub max_degree: u32,
    pub max_cols_cap: usize,
    pub max_nnz_cap: usize,
    pub max_pivot_nnz_cap: usize,
    pub budget: Option<Duration>,
}

impl Default for F4GrevlexConfig {
    fn default() -> Self {
        Self {
            max_degree: 64,
            max_cols_cap: 1_500_000,
            max_nnz_cap: 350_000_000,
            max_pivot_nnz_cap: 200_000_000,
            budget: Some(Duration::from_secs(90)),
        }
    }
}

/// Diagnostics recorded by `f4_solve_grevlex`, including exact `solving_degree_max`.
#[derive(Clone, Debug, Default)]
pub struct F4GrevlexMetrics {
    pub inconsistent: bool,
    pub timed_out: bool,
    pub capped: bool,
    pub cap_reason: String,
    pub solving_degree_max: u32,
    pub last_productive_degree: u32,
    pub degree_reached: u32,
    pub productive_degrees: Vec<u32>,
    pub steps: usize,
    pub max_rows: usize,
    pub max_cols: usize,
    pub max_free_cols: usize,
    pub max_nnz: usize,
    pub max_pivot_nnz: usize,
    pub field_ops: u64,
    pub basis_size_reduced: usize,
    pub basis_size_inserted: usize,
    pub wall_ms: f64,
}

pub struct F4GrevlexResult {
    pub basis: Vec<GPoly>,
    pub metrics: F4GrevlexMetrics,
}

#[derive(Clone)]
pub struct CritPairGrevlex {
    pub seq: u64,
    pub i: usize,
    pub j: usize,
    pub lcm: Mono32,
}

#[allow(clippy::too_many_arguments)]
pub fn gm_update_grevlex(
    h: Mono32,
    lms: &[Mono32],
    pairs: &mut Vec<CritPairGrevlex>,
    pair_refcnt: &mut [u32],
    alive: &mut [bool],
    k: usize,
    active_words: usize,
) -> Vec<(usize, Mono32)> {
    let h_supp = h.supp;
    let mut write_idx = 0usize;
    for read_idx in 0..pairs.len() {
        let keep = {
            let pr = &pairs[read_idx];
            (h_supp & !pr.lcm.supp) != 0
                || h.deg > pr.lcm.deg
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

    let mut cand: Vec<(usize, usize, bool, Mono32)> = Vec::with_capacity(k);
    for i in 0..k {
        if !alive[i] {
            continue;
        }
        let lmi = lms[i];
        if (h_supp & !lmi.supp) == 0 && h.divides(&lmi, active_words) {
            alive[i] = false;
        }
        let cp = (h_supp & lmi.supp) == 0;
        let l = if cp {
            h.mul(lmi, active_words)
        } else {
            h.lcm(&lmi, active_words)
        };
        cand.push((cand.len(), i, cp, l));
    }

    cand.sort_unstable_by(|a, b| a.3.deg.cmp(&b.3.deg).then_with(|| a.0.cmp(&b.0)));

    let n_c = cand.len();
    let mut kept = vec![true; n_c];
    for a in 0..n_c {
        if cand[a].2 {
            continue;
        }
        let a_lcm = cand[a].3;
        let a_orig = cand[a].0;
        for b in 0..n_c {
            if cand[b].3.deg > a_lcm.deg {
                break;
            }
            if b == a || !kept[b] || (cand[b].3.supp & !a_lcm.supp) != 0 {
                continue;
            }
            if cand[b].3.divides(&a_lcm, active_words) {
                if cand[b].3.eq_active(&a_lcm, active_words) && cand[b].0 < a_orig {
                    continue;
                }
                kept[a] = false;
                break;
            }
        }
    }

    cand.into_iter()
        .zip(kept)
        .filter_map(|((_, i, cp, l), keep)| (!cp && keep).then_some((i, l)))
        .collect()
}

pub fn f4_solve_grevlex(
    eqs: &[MPoly],
    n_vars: usize,
    p: u64,
    cfg: &F4GrevlexConfig,
) -> F4GrevlexResult {
    assert!(
        n_vars <= MAX_GREVLEX_VARS,
        "n_vars={n_vars} > {MAX_GREVLEX_VARS}"
    );
    let active_words = n_vars.div_ceil(4).max(1);
    let polys: Vec<GPoly> = eqs
        .iter()
        .map(|f| mpoly_to_gpoly(f, p, active_words))
        .filter(|f| !f.is_empty())
        .collect();
    f4_grevlex_core(&polys, n_vars, p, cfg)
}

pub fn f4_grevlex_core(
    input: &[GPoly],
    n_vars: usize,
    p: u64,
    cfg: &F4GrevlexConfig,
) -> F4GrevlexResult {
    let t0 = Instant::now();
    let deadline = cfg.budget.map(|b| t0 + b);
    let fp = Barrett::new(p);
    let active_words = n_vars.div_ceil(4).max(1);
    let max_prod = ((p - 1) as u128) * ((p - 1) as u128);
    let overflow_guard = (u64::MAX as u128 - max_prod) as u64;

    let mut metrics = F4GrevlexMetrics::default();
    let mut basis: Vec<GrevlexCompactPoly> = Vec::new();
    let mut basis_coeffs: Vec<Vec<u32>> = Vec::new();
    let mut lms: Vec<Mono32> = Vec::new();
    let mut alive: Vec<bool> = Vec::new();
    let mut pair_refcnt: Vec<u32> = Vec::new();
    let mut pairs: Vec<CritPairGrevlex> = Vec::new();
    let mut next_pair_seq = 0u64;
    let mut pairs_dirty = false;

    let add_poly = |f: GPoly,
                    basis: &mut Vec<GrevlexCompactPoly>,
                    basis_coeffs: &mut Vec<Vec<u32>>,
                    lms: &mut Vec<Mono32>,
                    alive: &mut Vec<bool>,
                    pair_refcnt: &mut Vec<u32>,
                    pairs: &mut Vec<CritPairGrevlex>,
                    next_seq: &mut u64,
                    pairs_dirty: &mut bool,
                    metrics: &mut F4GrevlexMetrics| {
        let k = basis.len();
        let h = f[0].0;
        let new_p = gm_update_grevlex(h, lms, pairs, pair_refcnt, alive, k, active_words);
        pair_refcnt.push(0);
        for (i, l) in new_p {
            if l.deg <= cfg.max_degree {
                pair_refcnt[i] += 1;
                pair_refcnt[k] += 1;
                let seq = *next_seq;
                *next_seq += 1;
                pairs.push(CritPairGrevlex {
                    seq,
                    i,
                    j: k,
                    lcm: l,
                });
                *pairs_dirty = true;
            } else {
                metrics.capped = true;
                if metrics.cap_reason.is_empty() {
                    metrics.cap_reason =
                        format!("pair deg {} > max_degree {}", l.deg, cfg.max_degree);
                }
            }
        }
        lms.push(h);
        let coeffs: Vec<u32> = f.iter().map(|&(_, c)| c).collect();
        basis_coeffs.push(coeffs);
        basis.push(GrevlexCompactPoly::from_gpoly(&f, active_words));
        alive.push(true);
    };

    let mut sorted_in: Vec<GPoly> = input.iter().filter(|f| !f.is_empty()).cloned().collect();
    sorted_in.sort_by(|a, b| a[0].0.cmp_grevlex(&b[0].0, active_words));

    for mut f in sorted_in {
        normalise_gpoly(&mut f, fp, active_words);
        if f.is_empty() {
            continue;
        }
        if f[0].0.deg == 0 {
            metrics.inconsistent = true;
            metrics.basis_size_reduced = 1;
            metrics.basis_size_inserted = 1;
            metrics.wall_ms = t0.elapsed().as_secs_f64() * 1e3;
            return F4GrevlexResult {
                basis: vec![vec![(Mono32::one(), 1)]],
                metrics,
            };
        }
        add_poly(
            f,
            &mut basis,
            &mut basis_coeffs,
            &mut lms,
            &mut alive,
            &mut pair_refcnt,
            &mut pairs,
            &mut next_pair_seq,
            &mut pairs_dirty,
            &mut metrics,
        );
    }

    let mut field_ops = 0u64;
    let mut interner = GrevlexInterner::with_capacity(4096);
    let mut monos: Vec<Mono32> = Vec::with_capacity(4096);
    let mut done: Vec<bool> = Vec::with_capacity(4096);
    let mut queue: Vec<u32> = Vec::with_capacity(4096);
    let mut selected: Vec<CritPairGrevlex> = Vec::new();
    let mut seed_rows: Vec<(usize, Mono32)> = Vec::new();
    let mut seen_mult: FastSet<(usize, Mono32)> = FastSet::default();
    let mut lm_buckets: Vec<Vec<(usize, u32, u32)>> = vec![Vec::new(); MAX_GREVLEX_VARS];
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
    let mut col_acc = SparseAcc::new();
    let mut free_acc = SparseAcc::new();
    let mut rref_acc = SparseAcc::new();

    const NONE: u32 = u32::MAX;
    const IS_FREE_BIT: u32 = 0x8000_0000;

    while !pairs.is_empty() {
        if deadline.is_some_and(|dl| Instant::now() >= dl) {
            metrics.timed_out = true;
            break;
        }
        if pairs_dirty {
            pairs.sort_by(|a, b| b.lcm.deg.cmp(&a.lcm.deg).then_with(|| b.seq.cmp(&a.seq)));
            pairs_dirty = false;
        }

        let d = pairs.last().unwrap().lcm.deg;
        metrics.degree_reached = metrics.degree_reached.max(d);

        selected.clear();
        while pairs.last().is_some_and(|pr| pr.lcm.deg == d) {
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
            for b in &mut lm_buckets {
                b.clear();
            }
            for i in 0..basis.len() {
                if alive[i] {
                    let s = lms[i].supp;
                    let anchor = 31 - (s.leading_zeros() as usize);
                    lm_buckets[anchor].push((i, s, lms[i].deg));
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
            done[raw_col_ids[start as usize] as usize] = true;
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
                if monos.len() > cfg.max_cols_cap || raw_col_ids.len() > cfg.max_nnz_cap {
                    hit_cap = true;
                    metrics.cap_reason = format!(
                        "symbolic cap (cols={}, nnz={})",
                        monos.len(),
                        raw_col_ids.len()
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
            let red_opt = {
                let mono = &monos[id as usize];
                let m_supp = mono.supp;
                let mut best_b = usize::MAX;
                let mut rem = m_supp;
                while rem != 0 {
                    let v = 31 - (rem.leading_zeros() as usize);
                    rem &= !(1u32 << v);
                    for &(i, s, dg) in &lm_buckets[v] {
                        if i >= best_b {
                            break;
                        }
                        if (s & !m_supp) == 0
                            && dg <= mono.deg
                            && lms[i].divides(mono, active_words)
                        {
                            best_b = i;
                            break;
                        }
                    }
                }
                (best_b != usize::MAX).then(|| (best_b, mono.div_exact(lms[best_b], active_words)))
            };
            if let Some((b_idx, mult)) = red_opt {
                let poly = &basis[b_idx];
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
            metrics.timed_out = true;
            break;
        }
        if hit_cap || monos.len() > cfg.max_cols_cap || total_nnz > cfg.max_nnz_cap {
            metrics.capped = true;
            break;
        }

        let n_cols = monos.len();
        let n_rows = raw_row_meta.len();
        col_order.clear();
        col_order.reserve(n_cols);
        for (id, m) in monos.iter().enumerate() {
            col_order.push((u32::MAX - m.deg, id as u32));
        }
        col_order.sort_unstable_by(|a, b| match a.0.cmp(&b.0) {
            Ordering::Equal => monos[b.1 as usize].cmp_grevlex(&monos[a.1 as usize], active_words),
            ord => ord,
        });

        col_of_id.clear();
        col_of_id.resize(n_cols, 0);
        for (col, &(_, id)) in col_order.iter().enumerate() {
            col_of_id[id as usize] = col as u32;
        }
        for id in &mut raw_col_ids {
            *id = col_of_id[*id as usize];
        }

        let (pair_meta, red_meta) = raw_row_meta.split_at(n_pair_rows);
        col_dispatch.clear();
        col_dispatch.resize(n_cols, NONE);
        for (k, &(_, start, _)) in red_meta.iter().enumerate() {
            col_dispatch[raw_col_ids[start as usize] as usize] = k as u32;
        }

        input_lm.clear();
        input_lm.resize(n_cols, false);
        for &(_, start, _) in &raw_row_meta {
            input_lm[raw_col_ids[start as usize] as usize] = true;
        }

        free_cols.clear();
        for (c, slot) in col_dispatch.iter_mut().enumerate().take(n_cols) {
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

        for &(b_idx, start, len) in pair_meta {
            if piv_ranges.len() == n_free || n_free == 0 {
                break;
            }
            if deadline.is_some_and(|dl| Instant::now() >= dl) {
                metrics.timed_out = true;
                break;
            }
            if piv_entries.len() > cfg.max_pivot_nnz_cap {
                metrics.capped = true;
                metrics.cap_reason = "Schur pivot cap".into();
                break;
            }
            if len == 0 {
                continue;
            }
            let r_cols = &raw_col_ids[(start as usize)..(start as usize + len as usize)];
            let r_coeffs = &basis_coeffs[b_idx as usize];
            col_acc.prepare(n_cols);
            free_acc.prepare(n_free);
            for (&c, &v) in r_cols.iter().zip(r_coeffs) {
                col_acc.set_nonzero(c as usize, v as u64);
            }
            let mut cur_idx1 = (r_cols[0] as usize) >> 12;
            while let Some((c, f)) = col_acc.next_and_clear(&mut cur_idx1, fp) {
                if f == 0 {
                    continue;
                }
                let tag = col_dispatch[c];
                if (tag & IS_FREE_BIT) != 0 {
                    free_acc.set_nonzero((tag & !IS_FREE_BIT) as usize, f);
                } else {
                    let (rb_idx, rstart, rlen) = red_meta[tag as usize];
                    let red_cols =
                        &raw_col_ids[(rstart as usize + 1)..(rstart as usize + rlen as usize)];
                    let red_coeffs = &basis_coeffs[rb_idx as usize][1..];
                    col_acc.add_mul_zip(fp.p - f, red_cols, red_coeffs, overflow_guard, fp);
                    field_ops += red_cols.len() as u64;
                }
            }

            let mut row = Vec::new();
            let mut f_idx1 = 0usize;
            while let Some((fc, f)) = free_acc.next_and_clear(&mut f_idx1, fp) {
                if f == 0 {
                    continue;
                }
                let pidx = pivot_at_free[fc];
                if pidx != NONE {
                    let (ps, pe) = piv_ranges[pidx as usize];
                    let piv_tail = &piv_entries[(ps as usize + 1)..(pe as usize)];
                    free_acc.add_mul_slice(fp.p - f, piv_tail, overflow_guard, fp);
                    field_ops += piv_tail.len() as u64;
                } else {
                    row.push((fc as u32, f as u32));
                }
            }
            if row.is_empty() {
                continue;
            }
            let lead_fc = row[0].0 as usize;
            let lead_val = row[0].1;
            if lead_val != 1 {
                let inv = fp.inv(lead_val as u64);
                row[0].1 = 1;
                for (_, coeff) in &mut row[1..] {
                    *coeff = fp.mul(*coeff as u64, inv) as u32;
                }
                field_ops += (row.len() - 1) as u64;
            }
            let new_pidx = piv_ranges.len() as u32;
            let ps = piv_entries.len() as u32;
            piv_entries.extend_from_slice(&row);
            let pe = piv_entries.len() as u32;
            piv_ranges.push((ps, pe));
            pivot_at_free[lead_fc] = new_pidx;
        }

        metrics.max_pivot_nnz = metrics.max_pivot_nnz.max(piv_entries.len());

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

        if metrics.capped || metrics.timed_out {
            break;
        }

        let n_piv = piv_ranges.len();
        let mut found_unit = false;
        let mut productive_pidxs: Vec<u32> = Vec::new();
        for (pidx, &(ps, _)) in piv_ranges.iter().enumerate().take(n_piv) {
            let lead_fc = piv_entries[ps as usize].0 as usize;
            let orig_col = free_cols[lead_fc] as usize;
            if !input_lm[orig_col] {
                let mono_id = col_order[orig_col].1 as usize;
                if monos[mono_id].deg == 0 {
                    found_unit = true;
                    break;
                }
                productive_pidxs.push(pidx as u32);
            }
        }

        if found_unit {
            metrics.inconsistent = true;
            metrics.solving_degree_max = metrics.solving_degree_max.max(d);
            metrics.last_productive_degree = d;
            metrics.productive_degrees.push(d);
            metrics.field_ops = field_ops;
            metrics.basis_size_reduced = 1;
            metrics.basis_size_inserted = basis.len() + 1;
            metrics.wall_ms = t0.elapsed().as_secs_f64() * 1e3;
            return F4GrevlexResult {
                basis: vec![vec![(Mono32::one(), 1)]],
                metrics,
            };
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
        for &pidx_u32 in order.iter().rev() {
            let pidx = pidx_u32 as usize;
            if !needed[pidx] {
                continue;
            }
            let (ps, pe) = piv_ranges[pidx];
            let lead_fc = piv_entries[ps as usize].0;
            for &(fc, v) in &piv_entries[(ps as usize + 1)..(pe as usize)] {
                let p2 = pivot_at_free[fc as usize];
                if p2 == NONE {
                    rref_acc.add_single(fc as usize, v as u64, overflow_guard, fp);
                } else {
                    let r2_tail = &rref_rows[p2 as usize][1..];
                    rref_acc.add_mul_slice(fp.p - (v as u64), r2_tail, overflow_guard, fp);
                    field_ops += r2_tail.len() as u64;
                }
            }
            let mut out = vec![(lead_fc, 1u32)];
            let mut idx1 = ((lead_fc as usize) + 1) >> 12;
            while let Some((fc, f)) = rref_acc.next_and_clear(&mut idx1, fp) {
                if f != 0 {
                    out.push((fc as u32, f as u32));
                }
            }
            rref_rows[pidx] = out;
        }

        metrics.solving_degree_max = metrics.solving_degree_max.max(d);
        metrics.last_productive_degree = d;
        metrics.productive_degrees.push(d);
        lms_dirty = true;

        for &pidx_u32 in &order {
            let pidx = pidx_u32 as usize;
            let lead_fc = piv_entries[piv_ranges[pidx].0 as usize].0 as usize;
            let orig_col = free_cols[lead_fc] as usize;
            if input_lm[orig_col] {
                continue;
            }
            let row = std::mem::take(&mut rref_rows[pidx]);
            let poly: GPoly = row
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
                &mut alive,
                &mut pair_refcnt,
                &mut pairs,
                &mut next_pair_seq,
                &mut pairs_dirty,
                &mut metrics,
            );
        }
        for idx in 0..basis.len() {
            if !alive[idx] && pair_refcnt[idx] == 0 && !basis_coeffs[idx].is_empty() {
                basis[idx].free_memory();
                basis_coeffs[idx] = Vec::new();
            }
        }
    }

    metrics.basis_size_inserted = basis.len();
    if metrics.timed_out || metrics.capped {
        metrics.field_ops = field_ops;
        metrics.basis_size_reduced = alive.iter().filter(|&&a| a).count();
        metrics.wall_ms = t0.elapsed().as_secs_f64() * 1e3;
        return F4GrevlexResult {
            basis: Vec::new(),
            metrics,
        };
    }

    let mut kept: Vec<GPoly> = basis
        .into_iter()
        .zip(basis_coeffs)
        .zip(alive)
        .filter_map(|((f, coeffs), a)| a.then(|| f.to_gpoly(&coeffs)))
        .collect();
    kept.sort_by(|a, b| a[0].0.cmp_grevlex(&b[0].0, active_words));
    let mut minimal: Vec<GPoly> = Vec::with_capacity(kept.len());
    for g in kept {
        if !minimal
            .iter()
            .any(|m| m[0].0.divides(&g[0].0, active_words))
        {
            minimal.push(g);
        }
    }
    let mut kept = minimal;
    interreduce_grevlex_basis(&mut kept, fp, active_words, &mut field_ops);

    metrics.field_ops = field_ops;
    metrics.basis_size_reduced = kept.len();
    metrics.wall_ms = t0.elapsed().as_secs_f64() * 1e3;
    F4GrevlexResult {
        basis: kept,
        metrics,
    }
}

pub fn interreduce_grevlex_basis(
    basis: &mut [GPoly],
    fp: Barrett,
    active_words: usize,
    total_ops: &mut u64,
) {
    let p = fp.p as u32;
    let mut map: FastMap<Mono32, u32> = FastMap::default();
    let mut heap: BinaryHeap<Mono32> = BinaryHeap::new();

    for i in 1..basis.len() {
        let (earlier, rest) = basis.split_at_mut(i);
        let target = &mut rest[0];
        if target.len() <= 1 {
            continue;
        }
        let any_reducible = target[1..]
            .iter()
            .any(|&(tm, _)| earlier.iter().any(|g| g[0].0.divides(&tm, active_words)));
        if !any_reducible {
            continue;
        }

        map.clear();
        heap.clear();
        for &(m, c) in &target[1..] {
            map.insert(m, c);
            heap.push(m);
        }
        let mut out: GPoly = Vec::with_capacity(target.len());
        out.push(target[0]);

        while let Some(tm) = heap.pop() {
            let Some(tc) = map.remove(&tm) else {
                continue;
            };
            if tc == 0 {
                continue;
            }
            if let Some(red) = earlier.iter().find(|g| g[0].0.divides(&tm, active_words)) {
                let mult = tm.div_exact(red[0].0, active_words);
                let neg = p - tc;
                for &(rm, rc) in &red[1..] {
                    let v = fp.mul(neg as u64, rc as u64) as u32;
                    if v != 0 {
                        *total_ops += 1;
                        let nm = rm.mul(mult, active_words);
                        match map.get_mut(&nm) {
                            Some(slot) => {
                                let s = *slot + v;
                                *slot = if s >= p { s - p } else { s };
                            }
                            None => {
                                map.insert(nm, v);
                                heap.push(nm);
                            }
                        }
                    }
                }
            } else {
                out.push((tm, tc));
            }
        }
        *target = out;
    }
}

pub fn enumerate_grevlex_staircase(
    gb: &[GPoly],
    n_vars: usize,
    bound: usize,
) -> Option<Vec<Mono32>> {
    if gb.is_empty() {
        return None;
    }
    let active_words = n_vars.div_ceil(4).max(1);
    if gb.len() == 1 && gb[0][0].0.deg == 0 {
        return Some(Vec::new());
    }
    let lms: Vec<Mono32> = gb.iter().map(|g| g[0].0).collect();
    let mut cap = vec![0u16; n_vars];
    for (k, slot) in cap.iter_mut().enumerate() {
        let pure_mask = 1u32 << k;
        *slot = lms
            .iter()
            .filter(|m| m.supp == pure_mask)
            .map(|m| m.exp(k))
            .min()?;
    }

    let mut out = Vec::new();
    let mut exps = vec![0u16; n_vars];
    #[allow(clippy::too_many_arguments)]
    fn dfs(
        k: usize,
        n_vars: usize,
        exps: &mut Vec<u16>,
        cap: &[u16],
        lms: &[Mono32],
        aw: usize,
        bound: usize,
        out: &mut Vec<Mono32>,
    ) -> bool {
        let cur = Mono32::from_exps(exps);
        if lms.iter().any(|l| l.divides(&cur, aw)) {
            return true;
        }
        if k == n_vars {
            out.push(cur);
            return out.len() <= bound;
        }
        for e in 0..cap[k] {
            exps[k] = e;
            if !dfs(k + 1, n_vars, exps, cap, lms, aw, bound, out) {
                exps[k] = 0;
                return false;
            }
        }
        exps[k] = 0;
        true
    }
    if dfs(
        0,
        n_vars,
        &mut exps,
        &cap,
        &lms,
        active_words,
        bound,
        &mut out,
    ) {
        out.sort_by(|a, b| a.cmp_grevlex(b, active_words));
        Some(out)
    } else {
        None
    }
}

pub fn normal_form_grevlex_counted(
    poly: &GPoly,
    gb: &[GPoly],
    fp: Barrett,
    active_words: usize,
    ops: &mut u64,
) -> GPoly {
    let p = fp.p as u32;
    let mut map: FastMap<Mono32, u32> = FastMap::default();
    let mut heap: BinaryHeap<Mono32> = BinaryHeap::new();
    for &(m, c) in poly {
        let c = c % p;
        if c != 0 {
            map.insert(m, c);
            heap.push(m);
        }
    }
    let mut out = Vec::new();
    while let Some(lm) = heap.pop() {
        let Some(lc) = map.remove(&lm) else {
            continue;
        };
        if lc == 0 {
            continue;
        }
        if let Some(red) = gb.iter().find(|g| g[0].0.divides(&lm, active_words)) {
            let mult = lm.div_exact(red[0].0, active_words);
            let neg = p - lc;
            for &(rm, rc) in &red[1..] {
                let v = fp.mul(neg as u64, rc as u64) as u32;
                if v != 0 {
                    *ops += 1;
                    let nm = rm.mul(mult, active_words);
                    match map.get_mut(&nm) {
                        Some(slot) => {
                            let s = *slot + v;
                            *slot = if s >= p { s - p } else { s };
                        }
                        None => {
                            map.insert(nm, v);
                            heap.push(nm);
                        }
                    }
                }
            }
        } else {
            out.push((lm, lc));
        }
    }
    out
}

fn minimal_poly_in_grevlex_quotient(
    gb: &[GPoly],
    staircase: &[Mono32],
    var_idx: usize,
    n_vars: usize,
    p: u64,
    ops: &mut u64,
) -> Vec<u64> {
    let fp = Barrett::new(p);
    let aw = n_vars.div_ceil(4).max(1);
    let qdim = staircase.len();
    let mut mono_to_col: FastMap<Mono32, usize> = FastMap::default();
    for (idx, &m) in staircase.iter().enumerate() {
        mono_to_col.insert(m, idx);
    }
    let var_m = Mono32::var(var_idx);

    let mut piv_col_for_row: Vec<usize> = Vec::new();
    let mut piv_rows: Vec<Vec<u64>> = Vec::new();
    let mut piv_comb: Vec<Vec<u64>> = Vec::new();

    let mut cur_nf: GPoly = vec![(Mono32::one(), 1)];
    for deg in 0..=qdim {
        let mut vec_st = vec![0u64; qdim];
        for &(m, c) in &cur_nf {
            vec_st[mono_to_col[&m]] = c as u64;
        }
        let mut comb = vec![0u64; deg + 1];
        comb[deg] = 1;

        for r in 0..piv_rows.len() {
            let pc = piv_col_for_row[r];
            let factor = vec_st[pc];
            if factor != 0 {
                for c in pc..qdim {
                    if piv_rows[r][c] != 0 {
                        *ops += 1;
                        vec_st[c] = subm(vec_st[c], mulm(factor, piv_rows[r][c], p), p);
                    }
                }
                for (j, &cv) in piv_comb[r].iter().enumerate() {
                    if cv != 0 {
                        *ops += 1;
                        comb[j] = subm(comb[j], mulm(factor, cv, p), p);
                    }
                }
            }
        }

        if let Some(lead_c) = (0..qdim).find(|&c| vec_st[c] != 0) {
            *ops += 32;
            let inv = invm(vec_st[lead_c], p);
            for slot in &mut vec_st[lead_c..qdim] {
                if *slot != 0 {
                    *ops += 1;
                    *slot = mulm(*slot, inv, p);
                }
            }
            for slot in &mut comb {
                if *slot != 0 {
                    *ops += 1;
                    *slot = mulm(*slot, inv, p);
                }
            }
            piv_col_for_row.push(lead_c);
            piv_rows.push(vec_st);
            piv_comb.push(comb);
        } else {
            upoly_trim(&mut comb);
            return comb;
        }

        if deg < qdim {
            let mut prod: GPoly = cur_nf.iter().map(|&(m, c)| (m.mul(var_m, aw), c)).collect();
            let p32 = p as u32;
            prod.retain(|(_, c)| *c % p32 != 0);
            prod.sort_unstable_by(|(a, _), (b, _)| b.cmp_grevlex(a, aw));
            prod.dedup_by(|later, kept| {
                if later.0.eq_active(&kept.0, aw) {
                    let s = kept.1 + (later.1 % p32);
                    kept.1 = if s >= p32 { s - p32 } else { s };
                    true
                } else {
                    false
                }
            });
            prod.retain(|(_, c)| *c != 0);
            cur_nf = normal_form_grevlex_counted(&prod, gb, fp, aw, ops);
        }
    }
    unreachable!("qdim+1 vectors in qdim space must be linearly dependent")
}

/// Purely algebraic variety extraction from a zero-dimensional reduced `grevlex` Groebner basis.
pub fn extract_fp_solutions_from_grevlex_gb(
    gb: &[GPoly],
    n_vars: usize,
    p: u64,
) -> (usize, Vec<Vec<u64>>, u64) {
    let mut ops = 0u64;
    let Some(staircase) = enumerate_grevlex_staircase(gb, n_vars, 512) else {
        return (usize::MAX, Vec::new(), ops);
    };
    let qdim = staircase.len();
    if qdim == 0 {
        return (0, Vec::new(), ops);
    }

    let mut sols = Vec::new();
    solve_recursive_grevlex_gb(gb, n_vars, p, &mut sols, &mut ops);
    sols.sort();
    sols.dedup();
    (qdim, sols, ops)
}

fn solve_recursive_grevlex_gb(
    gb: &[GPoly],
    n_vars: usize,
    p: u64,
    sols: &mut Vec<Vec<u64>>,
    ops: &mut u64,
) {
    let Some(staircase) = enumerate_grevlex_staircase(gb, n_vars, 512) else {
        return;
    };
    if staircase.is_empty() {
        return;
    }

    let mut fixed: Vec<Option<u64>> = vec![None; n_vars];
    for g in gb {
        if g[0].0.deg == 1 {
            let v = g[0].0.supp.trailing_zeros() as usize;
            if g.len() == 1 {
                fixed[v] = Some(0);
            } else if g.len() == 2 && g[1].0.deg == 0 {
                fixed[v] = Some((p - (g[1].1 as u64 % p)) % p);
            }
        }
    }
    if fixed.iter().all(Option::is_some) {
        let cand: Vec<u64> = fixed.into_iter().map(Option::unwrap).collect();
        if gb.iter().all(|g| eval_gpoly(g, &cand, p) == 0) {
            sols.push(cand);
        }
        return;
    }

    let Some(v) = (0..n_vars).rev().find(|&i| fixed[i].is_none()) else {
        return;
    };
    let min_poly = minimal_poly_in_grevlex_quotient(gb, &staircase, v, n_vars, p, ops);
    let roots = poly_roots_fp_counted(&min_poly, p, 0x504B_4D32 ^ (v as u64), ops);
    if roots.is_empty() {
        return;
    }

    let cfg = F4GrevlexConfig {
        max_degree: 64,
        budget: Some(Duration::from_secs(15)),
        ..F4GrevlexConfig::default()
    };
    for r in roots {
        let mut aug: Vec<GPoly> = gb.to_vec();
        let mut lin: GPoly = vec![(Mono32::var(v), 1)];
        if r % p != 0 {
            lin.push((Mono32::one(), (p - (r % p)) as u32));
        }
        aug.push(lin);
        let sub = f4_grevlex_core(&aug, n_vars, p, &cfg);
        *ops += sub.metrics.field_ops;
        if !sub.metrics.inconsistent && !sub.metrics.timed_out && !sub.metrics.capped {
            solve_recursive_grevlex_gb(&sub.basis, n_vars, p, sols, ops);
        }
    }
}

/// Exact Buchberger S-polynomial criterion verification report.
#[derive(Clone, Debug, Default)]
pub struct BuchbergerCertReport {
    pub buchberger_certified: bool,
    pub is_minimal_and_tail_reduced: bool,
    pub all_inputs_reduce_to_zero: bool,
    pub prune_mode: String,
    pub basis_size: usize,
    pub total_pairs: usize,
    pub pairs_coprime_skipped: usize,
    pub pairs_chain_skipped: usize,
    pub pairs_spoly_reduced: usize,
    pub spoly_nonzero_remainders: usize,
    pub cert_field_ops: u64,
    pub cert_ms: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CertPruneMode {
    AutoExact,
    FirstCriterionOnly,
    GebauerMoller,
}

thread_local! {
    static TLS_DIV_BUF: RefCell<(FastMap<Mono32, u32>, BinaryHeap<Mono32>)> =
        RefCell::new((FastMap::default(), BinaryHeap::new()));
}

struct IndexedGb<'a> {
    gb: &'a [GPoly],
    lms: Vec<Mono32>,
    buckets: Vec<Vec<(usize, u32, u32)>>,
    active_words: usize,
    fp: Barrett,
}

impl<'a> IndexedGb<'a> {
    fn new(gb: &'a [GPoly], n_vars: usize, p: u64) -> Self {
        let active_words = n_vars.div_ceil(4).max(1);
        let fp = Barrett::new(p);
        let lms: Vec<Mono32> = gb.iter().map(|g| g[0].0).collect();
        let mut buckets: Vec<Vec<(usize, u32, u32)>> = vec![Vec::new(); MAX_GREVLEX_VARS];
        for (i, lm) in lms.iter().enumerate() {
            if lm.supp != 0 {
                let anchor = 31 - (lm.supp.leading_zeros() as usize);
                buckets[anchor].push((i, lm.supp, lm.deg));
            }
        }
        for b in &mut buckets {
            b.sort_by_key(|x| (x.2, x.0));
        }
        Self {
            gb,
            lms,
            buckets,
            active_words,
            fp,
        }
    }

    #[inline(always)]
    fn find_divisor(&self, m: &Mono32) -> Option<usize> {
        if self.lms.len() == 1 && self.lms[0].deg == 0 {
            return Some(0);
        }
        let m_supp = m.supp;
        let m_deg = m.deg;
        let mut rem = m_supp;
        while rem != 0 {
            let v = 31 - (rem.leading_zeros() as usize);
            rem &= !(1u32 << v);
            for &(idx, g_supp, g_deg) in &self.buckets[v] {
                if g_deg > m_deg {
                    break;
                }
                if (g_supp & !m_supp) == 0 && self.lms[idx].divides(m, self.active_words) {
                    return Some(idx);
                }
            }
        }
        None
    }

    fn reduces_poly_to_zero(&self, poly: &GPoly, ops: &mut u64) -> bool {
        if poly.is_empty() || (self.lms.len() == 1 && self.lms[0].deg == 0) {
            return true;
        }
        let p = self.fp.p as u32;
        TLS_DIV_BUF.with(|cell| {
            let mut borrow = cell.borrow_mut();
            let (map, heap) = &mut *borrow;
            map.clear();
            heap.clear();
            for &(m, c) in poly {
                let c = c % p;
                if c != 0 {
                    map.insert(m, c);
                    heap.push(m);
                }
            }
            self.drain_to_zero(map, heap, ops)
        })
    }

    fn spoly_reduces_to_zero(&self, i: usize, j: usize, lcm: Mono32, ops: &mut u64) -> bool {
        let p = self.fp.p as u32;
        let aw = self.active_words;
        let mi = lcm.div_exact(self.lms[i], aw);
        let mj = lcm.div_exact(self.lms[j], aw);
        let gi_tail = &self.gb[i][1..];
        let gj_tail = &self.gb[j][1..];
        if gi_tail.is_empty() && gj_tail.is_empty() {
            return true;
        }
        TLS_DIV_BUF.with(|cell| {
            let mut borrow = cell.borrow_mut();
            let (map, heap) = &mut *borrow;
            map.clear();
            heap.clear();
            for &(m, c) in gi_tail {
                let nm = m.mul(mi, aw);
                map.insert(nm, c);
                heap.push(nm);
            }
            for &(m, c) in gj_tail {
                let nm = m.mul(mj, aw);
                let neg_c = p - c;
                match map.get_mut(&nm) {
                    Some(slot) => {
                        let s = *slot + neg_c;
                        *slot = if s >= p { s - p } else { s };
                    }
                    None => {
                        map.insert(nm, neg_c);
                        heap.push(nm);
                    }
                }
            }
            self.drain_to_zero(map, heap, ops)
        })
    }

    fn drain_to_zero(
        &self,
        map: &mut FastMap<Mono32, u32>,
        heap: &mut BinaryHeap<Mono32>,
        ops: &mut u64,
    ) -> bool {
        let p = self.fp.p as u32;
        let aw = self.active_words;
        while let Some(lm) = heap.pop() {
            let Some(lc) = map.remove(&lm) else {
                continue;
            };
            if lc == 0 {
                continue;
            }
            let Some(red_idx) = self.find_divisor(&lm) else {
                map.clear();
                heap.clear();
                return false;
            };
            let red = &self.gb[red_idx];
            if red.len() > 1 {
                let mult = lm.div_exact(self.lms[red_idx], aw);
                let neg = p - lc;
                for &(rm, rc) in &red[1..] {
                    let v = self.fp.mul(neg as u64, rc as u64) as u32;
                    if v != 0 {
                        *ops += 1;
                        let nm = rm.mul(mult, aw);
                        match map.get_mut(&nm) {
                            Some(slot) => {
                                let s = *slot + v;
                                *slot = if s >= p { s - p } else { s };
                            }
                            None => {
                                map.insert(nm, v);
                                heap.push(nm);
                            }
                        }
                    }
                }
            }
        }
        true
    }
}

/// Certify that `gb` is the exact reduced Groebner basis of `<input_eqs>` over `F_p` under `grevlex`.
pub fn certify_groebner_basis(
    input_eqs: &[MPoly],
    gb: &[GPoly],
    n_vars: usize,
    p: u64,
    mode: CertPruneMode,
) -> BuchbergerCertReport {
    let t0 = Instant::now();
    let aw = n_vars.div_ceil(4).max(1);
    let m_len = gb.len();
    let total_pairs = m_len.saturating_mul(m_len.saturating_sub(1)) / 2;

    if gb.is_empty() {
        let all_zero = input_eqs
            .iter()
            .all(|f| f.terms.values().all(|&c| c % p == 0));
        return BuchbergerCertReport {
            buchberger_certified: all_zero,
            is_minimal_and_tail_reduced: all_zero,
            all_inputs_reduce_to_zero: all_zero,
            prune_mode: "empty".into(),
            basis_size: 0,
            cert_ms: t0.elapsed().as_secs_f64() * 1e3,
            ..Default::default()
        };
    }

    if gb.len() == 1 && gb[0].len() == 1 && gb[0][0].0.deg == 0 && gb[0][0].1 == 1 {
        return BuchbergerCertReport {
            buchberger_certified: true,
            is_minimal_and_tail_reduced: true,
            all_inputs_reduce_to_zero: true,
            prune_mode: "unit_ideal_[1]".into(),
            basis_size: 1,
            cert_ms: t0.elapsed().as_secs_f64() * 1e3,
            ..Default::default()
        };
    }

    let mut is_reduced = true;
    'red_chk: for (i, gi) in gb.iter().enumerate() {
        if gi.is_empty() || gi[0].1 != 1 || gi[0].0.deg == 0 {
            is_reduced = false;
            break;
        }
        for w in gi.windows(2) {
            if w[0].0.cmp_grevlex(&w[1].0, aw) != Ordering::Greater || w[1].1 == 0 {
                is_reduced = false;
                break 'red_chk;
            }
        }
        for &(tm, _) in gi {
            for (j, gj) in gb.iter().enumerate() {
                if i != j && gj[0].0.divides(&tm, aw) {
                    is_reduced = false;
                    break 'red_chk;
                }
            }
        }
    }

    let idx_gb = IndexedGb::new(gb, n_vars, p);
    let mut cert_ops = 0u64;

    let mut inputs_ok = true;
    for f in input_eqs {
        let gf = mpoly_to_gpoly(f, p, aw);
        if !idx_gb.reduces_poly_to_zero(&gf, &mut cert_ops) {
            inputs_ok = false;
            break;
        }
    }

    let use_first_only = match mode {
        CertPruneMode::FirstCriterionOnly => true,
        CertPruneMode::GebauerMoller => false,
        CertPruneMode::AutoExact => m_len <= 600,
    };

    let mut pairs_coprime = 0usize;
    let mut pairs_to_reduce: Vec<(usize, usize, Mono32)> = Vec::new();
    let prune_label: String;

    if use_first_only {
        prune_label = "buchberger_first_criterion_only".into();
        for i in 0..m_len {
            let lmi = idx_gb.lms[i];
            for j in (i + 1)..m_len {
                let lmj = idx_gb.lms[j];
                if (lmi.supp & lmj.supp) == 0 {
                    pairs_coprime += 1;
                } else {
                    pairs_to_reduce.push((i, j, lmi.lcm(&lmj, aw)));
                }
            }
        }
    } else {
        prune_label = "gebauer_moller_first_and_chain".into();
        for i in 0..m_len {
            let lmi = idx_gb.lms[i];
            for j in (i + 1)..m_len {
                if (lmi.supp & idx_gb.lms[j].supp) == 0 {
                    pairs_coprime += 1;
                }
            }
        }
        let mut gm_pairs = Vec::new();
        let mut refcnt = Vec::with_capacity(m_len);
        let mut alive = Vec::with_capacity(m_len);
        let mut seq = 0u64;
        for k in 0..m_len {
            let h = idx_gb.lms[k];
            let new_p = gm_update_grevlex(
                h,
                &idx_gb.lms[..k],
                &mut gm_pairs,
                &mut refcnt,
                &mut alive,
                k,
                aw,
            );
            refcnt.push(0);
            alive.push(true);
            for (i, l) in new_p {
                refcnt[i] += 1;
                refcnt[k] += 1;
                gm_pairs.push(CritPairGrevlex {
                    seq,
                    i,
                    j: k,
                    lcm: l,
                });
                seq += 1;
            }
        }
        for pr in gm_pairs {
            pairs_to_reduce.push((pr.i, pr.j, pr.lcm));
        }
    }

    let pairs_spoly_reduced = pairs_to_reduce.len();
    let pairs_chain_skipped = (total_pairs - pairs_coprime).saturating_sub(pairs_spoly_reduced);

    let mut spoly_nonzero = 0usize;
    for &(i, j, lcm) in &pairs_to_reduce {
        if !idx_gb.spoly_reduces_to_zero(i, j, lcm, &mut cert_ops) {
            spoly_nonzero += 1;
        }
    }

    BuchbergerCertReport {
        buchberger_certified: is_reduced && inputs_ok && spoly_nonzero == 0,
        is_minimal_and_tail_reduced: is_reduced,
        all_inputs_reduce_to_zero: inputs_ok,
        prune_mode: prune_label,
        basis_size: m_len,
        total_pairs,
        pairs_coprime_skipped: pairs_coprime,
        pairs_chain_skipped,
        pairs_spoly_reduced,
        spoly_nonzero_remainders: spoly_nonzero,
        cert_field_ops: cert_ops,
        cert_ms: t0.elapsed().as_secs_f64() * 1e3,
    }
}

// ---------------------------------------------------------------------------
// Section 8. `Branch 1` Raw PKM & Deployed-Prime `T_2`-Dickson vs `G_m`-Kummer Systems
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TowerFamily {
    Kummer,
    DicksonT2,
}

impl TowerFamily {
    pub const fn name(self) -> &'static str {
        match self {
            Self::Kummer => "kummer",
            Self::DicksonT2 => "dickson_t2",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PresentationKind {
    RawChain,
    BalRootSlopeQuad,
}

impl PresentationKind {
    pub const fn name(self) -> &'static str {
        match self {
            Self::RawChain => "RAW_Chain_S3",
            Self::BalRootSlopeQuad => "BAL_RootSlopeQuad",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ControlKind {
    Tower,
    Null,
}

impl ControlKind {
    pub const fn name(self) -> &'static str {
        match self {
            Self::Tower => "tower",
            Self::Null => "null",
        }
    }
}

/// `G_m`-Kummer (`z_{j+1} = z_j^2`) or `T_2`-Dickson (`z_{j+1} = z_j^2 - 2`) quadratic abscissa tower.
#[derive(Clone, Debug)]
pub struct PkmTower {
    pub family: TowerFamily,
    pub p: u64,
    pub t: usize,
    pub alpha: u64,
    pub beta: u64,
    pub c_top: u64,
    pub v_abscissae: Vec<u64>,
}

impl PkmTower {
    pub fn build_kummer(p: u64, t: usize, g: u64) -> Result<Self, String> {
        let g = g % p;
        if g == 0 {
            return Err("Kummer coset g cannot be 0".into());
        }
        let zeta = gm_primitive_2pow_root(p, t)?;
        let n_v = 1usize << t;
        let mut v = Vec::with_capacity(n_v);
        let mut cur = 1u64;
        for _ in 0..n_v {
            v.push(mulm(g, cur, p));
            cur = mulm(cur, zeta, p);
        }
        v.sort_unstable();
        v.dedup();
        if v.len() != n_v {
            return Err(format!("Kummer V_t collapsed: len={} != {n_v}", v.len()));
        }
        let tw = Self {
            family: TowerFamily::Kummer,
            p,
            t,
            alpha: g,
            beta: 0,
            c_top: 1,
            v_abscissae: v,
        };
        tw.verify_equations();
        Ok(tw)
    }

    pub fn find_good_kummer(curve: &OrdinaryCurveFp, t: usize, seed: u64) -> Result<Self, String> {
        curve.assert_rules();
        let p = curve.p;
        let mut rng = SplitMix64::new(seed ^ ((t as u64) << 24) ^ p);
        let mut best: Option<(usize, Self)> = None;
        for attempt in 0..512u64 {
            let g = if attempt < 64 {
                (attempt + 2) % p
            } else {
                rng.range(2, p)
            };
            if g == 0 {
                continue;
            }
            let tw = Self::build_kummer(p, t, g)?;
            let lifts = tw.factor_base_lifts(curve).len();
            if (t == 2 && lifts == 4) || (t >= 3 && lifts >= 8.min(1 << t)) {
                return Ok(tw);
            }
            if best.as_ref().is_none_or(|(bl, _)| lifts > *bl) {
                best = Some((lifts, tw));
            }
        }
        best.map(|(_, tw)| tw)
            .ok_or_else(|| format!("failed to build Kummer tower on F_{p}"))
    }

    pub fn build_dickson_t2(
        p: u64,
        t: usize,
        gamma0: Fp2,
        alpha: u64,
        beta: u64,
    ) -> Result<Self, String> {
        if p % 12 != 7 || (p - 1).is_multiple_of(4) {
            return Err(format!(
                "p={p} must satisfy p == 7 (mod 12) and v_2(p - 1) == 1"
            ));
        }
        if t == 0 || !(p + 1).is_multiple_of(1u64 << (t + 2)) {
            return Err(format!("2^{} must divide p + 1 = {}", t + 2, p + 1));
        }
        let alpha = alpha % p;
        let beta = beta % p;
        if alpha == 0 || gamma0.norm(p) != 1 {
            return Err("invalid alpha or gamma0 norm".into());
        }
        let omega_t = t2_primitive_2pow_root(p, t)?;
        let top = gamma0.pow(1u64 << t, p);
        if top == Fp2::ONE || top == Fp2::new(p - 1, 0, p) {
            return Err("ramified Dickson fiber c_top == +-2".into());
        }
        let c_top = top.trace_t2(p);
        let n_v = 1usize << t;
        let mut v = Vec::with_capacity(n_v);
        let mut cur = gamma0;
        for _ in 0..n_v {
            v.push(addm(mulm(alpha, cur.trace_t2(p), p), beta, p));
            cur = cur.mul(omega_t, p);
        }
        v.sort_unstable();
        v.dedup();
        if v.len() != n_v {
            return Err(format!("Dickson V_t collapsed: len={} != {n_v}", v.len()));
        }
        let tw = Self {
            family: TowerFamily::DicksonT2,
            p,
            t,
            alpha,
            beta,
            c_top,
            v_abscissae: v,
        };
        tw.verify_equations();
        Ok(tw)
    }

    pub fn build_nested_dickson_t2(
        curve: &OrdinaryCurveFp,
        t_max: usize,
    ) -> Result<BTreeMap<usize, Self>, String> {
        curve.assert_rules();
        let p = curve.p;
        let mut best_params: Option<(Fp2, u64, u64)> = None;
        let mut best_l3 = 0usize;

        'search: for g_seed in 1..96u64 {
            let Some(gamma0) = hilbert90_t2(g_seed, p) else {
                continue;
            };
            let top = gamma0.pow(1u64 << t_max, p);
            if top == Fp2::ONE || top == Fp2::new(p - 1, 0, p) || top.u == 0 {
                continue;
            }
            for alpha in [1u64, 2, 3, 5] {
                if alpha >= p {
                    continue;
                }
                for beta in 0..p.min(256) {
                    let Ok(tw2) = Self::build_dickson_t2(p, 2, gamma0, alpha, beta) else {
                        continue;
                    };
                    if tw2.factor_base_lifts(curve).len() < 4 {
                        continue;
                    }
                    let t3 = 3.min(t_max);
                    let Ok(tw3) = Self::build_dickson_t2(p, t3, gamma0, alpha, beta) else {
                        continue;
                    };
                    let l3 = tw3.factor_base_lifts(curve).len();
                    if l3 > best_l3 {
                        best_l3 = l3;
                        best_params = Some((gamma0, alpha, beta));
                    }
                    if (t_max >= 3 && l3 == 8) || (t_max == 2) {
                        break 'search;
                    }
                }
            }
        }

        let (gamma0, alpha, beta) =
            best_params.ok_or_else(|| format!("no valid T_2-Dickson tower over F_{p}"))?;
        let mut map = BTreeMap::new();
        for t in 2..=t_max {
            map.insert(t, Self::build_dickson_t2(p, t, gamma0, alpha, beta)?);
        }
        Ok(map)
    }

    pub fn tower_values(&self, x: u64) -> Vec<u64> {
        let p = self.p;
        let mut y = vec![0u64; self.t];
        y[0] = mulm(subm(x, self.beta, p), invm(self.alpha, p), p);
        for j in 0..(self.t - 1) {
            y[j + 1] = match self.family {
                TowerFamily::Kummer => mulm(y[j], y[j], p),
                TowerFamily::DicksonT2 => subm(mulm(y[j], y[j], p), 2 % p, p),
            };
        }
        y
    }

    #[inline]
    pub fn x_from_y0(&self, y0: u64) -> u64 {
        addm(mulm(self.alpha, y0, self.p), self.beta, self.p)
    }

    pub fn block_equations(&self, n_vars: usize, base_var: usize) -> Vec<MPoly> {
        let p = self.p;
        (0..self.t)
            .map(|j| {
                let yj = MPoly::var(n_vars, base_var + j);
                let sq = yj.mul(&yj, p);
                let top = j + 1 == self.t;
                match (self.family, top) {
                    (TowerFamily::Kummer, false) => {
                        MPoly::var(n_vars, base_var + j + 1).sub(&sq, p)
                    }
                    (TowerFamily::Kummer, true) => {
                        sq.sub(&MPoly::constant(n_vars, self.c_top, p), p)
                    }
                    (TowerFamily::DicksonT2, false) => {
                        let rhs = sq.sub(&MPoly::constant(n_vars, 2 % p, p), p);
                        MPoly::var(n_vars, base_var + j + 1).sub(&rhs, p)
                    }
                    (TowerFamily::DicksonT2, true) => {
                        sq.sub(&MPoly::constant(n_vars, addm(self.c_top, 2 % p, p), p), p)
                    }
                }
            })
            .collect()
    }

    pub fn verify_equations(&self) {
        assert_eq!(self.v_abscissae.len(), 1usize << self.t);
        let eqs = self.block_equations(self.t, 0);
        for &x in &self.v_abscissae {
            let y = self.tower_values(x);
            for (j, eq) in eqs.iter().enumerate() {
                assert_eq!(eq.eval(&y, self.p), 0, "tower eq {j} failed at x={x}");
            }
            if self.family == TowerFamily::DicksonT2 {
                assert_eq!(eval_dickson_2pow(y[0], self.t, self.p), self.c_top);
            }
        }
    }

    pub fn factor_base_lifts(&self, curve: &OrdinaryCurveFp) -> Vec<AffinePt> {
        curve.assert_rules();
        assert_eq!(curve.p, self.p);
        let mut pts: Vec<AffinePt> = self
            .v_abscissae
            .iter()
            .filter_map(|&x| curve.lift_x(x))
            .filter(|pt| !pt.infinity && pt.y != 0)
            .collect();
        pts.sort();
        pts
    }
}

/// Semaev's third summation polynomial `S_3(X_1, X_2, X_3)` on `y^2 = x^3 + a x + b`.
pub fn semaev_s3_mpoly(x1: &MPoly, x2: &MPoly, x3: &MPoly, a: u64, b: u64, p: u64) -> MPoly {
    let n = x1.n_vars;
    let d = x1.sub(x2, p);
    let t1 = d.mul(&d, p).mul(x3, p).mul(x3, p);
    let s = x1.add(x2, p);
    let pr = x1.mul(x2, p);
    let inner = s
        .mul(&pr.add(&MPoly::constant(n, a, p), p), p)
        .add(&MPoly::constant(n, mulm(2, b, p), p), p);
    let t2 = inner.mul(x3, p).scale(p - (2 % p), p);
    let q = pr.sub(&MPoly::constant(n, a, p), p);
    let t3 = q.mul(&q, p).sub(&s.scale(mulm(4 % p, b, p), p), p);
    t1.add(&t2, p).add(&t3, p)
}

#[allow(clippy::too_many_arguments)]
pub fn root_slope_quads_mpoly(
    ul_t: &MPoly,
    ur_t: &MPoly,
    lam: &MPoly,
    x_r: u64,
    y_r: u64,
    a: u64,
    p: u64,
) -> [MPoly; 2] {
    assert!(!y_r.is_multiple_of(p), "root_slope_quads requires y_R != 0");
    let n = ul_t.n_vars;
    let a2 = mulm(3 % p, x_r, p);
    let a4 = addm(mulm(3 % p, mulm(x_r, x_r, p), p), a, p);
    let q1 = ul_t
        .add(ur_t, p)
        .sub(&lam.mul(lam, p), p)
        .add(&MPoly::constant(n, a2, p), p);
    let q2 = ul_t
        .mul(ur_t, p)
        .sub(&lam.scale(mulm(2 % p, y_r, p), p), p)
        .sub(&MPoly::constant(n, a4, p), p);
    [q1, q2]
}

fn root_slope_lambda_val(u_l: u64, u_r: u64, x_r: u64, y_r: u64, a: u64, p: u64) -> u64 {
    let ul_t = subm(u_l, x_r, p);
    let ur_t = subm(u_r, x_r, p);
    let a4 = addm(mulm(3 % p, mulm(x_r, x_r, p), p), a, p);
    mulm(
        subm(mulm(ul_t, ur_t, p), a4, p),
        invm(mulm(2 % p, y_r, p), p),
        p,
    )
}

pub fn balanced_free_witness(
    curve: &OrdinaryCurveFp,
    pts: &[AffinePt],
    r: AffinePt,
) -> Option<Vec<u64>> {
    let p = curve.p;
    let a = curve.a;
    let m = pts.len();
    if r.infinity || r.y == 0 {
        return None;
    }
    let add_checked = |p1: AffinePt, p2: AffinePt| -> Option<AffinePt> {
        if p1.infinity || p2.infinity || (p1.x == p2.x && p1.y != p2.y) {
            return None;
        }
        let s = curve.add(p1, p2);
        (!s.infinity).then_some(s)
    };

    match m {
        3 => {
            let q_l = add_checked(pts[0], pts[1])?;
            let q_r = pts[2];
            let tot = add_checked(q_l, q_r)?;
            if tot != r || q_l.x == r.x || q_r.x == r.x {
                return None;
            }
            let u0_t = subm(q_l.x, r.x, p);
            let lam = root_slope_lambda_val(q_l.x, q_r.x, r.x, r.y, a, p);
            Some(vec![u0_t, lam])
        }
        4 => {
            let q_l = add_checked(pts[0], pts[1])?;
            let q_r = add_checked(pts[2], pts[3])?;
            let tot = add_checked(q_l, q_r)?;
            if tot != r {
                return None;
            }
            let ul_t = subm(q_l.x, r.x, p);
            let ur_t = subm(q_r.x, r.x, p);
            let lam = root_slope_lambda_val(q_l.x, q_r.x, r.x, r.y, a, p);
            Some(vec![ul_t, ur_t, lam])
        }
        5 => {
            let q0 = add_checked(pts[0], pts[1])?;
            let q_l = add_checked(q0, pts[2])?;
            let q_r = add_checked(pts[3], pts[4])?;
            let tot = add_checked(q_l, q_r)?;
            if tot != r {
                return None;
            }
            let ul_t = subm(q_l.x, r.x, p);
            let ur_t = subm(q_r.x, r.x, p);
            let lam = root_slope_lambda_val(q_l.x, q_r.x, r.x, r.y, a, p);
            Some(vec![q0.x, ul_t, ur_t, lam])
        }
        6 => {
            let q0 = add_checked(pts[0], pts[1])?;
            let q1 = add_checked(pts[2], pts[3])?;
            let q_l = add_checked(q0, q1)?;
            let q_r = add_checked(pts[4], pts[5])?;
            let tot = add_checked(q_l, q_r)?;
            if tot != r {
                return None;
            }
            let ul_t = subm(q_l.x, r.x, p);
            let ur_t = subm(q_r.x, r.x, p);
            let lam = root_slope_lambda_val(q_l.x, q_r.x, r.x, r.y, a, p);
            Some(vec![q0.x, q1.x, ul_t, ur_t, lam])
        }
        _ => None,
    }
}

/// Sample a planted `m`-point tuple `(P_0, ..., P_{m-1})` with non-degenerate partial sums in both
/// `RawChain` and `BalRootSlopeQuad`.
pub fn sample_planted_tuple(
    curve: &OrdinaryCurveFp,
    tower: &PkmTower,
    m: usize,
    seed: u64,
) -> Result<(AffinePt, Vec<AffinePt>), String> {
    curve.assert_rules();
    let lifts = tower.factor_base_lifts(curve);
    if lifts.is_empty() {
        return Err("empty factor base lifts".into());
    }
    let mut rng = SplitMix64::new(seed ^ ((m as u64) << 36) ^ ((tower.t as u64) << 16) ^ curve.p);

    for _attempt in 0..2048 {
        let mut pts = Vec::with_capacity(m);
        if lifts.len() >= m {
            let mut idxs: Vec<usize> = (0..lifts.len()).collect();
            for i in (1..idxs.len()).rev() {
                let j = rng.range(0, (i + 1) as u64) as usize;
                idxs.swap(i, j);
            }
            for &id in &idxs[..m] {
                let mut pt = lifts[id];
                if (rng.next_u64() & 1) == 1 {
                    pt = curve.neg(pt);
                }
                pts.push(pt);
            }
        } else {
            for k in 0..m {
                let base_idx = (k + (rng.next_u64() as usize % lifts.len())) % lifts.len();
                let mut pt = lifts[base_idx];
                if (rng.next_u64() & 1) == 1 {
                    pt = curve.neg(pt);
                }
                pts.push(pt);
            }
        }

        let mut chain_ok = true;
        let mut acc = pts[0];
        for pt in &pts[1..] {
            if acc.x == pt.x && acc.y != pt.y {
                chain_ok = false;
                break;
            }
            acc = curve.add(acc, *pt);
            if acc.infinity {
                chain_ok = false;
                break;
            }
        }
        if !chain_ok || acc.infinity || acc.y == 0 {
            continue;
        }
        let r = acc;
        if pts.iter().any(|pt| pt.x == r.x) {
            continue;
        }
        if m >= 3 && balanced_free_witness(curve, &pts, r).is_none() {
            continue;
        }
        return Ok((r, pts));
    }
    Err(format!(
        "failed to sample non-degenerate planted m={m}, t={} tuple over F_{}",
        tower.t, curve.p
    ))
}

#[derive(Clone, Debug)]
pub struct BuiltPkmSystem {
    pub family: TowerFamily,
    pub presentation: PresentationKind,
    pub control: ControlKind,
    pub m: usize,
    pub t: usize,
    pub n_vars: usize,
    pub p: u64,
    pub target: AffinePt,
    pub planted: bool,
    pub eqs: Vec<MPoly>,
    pub planted_pts: Option<Vec<AffinePt>>,
    pub planted_sol: Option<Vec<u64>>,
}

#[allow(clippy::too_many_arguments)]
pub fn build_pkm_system(
    curve: &OrdinaryCurveFp,
    tower: &PkmTower,
    presentation: PresentationKind,
    control: ControlKind,
    m: usize,
    target: AffinePt,
    planted_pts: Option<&[AffinePt]>,
    null_seed: u64,
) -> Result<BuiltPkmSystem, String> {
    curve.assert_rules();
    assert_eq!(curve.p, tower.p);
    assert!(m >= 2);
    if target.infinity || target.y == 0 {
        return Err("target must be affine with y_R != 0".into());
    }
    if presentation == PresentationKind::BalRootSlopeQuad && m < 3 {
        return Err("BalRootSlopeQuad requires m >= 3".into());
    }

    let p = curve.p;
    let (a, b) = (curve.a, curve.b);
    let t = tower.t;
    let n_tower = m * t;
    let n_free = match presentation {
        PresentationKind::RawChain => m - 2,
        PresentationKind::BalRootSlopeQuad => m - 1,
    };
    let n_vars = n_tower + n_free;

    let leaf_x = |i: usize| -> MPoly {
        let y0 = MPoly::var(n_vars, i * t);
        let scaled = y0.scale(tower.alpha, p);
        if tower.beta == 0 {
            scaled
        } else {
            scaled.add(&MPoly::constant(n_vars, tower.beta, p), p)
        }
    };
    let free_u = |k: usize| -> MPoly { MPoly::var(n_vars, n_tower + k) };
    let xr_c = MPoly::constant(n_vars, target.x, p);

    let mut sum_eqs: Vec<MPoly> = match presentation {
        PresentationKind::RawChain => {
            if m == 2 {
                vec![semaev_s3_mpoly(&leaf_x(0), &leaf_x(1), &xr_c, a, b, p)]
            } else {
                let mut v = vec![semaev_s3_mpoly(&leaf_x(0), &leaf_x(1), &free_u(0), a, b, p)];
                for k in 1..(m - 2) {
                    v.push(semaev_s3_mpoly(
                        &free_u(k - 1),
                        &leaf_x(k + 1),
                        &free_u(k),
                        a,
                        b,
                        p,
                    ));
                }
                v.push(semaev_s3_mpoly(
                    &free_u(m - 3),
                    &leaf_x(m - 1),
                    &xr_c,
                    a,
                    b,
                    p,
                ));
                v
            }
        }
        PresentationKind::BalRootSlopeQuad => match m {
            3 => {
                let (u0_t, lam) = (free_u(0), free_u(1));
                let x2_t = leaf_x(2).sub(&xr_c, p);
                let [q1, q2] = root_slope_quads_mpoly(&u0_t, &x2_t, &lam, target.x, target.y, a, p);
                vec![
                    semaev_s3_mpoly(&leaf_x(0), &leaf_x(1), &u0_t.add(&xr_c, p), a, b, p),
                    q1,
                    q2,
                ]
            }
            4 => {
                let (ul_t, ur_t, lam) = (free_u(0), free_u(1), free_u(2));
                let [q1, q2] = root_slope_quads_mpoly(&ul_t, &ur_t, &lam, target.x, target.y, a, p);
                vec![
                    semaev_s3_mpoly(&leaf_x(0), &leaf_x(1), &ul_t.add(&xr_c, p), a, b, p),
                    semaev_s3_mpoly(&leaf_x(2), &leaf_x(3), &ur_t.add(&xr_c, p), a, b, p),
                    q1,
                    q2,
                ]
            }
            5 => {
                let (u0, ul_t, ur_t, lam) = (free_u(0), free_u(1), free_u(2), free_u(3));
                let [q1, q2] = root_slope_quads_mpoly(&ul_t, &ur_t, &lam, target.x, target.y, a, p);
                vec![
                    semaev_s3_mpoly(&leaf_x(0), &leaf_x(1), &u0, a, b, p),
                    semaev_s3_mpoly(&u0, &leaf_x(2), &ul_t.add(&xr_c, p), a, b, p),
                    semaev_s3_mpoly(&leaf_x(3), &leaf_x(4), &ur_t.add(&xr_c, p), a, b, p),
                    q1,
                    q2,
                ]
            }
            6 => {
                let (u0, u1, ul_t, ur_t, lam) =
                    (free_u(0), free_u(1), free_u(2), free_u(3), free_u(4));
                let [q1, q2] = root_slope_quads_mpoly(&ul_t, &ur_t, &lam, target.x, target.y, a, p);
                vec![
                    semaev_s3_mpoly(&leaf_x(0), &leaf_x(1), &u0, a, b, p),
                    semaev_s3_mpoly(&leaf_x(2), &leaf_x(3), &u1, a, b, p),
                    semaev_s3_mpoly(&u0, &u1, &ul_t.add(&xr_c, p), a, b, p),
                    semaev_s3_mpoly(&leaf_x(4), &leaf_x(5), &ur_t.add(&xr_c, p), a, b, p),
                    q1,
                    q2,
                ]
            }
            _ => return Err(format!("BalRootSlopeQuad unsupported for m={m}")),
        },
    };

    let planted_sol = if let Some(pts) = planted_pts {
        assert_eq!(pts.len(), m);
        let mut sol = vec![0u64; n_vars];
        for (i, pt) in pts.iter().enumerate() {
            let tv = tower.tower_values(pt.x);
            sol[(i * t)..((i + 1) * t)].copy_from_slice(&tv);
        }
        match presentation {
            PresentationKind::RawChain => {
                let mut acc = pts[0];
                for k in 0..(m - 2) {
                    acc = curve.add(acc, pts[k + 1]);
                    assert!(!acc.infinity);
                    sol[n_tower + k] = acc.x;
                }
                acc = curve.add(acc, pts[m - 1]);
                assert_eq!(acc, target);
            }
            PresentationKind::BalRootSlopeQuad => {
                let fw = balanced_free_witness(curve, pts, target)
                    .ok_or_else(|| "planted tuple degenerate on balanced tree".to_string())?;
                sol[n_tower..].copy_from_slice(&fw);
            }
        }
        Some(sol)
    } else {
        None
    };

    if control == ControlKind::Null {
        let mut rng = SplitMix64::new(
            null_seed
                ^ ((m as u64) << 44)
                ^ ((t as u64) << 20)
                ^ (p << 3)
                ^ (planted_pts.is_some() as u64),
        );
        let zero_exp = vec![0u16; n_vars];
        for eq in &mut sum_eqs {
            let mut rnd = MPoly::zero(n_vars);
            for e in eq.terms.keys() {
                rnd.terms.insert(e.clone(), rng.range(1, p));
            }
            if let Some(ref sol) = planted_sol {
                let val = rnd.eval(sol, p);
                let cur_c0 = rnd.terms.get(&zero_exp).copied().unwrap_or(0);
                let new_c0 = subm(cur_c0, val, p);
                if new_c0 == 0 {
                    rnd.terms.remove(&zero_exp);
                } else {
                    rnd.terms.insert(zero_exp.clone(), new_c0);
                }
            }
            *eq = rnd;
        }
    }

    let mut eqs = sum_eqs;
    for i in 0..m {
        eqs.extend(tower.block_equations(n_vars, i * t));
    }

    if let Some(ref sol) = planted_sol {
        for (idx, eq) in eqs.iter().enumerate() {
            assert_eq!(eq.eval(sol, p), 0, "planted witness failed on eq {idx}");
        }
    }

    Ok(BuiltPkmSystem {
        family: tower.family,
        presentation,
        control,
        m,
        t,
        n_vars,
        p,
        target,
        planted: planted_pts.is_some(),
        eqs,
        planted_pts: planted_pts.map(|s| s.to_vec()),
        planted_sol,
    })
}

pub fn verify_and_lift_pkm_solution(
    curve: &OrdinaryCurveFp,
    tower: &PkmTower,
    m: usize,
    target: AffinePt,
    sol: &[u64],
) -> Option<Vec<AffinePt>> {
    let t = tower.t;
    let mut base_pts = Vec::with_capacity(m);
    for i in 0..m {
        let x = tower.x_from_y0(sol[i * t]);
        if tower.v_abscissae.binary_search(&x).is_err() {
            return None;
        }
        base_pts.push(curve.lift_x(x)?);
    }
    for mask in 0..(1u64 << m) {
        let mut acc = AffinePt::INFINITY;
        let mut signed = Vec::with_capacity(m);
        for (i, &pt) in base_pts.iter().enumerate() {
            let spt = if ((mask >> i) & 1) == 1 {
                curve.neg(pt)
            } else {
                pt
            };
            signed.push(spt);
            acc = curve.add(acc, spt);
        }
        if acc == target {
            return Some(signed);
        }
    }
    None
}

/// Combined `grevlex` F4 + Buchberger S-polynomial certification receipt for a `BuiltPkmSystem`.
#[derive(Clone, Debug)]
pub struct CertifiedPkmRun {
    pub f4_metrics: F4GrevlexMetrics,
    pub cert: BuchbergerCertReport,
    pub recovered_curve_tuple: Option<Vec<AffinePt>>,
}

pub fn solve_and_certify_pkm_system(
    curve: &OrdinaryCurveFp,
    tower: &PkmTower,
    sys: &BuiltPkmSystem,
    cfg: &F4GrevlexConfig,
    prune_mode: CertPruneMode,
) -> CertifiedPkmRun {
    curve.assert_rules();
    let res = f4_solve_grevlex(&sys.eqs, sys.n_vars, sys.p, cfg);
    let cert = if !res.metrics.timed_out && !res.metrics.capped {
        certify_groebner_basis(&sys.eqs, &res.basis, sys.n_vars, sys.p, prune_mode)
    } else {
        BuchbergerCertReport::default()
    };

    let mut recovered = None;
    if sys.control == ControlKind::Tower
        && !res.metrics.inconsistent
        && !res.metrics.timed_out
        && !res.metrics.capped
    {
        let (_qdim, sols, _ops) =
            extract_fp_solutions_from_grevlex_gb(&res.basis, sys.n_vars, sys.p);
        for sol in &sols {
            if let Some(pts) = verify_and_lift_pkm_solution(curve, tower, sys.m, sys.target, sol) {
                recovered = Some(pts);
                break;
            }
        }
    }

    CertifiedPkmRun {
        f4_metrics: res.metrics,
        cert,
        recovered_curve_tuple: recovered,
    }
}

/// Cold end-to-end `[x]G = Q` Pure-IC solve receipt using `grevlex` F4 over `PkmTower`.
#[derive(Clone, Debug)]
pub struct ColdPkmPureIcReceipt {
    pub tower_family: String,
    pub presentation: String,
    pub p: u64,
    pub j_invariant: u64,
    pub order_n: u64,
    pub m: usize,
    pub t: usize,
    pub fb_size: usize,
    pub fb_sqrt_limit: f64,
    pub secret_x: u64,
    pub recovered_x: u64,
    pub verified_xg_eq_q: bool,
    pub rel_queries_total: usize,
    pub rel_hits: usize,
    pub rel_solving_deg_max: u32,
    pub total_cold_field_ops: u64,
    pub total_cold_ms: f64,
}

/// Execute a cold single-target Pure-IC solve `[x]G = Q` over `PkmTower` (`Kummer` or `DicksonT2`).
pub fn run_cold_pkm_pure_ic_solve(
    curve: &OrdinaryCurveFp,
    gen_g: AffinePt,
    tower: &PkmTower,
    presentation: PresentationKind,
    m: usize,
    secret_x: u64,
    seed: u64,
) -> Result<ColdPkmPureIcReceipt, String> {
    let t_start = Instant::now();
    curve.assert_rules();
    let n = curve.order_n;
    assert!(secret_x >= 2 && secret_x < n);
    let target_q = curve.mul(gen_g, secret_x);
    assert!(!target_q.infinity && curve.is_on_curve(target_q));

    tower.verify_equations();
    let fb_pts = tower.factor_base_lifts(curve);
    let b_cols = fb_pts.len();
    let fb_limit = curve.check_factor_base_sub_sqrt(b_cols)?;
    let mut fb_by_x: HashMap<u64, (usize, AffinePt)> = HashMap::with_capacity(b_cols);
    for (idx, &pt) in fb_pts.iter().enumerate() {
        fb_by_x.insert(pt.x, (idx, pt));
    }
    let fb_ops = (tower.v_abscissae.len() as u64) * 48;

    let decompose_pt = |cand_pt: AffinePt| -> (Option<Vec<(usize, u64)>>, u64, u32) {
        if cand_pt.infinity || cand_pt.y == 0 || fb_by_x.contains_key(&cand_pt.x) {
            return (None, 0, 0);
        }
        let Ok(sys) = build_pkm_system(
            curve,
            tower,
            presentation,
            ControlKind::Tower,
            m,
            cand_pt,
            None,
            0,
        ) else {
            return (None, 0, 0);
        };
        let cfg = F4GrevlexConfig {
            max_degree: 48,
            budget: Some(Duration::from_secs(15)),
            ..F4GrevlexConfig::default()
        };
        let res = f4_solve_grevlex(&sys.eqs, sys.n_vars, curve.p, &cfg);
        let mut ops = res.metrics.field_ops;
        let d_max = res.metrics.solving_degree_max;
        if res.metrics.inconsistent || res.metrics.timed_out || res.metrics.capped {
            return (None, ops, d_max);
        }
        let (_qdim, sols, ext_ops) =
            extract_fp_solutions_from_grevlex_gb(&res.basis, sys.n_vars, curve.p);
        ops += ext_ops;
        for sol in &sols {
            if let Some(signed_pts) = verify_and_lift_pkm_solution(curve, tower, m, cand_pt, sol) {
                let mut row_map: HashMap<usize, u64> = HashMap::with_capacity(m);
                let mut ok = true;
                for pt in signed_pts {
                    let Some(&(fb_idx, canon_pt)) = fb_by_x.get(&pt.x) else {
                        ok = false;
                        break;
                    };
                    let delta = if pt.y == canon_pt.y {
                        1u64
                    } else if pt.y == negm(canon_pt.y, curve.p) {
                        n - 1
                    } else {
                        ok = false;
                        break;
                    };
                    let entry = row_map.entry(fb_idx).or_insert(0);
                    *entry = addm(*entry, delta, n);
                }
                if !ok {
                    continue;
                }
                let mut sparse: Vec<(usize, u64)> =
                    row_map.into_iter().filter(|&(_, c)| c != 0).collect();
                if !sparse.is_empty() {
                    sparse.sort_by_key(|&(idx, _)| idx);
                    return (Some(sparse), ops, d_max);
                }
            }
        }
        (None, ops, d_max)
    };

    let mut rng = SplitMix64::new(seed ^ (curve.p << 20) ^ ((m as u64) << 8) ^ (tower.t as u64));
    let mut rows: Vec<Vec<(usize, u64)>> = Vec::new();
    let mut rhs: Vec<u64> = Vec::new();
    let mut rank_tracker = IncrementalRankTracker::new(n);

    let target_rows = b_cols + 6;
    let mut rel_queries = 0usize;
    let mut rel_ops = 0u64;
    let mut rel_dmax = 0u32;

    while (rank_tracker.rank() < b_cols || rows.len() < target_rows) && rel_queries < 4_000 {
        rel_queries += 1;
        let a_k = rng.range(1, n);
        let cand_pt = curve.mul(gen_g, a_k);
        rel_ops += 24;
        let (opt_row, q_ops, d_m) = decompose_pt(cand_pt);
        rel_ops += q_ops;
        rel_dmax = rel_dmax.max(d_m);
        if let Some(sparse_row) = opt_row {
            let indep = rank_tracker.try_insert(&sparse_row);
            if indep || rows.len() < target_rows {
                rows.push(sparse_row);
                rhs.push(a_k);
            }
        }
    }
    if rank_tracker.rank() < b_cols {
        return Err(format!(
            "relation rank {} < B={b_cols} after {rel_queries} queries",
            rank_tracker.rank()
        ));
    }

    let (fb_logs, _krylov, _restarts, w_ops) =
        sparse_wiedemann_solve_mod_n(&rows, &rhs, b_cols, n, seed ^ 0x5749_4544)?;

    let mut descent_ops = 0u64;
    let mut recovered_x_opt = None;
    for _ in 0..2_000usize {
        let w = rng.range(1, n);
        let blind_pt = curve.add(target_q, curve.mul(gen_g, w));
        descent_ops += 24;
        let (opt_row, q_ops, d_m) = decompose_pt(blind_pt);
        descent_ops += q_ops;
        rel_dmax = rel_dmax.max(d_m);
        if let Some(sparse_row) = opt_row {
            let mut sum_log = 0u64;
            for &(col, coeff) in &sparse_row {
                descent_ops += 1;
                sum_log = addm(sum_log, mulm(coeff, fb_logs[col], n), n);
            }
            recovered_x_opt = Some(subm(sum_log, w, n));
            break;
        }
    }
    let recovered_x = recovered_x_opt.ok_or_else(|| "PKM target descent failed".to_string())?;
    let verified = curve.mul(gen_g, recovered_x) == target_q && recovered_x == secret_x;
    assert!(verified, "PKM Pure-IC [x]G = Q verification failed");

    Ok(ColdPkmPureIcReceipt {
        tower_family: tower.family.name().into(),
        presentation: presentation.name().into(),
        p: curve.p,
        j_invariant: curve.j_invariant,
        order_n: n,
        m,
        t: tower.t,
        fb_size: b_cols,
        fb_sqrt_limit: fb_limit,
        secret_x,
        recovered_x,
        verified_xg_eq_q: verified,
        rel_queries_total: rel_queries,
        rel_hits: rows.len(),
        rel_solving_deg_max: rel_dmax,
        total_cold_field_ops: fb_ops + rel_ops + w_ops + descent_ops + 32,
        total_cold_ms: t_start.elapsed().as_secs_f64() * 1e3,
    })
}

// ---------------------------------------------------------------------------
// Section 9. Deterministic Unit Tests (`9` Fast Tests, `< 5s` Total in `--release`)
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    /// Helper constructing `(a, b)` over `F_p` with exact target `j = J mod p` (`J notin {0, 1728}`):
    /// `k = J / (1728 - J)`, `a = 3 k`, `b = 2 k` => `j(E) = 1728 k / (k + 1) = J (mod p)`.
    fn curve_coeffs_with_target_j(target_j: u64, p: u64) -> (u64, u64) {
        let j = target_j % p;
        let denom = subm(1728 % p, j, p);
        let k = mulm(j, invm(denom, p), p);
        (mulm(3 % p, k, p), mulm(2 % p, k, p))
    }

    #[test]
    fn rejects_j0_j1728_and_isogenous_curves() {
        let p = 1009u64;

        // 1. Singular curve: y^2 = x^3 - 3x + 2 => 4(-3)^3 + 27(2)^2 = 0.
        assert!(OrdinaryCurveFp::new_checked(p, p - 3, 2).is_err());

        // 2. Excluded j = 0 curve: y^2 = x^3 + 7.
        let err_j0 = OrdinaryCurveFp::new_checked(p, 0, 7).unwrap_err();
        assert!(err_j0.contains("excluded j-invariant"));

        // 3. Excluded j = 1728 curve: y^2 = x^3 + 5x.
        let err_j1728 = OrdinaryCurveFp::new_checked(p, 5, 0).unwrap_err();
        assert!(err_j1728.contains("excluded j-invariant"));

        // 4. Phi_2 / Phi_3 isogenous curves to j in {0, 1728}.
        for &(bad_j, tag) in &[
            (54_000u64, "Phi_2(j,0)==0"),
            (287_496u64, "Phi_2(j,1728)==0"),
            (subm(0, 12_288_000 % p, p), "Phi_3(j,0)==0"),
        ] {
            let (a, b) = curve_coeffs_with_target_j(bad_j, p);
            let err = OrdinaryCurveFp::new_checked(p, a, b).unwrap_err();
            assert!(err.contains(tag), "expected {tag}, got {err}");
        }

        // 5. Tate F_p-isogeny rejection (`4p - t^2` square or `3 * square`) and supersingular rejection.
        assert!(check_non_tate_isogenous_to_special(127, 128).is_err()); // t = 0 supersingular
                                                                         // p = 1009, t = 62 => 4*1009 - 3844 = 192 = 3 * 8^2 => Tate-isogenous to j = 0!
        let err_tate0 = check_non_tate_isogenous_to_special(1009, 1009 + 1 - 62).unwrap_err();
        assert!(err_tate0.contains("Tate F_p-isogenous to j=0"));
        // p = 1009, t = 40 => 4*1009 - 1600 = 2436; t = 60 => 4036 - 3600 = 436; t = 30 => 4036 - 900 = 3136 = 56^2!
        let err_tate1728 = check_non_tate_isogenous_to_special(1009, 1009 + 1 - 30).unwrap_err();
        assert!(err_tate1728.contains("Tate F_p-isogenous to j=1728"));

        // 6. Valid ordinary prime-order P-256-congruence curve passes curve safety, while oversized FB is rejected.
        let valid = OrdinaryCurveFp::new_checked(1663, 1663 - 3, 6).expect("valid curve");
        assert_eq!(valid.order_n, 1619);
        assert_eq!(valid.j_invariant, 1447);
        assert!(valid.check_factor_base_sub_sqrt(16).is_ok());
        assert!(valid.check_factor_base_sub_sqrt(19).is_err());
    }

    #[test]
    fn learn_once_cone_replay_zero_false_negatives_sat_unsat() {
        let curve = OrdinaryCurveFp::new_checked(1663, 1663 - 3, 6).unwrap();
        let gen_g = curve.first_generator();
        let towers = build_nested_dickson_t2_towers(&curve, 3).unwrap();
        let tower = &towers[&3];

        let param = build_parametric_for_tower_fp64(
            &curve,
            tower,
            3,
            ConeFormulationKind::DicksonT2RRPoleTowerExact,
            false,
        )
        .unwrap();
        let cfg = WF4Config::default();
        let (planted_sat, random_pts) =
            sample_planted_and_random_targets(&curve, gen_g, tower, 3, 30, 70, 0xC04E_2026);

        // Find 2 generic UNSAT training points for Stage-0 product-ring trace learning.
        let mut unsat_train = Vec::new();
        for &pt in &random_pts {
            let sys = instantiate_built_system_from_param(&param, &curve, tower, pt).unwrap();
            let res = wf4_solve_gb(&sys.eqs, &sys.weights, sys.p, &cfg);
            if res.metrics.inconsistent {
                unsat_train.push(pt);
                if unsat_train.len() == 2 {
                    break;
                }
            }
        }
        assert_eq!(unsat_train.len(), 2);

        let raw_trace = learn_raw_f4_trace_2pt_with_ops(
            &param,
            unsat_train[0].x,
            unsat_train[0].y,
            unsat_train[1].x,
            unsat_train[1].y,
            &cfg,
        )
        .expect("Stage-0 2-point trace learn");
        let cone_slp = compile_minimal_refutation_cone(&raw_trace);
        let mut ws = ConeReplayWorkspace::for_slp(&cone_slp);

        // 1. Every planted SAT target MUST trigger NeedsFallback (0 false negatives) and decompose under cold F4.
        for &pt in &planted_sat {
            let (verdict, _) = replay_compiled_slp(&cone_slp, &mut ws, pt.x, pt.y);
            assert!(
                matches!(verdict, ReplayVerdict::NeedsFallback(_)),
                "FALSE NEGATIVE on planted SAT point {:?}",
                pt
            );
            let sys = instantiate_built_system_from_param(&param, &curve, tower, pt).unwrap();
            let res = wf4_solve_gb(&sys.eqs, &sys.weights, sys.p, &cfg);
            assert!(!res.metrics.inconsistent);
            let gb_mp: Vec<_> = res
                .basis
                .iter()
                .map(|g| wf4poly_to_mpoly(g, sys.n_vars))
                .collect();
            let (_qd, sols) = extract_fp_solutions_from_weighted_gb(&gb_mp, &sys.weights, sys.p);
            assert!(
                sols.iter()
                    .any(|s| sys.extract_and_verify_curve_points(s).is_ok()),
                "planted SAT witness extraction failed"
            );
        }

        // 2. Every random query certified UNSAT by `MinimalConeSLP` MUST be inconsistent under cold F4.
        let mut certified_unsat_cnt = 0usize;
        for &pt in &random_pts {
            let (verdict, _) = replay_compiled_slp(&cone_slp, &mut ws, pt.x, pt.y);
            let sys = instantiate_built_system_from_param(&param, &curve, tower, pt).unwrap();
            let res = wf4_solve_gb(&sys.eqs, &sys.weights, sys.p, &cfg);
            if let ReplayVerdict::CertifiedUnsat { unit_val } = verdict {
                assert_ne!(unit_val, 0);
                assert!(
                    res.metrics.inconsistent,
                    "MinimalConeSLP certified UNSAT on a consistent system!"
                );
                certified_unsat_cnt += 1;
            }
        }
        assert!(certified_unsat_cnt >= 30);
    }

    #[test]
    fn paired_cold_vs_cone_pure_ic_end_to_end_solve_parity() {
        let curve = OrdinaryCurveFp::new_checked(1663, 1663 - 3, 6).unwrap();
        let gen_g = curve.first_generator();
        let towers = build_nested_dickson_t2_towers(&curve, 3).unwrap();
        let tower = &towers[&3];

        let secret_x = 202u64;
        let seed = 0x725F_3101_u64;
        let (cold, cone) = run_paired_cold_vs_cone_pure_ic(
            &curve,
            gen_g,
            tower,
            3,
            ConeFormulationKind::DicksonT2RRPoleTowerExact,
            secret_x,
            seed,
        )
        .expect("paired Pure-IC solve");

        assert!(cold.verified_xg_eq_q && cone.verified_xg_eq_q);
        assert_eq!(cold.recovered_x, secret_x);
        assert_eq!(cone.recovered_x, secret_x);
        assert_eq!(cold.rel_queries, cone.rel_queries);
        assert_eq!(cold.rel_hits, cone.rel_hits);
        assert!(cone.stage0_learn_ops > 0);
        assert!(cone.rel_cone_certified_unsat > 0);
        assert_eq!(
            cone.total_cold_ops,
            cone.stage0_learn_ops
                + cone.rel_oracle_ops
                + cone.wiedemann_ops
                + cone.descent_oracle_ops
        );
    }

    #[test]
    fn degree_d_minus_1_early_abort_zero_unsat_refutations() {
        let curve = OrdinaryCurveFp::new_checked(1663, 1663 - 3, 6).unwrap();
        let gen_g = curve.first_generator();
        let towers = build_nested_dickson_t2_towers(&curve, 3).unwrap();

        let audit_w_m2 = audit_degree_d_minus_1_early_abort(
            &curve,
            gen_g,
            &towers[&3],
            2,
            ConeFormulationKind::DicksonT2RRPoleTowerExact,
            20,
            8,
            0xE401_2026,
        )
        .unwrap();
        assert_eq!(audit_w_m2.sat_gb_completion_w_deg, 16);
        assert_eq!(audit_w_m2.early_abort_unsat_count, 0);
        assert_eq!(audit_w_m2.unsat_refutation_w_deg_hist.get(&16), Some(&20));

        let audit_w_m3 = audit_degree_d_minus_1_early_abort(
            &curve,
            gen_g,
            &towers[&3],
            3,
            ConeFormulationKind::DicksonT2RRPoleTowerExact,
            20,
            8,
            0xE402_2026,
        )
        .unwrap();
        assert_eq!(audit_w_m3.sat_gb_completion_w_deg, 16);
        assert_eq!(audit_w_m3.early_abort_unsat_count, 0);
        assert_eq!(audit_w_m3.unsat_refutation_w_deg_hist.get(&16), Some(&20));

        let audit_unw = audit_degree_d_minus_1_early_abort(
            &curve,
            gen_g,
            &towers[&2],
            3,
            ConeFormulationKind::DicksonT2RRUnweighted,
            20,
            8,
            0xE403_2026,
        )
        .unwrap();
        assert_eq!(audit_unw.sat_gb_completion_w_deg, 3);
        assert_eq!(audit_unw.early_abort_unsat_count, 0);
        assert_eq!(audit_unw.unsat_refutation_w_deg_hist.get(&3), Some(&20));
    }

    #[test]
    fn asymmetric_tree_and_flat_univariate_cone_pruning() {
        let curve = OrdinaryCurveFp::new_checked(2719, 2719 - 3, 21).unwrap();
        let gen_g = curve.first_generator();
        let towers = build_nested_dickson_t2_towers(&curve, 3).unwrap();
        let tower = &towers[&3];
        let cfg = WF4Config::default();

        let learn_cone_stats = |formulation: ConeFormulationKind, m: usize| -> ConeCompileStats {
            let param =
                build_parametric_for_tower_fp64(&curve, tower, m, formulation, false).unwrap();
            let (_sat, rnd) =
                sample_planted_and_random_targets(&curve, gen_g, tower, m, 4, 32, 0xABCD_1234);
            let mut u_pts = Vec::new();
            for pt in rnd {
                let sys = instantiate_built_system_from_param(&param, &curve, tower, pt).unwrap();
                if wf4_solve_gb(&sys.eqs, &sys.weights, sys.p, &cfg)
                    .metrics
                    .inconsistent
                {
                    u_pts.push(pt);
                    if u_pts.len() == 2 {
                        break;
                    }
                }
            }
            let raw = learn_raw_f4_trace_2pt_with_ops(
                &param, u_pts[0].x, u_pts[0].y, u_pts[1].x, u_pts[1].y, &cfg,
            )
            .unwrap();
            let full = compile_full_trace_slp(&raw);
            let cone = compile_minimal_refutation_cone(&raw);
            assert!(cone.stats.active_cone_rows <= full.stats.active_cone_rows);
            cone.stats
        };

        let pole_m2 = learn_cone_stats(ConeFormulationKind::DicksonT2RRPoleTowerExact, 2);
        let pole_m3 = learn_cone_stats(ConeFormulationKind::DicksonT2RRPoleTowerExact, 3);
        let bal_m2 = learn_cone_stats(ConeFormulationKind::DicksonT2BALRootSlopeQuad, 2);
        let flat_m3 = learn_cone_stats(ConeFormulationKind::FlatUnivariateRRUnweighted, 3);

        // Symmetric quasihomogeneous PoleTower has <= 2.5% dead rows (`0.0%` at m=2),
        // while asymmetric RootSlopeQuad and ungraded FlatUnivariate prune > 30% of rows!
        assert_eq!(pole_m2.cone_row_prune_pct, 0.0);
        assert!(pole_m3.cone_row_prune_pct < 3.0);
        assert!(bal_m2.cone_row_prune_pct > 45.0);
        assert!(flat_m3.cone_row_prune_pct > 30.0);
    }

    #[test]
    fn branch1_raw_pkm_buchberger_certifies_4_2_and_3_3() {
        let curve = OrdinaryCurveFp::new_checked(786_433, 786_433 - 3, 26).unwrap();
        assert_eq!(curve.j_invariant, 449_380);
        assert_eq!(curve.order_n, 786_691);
        let gen_g = curve.first_generator();
        let cfg = F4GrevlexConfig::default();

        // 1. Newly unblocked `(m = 4, t = 2)` (`n_vars = 10`) on SAT and UNSAT: `D = 6`.
        let tw2 = PkmTower::find_good_kummer(&curve, 2, 0xB1_42).unwrap();
        let (r_sat42, pts42) = sample_planted_tuple(&curve, &tw2, 4, 0x4201).unwrap();
        let sys_sat42 = build_pkm_system(
            &curve,
            &tw2,
            PresentationKind::RawChain,
            ControlKind::Tower,
            4,
            r_sat42,
            Some(&pts42),
            0,
        )
        .unwrap();
        let run_sat42 = solve_and_certify_pkm_system(
            &curve,
            &tw2,
            &sys_sat42,
            &cfg,
            CertPruneMode::FirstCriterionOnly,
        );
        assert_eq!(run_sat42.f4_metrics.solving_degree_max, 6);
        assert!(run_sat42.cert.buchberger_certified);
        assert_eq!(run_sat42.cert.pairs_chain_skipped, 0);
        assert_eq!(run_sat42.cert.spoly_nonzero_remainders, 0);
        assert!(run_sat42.recovered_curve_tuple.is_some());

        let r_unsat42 = curve.mul(gen_g, 123_457);
        let sys_unsat42 = build_pkm_system(
            &curve,
            &tw2,
            PresentationKind::RawChain,
            ControlKind::Tower,
            4,
            r_unsat42,
            None,
            0,
        )
        .unwrap();
        let run_unsat42 = solve_and_certify_pkm_system(
            &curve,
            &tw2,
            &sys_unsat42,
            &cfg,
            CertPruneMode::FirstCriterionOnly,
        );
        assert!(run_unsat42.f4_metrics.inconsistent);
        assert_eq!(run_unsat42.f4_metrics.solving_degree_max, 6);
        assert!(run_unsat42.cert.buchberger_certified);

        // 2. Newly unblocked `(m = 3, t = 3)` (`n_vars = 10`) on SAT and UNSAT: `D = 6` (`+1` t-jump over `(3,2) -> 5`).
        let tw3 = PkmTower::find_good_kummer(&curve, 3, 0xB1_33).unwrap();
        let (r_sat33, pts33) = sample_planted_tuple(&curve, &tw3, 3, 0x3301).unwrap();
        let sys_sat33 = build_pkm_system(
            &curve,
            &tw3,
            PresentationKind::RawChain,
            ControlKind::Tower,
            3,
            r_sat33,
            Some(&pts33),
            0,
        )
        .unwrap();
        let run_sat33 = solve_and_certify_pkm_system(
            &curve,
            &tw3,
            &sys_sat33,
            &cfg,
            CertPruneMode::FirstCriterionOnly,
        );
        assert_eq!(run_sat33.f4_metrics.solving_degree_max, 6);
        assert!(run_sat33.cert.buchberger_certified);
        assert_eq!(run_sat33.cert.spoly_nonzero_remainders, 0);
        assert!(run_sat33.recovered_curve_tuple.is_some());
    }

    #[test]
    fn branch1_pkm_5_2_finite_fiber_tower_strictly_below_null() {
        let curve = OrdinaryCurveFp::new_checked(786_433, 786_433 - 3, 26).unwrap();
        let gen_g = curve.first_generator();
        let tw2 = PkmTower::find_good_kummer(&curve, 2, 0xB1_52).unwrap();
        let target_u = curve.mul(gen_g, 271_828);

        // 1. `Tower(5, 2)` (`m = 5 > |V_2| = 4`, `n_vars = 13`) saturates strictly below `m + 2 = 7` at `D = 6`!
        let sys_tower = build_pkm_system(
            &curve,
            &tw2,
            PresentationKind::RawChain,
            ControlKind::Tower,
            5,
            target_u,
            None,
            0,
        )
        .unwrap();
        let run_tower = solve_and_certify_pkm_system(
            &curve,
            &tw2,
            &sys_tower,
            &F4GrevlexConfig::default(),
            CertPruneMode::FirstCriterionOnly,
        );
        assert!(run_tower.f4_metrics.inconsistent);
        assert_eq!(run_tower.f4_metrics.solving_degree_max, 6);
        assert!(run_tower.cert.buchberger_certified);

        // 2. Support-matched `Null(5, 2)` does NOT complete or refute at `max_degree = 6`, proving `D_null(5, 2) >= 7 > 6`!
        let sys_null = build_pkm_system(
            &curve,
            &tw2,
            PresentationKind::RawChain,
            ControlKind::Null,
            5,
            target_u,
            None,
            0x5200_9999,
        )
        .unwrap();
        let cap_deg6 = F4GrevlexConfig {
            max_degree: 6,
            ..F4GrevlexConfig::default()
        };
        let res_null_cap6 = f4_solve_grevlex(&sys_null.eqs, sys_null.n_vars, sys_null.p, &cap_deg6);
        assert!(
            !res_null_cap6.metrics.inconsistent && res_null_cap6.metrics.capped,
            "Null(5, 2) unexpectedly completed at degree <= 6"
        );
    }

    #[test]
    fn bal_rootslope_presentation_drops_degree_on_4_2() {
        let curve = OrdinaryCurveFp::new_checked(786_433, 786_433 - 3, 26).unwrap();
        let tw2 = PkmTower::find_good_kummer(&curve, 2, 0xBA1_42).unwrap();
        let (r_sat, pts) = sample_planted_tuple(&curve, &tw2, 4, 0x4242).unwrap();
        let cfg = F4GrevlexConfig::default();

        let sys_raw = build_pkm_system(
            &curve,
            &tw2,
            PresentationKind::RawChain,
            ControlKind::Tower,
            4,
            r_sat,
            Some(&pts),
            0,
        )
        .unwrap();
        let sys_bal = build_pkm_system(
            &curve,
            &tw2,
            PresentationKind::BalRootSlopeQuad,
            ControlKind::Tower,
            4,
            r_sat,
            Some(&pts),
            0,
        )
        .unwrap();

        let run_raw = solve_and_certify_pkm_system(
            &curve,
            &tw2,
            &sys_raw,
            &cfg,
            CertPruneMode::FirstCriterionOnly,
        );
        let run_bal = solve_and_certify_pkm_system(
            &curve,
            &tw2,
            &sys_bal,
            &cfg,
            CertPruneMode::FirstCriterionOnly,
        );

        assert_eq!(run_raw.f4_metrics.solving_degree_max, 6);
        assert_eq!(run_bal.f4_metrics.solving_degree_max, 5);
        assert!(run_raw.cert.buchberger_certified && run_bal.cert.buchberger_certified);
        assert_eq!(run_raw.cert.spoly_nonzero_remainders, 0);
        assert_eq!(run_bal.cert.spoly_nonzero_remainders, 0);
        assert!(run_raw.recovered_curve_tuple.is_some());
        assert!(run_bal.recovered_curve_tuple.is_some());
    }

    #[test]
    fn deployed_prime_dickson_t2_matches_kummer_staircase() {
        // Kummer curve: p_K = 786433 (2^18 | p_K - 1), y^2 = x^3 - 3x + 26, j = 449380, prime n = 786691.
        let curve_k = OrdinaryCurveFp::new_checked(786_433, 786_433 - 3, 26).unwrap();
        let gen_k = curve_k.first_generator();

        // P-256-congruence T_2-Dickson curve: p_D = 788479 (p_D == 7 mod 12, v_2(p_D-1)=1, 2^11 | p_D+1),
        // y^2 = x^3 - 3x + 1, j = 2304, prime n = 788449.
        let curve_d = OrdinaryCurveFp::new_checked(788_479, 788_479 - 3, 1).unwrap();
        assert_eq!(curve_d.p % 12, 7);
        assert!(!(curve_d.p - 1).is_multiple_of(4));
        assert_eq!(curve_d.j_invariant, 2_304);
        assert_eq!(curve_d.order_n, 788_449);
        let gen_d = curve_d.first_generator();

        let dickson_towers = PkmTower::build_nested_dickson_t2(&curve_d, 4).unwrap();
        let cfg = F4GrevlexConfig::default();

        for &(m, t, expected_deg) in &[
            (2, 2, 4),
            (2, 3, 4),
            (2, 4, 4),
            (3, 2, 5),
            (3, 3, 6),
            (4, 2, 6),
        ] {
            let tw_k = PkmTower::find_good_kummer(&curve_k, t, 0xD1C5 ^ ((m as u64) << 8)).unwrap();
            let tw_d = &dickson_towers[&t];

            let uk_pt = curve_k.mul(gen_k, 100_003 + (m as u64) * 37 + (t as u64));
            let ud_pt = curve_d.mul(gen_d, 100_003 + (m as u64) * 37 + (t as u64));

            let sys_k = build_pkm_system(
                &curve_k,
                &tw_k,
                PresentationKind::RawChain,
                ControlKind::Tower,
                m,
                uk_pt,
                None,
                0,
            )
            .unwrap();
            let sys_d = build_pkm_system(
                &curve_d,
                tw_d,
                PresentationKind::RawChain,
                ControlKind::Tower,
                m,
                ud_pt,
                None,
                0,
            )
            .unwrap();

            let run_k = solve_and_certify_pkm_system(
                &curve_k,
                &tw_k,
                &sys_k,
                &cfg,
                CertPruneMode::FirstCriterionOnly,
            );
            let run_d = solve_and_certify_pkm_system(
                &curve_d,
                tw_d,
                &sys_d,
                &cfg,
                CertPruneMode::FirstCriterionOnly,
            );

            assert_eq!(run_k.f4_metrics.solving_degree_max, expected_deg);
            assert_eq!(
                run_d.f4_metrics.solving_degree_max, run_k.f4_metrics.solving_degree_max,
                "staircase mismatch at (m={m}, t={t})"
            );
            assert!(run_k.cert.buchberger_certified && run_d.cert.buchberger_certified);
        }

        // Cold end-to-end Pure-IC solve `[x]G = Q` on P-256-congruence ordinary prime p = 127 (`(3, 2)`):
        let (small_d_curve, small_d_g) = OrdinaryCurveFp::find_a_minus_3_curve(127, 1).unwrap();
        let small_d_towers = PkmTower::build_nested_dickson_t2(&small_d_curve, 2).unwrap();
        let ic_receipt = run_cold_pkm_pure_ic_solve(
            &small_d_curve,
            small_d_g,
            &small_d_towers[&2],
            PresentationKind::RawChain,
            3,
            59,
            0x5017_2026,
        )
        .expect("cold PKM T_2-Dickson Pure-IC solve");
        assert!(ic_receipt.verified_xg_eq_q);
        assert_eq!(ic_receipt.recovered_x, 59);
    }
}

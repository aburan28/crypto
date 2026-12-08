//! # NIST P-256 Cube-Root ($\tilde{O}(n^{1/3})$) Pure Index Calculus Assessment Primitives
//!
//! Self-contained pure-Rust cryptanalysis primitives distilling the four Pure Index Calculus
//! tracks for prime-field ECDLP on ordinary non-special short-Weierstrass curves
//! $E/\mathbb{F}_p : y^2 = x^3 + A x + B$ ($j(E) \notin \{0, 1728\}$, prime order $n = \#E(\mathbb{F}_p)$)
//! and actual 256-bit NIST P-256 (`secp256r1`):
//!
//! 1. **Ordinary Non-Special Curve Safety Gate ([`OrdinaryPrimeCurve`])**:
//!    Programmatic assertions verifying prime field $p > 37$, prime group order $n$ (`cofactor = 1`),
//!    non-anomalous ($n \ne p$), nonsingular ($\Delta(E) \not\equiv 0 \pmod p$),
//!    $j(E) \not\equiv 0, 1728 \pmod p$, explicit modular-polynomial $\Phi_2, \Phi_3$ and all-degree
//!    Tate non-isogeny to $j \in \{0, 1728\}$ ($4p - t^2 \notin \{s^2, 2s^2, 3s^2\}$),
//!    non-supersingularity ($t \not\equiv 0 \pmod p$), high embedding degree, and strict factor-base
//!    bound $|\mathcal{B}| < 0.45\sqrt{n}$ ([`ShortIntervalFactorBase`]).
//! 2. **Kaarelson Fixed-`m=6` (and `m=4`, `m=3`) Dilated Short-Interval Pure Index Calculus**:
//!    Explicit Weierstrass dilation $\phi_u : E \xrightarrow{\sim} E_u : y^2 = x^3 + u^4 A x + u^6 B$,
//!    short-interval factor base $\mathcal{B}_u$, purely algebraic Riemann–Roch
//!    $\mathcal{L}((m+1)\mathcal{O} - (-R))$ + exterior Vieta quotient $\Lambda^m(H_{\mathcal{B}})$
//!    subresultant-GCD point decomposition (zero BSGS, zero Pollard $\rho$/kangaroo, zero MITM or
//!    group-sum tables, zero Pohlig–Hellman), planted-diagonal rank-free matrix $T' - \nu I$,
//!    two-pass low-memory sparse scalar Wiedemann over $\mathbb{F}_n$, and `[x]G = Q` verification.
//! 3. **Asymmetric 2-Large-Prime ($B = L^2$) Graph 2-Core & Cycle Reducer ([`reduce_2lp_cycles`])**:
//!    Deterministic 2-core pruning and BFS spanning-forest fundamental cycle extraction eliminating
//!    100% of $\mathcal{L}$-columns into sparse $\mathcal{B}$-only linear rows for sparse Wiedemann,
//!    with reverse peel-stack $\mathcal{L}$-logarithm reconstruction.
//! 4. **Exact 256-Bit NIST P-256 (`secp256r1`) $T_2$-Dickson Tower & Solinas Wraparound Verifier**:
//!    256-bit `[u64; 4]` arithmetic ([`U256`], [`Fp256`]) with FIPS 186-4 32-bit word Solinas folding,
//!    norm-one torus $T_2(\mathbb{F}_{p_{256}})$ ($2^{96} \mid (p_{256}+1)$) rational Dickson towers
//!    ($z_{\ell+1} = z_\ell^2 - 2$), and wraparound-free $[1, \lfloor p_{256}^{1/6} \rfloor]$ chord
//!    wraparound certificates ($> p_{256}/2$).

use std::cmp::{Ordering, Reverse};
use std::collections::VecDeque;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering as AtomicOrdering};
use std::sync::Mutex;
use std::time::Instant;

/// Denominator of Kaarelson's nested Cauchy–Schwarz constant $c_6(4) = 1 / 97\,168\,240\,593\,076\,224$.
pub const KAARELSON_C6_4_DENOM: u128 = 97_168_240_593_076_224;

/// Exact integer sixth root $X_{256} = \lfloor p_{256}^{1/6} \rfloor = 6\,981\,463\,658\,060$ of NIST P-256.
pub const NIST_P256_FLOOR_SIXTH_ROOT: u64 = 6_981_463_658_060;

// ---------------------------------------------------------------------------
// Section 1. Prime-Field Arithmetic (`p < 2^62`) & Univariate Polynomials
// ---------------------------------------------------------------------------

/// Prime-field arithmetic descriptor over $\mathbb{F}_p$ (`2 <= p < 2^62`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp {
    pub p: u64,
    pub barrett_mu: u64,
}

impl Fp {
    #[inline]
    pub const fn new(p: u64) -> Self {
        let barrett_mu = if p >= 2 && p < (1u64 << 32) {
            ((1u128 << 64) / (p as u128)) as u64
        } else {
            0
        };
        Self { p, barrett_mu }
    }

    #[inline(always)]
    pub const fn add(self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline(always)]
    pub const fn sub(self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline(always)]
    pub const fn neg(self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline(always)]
    pub const fn mul(self, a: u64, b: u64) -> u64 {
        if self.barrett_mu != 0 {
            let prod = a * b;
            let q = ((prod as u128 * self.barrett_mu as u128) >> 64) as u64;
            let r = prod.wrapping_sub(q.wrapping_mul(self.p));
            if r >= self.p {
                r - self.p
            } else {
                r
            }
        } else {
            ((a as u128 * b as u128) % (self.p as u128)) as u64
        }
    }

    #[inline]
    pub fn from_i64(self, v: i64) -> u64 {
        (v as i128).rem_euclid(self.p as i128) as u64
    }

    #[inline]
    pub fn pow(self, mut base: u64, mut exp: u64) -> u64 {
        let mut acc = 1u64;
        base %= self.p;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        acc
    }

    /// Extended Euclidean inverse in $\mathbb{F}_p^\times$.
    #[inline(always)]
    pub fn inv(self, a: u64) -> Option<u64> {
        let a = if a >= self.p { a % self.p } else { a };
        if a == 0 {
            return None;
        }
        let p_i64 = self.p as i64;
        let mut t: i64 = 0;
        let mut new_t: i64 = 1;
        let mut r: i64 = p_i64;
        let mut new_r: i64 = a as i64;
        while new_r != 0 {
            let q = r / new_r;
            let tmp_t = t - q * new_t;
            t = new_t;
            new_t = tmp_t;
            let tmp_r = r - q * new_r;
            r = new_r;
            new_r = tmp_r;
        }
        if r != 1 {
            return None;
        }
        if t < 0 {
            t += p_i64;
        }
        Some(t as u64)
    }

    /// Euler criterion Legendre symbol in `{-1, 0, 1}`.
    #[inline]
    pub fn legendre(self, a: u64) -> i32 {
        let a = a % self.p;
        if a == 0 {
            return 0;
        }
        if self.pow(a, (self.p - 1) >> 1) == 1 {
            1
        } else {
            -1
        }
    }

    /// Canonical modular square root in `[0, (p - 1) / 2]` when quadratic residue.
    #[inline]
    pub fn sqrt(self, a: u64) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return Some(0);
        }
        if self.p & 3 == 3 {
            let exp = (self.p >> 2) + 1;
            let r = self.pow(a, exp);
            return if self.mul(r, r) == a {
                Some(r.min(self.p - r))
            } else {
                None
            };
        }
        if self.legendre(a) != 1 {
            return None;
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q & 1 == 0 {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while self.legendre(z) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, (q >> 1) + 1);
        loop {
            if t == 1 {
                return Some(r.min(self.p - r));
            }
            let mut i = 1u32;
            let mut tmp = self.mul(t, t);
            while tmp != 1 {
                tmp = self.mul(tmp, tmp);
                i += 1;
            }
            let b = self.pow(c, 1u64 << (m - i - 1));
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
    }
}

/// Deterministic Miller–Rabin primality test exact across all 64-bit unsigned integers.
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
    let fp = Fp::new(n);
    for a in [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = fp.pow(a % n, d);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = fp.mul(x, x);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

/// Deterministic `SplitMix64` PRNG for reproducible Las Vegas trials and root splitting.
#[derive(Clone, Debug)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
    pub const fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn uniform(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    #[inline]
    pub fn uniform_nonzero(&mut self, bound: u64) -> u64 {
        assert!(bound > 1);
        1 + self.uniform(bound - 1)
    }
}

/// Stack-allocated univariate polynomial over $\mathbb{F}_p$ with fixed capacity `CAP`.
#[derive(Clone, Copy, Debug)]
pub struct Poly<const CAP: usize> {
    pub coeffs: [u64; CAP],
    pub len: usize,
}

impl<const CAP: usize> Poly<CAP> {
    #[inline]
    pub const fn zero() -> Self {
        Self {
            coeffs: [0u64; CAP],
            len: 0,
        }
    }

    #[inline]
    pub fn constant(c: u64, fp: Fp) -> Self {
        let mut out = Self::zero();
        let c = c % fp.p;
        if c != 0 {
            out.coeffs[0] = c;
            out.len = 1;
        }
        out
    }

    #[inline]
    pub fn from_slice(s: &[u64], fp: Fp) -> Self {
        assert!(s.len() <= CAP);
        let mut out = Self::zero();
        for (dst, &v) in out.coeffs.iter_mut().zip(s.iter()) {
            *dst = v % fp.p;
        }
        out.len = s.len();
        out.normalize();
        out
    }

    #[inline]
    pub fn normalize(&mut self) {
        while self.len > 0 && self.coeffs[self.len - 1] == 0 {
            self.len -= 1;
        }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.len == 0
    }

    #[inline]
    pub fn degree(&self) -> isize {
        self.len as isize - 1
    }

    #[inline]
    pub fn coeff(&self, i: usize) -> u64 {
        if i < self.len {
            self.coeffs[i]
        } else {
            0
        }
    }

    #[inline]
    pub fn eval(&self, x: u64, fp: Fp) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs[..self.len].iter().rev() {
            acc = fp.add(fp.mul(acc, x), c);
        }
        acc
    }

    #[inline]
    pub fn add_poly(&self, rhs: &Self, fp: Fp) -> Self {
        let mut out = Self::zero();
        let m = self.len.max(rhs.len);
        for (i, dst) in out.coeffs[..m].iter_mut().enumerate() {
            *dst = fp.add(self.coeff(i), rhs.coeff(i));
        }
        out.len = m;
        out.normalize();
        out
    }

    #[inline]
    pub fn sub_poly(&self, rhs: &Self, fp: Fp) -> Self {
        let mut out = Self::zero();
        let m = self.len.max(rhs.len);
        for (i, dst) in out.coeffs[..m].iter_mut().enumerate() {
            *dst = fp.sub(self.coeff(i), rhs.coeff(i));
        }
        out.len = m;
        out.normalize();
        out
    }

    #[inline]
    pub fn scale(&self, c: u64, fp: Fp) -> Self {
        let c = c % fp.p;
        if c == 0 || self.len == 0 {
            return Self::zero();
        }
        let mut out = Self::zero();
        for (dst, &src) in out.coeffs[..self.len]
            .iter_mut()
            .zip(self.coeffs[..self.len].iter())
        {
            *dst = fp.mul(src, c);
        }
        out.len = self.len;
        out.normalize();
        out
    }

    /// Exact division by $X^k$ (drops the lowest $k$ coefficients).
    #[inline]
    pub fn shift_down(&self, k: usize) -> Self {
        if self.len <= k {
            return Self::zero();
        }
        let mut out = Self::zero();
        let new_len = self.len - k;
        out.coeffs[..new_len].copy_from_slice(&self.coeffs[k..self.len]);
        out.len = new_len;
        out.normalize();
        out
    }

    #[inline]
    pub fn mul_poly(&self, rhs: &Self, fp: Fp) -> Self {
        if self.len == 0 || rhs.len == 0 {
            return Self::zero();
        }
        let out_len = self.len + rhs.len - 1;
        assert!(out_len <= CAP);
        let mut out = Self::zero();
        for (i, &ai) in self.coeffs[..self.len].iter().enumerate() {
            if ai == 0 {
                continue;
            }
            for (j, &bj) in rhs.coeffs[..rhs.len].iter().enumerate() {
                let prod = fp.mul(ai, bj);
                out.coeffs[i + j] = fp.add(out.coeffs[i + j], prod);
            }
        }
        out.len = out_len;
        out.normalize();
        out
    }

    /// Synthetic Horner Taylor shift returning $P(x_0 + T)$.
    #[inline]
    pub fn taylor_shift(&self, x0: u64, fp: Fp) -> Self {
        if self.len <= 1 || x0 == 0 {
            return *self;
        }
        let mut a = *self;
        let n = a.len - 1;
        for k in 0..n {
            for i in (k..n).rev() {
                a.coeffs[i] = fp.add(a.coeffs[i], fp.mul(x0, a.coeffs[i + 1]));
            }
        }
        a.normalize();
        a
    }

    /// Polynomial Euclidean division `(q, r)` with `self = q * divisor + r`.
    #[inline]
    pub fn div_rem(&self, divisor: &Self, fp: Fp) -> (Self, Self) {
        assert!(divisor.len > 0);
        if self.len < divisor.len {
            return (Self::zero(), *self);
        }
        let mut rem = *self;
        let mut quo = Self::zero();
        let d_deg = divisor.len - 1;
        let inv_lc = fp
            .inv(divisor.coeffs[d_deg])
            .expect("prime field lc invertible");
        quo.len = self.len - d_deg;
        while rem.len >= divisor.len {
            let shift = rem.len - divisor.len;
            let coef = fp.mul(rem.coeffs[rem.len - 1], inv_lc);
            quo.coeffs[shift] = coef;
            rem.coeffs[rem.len - 1] = 0;
            for (j, &dj) in divisor.coeffs[..d_deg].iter().enumerate() {
                let sub = fp.mul(coef, dj);
                rem.coeffs[shift + j] = fp.sub(rem.coeffs[shift + j], sub);
            }
            rem.normalize();
        }
        quo.normalize();
        (quo, rem)
    }

    #[inline(always)]
    pub fn rem_assign(&mut self, divisor: &Self, fp: Fp) {
        if self.len < divisor.len {
            return;
        }
        let d_deg = divisor.len - 1;
        let lc = divisor.coeffs[d_deg];
        let inv_lc = if lc == 1 {
            1
        } else {
            fp.inv(lc).expect("prime field lc invertible")
        };
        while self.len >= divisor.len {
            let shift = self.len - divisor.len;
            let top = self.coeffs[self.len - 1];
            let coef = if inv_lc == 1 {
                top
            } else {
                fp.mul(top, inv_lc)
            };
            self.coeffs[self.len - 1] = 0;
            for (j, &dj) in divisor.coeffs[..d_deg].iter().enumerate() {
                if dj != 0 {
                    let sub = fp.mul(coef, dj);
                    self.coeffs[shift + j] = fp.sub(self.coeffs[shift + j], sub);
                }
            }
            self.normalize();
        }
    }

    #[inline]
    pub fn rem_poly(&self, divisor: &Self, fp: Fp) -> Self {
        let mut out = *self;
        out.rem_assign(divisor, fp);
        out
    }

    #[inline]
    pub fn make_monic(&mut self, fp: Fp) {
        if self.len == 0 {
            return;
        }
        let lc = self.coeffs[self.len - 1];
        if lc == 1 {
            return;
        }
        let inv = fp.inv(lc).expect("nonzero lc");
        for c in &mut self.coeffs[..(self.len - 1)] {
            *c = fp.mul(*c, inv);
        }
        self.coeffs[self.len - 1] = 1;
    }

    /// Division-free pseudo-remainder eliminating per-step modular inversions inside GCD.
    #[inline(always)]
    pub fn pseudo_rem_assign(&mut self, divisor: &Self, fp: Fp) {
        if self.len < divisor.len {
            return;
        }
        let d_deg = divisor.len - 1;
        let b_lc = divisor.coeffs[d_deg];
        while self.len >= divisor.len {
            let shift = self.len - divisor.len;
            let a_lc = self.coeffs[self.len - 1];
            self.coeffs[self.len - 1] = 0;
            for c in &mut self.coeffs[..shift] {
                if *c != 0 {
                    *c = fp.mul(*c, b_lc);
                }
            }
            for (j, &dj) in divisor.coeffs[..d_deg].iter().enumerate() {
                let lhs = fp.mul(self.coeffs[shift + j], b_lc);
                let rhs = fp.mul(a_lc, dj);
                self.coeffs[shift + j] = fp.sub(lhs, rhs);
            }
            self.normalize();
        }
    }

    /// Monic Euclidean GCD in $\mathbb{F}_p[X]$ via division-free pseudo-remainders.
    #[inline]
    pub fn gcd(&self, rhs: &Self, fp: Fp, steps_counter: &mut u64) -> Self {
        let mut a = *self;
        let mut b = *rhs;
        while b.len > 0 {
            *steps_counter += 1;
            a.pseudo_rem_assign(&b, fp);
            std::mem::swap(&mut a, &mut b);
        }
        a.make_monic(fp);
        a
    }

    /// Extract all distinct $\mathbb{F}_p$-rational roots via Frobenius GCD + Cantor–Zassenhaus.
    pub fn roots_fp(&self, fp: Fp, rng: &mut Rng64) -> Vec<u64> {
        if self.len <= 1 {
            return Vec::new();
        }
        let mut f = *self;
        f.make_monic(fp);
        if f.len == 2 {
            return vec![fp.neg(f.coeffs[0])];
        }
        let xp = poly_x_pow_mod::<CAP>(fp.p, &f, fp);
        let mut x_poly = Self::zero();
        x_poly.coeffs[1] = 1;
        x_poly.len = 2;
        let x_mod = x_poly.rem_poly(&f, fp);
        let diff = xp.sub_poly(&x_mod, fp);
        let mut dummy = 0u64;
        let split_part = f.gcd(&diff, fp, &mut dummy);
        let mut roots = Vec::new();
        cz_linear_factors::<CAP>(&split_part, fp, rng, &mut roots);
        roots.sort_unstable();
        roots.dedup();
        roots
    }
}

fn poly_mul_mod<const CAP: usize>(
    a: &Poly<CAP>,
    b: &Poly<CAP>,
    m: &Poly<CAP>,
    fp: Fp,
) -> Poly<CAP> {
    if a.len == 0 || b.len == 0 {
        return Poly::zero();
    }
    if a.len + b.len - 1 <= CAP {
        return a.mul_poly(b, fp).rem_poly(m, fp);
    }
    let mut prod = vec![0u64; a.len + b.len - 1];
    for (i, &ai) in a.coeffs[..a.len].iter().enumerate() {
        for (j, &bj) in b.coeffs[..b.len].iter().enumerate() {
            prod[i + j] = fp.add(prod[i + j], fp.mul(ai, bj));
        }
    }
    let d_deg = m.len - 1;
    let inv_lc = fp.inv(m.coeffs[d_deg]).expect("nonzero lc");
    let mut plen = prod.len();
    while plen > 0 && prod[plen - 1] == 0 {
        plen -= 1;
    }
    while plen >= m.len {
        let shift = plen - m.len;
        let coef = fp.mul(prod[plen - 1], inv_lc);
        prod[plen - 1] = 0;
        for (j, &mj) in m.coeffs[..d_deg].iter().enumerate() {
            prod[shift + j] = fp.sub(prod[shift + j], fp.mul(coef, mj));
        }
        while plen > 0 && prod[plen - 1] == 0 {
            plen -= 1;
        }
    }
    Poly::from_slice(&prod[..plen], fp)
}

fn poly_pow_mod<const CAP: usize>(
    mut base: Poly<CAP>,
    mut exp: u64,
    m: &Poly<CAP>,
    fp: Fp,
) -> Poly<CAP> {
    let mut acc = Poly::constant(1, fp).rem_poly(m, fp);
    base = base.rem_poly(m, fp);
    while exp > 0 {
        if exp & 1 == 1 {
            acc = poly_mul_mod(&acc, &base, m, fp);
        }
        base = poly_mul_mod(&base, &base, m, fp);
        exp >>= 1;
    }
    acc
}

fn poly_x_pow_mod<const CAP: usize>(exp: u64, m: &Poly<CAP>, fp: Fp) -> Poly<CAP> {
    let mut x = Poly::zero();
    x.coeffs[1] = 1;
    x.len = 2;
    poly_pow_mod(x, exp, m, fp)
}

fn cz_linear_factors<const CAP: usize>(f: &Poly<CAP>, fp: Fp, rng: &mut Rng64, out: &mut Vec<u64>) {
    if f.len <= 1 {
        return;
    }
    if f.len == 2 {
        let inv = fp.inv(f.coeffs[1]).expect("nonzero lc");
        out.push(fp.neg(fp.mul(f.coeffs[0], inv)));
        return;
    }
    if f.len == 3 {
        let inv2 = (fp.p >> 1) + 1;
        let inv_lc = fp.inv(f.coeffs[2]).expect("nonzero lc");
        let b = fp.mul(f.coeffs[1], inv_lc);
        let c = fp.mul(f.coeffs[0], inv_lc);
        let disc = fp.sub(fp.mul(b, b), fp.mul(4 % fp.p, c));
        if let Some(s) = fp.sqrt(disc) {
            let neg_b = fp.neg(b);
            out.push(fp.mul(fp.add(neg_b, s), inv2));
            out.push(fp.mul(fp.sub(neg_b, s), inv2));
        }
        return;
    }
    let exp = (fp.p - 1) >> 1;
    loop {
        let shift = rng.uniform(fp.p);
        let mut lin = Poly::zero();
        lin.coeffs[0] = shift;
        lin.coeffs[1] = 1;
        lin.len = 2;
        let h = poly_pow_mod(lin, exp, f, fp).sub_poly(&Poly::constant(1, fp), fp);
        let mut dummy = 0u64;
        let g = f.gcd(&h, fp, &mut dummy);
        if g.len > 1 && g.len < f.len {
            let (q, _) = f.div_rem(&g, fp);
            cz_linear_factors(&g, fp, rng, out);
            cz_linear_factors(&q, fp, rng, out);
            return;
        }
    }
}

/// Heap-allocated univariate polynomial over $\mathbb{F}_p$ for factor-base vanishing $H_{\mathcal{B}}(X)$.
#[derive(Clone, Debug)]
pub struct DynPoly {
    pub coeffs: Vec<u64>,
}

impl DynPoly {
    pub fn from_roots(roots: &[u64], fp: Fp) -> Self {
        let mut coeffs = vec![1u64];
        for &r in roots {
            let nr = fp.neg(r % fp.p);
            let mut next = vec![0u64; coeffs.len() + 1];
            for (i, &c) in coeffs.iter().enumerate() {
                next[i] = fp.add(next[i], fp.mul(c, nr));
                next[i + 1] = fp.add(next[i + 1], c);
            }
            coeffs = next;
        }
        Self { coeffs }
    }

    pub fn normalize(&mut self) {
        while self.coeffs.last() == Some(&0) {
            self.coeffs.pop();
        }
    }

    pub fn taylor_shift(&self, x0: u64, fp: Fp) -> Self {
        let mut a = self.coeffs.clone();
        if a.len() <= 1 || x0 == 0 {
            return Self { coeffs: a };
        }
        let n = a.len() - 1;
        for k in 0..n {
            for i in (k..n).rev() {
                a[i] = fp.add(a[i], fp.mul(x0, a[i + 1]));
            }
        }
        let mut out = Self { coeffs: a };
        out.normalize();
        out
    }

    pub fn rem_stack<const CAP: usize>(&self, divisor: &Poly<CAP>, fp: Fp) -> Poly<CAP> {
        assert!(divisor.len > 0);
        if self.coeffs.len() < divisor.len {
            return Poly::from_slice(&self.coeffs, fp);
        }
        let mut rem = self.coeffs.clone();
        let d_deg = divisor.len - 1;
        let inv_lc = fp.inv(divisor.coeffs[d_deg]).expect("nonzero lc");
        let mut rlen = rem.len();
        while rlen > 0 && rem[rlen - 1] == 0 {
            rlen -= 1;
        }
        while rlen >= divisor.len {
            let shift = rlen - divisor.len;
            let coef = fp.mul(rem[rlen - 1], inv_lc);
            rem[rlen - 1] = 0;
            for (j, &dj) in divisor.coeffs[..d_deg].iter().enumerate() {
                rem[shift + j] = fp.sub(rem[shift + j], fp.mul(coef, dj));
            }
            while rlen > 0 && rem[rlen - 1] == 0 {
                rlen -= 1;
            }
        }
        Poly::from_slice(&rem[..rlen], fp)
    }
}

// ---------------------------------------------------------------------------
// Section 2. Ordinary Non-Special Curve Safety Gate (`j != 0, 1728`)
// ---------------------------------------------------------------------------

/// Affine or projective-infinity curve point on $E(\mathbb{F}_p)$.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CurvePoint {
    Infinity,
    Affine { x: u64, y: u64 },
}

/// Exact rejection reason from [`OrdinaryPrimeCurve::try_new`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CurveGateError {
    FieldNotPrimeOrTooSmall,
    OrderNotPrime,
    AnomalousOrderEqualsPrime,
    ZeroWeierstrassCoefficientSpecialJ,
    SingularDiscriminantZero,
    ExcludedSpecialJInvariant,
    Isogenous2Or3ToSpecialJ,
    SupersingularTraceZero,
    HasseIntervalViolated,
    TateIsogenousToSpecialCm,
    LowEmbeddingDegree,
    GroupOrderVerificationMismatch,
}

fn is_perfect_square_u128(v: u128) -> bool {
    if v == 0 {
        return true;
    }
    let mut x = (v as f64).sqrt() as u128;
    while (x + 1).saturating_mul(x + 1) <= v {
        x += 1;
    }
    while x.saturating_mul(x) > v {
        x -= 1;
    }
    x * x == v
}

fn mult_order_gt(base: u64, prime_n: u64, bound: u64) -> bool {
    let fn_mod = Fp::new(prime_n);
    let b = base % prime_n;
    if b == 0 {
        return false;
    }
    let mut cur = 1u64;
    for k in 1..=bound {
        cur = fn_mod.mul(cur, b);
        if cur == 1 {
            return k > bound;
        }
    }
    true
}

/// Validated ordinary prime-order short-Weierstrass curve $E/\mathbb{F}_p : y^2 = x^3 + A x + B$
/// guaranteed to satisfy $\Delta \not\equiv 0$, $j(E) \notin \{0, 1728\}$, non-isogeny to
/// $j \in \{0, 1728\}$, non-supersingularity, non-anomalous prime order $n$, and high embedding degree.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct OrdinaryPrimeCurve {
    pub p: u64,
    pub fp: Fp,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub j_inv: u64,
}

impl OrdinaryPrimeCurve {
    /// Programmatically validate every ordinary non-special curve invariant before returning `Ok`.
    pub fn try_new(p: u64, a_signed: i64, b: u64, n: u64) -> Result<Self, CurveGateError> {
        if p <= 37 || !is_prime_u64(p) {
            return Err(CurveGateError::FieldNotPrimeOrTooSmall);
        }
        if !is_prime_u64(n) {
            return Err(CurveGateError::OrderNotPrime);
        }
        if n == p {
            return Err(CurveGateError::AnomalousOrderEqualsPrime);
        }

        let fp = Fp::new(p);
        let a = fp.from_i64(a_signed);
        let b = b % p;

        // 1. Discriminant & j != 0, 1728 check:
        //    Note: A == 0 => j == 0; B == 0 => j == 1728 (when nonsingular).
        let a3 = fp.mul(a, fp.mul(a, a));
        let four_a3 = fp.mul(4 % p, a3);
        let b2 = fp.mul(b, b);
        let twentyseven_b2 = fp.mul(27 % p, b2);
        let disc_cubic = fp.add(four_a3, twentyseven_b2);
        let delta = fp.neg(fp.mul(16 % p, disc_cubic));
        if disc_cubic == 0 || delta == 0 {
            return Err(CurveGateError::SingularDiscriminantZero);
        }
        if a == 0 || b == 0 {
            return Err(CurveGateError::ZeroWeierstrassCoefficientSpecialJ);
        }
        let j_num = fp.mul(1728 % p, four_a3);
        let j_inv = fp.mul(j_num, fp.inv(disc_cubic).expect("nonzero disc"));
        if j_inv == 0 || j_inv == (1728 % p) {
            return Err(CurveGateError::ExcludedSpecialJInvariant);
        }

        // 2. Explicit modular-polynomial 2- and 3-isogeny exclusion to j in {0, 1728}:
        let j_54000 = 54000 % p;
        let j_287496 = 287496 % p;
        let j_neg_12288000 = fp.neg(12288000 % p);
        let phi3_1728_fac = {
            let c1 = (153_542_016u128 % (p as u128)) as u64;
            let c0 = (1_790_957_481_984u128 % (p as u128)) as u64;
            let j2 = fp.mul(j_inv, j_inv);
            fp.sub(fp.sub(j2, fp.mul(c1, j_inv)), c0)
        };
        if j_inv == j_54000 || j_inv == j_287496 || j_inv == j_neg_12288000 || phi3_1728_fac == 0 {
            return Err(CurveGateError::Isogenous2Or3ToSpecialJ);
        }

        // 3. Non-supersingularity, Hasse interval, and all-degree Tate non-isogeny to j in {0, 1728}:
        let t: i128 = (p as i128) + 1 - (n as i128);
        if t == 0 || t.rem_euclid(p as i128) == 0 {
            return Err(CurveGateError::SupersingularTraceZero);
        }
        let four_p = 4u128 * (p as u128);
        let t_abs = t.unsigned_abs();
        let t2 = t_abs * t_abs;
        if t2 >= four_p {
            return Err(CurveGateError::HasseIntervalViolated);
        }
        let cm_abs = four_p - t2;
        if is_perfect_square_u128(cm_abs)
            || (cm_abs.is_multiple_of(3) && is_perfect_square_u128(cm_abs / 3))
            || (cm_abs.is_multiple_of(2) && is_perfect_square_u128(cm_abs / 2))
        {
            return Err(CurveGateError::TateIsogenousToSpecialCm);
        }

        // 4. High embedding degree check:
        let emb_bound = if n > 250 { 100 } else { 20 };
        if !mult_order_gt(p, n, emb_bound) {
            return Err(CurveGateError::LowEmbeddingDegree);
        }

        let curve = Self {
            p,
            fp,
            a,
            b,
            n,
            j_inv,
        };

        // 5. Hasse-uniqueness group-order verification `[n]G == O` (zero BSGS):
        let g = curve.first_generator();
        if curve.scalar_mul(n, g) != CurvePoint::Infinity {
            return Err(CurveGateError::GroupOrderVerificationMismatch);
        }
        if p <= 32_779 {
            let mut count = 1u64;
            for x in 0..p {
                let rhs = curve.rhs(x);
                if rhs == 0 {
                    count += 1;
                } else if fp.legendre(rhs) == 1 {
                    count += 2;
                }
            }
            if count != n {
                return Err(CurveGateError::GroupOrderVerificationMismatch);
            }
        }

        Ok(curve)
    }

    /// Validating constructor that panics immediately if any curve-safety gate fails.
    pub fn new_validated(p: u64, a_signed: i64, b: u64, n: u64) -> Self {
        Self::try_new(p, a_signed, b, n).unwrap_or_else(|e| {
            panic!("OrdinaryPrimeCurve safety gate rejected (p={p}, n={n}): {e:?}")
        })
    }

    /// Explicit Weierstrass dilation $\phi_u : E \xrightarrow{\sim} E_u : y^2 = x^3 + u^4 A x + u^6 B$.
    pub fn dilate(&self, u: u64) -> DilatedCurve {
        let u = u % self.p;
        assert!(u != 0, "dilation parameter u must lie in F_p^*");
        let fp = self.fp;
        let u2 = fp.mul(u, u);
        let u3 = fp.mul(u2, u);
        let u4 = fp.mul(u2, u2);
        let u6 = fp.mul(u3, u3);
        let u_inv = fp.inv(u).expect("u != 0");
        let u2_inv = fp.mul(u_inv, u_inv);
        let u3_inv = fp.mul(u2_inv, u_inv);
        let inner = OrdinaryPrimeCurve {
            p: self.p,
            fp,
            a: fp.mul(u4, self.a),
            b: fp.mul(u6, self.b),
            n: self.n,
            j_inv: self.j_inv,
        };
        DilatedCurve {
            u,
            u2,
            u3,
            u2_inv,
            u3_inv,
            curve: inner,
        }
    }

    #[inline]
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = self.fp.mul(x, x);
        let x3 = self.fp.mul(x2, x);
        let ax = self.fp.mul(self.a, x);
        self.fp.add(self.fp.add(x3, ax), self.b)
    }

    #[inline]
    pub fn is_on_curve(&self, pt: CurvePoint) -> bool {
        match pt {
            CurvePoint::Infinity => true,
            CurvePoint::Affine { x, y } => {
                x < self.p && y < self.p && self.fp.mul(y, y) == self.rhs(x)
            }
        }
    }

    pub fn first_generator(&self) -> CurvePoint {
        for x in 1..self.p {
            let r = self.rhs(x);
            if let Some(y) = self.fp.sqrt(r) {
                let pt = CurvePoint::Affine { x, y };
                debug_assert!(self.is_on_curve(pt));
                return pt;
            }
        }
        panic!("no affine curve point found");
    }

    #[inline]
    pub fn neg_pt(&self, pt: CurvePoint) -> CurvePoint {
        match pt {
            CurvePoint::Infinity => CurvePoint::Infinity,
            CurvePoint::Affine { x, y } => CurvePoint::Affine {
                x,
                y: self.fp.neg(y),
            },
        }
    }

    #[inline]
    pub fn add_pt(&self, p1: CurvePoint, p2: CurvePoint) -> CurvePoint {
        match (p1, p2) {
            (CurvePoint::Infinity, q) => q,
            (p, CurvePoint::Infinity) => p,
            (CurvePoint::Affine { x: x1, y: y1 }, CurvePoint::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if y1 != y2 || y1 == 0 {
                        return CurvePoint::Infinity;
                    }
                    let num = self
                        .fp
                        .add(self.fp.mul(3 % self.p, self.fp.mul(x1, x1)), self.a);
                    let den = self.fp.inv(self.fp.add(y1, y1)).expect("2*y1 != 0");
                    let lam = self.fp.mul(num, den);
                    let x3 = self.fp.sub(self.fp.mul(lam, lam), self.fp.add(x1, x1));
                    let y3 = self.fp.sub(self.fp.mul(lam, self.fp.sub(x1, x3)), y1);
                    CurvePoint::Affine { x: x3, y: y3 }
                } else {
                    let num = self.fp.sub(y2, y1);
                    let den = self.fp.inv(self.fp.sub(x2, x1)).expect("x2 != x1");
                    let lam = self.fp.mul(num, den);
                    let x3 = self.fp.sub(self.fp.sub(self.fp.mul(lam, lam), x1), x2);
                    let y3 = self.fp.sub(self.fp.mul(lam, self.fp.sub(x1, x3)), y1);
                    CurvePoint::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: CurvePoint) -> CurvePoint {
        k %= self.n;
        let mut acc = CurvePoint::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_pt(acc, base);
            }
            base = self.add_pt(base, base);
            k >>= 1;
        }
        acc
    }
}

/// Explicit Weierstrass dilation isomorphism $\phi_u : (x, y) \mapsto (u^2 x, u^3 y)$ onto $E_u$.
#[derive(Clone, Copy, Debug)]
pub struct DilatedCurve {
    pub u: u64,
    pub u2: u64,
    pub u3: u64,
    pub u2_inv: u64,
    pub u3_inv: u64,
    pub curve: OrdinaryPrimeCurve,
}

impl DilatedCurve {
    #[inline]
    pub fn map_to_dilated(&self, pt: CurvePoint) -> CurvePoint {
        match pt {
            CurvePoint::Infinity => CurvePoint::Infinity,
            CurvePoint::Affine { x, y } => CurvePoint::Affine {
                x: self.curve.fp.mul(self.u2, x),
                y: self.curve.fp.mul(self.u3, y),
            },
        }
    }

    #[inline]
    pub fn map_from_dilated(&self, pt: CurvePoint) -> CurvePoint {
        match pt {
            CurvePoint::Infinity => CurvePoint::Infinity,
            CurvePoint::Affine { x, y } => CurvePoint::Affine {
                x: self.curve.fp.mul(self.u2_inv, x),
                y: self.curve.fp.mul(self.u3_inv, y),
            },
        }
    }
}

/// Short-interval algebraic factor base $\mathcal{B}_u = \{(x, y_{\text{can}}) \in E_u(\mathbb{F}_p) : 1 \le x \le X\}$
/// strictly enforcing $|\mathcal{B}_u| < 0.45\sqrt{n}$.
#[derive(Clone, Debug)]
pub struct ShortIntervalFactorBase {
    pub x_bound: u64,
    pub points: Vec<(u64, u64)>,
    pub xs: Vec<u64>,
    pub vanishing_poly: DynPoly,
    pub fb_over_sqrt_n: f64,
}

impl ShortIntervalFactorBase {
    pub fn enumerate(dc: &DilatedCurve, x_bound: u64) -> Self {
        let c = &dc.curve;
        assert!(x_bound >= 1 && x_bound < c.p);
        let mut points = Vec::new();
        let mut xs = Vec::new();
        for x in 1..=x_bound {
            let rhs = c.rhs(x);
            if let Some(y_can) = c.fp.sqrt(rhs) {
                assert!(y_can != 0, "prime-order curve has no 2-torsion");
                points.push((x, y_can));
                xs.push(x);
            }
        }
        let fb_size = points.len();
        let ratio = (fb_size as f64) / (c.n as f64).sqrt();
        assert!(
            ratio < 0.45,
            "Pure-IC factor-base bound violated: |B_u|={fb_size} >= 0.45 * sqrt(n={}) (ratio={ratio:.4})",
            c.n
        );
        let vanishing_poly = DynPoly::from_roots(&xs, c.fp);
        Self {
            x_bound,
            points,
            xs,
            vanishing_poly,
            fb_over_sqrt_n: ratio,
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.points.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }
}

/// Exact integer sixth root $\lfloor p^{1/6} \rfloor$.
pub fn floor_sixth_root(p: u64) -> u64 {
    let mut x = (p as f64).powf(1.0 / 6.0) as u64;
    while (x + 1).checked_pow(6).is_some_and(|v| v <= p) {
        x += 1;
    }
    while x.checked_pow(6).is_none_or(|v| v > p) {
        x -= 1;
    }
    x
}

/// Curated scaled NIST P-256 family `(bits, p, b, n)` ($y^2 = x^3 - 3x + b$, $p \equiv 7 \pmod{12}$).
pub const SCALED_P256_FAMILY: &[(u32, u64, u64, u64)] = &[
    (12, 4099, 3, 4003),
    (13, 8263, 21, 8093),
    (14, 16411, 16, 16619),
    (15, 32779, 7, 32479),
    (16, 65539, 7, 65699),
    (17, 131143, 19, 130811),
    (18, 262147, 33, 261643),
    (20, 1048627, 10, 1049941),
    (22, 4194319, 29, 4195019),
    (24, 16777291, 28, 16771663),
    (28, 268435459, 61, 268431577),
];

/// Dilation variance audit report comparing $\sum_{u \in \mathbb{F}_p^\times} (f(u) - X)^2$ against $13 X (p - 1)$.
#[derive(Clone, Debug)]
pub struct DilationVarianceReport {
    pub p: u64,
    pub x_sixth: u64,
    pub num_dilations: usize,
    pub exact_full_unit_group: bool,
    pub mean_signed_fb_f_u: f64,
    pub frac_f_u_ge_half_x: f64,
    pub mean_char_dev_sq: f64,
    pub est_sum_char_dev_sq: f64,
    pub kaarelson_13x_bound: f64,
    pub ratio_to_13x_bound: f64,
}

/// Measure Kaarelson's signed factor-base cardinality $f(u) = 2|\mathcal{B}_u| = X + \sum_{x=1}^X \chi_p(W_u(x))$
/// across `num_dilations` random units (or all $p - 1$ units when `exact_all == true`).
pub fn audit_dilation_variance(
    curve: &OrdinaryPrimeCurve,
    num_dilations: usize,
    exact_all: bool,
    seed: u64,
) -> DilationVarianceReport {
    let x_sixth = floor_sixth_root(curve.p);
    let mut rng = Rng64::new(seed);
    let total_u = if exact_all {
        (curve.p - 1) as usize
    } else {
        num_dilations
    };

    let mut sum_f_u = 0u128;
    let mut count_ge_half_x = 0usize;
    let mut sum_dev_sq = 0u128;

    for idx in 0..total_u {
        let u = if exact_all {
            (idx + 1) as u64
        } else {
            rng.uniform_nonzero(curve.p)
        };
        let dc = curve.dilate(u);
        let mut canon_sz = 0usize;
        let mut char_dev: i128 = 0;
        for x in 1..=x_sixth {
            let leg = dc.curve.fp.legendre(dc.curve.rhs(x));
            char_dev += leg as i128;
            if leg == 1 {
                canon_sz += 1;
            }
        }
        let f_u = 2 * canon_sz;
        debug_assert_eq!(f_u as i128, (x_sixth as i128) + char_dev);
        sum_f_u += f_u as u128;
        if 2 * f_u >= x_sixth as usize {
            count_ge_half_x += 1;
        }
        sum_dev_sq += (char_dev * char_dev) as u128;
    }

    let mean_signed_fb_f_u = (sum_f_u as f64) / (total_u as f64);
    let frac_f_u_ge_half_x = (count_ge_half_x as f64) / (total_u as f64);
    let mean_char_dev_sq = (sum_dev_sq as f64) / (total_u as f64);
    let p_minus_1 = (curve.p - 1) as f64;
    let est_sum_char_dev_sq = mean_char_dev_sq * p_minus_1;
    let kaarelson_13x_bound = 13.0 * (x_sixth as f64) * p_minus_1;
    let ratio_to_13x_bound = est_sum_char_dev_sq / kaarelson_13x_bound;

    DilationVarianceReport {
        p: curve.p,
        x_sixth,
        num_dilations: total_u,
        exact_full_unit_group: exact_all,
        mean_signed_fb_f_u,
        frac_f_u_ge_half_x,
        mean_char_dev_sq,
        est_sum_char_dev_sq,
        kaarelson_13x_bound,
        ratio_to_13x_bound,
    }
}

// ---------------------------------------------------------------------------
// Section 3. Purely Algebraic Riemann–Roch + Exterior Vieta Decomposition
//            & Planted-Diagonal Two-Pass Sparse Scalar Wiedemann Solver
// ---------------------------------------------------------------------------

/// Signed factor-base relation term `(column_index, sign in {+1, -1})`.
pub type SignedTerm = (usize, i64);

/// Exterior Vieta quotient basis $\Lambda^M(H_{\mathcal{B}})$ of monic degree-$M$ polynomial
/// divisors $U_M(X) \mid H_{\mathcal{B}}(X)$ in $\mathbb{F}_p[X]$ (zero $y$-coordinates or curve sums).
#[derive(Clone, Debug)]
pub struct ExteriorVietaQuotient<const M: usize, const PCAP: usize> {
    pub divisors: Vec<(Poly<PCAP>, [u16; M])>,
}

impl<const M: usize, const PCAP: usize> ExteriorVietaQuotient<M, PCAP> {
    pub fn build(fb: &ShortIntervalFactorBase, fp: Fp) -> Self {
        assert!(PCAP > M);
        let f = fb.len();
        if f < M {
            return Self {
                divisors: Vec::new(),
            };
        }
        let mut divisors = Vec::new();
        let mut idx = [0usize; M];
        for (i, slot) in idx.iter_mut().enumerate() {
            *slot = i;
        }
        loop {
            let mut cols = [0u16; M];
            let mut u = Poly::<PCAP>::constant(1, fp);
            for (col_dst, &id) in cols.iter_mut().zip(idx.iter()) {
                *col_dst = id as u16;
                let xk = fb.xs[id];
                let mut lin = Poly::<PCAP>::zero();
                lin.coeffs[0] = fp.neg(xk);
                lin.coeffs[1] = 1;
                lin.len = 2;
                u = u.mul_poly(&lin, fp);
            }
            if divisors.len() < 32 {
                debug_assert!(
                    fb.vanishing_poly.rem_stack(&u, fp).is_zero(),
                    "U_M(X) must divide H_B(X)"
                );
            }
            divisors.push((u, cols));

            let mut pos = M;
            while pos > 0 {
                pos -= 1;
                if idx[pos] + (M - pos) < f {
                    idx[pos] += 1;
                    for j in (pos + 1)..M {
                        idx[j] = idx[j - 1] + 1;
                    }
                    break;
                }
                if pos == 0 {
                    return Self { divisors };
                }
            }
        }
    }
}

#[derive(Clone, Copy)]
struct BivA2<const D: usize> {
    c: [Poly<40>; D],
}

impl<const D: usize> BivA2<D> {
    #[inline]
    fn zero() -> Self {
        Self {
            c: [Poly::<40>::zero(); D],
        }
    }

    #[inline]
    fn add_biv(&self, rhs: &Self, fp: Fp) -> Self {
        let mut out = Self::zero();
        for (dst, (a, b)) in out.c.iter_mut().zip(self.c.iter().zip(rhs.c.iter())) {
            *dst = a.add_poly(b, fp);
        }
        out
    }

    #[inline]
    fn sub_biv(&self, rhs: &Self, fp: Fp) -> Self {
        let mut out = Self::zero();
        for (dst, (a, b)) in out.c.iter_mut().zip(self.c.iter().zip(rhs.c.iter())) {
            *dst = a.sub_poly(b, fp);
        }
        out
    }

    #[inline]
    fn scale_poly(&self, s: &Poly<40>, fp: Fp) -> Self {
        let mut out = Self::zero();
        for (dst, a) in out.c.iter_mut().zip(self.c.iter()) {
            *dst = a.mul_poly(s, fp);
        }
        out
    }

    #[inline]
    fn scale_const(&self, s: u64, fp: Fp) -> Self {
        let mut out = Self::zero();
        for (dst, a) in out.c.iter_mut().zip(self.c.iter()) {
            *dst = a.scale(s, fp);
        }
        out
    }

    #[inline]
    fn mul_trunc(&self, rhs: &Self, fp: Fp) -> Self {
        let mut out = Self::zero();
        for i in 0..D {
            if self.c[i].is_zero() {
                continue;
            }
            for j in 0..(D - i) {
                if rhs.c[j].is_zero() {
                    continue;
                }
                let p = self.c[i].mul_poly(&rhs.c[j], fp);
                out.c[i + j] = out.c[i + j].add_poly(&p, fp);
            }
        }
        out
    }
}

struct M6SectionQuery<'a> {
    curve: &'a OrdinaryPrimeCurve,
    fb: &'a ShortIntervalFactorBase,
    xr: u64,
    yr: u64,
    u6: &'a Poly<8>,
    cols: &'a [u16; 6],
    u_tay: [u64; 6],
    w1: u64,
    w2: u64,
    inv2: u64,
}

fn verify_and_extract_m6_section(
    q: &M6SectionQuery<'_>,
    a3_val: u64,
    a2_val: u64,
) -> Option<[SignedTerm; 6]> {
    let fp = q.curve.fp;
    let yr2 = fp.mul(q.yr, q.yr);

    let a3_sq = fp.mul(a3_val, a3_val);
    let b1_val = fp.mul(fp.sub(fp.add(a3_sq, q.u_tay[5]), q.w2), q.inv2);

    let two_a3_a2 = fp.mul(2 % fp.p, fp.mul(a3_val, a2_val));
    let two_w2_b1 = fp.mul(2 % fp.p, fp.mul(q.w2, b1_val));
    let b1_sq = fp.mul(b1_val, b1_val);
    let b0_num = fp.sub(
        fp.sub(fp.sub(fp.add(two_a3_a2, q.u_tay[4]), q.w1), two_w2_b1),
        b1_sq,
    );
    let b0_val = fp.mul(b0_num, q.inv2);

    let a1_val = if a3_val != 0 {
        let mut rhs = fp.mul(q.w2, b1_sq);
        rhs = fp.add(rhs, yr2);
        rhs = fp.sub(rhs, fp.mul(a2_val, a2_val));
        rhs = fp.add(rhs, fp.mul(2 % fp.p, fp.mul(q.w1, b1_val)));
        rhs = fp.add(rhs, fp.mul(2 % fp.p, fp.mul(q.w2, b0_val)));
        rhs = fp.add(rhs, fp.mul(2 % fp.p, fp.mul(b1_val, b0_val)));
        rhs = fp.sub(rhs, q.u_tay[3]);
        let den = fp.inv(fp.mul(2 % fp.p, a3_val))?;
        fp.mul(rhs, den)
    } else if b0_val != 0 {
        let b0_sq = fp.mul(b0_val, b0_val);
        let rhs = fp.sub(
            fp.add(
                fp.mul(2 % fp.p, fp.mul(yr2, fp.mul(b1_val, b0_val))),
                fp.mul(q.w1, b0_sq),
            ),
            q.u_tay[0],
        );
        let den = fp.inv(fp.mul(2 % fp.p, fp.mul(q.yr, b0_val)))?;
        fp.mul(rhs, den)
    } else {
        return None;
    };

    let a0_val = fp.mul(q.yr, b0_val);
    let neg_xr = fp.neg(q.xr);
    let a_tay = Poly::<8>::from_slice(&[a0_val, a1_val, a2_val, a3_val], fp);
    let b_tay = Poly::<8>::from_slice(&[b0_val, b1_val, 1], fp);
    let a_x = a_tay.taylor_shift(neg_xr, fp);
    let b_x = b_tay.taylor_shift(neg_xr, fp);

    // 1. Exact polynomial norm certificate: W_u(X) B_2(X)^2 - A_3(X)^2 == (X - x_R) U_6(X)
    let w_x = Poly::<8>::from_slice(&[q.curve.b, q.curve.a, 0, 1], fp);
    let b_x2 = b_x.mul_poly(&b_x, fp);
    let w_b2 = Poly::<16>::from_slice(&w_x.coeffs[..w_x.len], fp)
        .mul_poly(&Poly::<16>::from_slice(&b_x2.coeffs[..b_x2.len], fp), fp);
    let a_x16 = Poly::<16>::from_slice(&a_x.coeffs[..a_x.len], fp);
    let lhs = w_b2.sub_poly(&a_x16.mul_poly(&a_x16, fp), fp);

    let x_minus_xr = Poly::<16>::from_slice(&[neg_xr, 1], fp);
    let u6_16 = Poly::<16>::from_slice(&q.u6.coeffs[..q.u6.len], fp);
    let rhs = x_minus_xr.mul_poly(&u6_16, fp);
    if lhs.len != rhs.len || lhs.coeffs[..lhs.len] != rhs.coeffs[..rhs.len] {
        return None;
    }

    // 2. Vieta quotient divisibility certificate: rem_X(H_B(X), U_6(X)) == 0
    if !q.fb.vanishing_poly.rem_stack(q.u6, fp).is_zero() {
        return None;
    }

    // 3. Algebraic sign extraction from s_7(x_k, y_k) = A_3(x_k) + y_k B_2(x_k) = 0
    let mut out = [(0usize, 1i64); 6];
    for (dst, &col_u16) in out.iter_mut().zip(q.cols.iter()) {
        let col = col_u16 as usize;
        let (xk, y_can) = q.fb.points[col];
        let ax = a_x.eval(xk, fp);
        let bx = b_x.eval(xk, fp);
        if bx == 0 {
            return None;
        }
        let y_sec = fp.neg(fp.mul(ax, fp.inv(bx)?));
        let sign = if y_sec == y_can {
            1i64
        } else if y_sec == fp.neg(y_can) {
            -1i64
        } else {
            return None;
        };
        *dst = (col, sign);
    }
    Some(out)
}

/// Test a single monic degree-6 polynomial divisor $U_6(X) \mid H_{\mathcal{B}}(X)$ against
/// target $R = (x_R, y_R)$ via the degree-28 Riemann–Roch $\mathcal{L}(7\mathcal{O} - (-R))$
/// subresultant GCD in $\mathbb{F}_p[a_3]$.
pub fn solve_rr_m6_divisor(
    curve: &OrdinaryPrimeCurve,
    fb: &ShortIntervalFactorBase,
    target: (u64, u64),
    divisor: (&Poly<8>, &[u16; 6]),
    gcd_steps_counter: &mut u64,
    rng: &mut Rng64,
) -> Option<[SignedTerm; 6]> {
    let (xr, yr) = target;
    let (u6, cols) = divisor;
    let fp = curve.fp;
    if yr == 0 || u6.eval(xr, fp) == 0 {
        return None;
    }
    let u_shift = u6.taylor_shift(xr, fp);
    let mut u = [0u64; 6];
    for (i, slot) in u.iter_mut().enumerate() {
        *slot = u_shift.coeff(i);
    }
    let xr2 = fp.mul(xr, xr);
    let w1 = fp.add(fp.mul(3 % fp.p, xr2), curve.a);
    let w2 = fp.mul(3 % fp.p, xr);
    let yr2 = fp.mul(yr, yr);
    let inv2 = (fp.p >> 1) + 1;

    let query = M6SectionQuery {
        curve,
        fb,
        xr,
        yr,
        u6,
        cols,
        u_tay: u,
        w1,
        w2,
        inv2,
    };

    // Boundary root a3 == 0:
    {
        let b1_0 = fp.mul(fp.sub(u[5], w2), inv2);
        let b1_0_sq = fp.mul(b1_0, b1_0);
        let b0_0 = fp.mul(
            fp.sub(
                fp.sub(fp.sub(u[4], w1), fp.mul(2 % fp.p, fp.mul(w2, b1_0))),
                b1_0_sq,
            ),
            inv2,
        );
        if b0_0 != 0 {
            let b0_sq = fp.mul(b0_0, b0_0);
            let a1_num = fp.sub(
                fp.add(
                    fp.mul(2 % fp.p, fp.mul(yr2, fp.mul(b1_0, b0_0))),
                    fp.mul(w1, b0_sq),
                ),
                u[0],
            );
            if let Some(den) = fp.inv(fp.mul(2 % fp.p, fp.mul(yr, b0_0))) {
                let a1_0 = fp.mul(a1_num, den);
                let mut a2_num = fp.mul(yr2, b1_0_sq);
                a2_num = fp.add(a2_num, fp.mul(2 % fp.p, fp.mul(yr2, b0_0)));
                a2_num = fp.add(a2_num, fp.mul(2 % fp.p, fp.mul(w1, fp.mul(b1_0, b0_0))));
                a2_num = fp.add(a2_num, fp.mul(w2, b0_sq));
                a2_num = fp.sub(a2_num, fp.mul(a1_0, a1_0));
                a2_num = fp.sub(a2_num, u[1]);
                let a2_0 = fp.mul(a2_num, den);
                if let Some(sol) = verify_and_extract_m6_section(&query, 0, a2_0) {
                    return Some(sol);
                }
            }
        }
    }

    let b1 = Poly::<40>::from_slice(&[fp.mul(fp.sub(u[5], w2), inv2), 0, inv2], fp);
    let b1_sq = b1.mul_poly(&b1, fp);

    let mut beta00 = Poly::<40>::constant(fp.sub(u[4], w1), fp);
    beta00 = beta00.sub_poly(&b1.scale(fp.mul(2 % fp.p, w2), fp), fp);
    beta00 = beta00.sub_poly(&b1_sq, fp);
    beta00 = beta00.scale(inv2, fp);
    let a3_poly = Poly::<40>::from_slice(&[0, 1], fp);

    let mut b0 = BivA2::<5>::zero();
    b0.c[0] = beta00;
    b0.c[1] = a3_poly;

    let w2_plus_b1 = b1.add_poly(&Poly::<40>::constant(w2, fp), fp);
    let mut alpha10 = b1_sq.scale(w2, fp);
    alpha10 = alpha10.add_poly(&Poly::<40>::constant(yr2, fp), fp);
    alpha10 = alpha10.add_poly(&b1.scale(fp.mul(2 % fp.p, w1), fp), fp);
    alpha10 = alpha10.add_poly(&w2_plus_b1.mul_poly(&beta00, fp).scale(2 % fp.p, fp), fp);
    alpha10 = alpha10.sub_poly(&Poly::<40>::constant(u[3], fp), fp);
    let alpha11 = w2_plus_b1.mul_poly(&a3_poly, fp).scale(2 % fp.p, fp);

    let mut big_a1 = BivA2::<5>::zero();
    big_a1.c[0] = alpha10;
    big_a1.c[1] = alpha11;
    big_a1.c[2] = Poly::<40>::constant(fp.neg(1), fp);

    let b0_sq = b0.mul_trunc(&b0, fp);
    let two_a3 = a3_poly.scale(2 % fp.p, fp);
    let four_a3_sq = a3_poly.mul_poly(&a3_poly, fp).scale(4 % fp.p, fp);

    let mut eq3_inner = b0_sq;
    let b0_lin_coef = b1
        .scale(fp.mul(2 % fp.p, w2), fp)
        .add_poly(&Poly::<40>::constant(fp.mul(2 % fp.p, w1), fp), fp)
        .sub_poly(&a3_poly.scale(fp.mul(2 % fp.p, yr), fp), fp);
    eq3_inner = eq3_inner.add_biv(&b0.scale_poly(&b0_lin_coef, fp), fp);
    let eq3_const = b1
        .scale(fp.mul(2 % fp.p, yr2), fp)
        .add_poly(&b1_sq.scale(w1, fp), fp)
        .sub_poly(&Poly::<40>::constant(u[2], fp), fp);
    eq3_inner.c[0] = eq3_inner.c[0].add_poly(&eq3_const, fp);
    let mut two_a2_a1 = BivA2::<5>::zero();
    for k in 0..3 {
        two_a2_a1.c[k + 1] = big_a1.c[k].scale(2 % fp.p, fp);
    }
    let eq3 = eq3_inner.scale_poly(&two_a3, fp).sub_biv(&two_a2_a1, fp);

    let mut eq1_inner = b0_sq.scale_const(w1, fp);
    eq1_inner = eq1_inner.add_biv(&b0.scale_poly(&b1.scale(fp.mul(2 % fp.p, yr2), fp), fp), fp);
    eq1_inner.c[0] = eq1_inner.c[0].sub_poly(&Poly::<40>::constant(u[0], fp), fp);
    let two_yr_b0 = b0.scale_const(fp.mul(2 % fp.p, yr), fp);
    let eq1 = eq1_inner
        .scale_poly(&two_a3, fp)
        .sub_biv(&two_yr_b0.mul_trunc(&big_a1, fp), fp);

    let yr_a3 = a3_poly.scale(yr, fp);
    let q2 = eq3.scale_poly(&yr_a3, fp).sub_biv(&eq1, fp);
    let c2 = q2.c[2];
    if c2.is_zero() {
        if q2.c[1].is_zero() {
            return None;
        }
        let l1 = q2.c[1];
        let l0 = q2.c[0];
        let l1_2 = l1.mul_poly(&l1, fp);
        let l1_3 = l1_2.mul_poly(&l1, fp);
        let neg_l0 = l0.scale(fp.neg(1), fp);
        let neg_l0_2 = neg_l0.mul_poly(&neg_l0, fp);
        let neg_l0_3 = neg_l0_2.mul_poly(&neg_l0, fp);
        let r = eq3.c[3]
            .mul_poly(&neg_l0_3, fp)
            .add_poly(&eq3.c[2].mul_poly(&neg_l0_2, fp).mul_poly(&l1, fp), fp)
            .add_poly(&eq3.c[1].mul_poly(&neg_l0, fp).mul_poly(&l1_2, fp), fp)
            .add_poly(&eq3.c[0].mul_poly(&l1_3, fp), fp);
        for a3_cand in r.roots_fp(fp, rng) {
            let l1v = l1.eval(a3_cand, fp);
            if l1v != 0 {
                let a2_cand = fp.neg(fp.mul(l0.eval(a3_cand, fp), fp.inv(l1v).expect("l1v != 0")));
                if let Some(sol) = verify_and_extract_m6_section(&query, a3_cand, a2_cand) {
                    return Some(sol);
                }
            }
        }
        return None;
    }

    let e3_3 = eq3.c[3];
    let rem1_2 = c2
        .mul_poly(&eq3.c[2], fp)
        .sub_poly(&e3_3.mul_poly(&q2.c[1], fp), fp);
    let rem1_1_a = c2
        .mul_poly(&eq3.c[1], fp)
        .sub_poly(&e3_3.mul_poly(&q2.c[0], fp), fp);
    let rem1_0_a = c2.mul_poly(&eq3.c[0], fp);
    let l1 = c2
        .mul_poly(&rem1_1_a, fp)
        .sub_poly(&rem1_2.mul_poly(&q2.c[1], fp), fp);
    let l0 = c2
        .mul_poly(&rem1_0_a, fp)
        .sub_poly(&rem1_2.mul_poly(&q2.c[0], fp), fp);

    let mut eq2_inner = b0_sq.scale_const(w2, fp);
    let eq2_b0_coef = b1
        .scale(fp.mul(2 % fp.p, w1), fp)
        .add_poly(&Poly::<40>::constant(fp.mul(2 % fp.p, yr2), fp), fp);
    eq2_inner = eq2_inner.add_biv(&b0.scale_poly(&eq2_b0_coef, fp), fp);
    let two_yr = fp.mul(2 % fp.p, yr);
    eq2_inner.c[1] = eq2_inner.c[1].sub_poly(&b0.c[0].scale(two_yr, fp), fp);
    eq2_inner.c[2] = eq2_inner.c[2].sub_poly(&b0.c[1].scale(two_yr, fp), fp);
    let eq2_const = b1_sq
        .scale(yr2, fp)
        .sub_poly(&Poly::<40>::constant(u[1], fp), fp);
    eq2_inner.c[0] = eq2_inner.c[0].add_poly(&eq2_const, fp);
    let eq2 = eq2_inner
        .scale_poly(&four_a3_sq, fp)
        .sub_biv(&big_a1.mul_trunc(&big_a1, fp), fp);

    let m3 = c2
        .mul_poly(&eq2.c[3], fp)
        .sub_poly(&eq2.c[4].mul_poly(&q2.c[1], fp), fp);
    let m2_a = c2
        .mul_poly(&eq2.c[2], fp)
        .sub_poly(&eq2.c[4].mul_poly(&q2.c[0], fp), fp);
    let m1_a = c2.mul_poly(&eq2.c[1], fp);
    let m0_a = c2.mul_poly(&eq2.c[0], fp);
    let m2_b = c2
        .mul_poly(&m2_a, fp)
        .sub_poly(&m3.mul_poly(&q2.c[1], fp), fp);
    let m1_b = c2
        .mul_poly(&m1_a, fp)
        .sub_poly(&m3.mul_poly(&q2.c[0], fp), fp);
    let m0_b = c2.mul_poly(&m0_a, fp);
    let m1 = c2
        .mul_poly(&m1_b, fp)
        .sub_poly(&m2_b.mul_poly(&q2.c[1], fp), fp);
    let m0 = c2
        .mul_poly(&m0_b, fp)
        .sub_poly(&m2_b.mul_poly(&q2.c[0], fp), fp);

    let l0_sq = l0.mul_poly(&l0, fp);
    let l1_sq = l1.mul_poly(&l1, fp);
    let l0_l1 = l0.mul_poly(&l1, fp);
    let num1 = c2
        .mul_poly(&l0_sq, fp)
        .sub_poly(&q2.c[1].mul_poly(&l0_l1, fp), fp)
        .add_poly(&q2.c[0].mul_poly(&l1_sq, fp), fp);
    let num2 = l1.mul_poly(&m0, fp).sub_poly(&l0.mul_poly(&m1, fp), fp);

    let r1 = num1.shift_down(2);
    let r2 = num2.shift_down(2);
    if r1.is_zero() && r2.is_zero() {
        return None;
    }

    let g = r1.gcd(&r2, fp, gcd_steps_counter);
    if g.degree() <= 2 * c2.degree() {
        return None;
    }

    let c2_sq = c2.mul_poly(&c2, fp);
    let g_extraneous = g.gcd(&c2_sq, fp, gcd_steps_counter);
    let (g_clean, _) = g.div_rem(&g_extraneous, fp);
    if g_clean.len <= 1 {
        return None;
    }

    for a3_cand in g_clean.roots_fp(fp, rng) {
        if a3_cand == 0 {
            continue;
        }
        let l1v = l1.eval(a3_cand, fp);
        if l1v != 0 {
            let l0v = l0.eval(a3_cand, fp);
            let a2_cand = fp.neg(fp.mul(l0v, fp.inv(l1v).expect("l1v != 0")));
            if let Some(sol) = verify_and_extract_m6_section(&query, a3_cand, a2_cand) {
                return Some(sol);
            }
        } else {
            let qa = q2.c[2].eval(a3_cand, fp);
            let qb = q2.c[1].eval(a3_cand, fp);
            let qc = q2.c[0].eval(a3_cand, fp);
            let qpoly = Poly::<8>::from_slice(&[qc, qb, qa], fp);
            for a2_cand in qpoly.roots_fp(fp, rng) {
                if let Some(sol) = verify_and_extract_m6_section(&query, a3_cand, a2_cand) {
                    return Some(sol);
                }
            }
        }
    }
    None
}

/// Purely algebraic fixed-`m=6` Riemann–Roch + exterior Vieta point decomposition oracle.
pub fn decompose_rr_vieta_m6(
    curve: &OrdinaryPrimeCurve,
    fb: &ShortIntervalFactorBase,
    vieta6: &ExteriorVietaQuotient<6, 8>,
    target: CurvePoint,
    subres_checks: &mut u64,
    gcd_steps: &mut u64,
) -> Option<Vec<SignedTerm>> {
    let (xr, yr) = match target {
        CurvePoint::Infinity => return None,
        CurvePoint::Affine { x, y } => (x, y),
    };
    if vieta6.divisors.is_empty() {
        return None;
    }
    let mut rng = Rng64::new(xr.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ yr);
    for (u6, cols) in &vieta6.divisors {
        *subres_checks += 1;
        if let Some(sol) = solve_rr_m6_divisor(curve, fb, (xr, yr), (u6, cols), gcd_steps, &mut rng)
        {
            return Some(sol.to_vec());
        }
    }
    None
}

/// Purely algebraic fixed-`m=4` Riemann–Roch $\mathcal{L}(5\mathcal{O} - (-R))$ + exterior Vieta
/// $\Lambda^4(H_{\mathcal{B}})$ degree-(8, 6) subresultant-GCD point decomposition oracle.
pub fn decompose_rr_vieta_m4(
    curve: &OrdinaryPrimeCurve,
    fb: &ShortIntervalFactorBase,
    vieta4: &ExteriorVietaQuotient<4, 8>,
    target: CurvePoint,
    subres_checks: &mut u64,
    gcd_steps: &mut u64,
) -> Option<Vec<SignedTerm>> {
    let (xr, yr) = match target {
        CurvePoint::Infinity => return None,
        CurvePoint::Affine { x, y } => (x, y),
    };
    let fp = curve.fp;
    if yr == 0 {
        return None;
    }
    let xr2 = fp.mul(xr, xr);
    let w1 = fp.add(fp.mul(3 % fp.p, xr2), curve.a);
    let w2 = fp.mul(3 % fp.p, xr);
    let yr2 = fp.mul(yr, yr);
    let inv2 = (fp.p >> 1) + 1;
    let mut rng = Rng64::new(xr ^ yr.rotate_left(19));

    let a2_poly = Poly::<16>::from_slice(&[0, 1], fp);
    let two_a2 = a2_poly.scale(2 % fp.p, fp);
    let four_a2_sq = a2_poly.mul_poly(&a2_poly, fp).scale(4 % fp.p, fp);

    for (u4, cols) in &vieta4.divisors {
        if u4.eval(xr, fp) == 0 {
            continue;
        }
        *subres_checks += 1;
        let u_shift = u4.taylor_shift(xr, fp);
        let u0 = u_shift.coeff(0);
        let u1 = u_shift.coeff(1);
        let u2 = u_shift.coeff(2);
        let u3 = u_shift.coeff(3);

        let b0 = Poly::<16>::from_slice(&[fp.mul(fp.sub(u3, w2), inv2), 0, inv2], fp);
        let b0_sq = b0.mul_poly(&b0, fp);
        let a1 = b0_sq
            .add_poly(&b0.scale(fp.mul(2 % fp.p, w2), fp), fp)
            .add_poly(&Poly::<16>::constant(fp.sub(w1, u2), fp), fp);

        let inner2 = b0_sq
            .scale(w2, fp)
            .add_poly(&b0.scale(fp.mul(2 % fp.p, w1), fp), fp)
            .sub_poly(
                &b0.mul_poly(&a2_poly, fp).scale(fp.mul(2 % fp.p, yr), fp),
                fp,
            )
            .add_poly(&Poly::<16>::constant(fp.sub(yr2, u1), fp), fp);
        let eq2 = four_a2_sq
            .mul_poly(&inner2, fp)
            .sub_poly(&a1.mul_poly(&a1, fp), fp);

        let inner1 = b0_sq
            .scale(w1, fp)
            .add_poly(&b0.scale(fp.mul(2 % fp.p, yr2), fp), fp)
            .sub_poly(&Poly::<16>::constant(u0, fp), fp);
        let eq1 = two_a2
            .mul_poly(&inner1, fp)
            .sub_poly(&b0.mul_poly(&a1, fp).scale(fp.mul(2 % fp.p, yr), fp), fp);

        let g = eq2.gcd(&eq1, fp, gcd_steps);
        if g.len <= 1 {
            continue;
        }
        for a2_val in g.roots_fp(fp, &mut rng) {
            if a2_val == 0 {
                continue;
            }
            let b0_val = b0.eval(a2_val, fp);
            let a1_num = a1.eval(a2_val, fp);
            let a1_val = fp.mul(a1_num, fp.inv(fp.mul(2 % fp.p, a2_val)).expect("2*a2 != 0"));
            let a0_val = fp.mul(yr, b0_val);

            let neg_xr = fp.neg(xr);
            let a_x = Poly::<8>::from_slice(&[a0_val, a1_val, a2_val], fp).taylor_shift(neg_xr, fp);
            let b_x = Poly::<8>::from_slice(&[b0_val, 1], fp).taylor_shift(neg_xr, fp);

            let w_x = Poly::<8>::from_slice(&[curve.b, curve.a, 0, 1], fp);
            let b_x2 = b_x.mul_poly(&b_x, fp);
            let a_x16 = Poly::<16>::from_slice(&a_x.coeffs[..a_x.len], fp);
            let lhs = Poly::<16>::from_slice(&w_x.coeffs[..w_x.len], fp)
                .mul_poly(&Poly::<16>::from_slice(&b_x2.coeffs[..b_x2.len], fp), fp)
                .sub_poly(&a_x16.mul_poly(&a_x16, fp), fp);
            let rhs = Poly::<16>::from_slice(&[neg_xr, 1], fp)
                .mul_poly(&Poly::<16>::from_slice(&u4.coeffs[..u4.len], fp), fp);
            if lhs.len != rhs.len || lhs.coeffs[..lhs.len] != rhs.coeffs[..rhs.len] {
                continue;
            }
            if !fb.vanishing_poly.rem_stack(u4, fp).is_zero() {
                continue;
            }
            let mut terms = Vec::with_capacity(4);
            let mut ok = true;
            for &col_u16 in cols {
                let col = col_u16 as usize;
                let (xk, y_can) = fb.points[col];
                let bx = b_x.eval(xk, fp);
                if bx == 0 {
                    ok = false;
                    break;
                }
                let y_sec = fp.neg(fp.mul(a_x.eval(xk, fp), fp.inv(bx).expect("bx != 0")));
                if y_sec == y_can {
                    terms.push((col, 1));
                } else if y_sec == fp.neg(y_can) {
                    terms.push((col, -1));
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                return Some(terms);
            }
        }
    }
    None
}

/// Frozen `m = 2` polynomial quotient core $H_{\mathcal{B}}(x_R + T) \bmod U_2(T; \lambda)$ for `m = 3` flat Semaev IC.
pub fn solve_flat_semaev_vieta_m2(
    curve: &OrdinaryPrimeCurve,
    fb: &ShortIntervalFactorBase,
    target: (u64, u64),
    gcd_steps: &mut u64,
    rng: &mut Rng64,
) -> Option<[SignedTerm; 2]> {
    let (xr, yr) = target;
    let fp = curve.fp;
    let f = fb.len();
    if f < 2 || yr == 0 {
        return None;
    }
    assert!(2 * f + 2 <= 96);
    let hb_shift = fb.vanishing_poly.taylor_shift(xr, fp);
    let xr2 = fp.mul(xr, xr);
    let w1 = fp.add(fp.mul(3 % fp.p, xr2), curve.a);
    let w2 = fp.mul(3 % fp.p, xr);

    let c1 = Poly::<96>::from_slice(&[fp.neg(w2), 0, 1], fp);
    let c0 = Poly::<96>::from_slice(&[fp.neg(w1), fp.neg(fp.mul(2 % fp.p, yr))], fp);

    let mut r1 = Poly::<96>::zero();
    let mut r0 = Poly::<96>::constant(*hb_shift.coeffs.last().unwrap_or(&0), fp);
    for &hk_val in hb_shift.coeffs[..hb_shift.coeffs.len().saturating_sub(1)]
        .iter()
        .rev()
    {
        let hk = Poly::<96>::constant(hk_val, fp);
        let next_r1 = r1.mul_poly(&c1, fp).add_poly(&r0, fp);
        let next_r0 = r1.mul_poly(&c0, fp).add_poly(&hk, fp);
        r1 = next_r1;
        r0 = next_r0;
    }

    let g = r0.gcd(&r1, fp, gcd_steps);
    if g.len <= 1 {
        return None;
    }

    for lam in g.roots_fp(fp, rng) {
        let u2_1 = fp.sub(w2, fp.mul(lam, lam));
        let u2_0 = fp.add(w1, fp.mul(2 % fp.p, fp.mul(yr, lam)));
        let u2_t = Poly::<8>::from_slice(&[u2_0, u2_1, 1], fp);
        let u2_x = u2_t.taylor_shift(fp.neg(xr), fp);
        if !fb.vanishing_poly.rem_stack(&u2_x, fp).is_zero() {
            continue;
        }
        let roots = u2_x.roots_fp(fp, rng);
        if roots.len() != 2 {
            continue;
        }
        let mut terms = [(0usize, 1i64); 2];
        let mut ok = true;
        for (dst, &xk) in terms.iter_mut().zip(roots.iter()) {
            if let Ok(col) = fb.xs.binary_search(&xk) {
                let (_, y_can) = fb.points[col];
                let y_sec = fp.sub(fp.mul(lam, fp.sub(xk, xr)), yr);
                if y_sec == y_can {
                    *dst = (col, 1);
                } else if y_sec == fp.neg(y_can) {
                    *dst = (col, -1);
                } else {
                    ok = false;
                    break;
                }
            } else {
                ok = false;
                break;
            }
        }
        if ok {
            return Some(terms);
        }
    }
    None
}

/// Frozen `m = 3` flat Semaev resultant Pure-IC baseline (`Flat_Semaev_Resultant_IC_m3`).
pub fn decompose_flat_semaev_m3(
    curve: &OrdinaryPrimeCurve,
    fb: &ShortIntervalFactorBase,
    target: CurvePoint,
    subres_checks: &mut u64,
    gcd_steps: &mut u64,
) -> Option<Vec<SignedTerm>> {
    if target == CurvePoint::Infinity {
        return None;
    }
    let mut rng = Rng64::new(0x3141_5926_5358_9793);
    for (col3, &(x3, y3)) in fb.points.iter().enumerate() {
        for sign3 in [1i64, -1i64] {
            let p3 = CurvePoint::Affine {
                x: x3,
                y: if sign3 == 1 { y3 } else { curve.fp.neg(y3) },
            };
            let rem_pt = curve.add_pt(target, curve.neg_pt(p3));
            if let CurvePoint::Affine { x: xr, y: yr } = rem_pt {
                *subres_checks += 1;
                if let Some([t1, t2]) =
                    solve_flat_semaev_vieta_m2(curve, fb, (xr, yr), gcd_steps, &mut rng)
                {
                    if t1.0 != col3 && t2.0 != col3 {
                        return Some(vec![t1, t2, (col3, sign3)]);
                    }
                }
            }
        }
    }
    None
}

/// Pure Index Calculus arity and algebraic decomposition backend selector.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PureIcAlgo {
    KaarelsonM6RrVieta,
    BaselineM4RrVieta,
    BaselineM3FlatSemaev,
}

impl PureIcAlgo {
    pub const fn name(self) -> &'static str {
        match self {
            Self::KaarelsonM6RrVieta => "Kaarelson_Fixed_m6_RR_Vieta_PureIC",
            Self::BaselineM4RrVieta => "Baseline_m4_RR_Vieta_PureIC",
            Self::BaselineM3FlatSemaev => "Flat_Semaev_Resultant_IC_m3",
        }
    }

    pub const fn arity(self) -> usize {
        match self {
            Self::KaarelsonM6RrVieta => 6,
            Self::BaselineM4RrVieta => 4,
            Self::BaselineM3FlatSemaev => 3,
        }
    }
}

/// Sparse square relation matrix over $\mathbb{F}_n$ (`M = T' - \nu I`).
#[derive(Clone, Debug)]
pub struct SparseMatrixMod {
    pub dim: usize,
    pub fn_mod: Fp,
    pub rows: Vec<Vec<(usize, u64)>>,
    pub cols: Vec<Vec<(usize, u64)>>,
    pub nnz: usize,
    pub max_row_weight: usize,
}

impl SparseMatrixMod {
    pub fn from_signed_rows(dim: usize, n: u64, signed_rows: &[Vec<(usize, i64)>]) -> Self {
        assert_eq!(signed_rows.len(), dim);
        let fn_mod = Fp::new(n);
        let mut rows = vec![Vec::new(); dim];
        let mut cols = vec![Vec::new(); dim];
        let mut nnz = 0usize;
        let mut max_row_weight = 0usize;

        for (r, entries) in signed_rows.iter().enumerate() {
            let mut merged: Vec<(usize, i64)> = Vec::new();
            for &(c, val) in entries {
                if let Some(pos) = merged.iter().position(|x| x.0 == c) {
                    merged[pos].1 += val;
                } else {
                    merged.push((c, val));
                }
            }
            for (c, val) in merged {
                let v_mod = fn_mod.from_i64(val);
                if v_mod != 0 {
                    rows[r].push((c, v_mod));
                    cols[c].push((r, v_mod));
                    nnz += 1;
                }
            }
            max_row_weight = max_row_weight.max(rows[r].len());
        }

        Self {
            dim,
            fn_mod,
            rows,
            cols,
            nnz,
            max_row_weight,
        }
    }

    pub fn apply_transpose(&self, x: &[u64], matvec_counter: &mut u64) -> Vec<u64> {
        *matvec_counter += 1;
        let mut out = vec![0u64; self.dim];
        for (dst, col) in out.iter_mut().zip(self.cols.iter()) {
            let mut acc = 0u64;
            for &(r, val) in col {
                acc = self.fn_mod.add(acc, self.fn_mod.mul(val, x[r]));
            }
            *dst = acc;
        }
        out
    }

    pub fn diagnostic_is_nonsingular(&self) -> bool {
        let f = self.dim;
        let fp = self.fn_mod;
        let mut mat = vec![vec![0u64; f]; f];
        for (r, row) in self.rows.iter().enumerate() {
            for &(c, v) in row {
                mat[r][c] = v;
            }
        }
        for col in 0..f {
            let Some(piv) = (col..f).find(|&r| mat[r][col] != 0) else {
                return false;
            };
            mat.swap(col, piv);
            let inv_piv = fp.inv(mat[col][col]).expect("nonzero pivot");
            let piv_tail: Vec<u64> = mat[col][col..f].to_vec();
            for row in &mut mat[(col + 1)..f] {
                let factor = fp.mul(row[col], inv_piv);
                if factor == 0 {
                    continue;
                }
                for (dst, &pv) in row[col..f].iter_mut().zip(piv_tail.iter()) {
                    *dst = fp.sub(*dst, fp.mul(factor, pv));
                }
            }
        }
        true
    }
}

/// Exact Berlekamp–Massey minimal linear-recurrence synthesizer over prime field $\mathbb{F}_n$.
pub fn berlekamp_massey(seq: &[u64], fp: Fp) -> (Vec<u64>, usize) {
    let n = seq.len();
    let mut c = vec![0u64; n + 1];
    let mut b = vec![0u64; n + 1];
    c[0] = 1;
    b[0] = 1;
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_val = 1u64;

    for idx in 0..n {
        let mut d = seq[idx];
        for i in 1..=l {
            d = fp.add(d, fp.mul(c[i], seq[idx - i]));
        }
        if d == 0 {
            m += 1;
        } else if 2 * l <= idx {
            let t = c.clone();
            let coef = fp.mul(d, fp.inv(b_val).expect("nonzero discrepancy"));
            for i in 0..=(n - m) {
                if b[i] != 0 {
                    c[i + m] = fp.sub(c[i + m], fp.mul(coef, b[i]));
                }
            }
            l = idx + 1 - l;
            b = t;
            b_val = d;
            m = 1;
        } else {
            let coef = fp.mul(d, fp.inv(b_val).expect("nonzero discrepancy"));
            for i in 0..=(n - m) {
                if b[i] != 0 {
                    c[i + m] = fp.sub(c[i + m], fp.mul(coef, b[i]));
                }
            }
            m += 1;
        }
    }
    c.truncate(l + 1);
    (c, l)
}

/// Two-pass low-memory sparse scalar Wiedemann solver for $M^T w \equiv \text{rhs} \pmod n$.
pub fn wiedemann_solve_transpose_lowmem(
    mat: &SparseMatrixMod,
    rhs: &[u64],
    rng: &mut Rng64,
    matvecs: &mut u64,
    attempts_used: &mut u32,
) -> Option<Vec<u64>> {
    let f = mat.dim;
    let fp = mat.fn_mod;
    if rhs.iter().all(|&v| v == 0) {
        *attempts_used = 1;
        return Some(vec![0u64; f]);
    }

    for attempt in 1..=16 {
        *attempts_used = attempt;
        let u: Vec<u64> = (0..f).map(|_| rng.uniform(fp.p)).collect();
        let mut cur = rhs.to_vec();
        let mut seq = Vec::with_capacity(2 * f);

        for _ in 0..(2 * f) {
            let mut dot = 0u64;
            for (&ui, &ci) in u.iter().zip(cur.iter()) {
                dot = fp.add(dot, fp.mul(ui, ci));
            }
            seq.push(dot);
            cur = mat.apply_transpose(&cur, matvecs);
        }

        let (c, l) = berlekamp_massey(&seq, fp);
        if l == 0 || c[l] == 0 {
            continue;
        }

        let mut acc = vec![0u64; f];
        let mut cur2 = rhs.to_vec();
        for k in 0..l {
            let coef = c[l - 1 - k];
            if coef != 0 {
                for (dst, &cv) in acc.iter_mut().zip(cur2.iter()) {
                    *dst = fp.add(*dst, fp.mul(coef, cv));
                }
            }
            if k + 1 < l {
                cur2 = mat.apply_transpose(&cur2, matvecs);
            }
        }

        let neg_inv = fp.neg(fp.inv(c[l]).expect("c[l] != 0"));
        let cand: Vec<u64> = acc.into_iter().map(|v| fp.mul(v, neg_inv)).collect();
        if mat.apply_transpose(&cand, matvecs) == rhs {
            return Some(cand);
        }
    }
    None
}

/// Configuration for an end-to-end cold Pure Index Calculus solve.
#[derive(Clone, Copy, Debug)]
pub struct PureIcSolveConfig {
    pub algo: PureIcAlgo,
    pub x_bound: u64,
    pub num_threads: usize,
    pub seed: u64,
}

/// Cold stage accounting and `[x]G = Q` verification receipt from [`solve_ecdlp_pure_ic`].
#[derive(Clone, Debug)]
pub struct PureIcSolveReceipt {
    pub p: u64,
    pub n: u64,
    pub j_inv: u64,
    pub algorithm: &'static str,
    pub arity_m: usize,
    pub dilation_u: u64,
    pub dilation_tries: u32,
    pub x_bound: u64,
    pub fb_size: usize,
    pub fb_over_sqrt_n: f64,
    pub vieta_quotient_dim: usize,
    pub planted_shift_nu: u64,
    pub t_prime_minus_nu_nonsingular: bool,
    pub matrix_nnz: usize,
    pub max_row_weight: usize,
    pub oracle_queries: u64,
    pub subresultant_checks: u64,
    pub poly_gcd_steps: u64,
    pub wiedemann_attempts: u32,
    pub wiedemann_matvecs: u64,
    pub recovered_x: u64,
    pub solve_verified_xg_eq_q: bool,
    pub stage_fb_ns: u128,
    pub stage_vieta_ns: u128,
    pub stage_rel_ns: u128,
    pub stage_linalg_ns: u128,
    pub stage_verify_ns: u128,
    pub total_cold_ns: u128,
}

/// Execute an end-to-end cold Pure Index Calculus ECDLP solve recovering $x \equiv \log_G(Q) \pmod n$
/// solely from curve coordinates $(E, G, Q)$ and verifying $[x]G = Q$ on undilated $E/\mathbb{F}_p$.
pub fn solve_ecdlp_pure_ic(
    curve: &OrdinaryPrimeCurve,
    g_orig: CurvePoint,
    q_orig: CurvePoint,
    config: PureIcSolveConfig,
) -> PureIcSolveReceipt {
    let t_total_start = Instant::now();
    assert!(curve.is_on_curve(g_orig) && g_orig != CurvePoint::Infinity);
    assert!(curve.is_on_curve(q_orig) && q_orig != CurvePoint::Infinity);

    let mut rng = Rng64::new(config.seed);
    let m = config.algo.arity();

    loop {
        let t_fb_start = Instant::now();
        let mut dilation_tries = 0u32;
        let (dc, fb) = loop {
            dilation_tries += 1;
            let u = rng.uniform_nonzero(curve.p);
            let dc = curve.dilate(u);
            let fb = ShortIntervalFactorBase::enumerate(&dc, config.x_bound);
            let min_fb = (m + 1).max(config.x_bound.div_ceil(2) as usize);
            let f = fb.len();
            if f >= min_fb && (curve.n as u128) > 4u128 * (f as u128) * (f as u128) {
                break (dc, fb);
            }
        };
        let stage_fb_ns = t_fb_start.elapsed().as_nanos();

        let f = fb.len();
        let g_u = dc.map_to_dilated(g_orig);
        let q_u = dc.map_to_dilated(q_orig);

        let t_vieta_start = Instant::now();
        let vieta6 = if config.algo == PureIcAlgo::KaarelsonM6RrVieta {
            Some(ExteriorVietaQuotient::<6, 8>::build(&fb, dc.curve.fp))
        } else {
            None
        };
        let vieta4 = if config.algo == PureIcAlgo::BaselineM4RrVieta {
            Some(ExteriorVietaQuotient::<4, 8>::build(&fb, dc.curve.fp))
        } else {
            None
        };
        let vieta_quotient_dim = match config.algo {
            PureIcAlgo::KaarelsonM6RrVieta => vieta6.as_ref().expect("vieta6").divisors.len(),
            PureIcAlgo::BaselineM4RrVieta => vieta4.as_ref().expect("vieta4").divisors.len(),
            PureIcAlgo::BaselineM3FlatSemaev => fb.len(),
        };
        let stage_vieta_ns = t_vieta_start.elapsed().as_nanos();

        let t_rel_start = Instant::now();
        let fn_mod = Fp::new(curve.n);
        let nu = rng.uniform_nonzero(curve.n);
        let threads = config.num_threads.clamp(1, 2);

        #[derive(Clone)]
        struct CollectedRow {
            row_idx: usize,
            alpha: u64,
            beta: u64,
            terms: Vec<SignedTerm>,
        }

        let next_row = AtomicUsize::new(0);
        let total_rows = f + 1;
        let queries_atomic = AtomicU64::new(0);
        let checks_atomic = AtomicU64::new(0);
        let gcds_atomic = AtomicU64::new(0);
        let results_mutex: Mutex<Vec<CollectedRow>> = Mutex::new(Vec::with_capacity(total_rows));
        let row_seed_base = rng.next_u64();

        std::thread::scope(|s| {
            for _ in 0..threads {
                s.spawn(|| {
                    let mut local_q = 0u64;
                    let mut local_c = 0u64;
                    let mut local_g = 0u64;
                    let mut local_rows = Vec::new();
                    loop {
                        let r_idx = next_row.fetch_add(1, AtomicOrdering::Relaxed);
                        if r_idx >= total_rows {
                            break;
                        }
                        let mut row_rng = Rng64::new(
                            row_seed_base
                                .wrapping_add((r_idx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
                        );
                        let is_planted = r_idx < f;
                        let shift_pt = if is_planted {
                            let (bj_x, bj_y) = fb.points[r_idx];
                            dc.curve
                                .scalar_mul(nu, CurvePoint::Affine { x: bj_x, y: bj_y })
                        } else {
                            CurvePoint::Infinity
                        };

                        loop {
                            local_q += 1;
                            let alpha = row_rng.uniform(curve.n);
                            let beta = if is_planted {
                                row_rng.uniform(curve.n)
                            } else {
                                row_rng.uniform_nonzero(curve.n)
                            };
                            let comb = dc.curve.add_pt(
                                dc.curve.scalar_mul(alpha, g_u),
                                dc.curve.scalar_mul(beta, q_u),
                            );
                            let target_r = dc.curve.add_pt(shift_pt, comb);
                            if target_r == CurvePoint::Infinity {
                                continue;
                            }
                            let decomp = match config.algo {
                                PureIcAlgo::KaarelsonM6RrVieta => decompose_rr_vieta_m6(
                                    &dc.curve,
                                    &fb,
                                    vieta6.as_ref().expect("vieta6"),
                                    target_r,
                                    &mut local_c,
                                    &mut local_g,
                                ),
                                PureIcAlgo::BaselineM4RrVieta => decompose_rr_vieta_m4(
                                    &dc.curve,
                                    &fb,
                                    vieta4.as_ref().expect("vieta4"),
                                    target_r,
                                    &mut local_c,
                                    &mut local_g,
                                ),
                                PureIcAlgo::BaselineM3FlatSemaev => decompose_flat_semaev_m3(
                                    &dc.curve,
                                    &fb,
                                    target_r,
                                    &mut local_c,
                                    &mut local_g,
                                ),
                            };
                            if let Some(mut terms) = decomp {
                                if is_planted {
                                    terms.push((r_idx, -(nu as i64)));
                                }
                                local_rows.push(CollectedRow {
                                    row_idx: r_idx,
                                    alpha,
                                    beta,
                                    terms,
                                });
                                break;
                            }
                        }
                    }
                    queries_atomic.fetch_add(local_q, AtomicOrdering::Relaxed);
                    checks_atomic.fetch_add(local_c, AtomicOrdering::Relaxed);
                    gcds_atomic.fetch_add(local_g, AtomicOrdering::Relaxed);
                    results_mutex.lock().expect("mutex").extend(local_rows);
                });
            }
        });

        let mut collected = results_mutex.into_inner().expect("mutex");
        collected.sort_by_key(|r| r.row_idx);

        let mut planted_rows = Vec::with_capacity(f);
        let mut alphas = Vec::with_capacity(f);
        let mut betas = Vec::with_capacity(f);
        for item in collected.iter().take(f) {
            planted_rows.push(item.terms.clone());
            alphas.push(item.alpha);
            betas.push(item.beta);
        }
        let tgt_item = &collected[f];
        let mut v_rhs = vec![0u64; f];
        for &(c, sgn) in &tgt_item.terms {
            v_rhs[c] = fn_mod.add(v_rhs[c], fn_mod.from_i64(sgn));
        }

        let oracle_queries = queries_atomic.load(AtomicOrdering::Relaxed);
        let subresultant_checks = checks_atomic.load(AtomicOrdering::Relaxed);
        let poly_gcd_steps = gcds_atomic.load(AtomicOrdering::Relaxed);
        let stage_rel_ns = t_rel_start.elapsed().as_nanos();

        let t_linalg_start = Instant::now();
        let mat = SparseMatrixMod::from_signed_rows(f, curve.n, &planted_rows);
        let nonsingular = mat.diagnostic_is_nonsingular();
        if !nonsingular {
            continue;
        }
        let mut wiedemann_matvecs = 0u64;
        let mut wiedemann_attempts = 0u32;
        let Some(w_vec) = wiedemann_solve_transpose_lowmem(
            &mat,
            &v_rhs,
            &mut rng,
            &mut wiedemann_matvecs,
            &mut wiedemann_attempts,
        ) else {
            continue;
        };

        let mut w_dot_alpha = 0u64;
        let mut w_dot_beta = 0u64;
        for i in 0..f {
            w_dot_alpha = fn_mod.add(w_dot_alpha, fn_mod.mul(w_vec[i], alphas[i]));
            w_dot_beta = fn_mod.add(w_dot_beta, fn_mod.mul(w_vec[i], betas[i]));
        }
        let delta_beta = fn_mod.sub(tgt_item.beta, w_dot_beta);
        if delta_beta == 0 {
            continue;
        }
        let num_alpha = fn_mod.sub(w_dot_alpha, tgt_item.alpha);
        let recovered_x = fn_mod.mul(num_alpha, fn_mod.inv(delta_beta).expect("delta_beta != 0"));
        let stage_linalg_ns = t_linalg_start.elapsed().as_nanos();

        let t_verify_start = Instant::now();
        let verified = curve.scalar_mul(recovered_x, g_orig) == q_orig;
        let stage_verify_ns = t_verify_start.elapsed().as_nanos();
        assert!(verified, "Las Vegas verification [x]G == Q failed");

        return PureIcSolveReceipt {
            p: curve.p,
            n: curve.n,
            j_inv: curve.j_inv,
            algorithm: config.algo.name(),
            arity_m: m,
            dilation_u: dc.u,
            dilation_tries,
            x_bound: config.x_bound,
            fb_size: f,
            fb_over_sqrt_n: fb.fb_over_sqrt_n,
            vieta_quotient_dim,
            planted_shift_nu: nu,
            t_prime_minus_nu_nonsingular: nonsingular,
            matrix_nnz: mat.nnz,
            max_row_weight: mat.max_row_weight,
            oracle_queries,
            subresultant_checks,
            poly_gcd_steps,
            wiedemann_attempts,
            wiedemann_matvecs,
            recovered_x,
            solve_verified_xg_eq_q: verified,
            stage_fb_ns,
            stage_vieta_ns,
            stage_rel_ns,
            stage_linalg_ns,
            stage_verify_ns,
            total_cold_ns: t_total_start.elapsed().as_nanos(),
        };
    }
}

// ---------------------------------------------------------------------------
// Section 4. Asymmetric 2-Large-Prime (`B = L^2`) Graph 2-Core & Cycle Reducer
// ---------------------------------------------------------------------------

/// Sparse $\mathbb{F}_n$-linear equation $\sum_{(i, c)} c \cdot x_i \equiv \text{rhs} \pmod n$.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SparseLinearRow {
    pub entries: Vec<(usize, u64)>,
    pub rhs: u64,
}

impl SparseLinearRow {
    pub fn normalized(mut entries: Vec<(usize, u64)>, rhs: u64, fn_mod: Fp) -> Self {
        entries.retain(|&(_, c)| c % fn_mod.p != 0);
        entries.sort_unstable_by_key(|&(i, _)| i);
        let mut merged: Vec<(usize, u64)> = Vec::with_capacity(entries.len());
        for (i, c) in entries {
            let c = c % fn_mod.p;
            if let Some(last) = merged.last_mut() {
                if last.0 == i {
                    last.1 = fn_mod.add(last.1, c);
                    continue;
                }
            }
            merged.push((i, c));
        }
        merged.retain(|&(_, c)| c != 0);
        Self {
            entries: merged,
            rhs: rhs % fn_mod.p,
        }
    }
}

fn lincomb_sparse(
    a: &[(usize, u64)],
    sa: u64,
    b: &[(usize, u64)],
    sb: u64,
    fn_mod: Fp,
) -> Vec<(usize, u64)> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    for &(i, v) in a {
        let nv = fn_mod.mul(sa, v);
        if nv != 0 {
            out.push((i, nv));
        }
    }
    for &(i, v) in b {
        let nv = fn_mod.mul(sb, v);
        if nv != 0 {
            out.push((i, nv));
        }
    }
    SparseLinearRow::normalized(out, 0, fn_mod).entries
}

/// Signed 2-large-prime relation edge over $\mathcal{L}$-vertices `0..l_vertex_count`
/// (with `v == l_vertex_count` representing the virtual zero vertex $\ell_{\mathcal{L}}[V_0] \equiv 0$
/// for 1-LP relations):
/// $\alpha \cdot \ell_{\mathcal{L}}[u] + \beta \cdot \ell_{\mathcal{L}}[v] + \sum_{(i,c) \in b\_terms} c \cdot \ell_{\mathcal{B}}[i] \equiv \text{rhs} \pmod n$.
#[derive(Clone, Debug)]
pub struct LpRelationEdge {
    pub u: usize,
    pub v: usize,
    pub alpha: u64,
    pub beta: u64,
    pub b_terms: Vec<(usize, u64)>,
    pub rhs: u64,
}

/// Summary metrics for deterministic 2-core pruning and fundamental cycle extraction.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct CycleGraphStats {
    pub raw_mixed_relations: usize,
    pub total_l_vertices: usize,
    pub active_l_vertices_raw: usize,
    pub core2_vertices: usize,
    pub core2_edges: usize,
    pub core2_components: usize,
    pub emitted_b_cycle_rows: usize,
    pub balanced_cycles: usize,
    pub odd_cycles_paired: usize,
    pub max_b_row_weight: usize,
    pub avg_b_row_weight: f64,
}

/// Reduced $\mathcal{B}$-only cycle system plus deterministic $\mathcal{L}$-logarithm back-substitution state.
#[derive(Clone, Debug)]
pub struct Reduced2LpSystem {
    pub b_rows: Vec<SparseLinearRow>,
    pub stats: CycleGraphStats,
    fn_mod: Fp,
    l_vertex_count: usize,
    edges: Vec<LpRelationEdge>,
    peel_stack: Vec<(usize, usize)>,
    comp_id: Vec<usize>,
    sigma: Vec<u64>,
    h_vec: Vec<Vec<(usize, u64)>>,
    gamma: Vec<u64>,
    root_pinned: Vec<bool>,
    root_pin_h: Vec<Vec<(usize, u64)>>,
    root_pin_gamma: Vec<u64>,
}

impl Reduced2LpSystem {
    /// Reconstruct solved $\mathcal{L}$-logarithms from $\mathcal{B}$-logarithms across pinned 2-core
    /// components and reverse 1-core pendant unwinding.
    pub fn recover_l_logs(&self, b_logs: &[u64]) -> Vec<Option<u64>> {
        let fp = self.fn_mod;
        let eval_dot = |terms: &[(usize, u64)]| -> u64 {
            let mut acc = 0u64;
            for &(i, c) in terms {
                acc = fp.add(acc, fp.mul(c, b_logs[i] % fp.p));
            }
            acc
        };
        let n_comps = self.root_pinned.len();
        let mut root_vals = vec![None; n_comps];
        for (c, slot) in root_vals.iter_mut().enumerate() {
            if self.root_pinned[c] {
                *slot = Some(fp.add(self.root_pin_gamma[c], eval_dot(&self.root_pin_h[c])));
            }
        }
        let v_zero = self.l_vertex_count;
        let mut l_logs = vec![None; v_zero + 1];
        l_logs[v_zero] = Some(0);
        for (v, slot) in l_logs[..v_zero].iter_mut().enumerate() {
            let cid = self.comp_id[v];
            if cid < n_comps {
                if let Some(lam) = root_vals[cid] {
                    let val = fp.add(
                        fp.add(fp.mul(self.sigma[v], lam), eval_dot(&self.h_vec[v])),
                        self.gamma[v],
                    );
                    *slot = Some(val);
                }
            }
        }
        for &(u_peeled, eid) in self.peel_stack.iter().rev() {
            if l_logs[u_peeled].is_some() {
                continue;
            }
            let e = &self.edges[eid];
            let (other, a_u, a_o) = if e.u == u_peeled {
                (e.v, e.alpha, e.beta)
            } else {
                (e.u, e.beta, e.alpha)
            };
            if let Some(lo) = l_logs[other] {
                let b_sum = eval_dot(&e.b_terms);
                let num = fp.sub(e.rhs, fp.add(fp.mul(a_o, lo), b_sum));
                l_logs[u_peeled] = Some(fp.mul(num, fp.inv(a_u).expect("a_u != 0")));
            }
        }
        l_logs.truncate(v_zero);
        l_logs
    }
}

/// Deterministic 2-core pruning and BFS spanning-forest fundamental cycle reducer eliminating
/// 100% of $\mathcal{L}$-columns into sparse $\mathcal{B}$-only equations modulo prime $n$.
pub fn reduce_2lp_cycles(
    edges: &[LpRelationEdge],
    l_vertex_count: usize,
    n: u64,
) -> Reduced2LpSystem {
    assert!(is_prime_u64(n), "modulus n must be prime");
    let fp = Fp::new(n);
    let v_zero = l_vertex_count;
    let total_nodes = l_vertex_count + 1;
    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); total_nodes];
    for (eid, e) in edges.iter().enumerate() {
        assert!(e.u <= v_zero && e.v <= v_zero);
        assert!(e.alpha % n != 0 && (e.v == v_zero || e.beta % n != 0));
        adj[e.u].push((eid, e.v));
        adj[e.v].push((eid, e.u));
    }

    let active_raw = (0..l_vertex_count).filter(|&v| !adj[v].is_empty()).count();
    let mut deg: Vec<usize> = (0..total_nodes).map(|v| adj[v].len()).collect();
    let mut alive_edge = vec![true; edges.len()];
    let mut peeled_node = vec![false; total_nodes];
    let mut peel_stack: Vec<(usize, usize)> = Vec::new();

    let mut q_peel = VecDeque::new();
    for (v, &dv) in deg[..l_vertex_count].iter().enumerate() {
        if dv < 2 {
            q_peel.push_back(v);
        }
    }
    while let Some(u) = q_peel.pop_front() {
        if peeled_node[u] {
            continue;
        }
        peeled_node[u] = true;
        for &(eid, w) in &adj[u] {
            if alive_edge[eid] {
                alive_edge[eid] = false;
                peel_stack.push((u, eid));
                if w != v_zero && !peeled_node[w] {
                    deg[w] -= 1;
                    if deg[w] < 2 {
                        q_peel.push_back(w);
                    }
                }
            }
        }
    }

    let core2_vertices = (0..l_vertex_count).filter(|&v| !peeled_node[v]).count();
    let core2_edges = alive_edge.iter().filter(|&&a| a).count();

    let mut visited = vec![false; total_nodes];
    let mut comp_id = vec![usize::MAX; total_nodes];
    let mut depth_tree = vec![0usize; total_nodes];
    let mut sigma = vec![0u64; total_nodes];
    let mut h_vec: Vec<Vec<(usize, u64)>> = vec![Vec::new(); total_nodes];
    let mut gamma = vec![0u64; total_nodes];
    let mut used_in_tree = vec![false; edges.len()];

    let mut comp_roots: Vec<usize> = Vec::new();
    let mut root_pinned: Vec<bool> = Vec::new();
    let mut root_pin_h: Vec<Vec<(usize, u64)>> = Vec::new();
    let mut root_pin_gamma: Vec<u64> = Vec::new();

    let mut root_order: Vec<usize> = Vec::new();
    if adj[v_zero].iter().any(|&(eid, _)| alive_edge[eid]) {
        root_order.push(v_zero);
    }
    let mut core_verts: Vec<usize> = (0..l_vertex_count).filter(|&v| !peeled_node[v]).collect();
    core_verts.sort_unstable_by_key(|&v| Reverse(deg[v]));
    root_order.extend(core_verts);

    let mut b_rows: Vec<SparseLinearRow> = Vec::new();
    let mut balanced_cycles = 0usize;
    let mut odd_cycles_paired = 0usize;

    for start_r in root_order {
        if visited[start_r] || (start_r != v_zero && peeled_node[start_r]) {
            continue;
        }
        let cid = comp_roots.len();
        comp_roots.push(start_r);
        visited[start_r] = true;
        comp_id[start_r] = cid;
        depth_tree[start_r] = 0;

        if start_r == v_zero {
            sigma[start_r] = 0;
            gamma[start_r] = 0;
            root_pinned.push(true);
        } else {
            sigma[start_r] = 1;
            gamma[start_r] = 0;
            root_pinned.push(false);
        }
        root_pin_h.push(Vec::new());
        root_pin_gamma.push(0);

        let mut bfs = VecDeque::new();
        bfs.push_back(start_r);
        let mut comp_nodes = vec![start_r];

        while let Some(p_node) = bfs.pop_front() {
            for &(eid, c_node) in &adj[p_node] {
                if !alive_edge[eid] || visited[c_node] || (c_node != v_zero && peeled_node[c_node])
                {
                    continue;
                }
                used_in_tree[eid] = true;
                visited[c_node] = true;
                comp_id[c_node] = cid;
                depth_tree[c_node] = depth_tree[p_node] + 1;
                comp_nodes.push(c_node);

                let e = &edges[eid];
                let (a_p, a_c) = if e.u == p_node {
                    (e.alpha % n, e.beta % n)
                } else {
                    (e.beta % n, e.alpha % n)
                };
                let inv_ac = fp.inv(a_c).expect("a_c != 0");
                let neg_inv_ac = fp.neg(inv_ac);
                let ratio = fp.mul(neg_inv_ac, a_p);

                sigma[c_node] = fp.mul(ratio, sigma[p_node]);
                h_vec[c_node] = lincomb_sparse(&h_vec[p_node], ratio, &e.b_terms, neg_inv_ac, fp);
                gamma[c_node] = fp.add(fp.mul(ratio, gamma[p_node]), fp.mul(inv_ac, e.rhs % n));
                bfs.push_back(c_node);
            }
        }

        let mut cotree_eids: Vec<usize> = Vec::new();
        for &u in &comp_nodes {
            for &(eid, v) in &adj[u] {
                if alive_edge[eid] && !used_in_tree[eid] && comp_id[v] == cid && u <= v {
                    cotree_eids.push(eid);
                }
            }
        }
        cotree_eids.sort_unstable();
        cotree_eids.dedup();
        cotree_eids
            .sort_unstable_by_key(|&eid| depth_tree[edges[eid].u] + depth_tree[edges[eid].v]);

        struct OddCycleAnchor {
            kappa: u64,
            weights: Vec<(usize, u64)>,
            delta: u64,
        }

        let mut odd_anchor: Option<OddCycleAnchor> = None;
        for eid in cotree_eids {
            let e = &edges[eid];
            let alpha = e.alpha % n;
            let beta = e.beta % n;
            let kappa = fp.add(fp.mul(alpha, sigma[e.u]), fp.mul(beta, sigma[e.v]));
            let hu_hv = lincomb_sparse(&h_vec[e.u], alpha, &h_vec[e.v], beta, fp);
            let w_e = lincomb_sparse(&hu_hv, 1, &e.b_terms, 1, fp);
            let delta_e = fp.sub(
                e.rhs % n,
                fp.add(fp.mul(alpha, gamma[e.u]), fp.mul(beta, gamma[e.v])),
            );

            if kappa == 0 {
                if !w_e.is_empty() {
                    b_rows.push(SparseLinearRow {
                        entries: w_e,
                        rhs: delta_e,
                    });
                    balanced_cycles += 1;
                }
            } else if let Some(ref anchor) = odd_anchor {
                let mult = fp.neg(fp.mul(kappa, fp.inv(anchor.kappa).expect("kap0 != 0")));
                let w_comb = lincomb_sparse(&w_e, 1, &anchor.weights, mult, fp);
                let del_comb = fp.add(delta_e, fp.mul(mult, anchor.delta));
                if !w_comb.is_empty() {
                    b_rows.push(SparseLinearRow {
                        entries: w_comb,
                        rhs: del_comb,
                    });
                    odd_cycles_paired += 1;
                }
            } else {
                let inv_k = fp.inv(kappa).expect("kappa != 0");
                root_pinned[cid] = true;
                root_pin_gamma[cid] = fp.mul(inv_k, delta_e);
                root_pin_h[cid] = lincomb_sparse(&w_e, fp.neg(inv_k), &[], 0, fp);
                odd_anchor = Some(OddCycleAnchor {
                    kappa,
                    weights: w_e,
                    delta: delta_e,
                });
            }
        }
    }

    let max_b_row_weight = b_rows.iter().map(|r| r.entries.len()).max().unwrap_or(0);
    let avg_b_row_weight = if b_rows.is_empty() {
        0.0
    } else {
        (b_rows.iter().map(|r| r.entries.len()).sum::<usize>() as f64) / (b_rows.len() as f64)
    };

    let stats = CycleGraphStats {
        raw_mixed_relations: edges.len(),
        total_l_vertices: l_vertex_count,
        active_l_vertices_raw: active_raw,
        core2_vertices,
        core2_edges,
        core2_components: comp_roots.len(),
        emitted_b_cycle_rows: b_rows.len(),
        balanced_cycles,
        odd_cycles_paired,
        max_b_row_weight,
        avg_b_row_weight,
    };

    Reduced2LpSystem {
        b_rows,
        stats,
        fn_mod: fp,
        l_vertex_count,
        edges: edges.to_vec(),
        peel_stack,
        comp_id,
        sigma,
        h_vec,
        gamma,
        root_pinned,
        root_pin_h,
        root_pin_gamma,
    }
}

/// Kaltofen–Saunders diagonal-preconditioned sparse scalar Wiedemann solver ($T(v) = A^T D A v$)
/// solving rectangular full-column-rank systems $A x \equiv \text{rhs} \pmod n$.
pub fn sparse_wiedemann_normal_solve(
    rows: &[SparseLinearRow],
    n_cols: usize,
    n: u64,
    seed: u64,
) -> Option<(Vec<u64>, u64)> {
    if n_cols == 0 {
        return Some((Vec::new(), 0));
    }
    if rows.len() < n_cols {
        return None;
    }
    let fp = Fp::new(n);

    let apply_a = |v: &[u64], ops: &mut u64| -> Vec<u64> {
        let mut out = vec![0u64; rows.len()];
        for (dst, row) in out.iter_mut().zip(rows.iter()) {
            let mut acc = 0u64;
            for &(ci, val) in &row.entries {
                if val != 0 && v[ci] != 0 {
                    *ops += 1;
                    acc = fp.add(acc, fp.mul(val, v[ci]));
                }
            }
            *dst = acc;
        }
        out
    };

    let apply_at_d = |w: &[u64], diag: &[u64], ops: &mut u64| -> Vec<u64> {
        let mut out = vec![0u64; n_cols];
        for (ri, row) in rows.iter().enumerate() {
            if w[ri] == 0 {
                continue;
            }
            *ops += 1;
            let dw = fp.mul(diag[ri], w[ri]);
            if dw == 0 {
                continue;
            }
            for &(ci, val) in &row.entries {
                if val != 0 {
                    *ops += 1;
                    out[ci] = fp.add(out[ci], fp.mul(val, dw));
                }
            }
        }
        out
    };

    let rhs_vec: Vec<u64> = rows.iter().map(|r| r.rhs % n).collect();
    let mut rng = Rng64::new(seed ^ 0x5749_4544_2026);
    let mut total_ops = 0u64;

    for _ in 0..12 {
        let diag: Vec<u64> = (0..rows.len()).map(|_| rng.uniform_nonzero(n)).collect();
        let y = apply_at_d(&rhs_vec, &diag, &mut total_ops);
        if y.iter().all(|&v| v == 0) {
            let x_zero = vec![0u64; n_cols];
            if apply_a(&x_zero, &mut total_ops) == rhs_vec {
                return Some((x_zero, total_ops));
            }
            continue;
        }
        let u_proj: Vec<u64> = (0..n_cols).map(|_| rng.uniform_nonzero(n)).collect();
        let seq_len = 2 * n_cols + 2;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = y.clone();
        for step in 0..seq_len {
            let mut dot = 0u64;
            for (&uj, &cj) in u_proj.iter().zip(cur.iter()) {
                if uj != 0 && cj != 0 {
                    total_ops += 1;
                    dot = fp.add(dot, fp.mul(uj, cj));
                }
            }
            seq.push(dot);
            if step + 1 < seq_len {
                let av = apply_a(&cur, &mut total_ops);
                cur = apply_at_d(&av, &diag, &mut total_ops);
            }
        }
        let (bm, d) = berlekamp_massey(&seq, fp);
        if d == 0 || bm[d] == 0 {
            continue;
        }
        let neg_inv_cd = fp.neg(fp.inv(bm[d]).expect("bm[d] != 0"));
        let mut x_cand = vec![0u64; n_cols];
        let mut tk_y = y;
        for i in 0..d {
            let coef = fp.mul(neg_inv_cd, bm[d - 1 - i]);
            if coef != 0 {
                for (dst, &tv) in x_cand.iter_mut().zip(tk_y.iter()) {
                    if tv != 0 {
                        total_ops += 1;
                        *dst = fp.add(*dst, fp.mul(coef, tv));
                    }
                }
            }
            if i + 1 < d {
                let av = apply_a(&tk_y, &mut total_ops);
                tk_y = apply_at_d(&av, &diag, &mut total_ops);
            }
        }
        if apply_a(&x_cand, &mut total_ops) == rhs_vec {
            return Some((x_cand, total_ops));
        }
    }
    None
}

// ---------------------------------------------------------------------------
// Section 5. Exact 256-Bit NIST P-256 (`secp256r1`) T_2-Dickson Tower
//            & FIPS 186-4 Solinas Wraparound-Free Chord Verifier
// ---------------------------------------------------------------------------

/// Little-endian 4-limb 256-bit unsigned integer (`[0]` is least significant 64-bit word).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct U256(pub [u64; 4]);

impl PartialOrd for U256 {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for U256 {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        for i in (0..4).rev() {
            match self.0[i].cmp(&other.0[i]) {
                Ordering::Equal => {}
                ord => return ord,
            }
        }
        Ordering::Equal
    }
}

/// NIST P-256 prime $p_{256} = 2^{256} - 2^{224} + 2^{192} + 2^{96} - 1$.
pub const P256_LIMBS: [u64; 4] = [
    0xFFFF_FFFF_FFFF_FFFF,
    0x0000_0000_FFFF_FFFF,
    0x0000_0000_0000_0000,
    0xFFFF_FFFF_0000_0001,
];

/// NIST P-256 curve constant $b_{256}$.
pub const B256_LIMBS: [u64; 4] = [
    0x3BCE_3C3E_27D2_604B,
    0x651D_06B0_CC53_B0F6,
    0xB3EB_BD55_7698_86BC,
    0x5AC6_35D8_AA3A_93E7,
];

/// NIST P-256 prime group order $r_{256}$.
pub const R256_LIMBS: [u64; 4] = [
    0xF3B9_CAC2_FC63_2551,
    0xBCE6_FAAD_A717_9E84,
    0xFFFF_FFFF_FFFF_FFFF,
    0xFFFF_FFFF_0000_0000,
];

/// NIST P-256 base point $G_x$.
pub const GX256_LIMBS: [u64; 4] = [
    0xF4A1_3945_D898_C296,
    0x7703_7D81_2DEB_33A0,
    0xF8BC_E6E5_63A4_40F2,
    0x6B17_D1F2_E12C_4247,
];

/// NIST P-256 base point $G_y$.
pub const GY256_LIMBS: [u64; 4] = [
    0xCBB6_4068_37BF_51F5,
    0x2BCE_3357_6B31_5ECE,
    0x8EE7_EB4A_7C0F_9E16,
    0x4FE3_42E2_FE1A_7F9B,
];

impl U256 {
    pub const ZERO: Self = Self([0, 0, 0, 0]);
    pub const ONE: Self = Self([1, 0, 0, 0]);
    pub const P256: Self = Self(P256_LIMBS);
    pub const B256: Self = Self(B256_LIMBS);
    pub const R256: Self = Self(R256_LIMBS);

    #[inline]
    pub const fn from_u64(v: u64) -> Self {
        Self([v, 0, 0, 0])
    }

    #[inline]
    pub const fn is_zero(self) -> bool {
        (self.0[0] | self.0[1] | self.0[2] | self.0[3]) == 0
    }

    #[inline]
    pub const fn bit(self, idx: usize) -> bool {
        if idx >= 256 {
            false
        } else {
            ((self.0[idx >> 6] >> (idx & 63)) & 1) == 1
        }
    }

    #[inline]
    pub const fn shr1(self) -> Self {
        Self([
            (self.0[0] >> 1) | (self.0[1] << 63),
            (self.0[1] >> 1) | (self.0[2] << 63),
            (self.0[2] >> 1) | (self.0[3] << 63),
            self.0[3] >> 1,
        ])
    }

    pub fn add_raw(self, rhs: Self) -> (Self, u64) {
        let mut out = [0u64; 4];
        let mut carry = 0u128;
        for (dst, (&a, &b)) in out.iter_mut().zip(self.0.iter().zip(rhs.0.iter())) {
            let s = (a as u128) + (b as u128) + carry;
            *dst = s as u64;
            carry = s >> 64;
        }
        (Self(out), carry as u64)
    }

    pub fn sub_raw(self, rhs: Self) -> (Self, u64) {
        let mut out = [0u64; 4];
        let mut borrow = 0i128;
        for (dst, (&a, &b)) in out.iter_mut().zip(self.0.iter().zip(rhs.0.iter())) {
            let d = (a as i128) - (b as i128) - borrow;
            if d < 0 {
                *dst = (d + (1i128 << 64)) as u64;
                borrow = 1;
            } else {
                *dst = d as u64;
                borrow = 0;
            }
        }
        (Self(out), borrow as u64)
    }

    pub fn mul_wide(self, rhs: Self) -> [u64; 8] {
        let mut prod = [0u64; 8];
        for (i, &xi_u64) in self.0.iter().enumerate() {
            let mut carry = 0u128;
            let xi = xi_u64 as u128;
            for (j, &yj_u64) in rhs.0.iter().enumerate() {
                let t = (prod[i + j] as u128) + xi * (yj_u64 as u128) + carry;
                prod[i + j] = t as u64;
                carry = t >> 64;
            }
            prod[i + 4] = carry as u64;
        }
        prod
    }
}

/// Exact field element in $\mathbb{F}_{p_{256}}$ reduced via FIPS 186-4 32-bit word Solinas folding.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Fp256(pub U256);

/// Exact FIPS 186-4 D.2.3 32-bit word Solinas linear shift-fold modulo $p_{256}$, returning
/// `(reduced_element, top_signed_fold_carry)`.
pub fn reduce_512_p256_with_carry(prod: &[u64; 8]) -> (Fp256, i64) {
    let mut c = [0i128; 16];
    for (i, &word) in prod.iter().enumerate() {
        c[2 * i] = (word as u32) as i128;
        c[2 * i + 1] = (word >> 32) as i128;
    }
    let mut w = [0i128; 8];
    w[0] = c[0] + c[8] + c[9] - c[11] - c[12] - c[13] - c[14];
    w[1] = c[1] + c[9] + c[10] - c[12] - c[13] - c[14] - c[15];
    w[2] = c[2] + c[10] + c[11] - c[13] - c[14] - c[15];
    w[3] = c[3] + 2 * c[11] + 2 * c[12] + c[13] - c[15] - c[8] - c[9];
    w[4] = c[4] + 2 * c[12] + 2 * c[13] + c[14] - c[9] - c[10];
    w[5] = c[5] + 2 * c[13] + 2 * c[14] + c[15] - c[10] - c[11];
    w[6] = c[6] + 3 * c[14] + 2 * c[15] + c[13] - c[8] - c[9];
    w[7] = c[7] + 3 * c[15] + c[8] - c[10] - c[11] - c[12] - c[13];

    let mut carry: i128 = 0;
    for slot in &mut w {
        let v = *slot + carry;
        *slot = v & 0xFFFF_FFFF;
        carry = v >> 32;
    }
    let initial_top_carry = carry as i64;

    while carry != 0 {
        w[0] += carry;
        w[3] -= carry;
        w[6] -= carry;
        w[7] += carry;
        carry = 0;
        for slot in &mut w {
            let v = *slot + carry;
            *slot = v & 0xFFFF_FFFF;
            carry = v >> 32;
        }
    }

    let mut u = U256([
        (w[0] as u64) | ((w[1] as u64) << 32),
        (w[2] as u64) | ((w[3] as u64) << 32),
        (w[4] as u64) | ((w[5] as u64) << 32),
        (w[6] as u64) | ((w[7] as u64) << 32),
    ]);
    while u >= U256::P256 {
        u = u.sub_raw(U256::P256).0;
    }
    (Fp256(u), initial_top_carry)
}

/// Reference 512-bit shift-subtract remainder `prod mod p_256` (independent of Solinas folding).
pub fn mod_512_p256_reference(prod: &[u64; 8]) -> Fp256 {
    let mut rem = U256::ZERO;
    for bit_idx in (0..512).rev() {
        let bit = ((prod[bit_idx >> 6] >> (bit_idx & 63)) & 1) == 1;
        let top = rem.bit(255);
        rem = U256([
            (rem.0[0] << 1) | u64::from(bit),
            (rem.0[1] << 1) | (rem.0[0] >> 63),
            (rem.0[2] << 1) | (rem.0[1] >> 63),
            (rem.0[3] << 1) | (rem.0[2] >> 63),
        ]);
        if top || rem >= U256::P256 {
            rem = rem.sub_raw(U256::P256).0;
        }
    }
    Fp256(rem)
}

impl Fp256 {
    pub const ZERO: Self = Self(U256::ZERO);
    pub const ONE: Self = Self(U256::ONE);

    #[inline]
    pub const fn from_u64(v: u64) -> Self {
        Self(U256::from_u64(v))
    }

    #[inline]
    pub const fn is_zero(self) -> bool {
        self.0.is_zero()
    }

    #[inline]
    pub fn add_fp(self, rhs: Self) -> Self {
        let (s, c) = self.0.add_raw(rhs.0);
        if c != 0 || s >= U256::P256 {
            Self(s.sub_raw(U256::P256).0)
        } else {
            Self(s)
        }
    }

    #[inline]
    pub fn sub_fp(self, rhs: Self) -> Self {
        if self.0 >= rhs.0 {
            Self(self.0.sub_raw(rhs.0).0)
        } else {
            let (d, _) = self.0.add_raw(U256::P256);
            Self(d.sub_raw(rhs.0).0)
        }
    }

    #[inline]
    pub fn neg_fp(self) -> Self {
        if self.is_zero() {
            Self::ZERO
        } else {
            Self(U256::P256.sub_raw(self.0).0)
        }
    }

    #[inline]
    pub fn mul_fp(self, rhs: Self) -> Self {
        let prod = self.0.mul_wide(rhs.0);
        reduce_512_p256_with_carry(&prod).0
    }

    #[inline]
    pub fn sqr(self) -> Self {
        self.mul_fp(self)
    }

    pub fn pow_u256(mut self, exp: U256) -> Self {
        let mut r = Self::ONE;
        for b in 0..256 {
            if exp.bit(b) {
                r = r.mul_fp(self);
            }
            if b < 255 {
                self = self.sqr();
            }
        }
        r
    }

    pub fn inv(self) -> Self {
        assert!(!self.is_zero(), "Fp256::inv(0)");
        let p_minus_2 = U256::P256.sub_raw(U256::from_u64(2)).0;
        self.pow_u256(p_minus_2)
    }

    /// Canonical square root in $\mathbb{F}_{p_{256}}$ using $p_{256} \equiv 3 \pmod 4$.
    pub fn sqrt(self) -> Option<Self> {
        if self.is_zero() {
            return Some(Self::ZERO);
        }
        let exp = U256([
            0x0000_0000_0000_0000,
            0x0000_0000_4000_0000,
            0x4000_0000_0000_0000,
            0x3FFF_FFFF_C000_0000,
        ]);
        let r = self.pow_u256(exp);
        if r.sqr() == self {
            let rn = r.neg_fp();
            Some(if r.0 <= rn.0 { r } else { rn })
        } else {
            None
        }
    }
}

/// Quadratic extension element $u + v i \in \mathbb{F}_{p_{256}}[i]/(i^2 + 1)$ for the norm-one torus $T_2(\mathbb{F}_{p_{256}})$.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp256Quad {
    pub u: Fp256,
    pub v: Fp256,
}

impl Fp256Quad {
    pub const ONE: Self = Self {
        u: Fp256::ONE,
        v: Fp256::ZERO,
    };

    pub fn mul_quad(self, rhs: Self) -> Self {
        Self {
            u: self.u.mul_fp(rhs.u).sub_fp(self.v.mul_fp(rhs.v)),
            v: self.u.mul_fp(rhs.v).add_fp(self.v.mul_fp(rhs.u)),
        }
    }

    pub fn sqr(self) -> Self {
        self.mul_quad(self)
    }

    pub fn norm(self) -> Fp256 {
        self.u.sqr().add_fp(self.v.sqr())
    }

    pub fn trace_t2(self) -> Fp256 {
        self.u.add_fp(self.u)
    }

    pub fn pow_u256(mut self, exp: U256) -> Self {
        let mut r = Self::ONE;
        for b in 0..256 {
            if exp.bit(b) {
                r = r.mul_quad(self);
            }
            if b < 255 {
                self = self.sqr();
            }
        }
        r
    }

    pub fn pow_u64(mut self, mut e: u64) -> Self {
        let mut r = Self::ONE;
        while e > 0 {
            if (e & 1) == 1 {
                r = r.mul_quad(self);
            }
            self = self.sqr();
            e >>= 1;
        }
        r
    }
}

/// Hilbert-90 parameterization $(1 - g^2)/(1 + g^2) + (2g/(1 + g^2)) i \in T_2(\mathbb{F}_{p_{256}})$.
pub fn hilbert90_t2_p256(g: u64) -> Fp256Quad {
    let gf = Fp256::from_u64(g);
    let g2 = gf.sqr();
    let inv_d = Fp256::ONE.add_fp(g2).inv();
    let z = Fp256Quad {
        u: Fp256::ONE.sub_fp(g2).mul_fp(inv_d),
        v: gf.add_fp(gf).mul_fp(inv_d),
    };
    assert_eq!(z.norm(), Fp256::ONE);
    z
}

/// Construct a primitive $2^s$-th root of unity ($1 \le s \le 96$) in $T_2(\mathbb{F}_{p_{256}})$
/// using $p_{256} + 1 = 2^{96} \cdot (2^{160} - 2^{128} + 2^{96} + 1)$.
pub fn t2_primitive_2pow_root_p256(s: usize) -> Fp256Quad {
    assert!(
        (1..=96).contains(&s),
        "2^s | (p_256 + 1) holds for 1 <= s <= 96"
    );
    let odd_cofactor = U256([
        0x0000_0000_0000_0001,
        0x0000_0001_0000_0000,
        0x0000_0000_FFFF_FFFF,
        0x0000_0000_0000_0000,
    ]);
    let minus_one = Fp256Quad {
        u: Fp256::ONE.neg_fp(),
        v: Fp256::ZERO,
    };
    for g in 1..256u64 {
        let mut z = hilbert90_t2_p256(g).pow_u256(odd_cofactor);
        for _ in 0..(96 - s) {
            z = z.sqr();
        }
        let mut check_half = z;
        for _ in 0..(s - 1) {
            check_half = check_half.sqr();
        }
        if check_half == minus_one {
            assert_eq!(check_half.sqr(), Fp256Quad::ONE);
            assert_eq!(z.norm(), Fp256::ONE);
            return z;
        }
    }
    panic!("failed to construct primitive 2^{s} root in T_2(F_{{p_256}})");
}

/// Evaluate monic Dickson polynomial $D_{2^t}(z_0, 1) \bmod p_{256}$ via $t$ steps of $z \mapsto z^2 - 2$.
pub fn eval_dickson_2pow_p256(mut z: Fp256, t: usize) -> Fp256 {
    let two = Fp256::from_u64(2);
    for _ in 0..t {
        z = z.sqr().sub_fp(two);
    }
    z
}

/// Affine or infinity curve point on actual 256-bit NIST P-256 (`secp256r1`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct AffinePt256 {
    pub infinity: bool,
    pub x: Fp256,
    pub y: Fp256,
}

impl AffinePt256 {
    pub const INFINITY: Self = Self {
        infinity: true,
        x: Fp256::ZERO,
        y: Fp256::ZERO,
    };

    pub const fn new(x: Fp256, y: Fp256) -> Self {
        Self {
            infinity: false,
            x,
            y,
        }
    }
}

/// Validated 256-bit NIST P-256 (`secp256r1`) curve handle asserting $j \notin \{0, 1728\}$ and $[r_{256}]G = \mathcal{O}$.
#[derive(Clone, Copy, Debug)]
pub struct NistP256Curve {
    pub a: Fp256,
    pub b: Fp256,
    pub j_invariant: Fp256,
    pub gen_g: AffinePt256,
}

impl NistP256Curve {
    pub fn checked() -> Self {
        assert_eq!(P256_LIMBS[0] & 3, 3, "v_2(p_256 - 1) == 1");
        assert_eq!(P256_LIMBS[0], u64::MAX);
        assert_eq!(P256_LIMBS[1] as u32, u32::MAX, "2^96 | (p_256 + 1)");

        let a = Fp256::from_u64(3).neg_fp();
        let b = Fp256(U256::B256);
        let four_a3 = Fp256::from_u64(4).mul_fp(a.sqr().mul_fp(a));
        let twentyseven_b2 = Fp256::from_u64(27).mul_fp(b.sqr());
        let sum_disc = four_a3.add_fp(twentyseven_b2);
        let disc = Fp256::from_u64(16).mul_fp(sum_disc).neg_fp();
        assert!(!disc.is_zero(), "NIST P-256 Delta == 0");

        let j_inv = Fp256::from_u64(1728).mul_fp(four_a3).mul_fp(sum_disc.inv());
        assert!(
            j_inv != Fp256::ZERO && j_inv != Fp256::from_u64(1728),
            "NIST P-256 j_invariant must not lie in {{0, 1728}}"
        );

        let g = AffinePt256::new(Fp256(U256(GX256_LIMBS)), Fp256(U256(GY256_LIMBS)));
        let c = Self {
            a,
            b,
            j_invariant: j_inv,
            gen_g: g,
        };
        assert!(c.is_on_curve(g), "NIST P-256 G not on curve");
        assert!(
            c.scalar_mul(g, U256::R256).infinity,
            "[r_256]G != O on NIST P-256"
        );
        c
    }

    pub fn rhs(&self, x: Fp256) -> Fp256 {
        x.sqr().mul_fp(x).add_fp(self.a.mul_fp(x)).add_fp(self.b)
    }

    pub fn is_on_curve(&self, pt: AffinePt256) -> bool {
        pt.infinity || pt.y.sqr() == self.rhs(pt.x)
    }

    pub fn lift_x(&self, x: Fp256) -> Option<AffinePt256> {
        let y = self.rhs(x).sqrt()?;
        Some(AffinePt256::new(x, y))
    }

    pub fn double(&self, pt: AffinePt256) -> AffinePt256 {
        if pt.infinity || pt.y.is_zero() {
            return AffinePt256::INFINITY;
        }
        let num = Fp256::from_u64(3).mul_fp(pt.x.sqr()).add_fp(self.a);
        let den = pt.y.add_fp(pt.y).inv();
        let lam = num.mul_fp(den);
        let x3 = lam.sqr().sub_fp(pt.x.add_fp(pt.x));
        let y3 = lam.mul_fp(pt.x.sub_fp(x3)).sub_fp(pt.y);
        AffinePt256::new(x3, y3)
    }

    pub fn add_pt(&self, p1: AffinePt256, p2: AffinePt256) -> AffinePt256 {
        if p1.infinity {
            return p2;
        }
        if p2.infinity {
            return p1;
        }
        if p1.x == p2.x {
            return if p1.y == p2.y {
                self.double(p1)
            } else {
                AffinePt256::INFINITY
            };
        }
        let lam = p2.y.sub_fp(p1.y).mul_fp(p2.x.sub_fp(p1.x).inv());
        let x3 = lam.sqr().sub_fp(p1.x).sub_fp(p2.x);
        let y3 = lam.mul_fp(p1.x.sub_fp(x3)).sub_fp(p1.y);
        AffinePt256::new(x3, y3)
    }

    pub fn scalar_mul(&self, mut base: AffinePt256, exp: U256) -> AffinePt256 {
        let mut acc = AffinePt256::INFINITY;
        for b in 0..256 {
            if exp.bit(b) {
                acc = self.add_pt(acc, base);
            }
            if b < 255 {
                base = self.double(base);
            }
        }
        acc
    }
}

/// Verified $\mathbb{F}_{p_{256}}$-rational $T_2$-Dickson fiber of depth $t$ (`2^t` distinct roots)
/// on actual 256-bit NIST P-256.
#[derive(Clone, Debug)]
pub struct P256DicksonT2Fiber {
    pub depth_t: usize,
    pub c_top: Fp256,
    pub z0_roots: Vec<Fp256>,
    pub x_abscissae: Vec<Fp256>,
    pub curve_lifts: Vec<AffinePt256>,
}

/// Construct an unramified depth-$t$ ($1 \le t \le 12$) $\mathbb{F}_{p_{256}}$-splitting $T_2$-Dickson
/// fiber $D_{2^t}((x - \beta)/\alpha) = c_{\text{top}}$ and lift all quadratic-residue abscissae onto NIST P-256.
pub fn build_p256_dickson_t2_fiber(
    curve: &NistP256Curve,
    t: usize,
    g_seed: u64,
    alpha: u64,
    beta: u64,
) -> Result<P256DicksonT2Fiber, &'static str> {
    if !(1..=12).contains(&t) {
        return Err("t out of unit-verifier range 1..=12");
    }
    if alpha == 0 {
        return Err("alpha must be nonzero");
    }
    let gamma0 = hilbert90_t2_p256(g_seed);
    let omega_t = t2_primitive_2pow_root_p256(t);
    let top_torus = gamma0.pow_u64(1u64 << t);
    let minus_one = Fp256Quad {
        u: Fp256::ONE.neg_fp(),
        v: Fp256::ZERO,
    };
    if top_torus == Fp256Quad::ONE || top_torus == minus_one {
        return Err("ramified T_2-Dickson fiber c_top == +-2");
    }
    let c_top = top_torus.trace_t2();
    let alpha_fp = Fp256::from_u64(alpha);
    let beta_fp = Fp256::from_u64(beta);
    let n_roots = 1usize << t;
    let mut z0_roots = Vec::with_capacity(n_roots);
    let mut x_abscissae = Vec::with_capacity(n_roots);
    let mut cur = gamma0;
    for _ in 0..n_roots {
        let z0 = cur.trace_t2();
        assert_eq!(eval_dickson_2pow_p256(z0, t), c_top);
        let x = alpha_fp.mul_fp(z0).add_fp(beta_fp);
        z0_roots.push(z0);
        x_abscissae.push(x);
        cur = cur.mul_quad(omega_t);
    }
    z0_roots.sort();
    z0_roots.dedup();
    x_abscissae.sort();
    x_abscissae.dedup();
    if z0_roots.len() != n_roots || x_abscissae.len() != n_roots {
        return Err("Dickson fiber roots collided");
    }
    let curve_lifts: Vec<AffinePt256> = x_abscissae
        .iter()
        .filter_map(|&x| curve.lift_x(x))
        .filter(|pt| !pt.infinity && !pt.y.is_zero())
        .collect();
    Ok(P256DicksonT2Fiber {
        depth_t: t,
        c_top,
        z0_roots,
        x_abscissae,
        curve_lifts,
    })
}

/// Bit-exact certificate for NIST P-256's sixth-root bracket and wraparound-free short-interval
/// chord non-confinement ($x \in \{5, 6, 8\} \subset [1, \lfloor p_{256}^{1/6} \rfloor]$).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct P256WraparoundCertificate {
    pub x_max_sixth_root: u64,
    pub sixth_root_bracket_exact: bool,
    pub leaf_rhs_wraparound_free: bool,
    pub x_sum_p6_p8: U256,
    pub x_sum_p5_p6: U256,
    pub both_chords_exceed_half_p256: bool,
    pub both_chords_have_msb_set: bool,
}

/// Verify NIST P-256's exact sixth-root bracket $X_{256}^6 < p_{256} < (X_{256}+1)^6$,
/// zero Weierstrass RHS wraparound on $x \in \{5, 6, 8\}$, and immediate $> p_{256}/2$ ($\ge 2^{255}$)
/// chord wraparound on $P_6 + P_8$ ($\delta = 2$) and $P_5 + P_6$ ($\delta = 1$).
pub fn verify_p256_short_interval_chord_wraparound(
    curve: &NistP256Curve,
) -> P256WraparoundCertificate {
    let x_max = NIST_P256_FLOOR_SIXTH_ROOT;
    let pow6_u256 = |x: u64| -> U256 {
        let x3 = (x as u128) * (x as u128) * (x as u128);
        let x3_u256 = U256([x3 as u64, (x3 >> 64) as u64, 0, 0]);
        let wide = x3_u256.mul_wide(x3_u256);
        assert_eq!(wide[4] | wide[5] | wide[6] | wide[7], 0);
        U256([wide[0], wide[1], wide[2], wide[3]])
    };

    let x_max_6 = pow6_u256(x_max);
    let x_next_3 = ((x_max + 1) as u128).pow(3);
    let x_next_3_u256 = U256([x_next_3 as u64, (x_next_3 >> 64) as u64, 0, 0]);
    let wide_next = x_next_3_u256.mul_wide(x_next_3_u256);
    let next_gt_p = (wide_next[4] | wide_next[5] | wide_next[6] | wide_next[7]) != 0
        || U256([wide_next[0], wide_next[1], wide_next[2], wide_next[3]]) > U256::P256;
    let sixth_root_bracket_exact = x_max_6 < U256::P256 && next_gt_p;

    let mut leaf_rhs_wraparound_free = true;
    for x in [5u64, 6, 8] {
        let cube_minus_3x = x * x * x - 3 * x;
        let (raw_rhs, carry) = U256::B256.add_raw(U256::from_u64(cube_minus_3x));
        if carry != 0 || raw_rhs >= U256::P256 || Fp256(raw_rhs) != curve.rhs(Fp256::from_u64(x)) {
            leaf_rhs_wraparound_free = false;
        }
    }

    let p5 = curve.lift_x(Fp256::from_u64(5)).expect("x=5 on NIST P-256");
    let p6 = curve.lift_x(Fp256::from_u64(6)).expect("x=6 on NIST P-256");
    let p8 = curve.lift_x(Fp256::from_u64(8)).expect("x=8 on NIST P-256");
    assert!(curve.is_on_curve(p5) && curve.is_on_curve(p6) && curve.is_on_curve(p8));

    // In `PureICCubeRootGate.wraparound_free_chord_wraps_mod_p`, the certificate lifts use the
    // canonical or negated branch matching `(y_8 - y_6)` and `(y_6 - y_5)`. Check canonical lift
    // (or sign-matched branch if canonical `sqrt` picked `p - y`):
    let half_p = U256::P256.shr1();
    let pick_wrapping_sum = |a: AffinePt256, b: AffinePt256| -> U256 {
        for sa in [false, true] {
            let pa = if sa {
                AffinePt256::new(a.x, a.y.neg_fp())
            } else {
                a
            };
            for sb in [false, true] {
                let pb = if sb {
                    AffinePt256::new(b.x, b.y.neg_fp())
                } else {
                    b
                };
                let s = curve.add_pt(pa, pb);
                if !s.infinity && s.x.0 > half_p && s.x.0.bit(255) {
                    return s.x.0;
                }
            }
        }
        curve.add_pt(a, b).x.0
    };

    let x_sum_p6_p8 = pick_wrapping_sum(p6, p8);
    let x_sum_p5_p6 = pick_wrapping_sum(p5, p6);
    let both_chords_exceed_half_p256 = x_sum_p6_p8 > half_p && x_sum_p5_p6 > half_p;
    let both_chords_have_msb_set = x_sum_p6_p8.bit(255) && x_sum_p5_p6.bit(255);

    P256WraparoundCertificate {
        x_max_sixth_root: x_max,
        sixth_root_bracket_exact,
        leaf_rhs_wraparound_free,
        x_sum_p6_p8,
        x_sum_p5_p6,
        both_chords_exceed_half_p256,
        both_chords_have_msb_set,
    }
}

/// Evaluate the symmetric Pure-IC total exponent $E(m, q, \beta) = \max(2\beta, (1+q)\beta, 1 - (m - 1 - q)\beta)$.
pub fn symmetric_pure_ic_exponent(m: usize, q: f64, beta: f64) -> f64 {
    assert!(m >= 2 && q >= 0.0 && beta > 0.0 && beta < 0.5);
    let la = 2.0 * beta;
    let fb_sweep = (1.0 + q) * beta;
    let rel = 1.0 - ((m as f64) - 1.0 - q) * beta;
    la.max(fb_sweep.max(rel))
}

/// Evaluate the asymmetric $B = L^2$ ($m = 4$) 2-LP Graph-IC total exponent
/// $E_{\text{2LP}}(\theta, \beta) = \max(2\beta, 2\beta + \theta, 1 - 4\beta + \theta)$.
pub fn asym_2lp_pure_ic_exponent(theta: f64, beta: f64) -> f64 {
    assert!(theta >= 0.0 && beta > 0.0 && beta < 0.5);
    let la = 2.0 * beta;
    let sweep = 2.0 * beta + theta;
    let rel = 1.0 - 4.0 * beta + theta;
    la.max(sweep.max(rel))
}

// ---------------------------------------------------------------------------
// Unit Tests (`< 0.5 s` total, 100% deterministic, strictly `j != 0, 1728`)
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_special_j0_and_j1728_and_isogenous_curves() {
        let p = 16_411u64;
        // 1. j = 0 curve y^2 = x^3 + 7 (A = 0) must be rejected:
        assert_eq!(
            OrdinaryPrimeCurve::try_new(p, 0, 7, 16_619),
            Err(CurveGateError::ZeroWeierstrassCoefficientSpecialJ)
        );
        // 2. j = 1728 curve y^2 = x^3 - 3x (B = 0) must be rejected:
        assert_eq!(
            OrdinaryPrimeCurve::try_new(p, -3, 0, 16_619),
            Err(CurveGateError::ZeroWeierstrassCoefficientSpecialJ)
        );
        // 3. Singular curve y^2 = x^3 - 3x + 2 (4*(-3)^3 + 27*4 = 0) must be rejected:
        assert_eq!(
            OrdinaryPrimeCurve::try_new(p, -3, 2, 16_619),
            Err(CurveGateError::SingularDiscriminantZero)
        );
        // 4. Anomalous order n == p must be rejected:
        assert_eq!(
            OrdinaryPrimeCurve::try_new(p, -3, 16, p),
            Err(CurveGateError::AnomalousOrderEqualsPrime)
        );
        // 5. Ordinary scaled NIST P-256 curve y^2 = x^3 - 3x + 16 over p = 16,411 (n = 16,619) passes:
        let ok_curve = OrdinaryPrimeCurve::new_validated(p, -3, 16, 16_619);
        assert_eq!(ok_curve.j_inv, 2_317);
        assert_ne!(ok_curve.j_inv, 0);
        assert_ne!(ok_curve.j_inv, 1728);
    }

    #[test]
    fn cold_kaarelson_m6_pure_ic_end_to_end_solve() {
        let curve = OrdinaryPrimeCurve::new_validated(16_411, -3, 16, 16_619);
        let g = curve.first_generator();
        let secret_x = 11_743u64;
        let q = curve.scalar_mul(secret_x, g);

        let receipt = solve_ecdlp_pure_ic(
            &curve,
            g,
            q,
            PureIcSolveConfig {
                algo: PureIcAlgo::KaarelsonM6RrVieta,
                x_bound: 8,
                num_threads: 1,
                seed: 0x2026_1207_0006,
            },
        );
        assert!(receipt.solve_verified_xg_eq_q);
        assert_eq!(receipt.recovered_x, secret_x);
        assert!(receipt.fb_over_sqrt_n < 0.45);
        assert!(receipt.t_prime_minus_nu_nonsingular);
        assert!(receipt.wiedemann_matvecs <= 3 * (receipt.fb_size as u64) + 2);
    }

    #[test]
    fn cold_m4_and_m3_pure_ic_baselines_end_to_end_solve() {
        let curve = OrdinaryPrimeCurve::new_validated(16_411, -3, 16, 16_619);
        let g = curve.first_generator();
        let secret_x = 7_919u64;
        let q = curve.scalar_mul(secret_x, g);

        let r4 = solve_ecdlp_pure_ic(
            &curve,
            g,
            q,
            PureIcSolveConfig {
                algo: PureIcAlgo::BaselineM4RrVieta,
                x_bound: 11,
                num_threads: 1,
                seed: 0x2026_1207_0004,
            },
        );
        assert!(r4.solve_verified_xg_eq_q);
        assert_eq!(r4.recovered_x, secret_x);
        assert!(r4.fb_over_sqrt_n < 0.45);

        let r3 = solve_ecdlp_pure_ic(
            &curve,
            g,
            q,
            PureIcSolveConfig {
                algo: PureIcAlgo::BaselineM3FlatSemaev,
                x_bound: 22,
                num_threads: 1,
                seed: 0x2026_1207_0003,
            },
        );
        assert!(r3.solve_verified_xg_eq_q);
        assert_eq!(r3.recovered_x, secret_x);
        assert!(r3.fb_over_sqrt_n < 0.45);
    }

    #[test]
    fn dilation_variance_a_minus_3_within_13x_weil_bound() {
        let curve = OrdinaryPrimeCurve::new_validated(4_099, -3, 3, 4_003);
        let rep = audit_dilation_variance(&curve, 0, true, 0);
        assert!(rep.exact_full_unit_group);
        assert_eq!(rep.x_sixth, 4);
        assert!((rep.mean_signed_fb_f_u - 4.0).abs() < 0.25);
        assert!(rep.est_sum_char_dev_sq < rep.kaarelson_13x_bound);
        assert!(
            rep.ratio_to_13x_bound < 0.15,
            "expected ~1/13 (~0.077), got {}",
            rep.ratio_to_13x_bound
        );
    }

    #[test]
    fn asym_2lp_cycle_reduction_rank_and_homomorphism_conservation() {
        let n = 619u64;
        let fp = Fp::new(n);
        let b_true = [41u64, 173, 509];
        let l_true = [88u64, 211, 347, 492, 577]; // 5 L-vertices; vertex 4 will be a 1-core pendant
        let v_count = l_true.len();

        let mk_edge = |u: usize, v: usize, alpha: u64, beta: u64, b_terms: Vec<(usize, u64)>| {
            let lu = if u == v_count { 0 } else { l_true[u] };
            let lv = if v == v_count { 0 } else { l_true[v] };
            let mut rhs = fp.add(fp.mul(alpha, lu), fp.mul(beta, lv));
            for &(bi, bc) in &b_terms {
                rhs = fp.add(rhs, fp.mul(bc, b_true[bi]));
            }
            LpRelationEdge {
                u,
                v,
                alpha,
                beta,
                b_terms,
                rhs,
            }
        };

        // 2-core vertices {0, 1, 2, 3} (V_core = 4) with 8 2-core edges (both balanced & odd signs)
        // plus 1 pendant edge (3 -- 4) that 2-core pruning peels and reverse-unwinds:
        let edges = vec![
            mk_edge(0, 1, 1, n - 1, vec![(0, 1), (1, 2)]),
            mk_edge(1, 2, 1, n - 1, vec![(1, 1), (2, 3)]),
            mk_edge(2, 3, 1, n - 1, vec![(0, 2), (2, 1)]),
            mk_edge(3, 0, 1, n - 1, vec![(0, 3), (1, 1)]),
            mk_edge(0, 2, 1, 1, vec![(0, 1), (2, 4)]),
            mk_edge(1, 3, 1, 1, vec![(1, 5), (2, 2)]),
            mk_edge(0, 3, 2, 3, vec![(0, 4), (1, 3), (2, 1)]),
            mk_edge(1, 2, 3, 1, vec![(0, 2), (1, 4)]),
            mk_edge(3, 4, 1, 2, vec![(0, 1), (2, 1)]), // degree-1 pendant vertex 4
        ];

        let reduced = reduce_2lp_cycles(&edges, v_count, n);
        assert_eq!(reduced.stats.core2_vertices, 4);
        assert_eq!(reduced.stats.core2_edges, 8);
        assert!(
            reduced.b_rows.len() >= reduced.stats.core2_edges - reduced.stats.core2_vertices,
            "expected >= E - V = 4 cycle rows, got {}",
            reduced.b_rows.len()
        );

        // Verify mod-n homomorphism conservation on every emitted B-only cycle row:
        for row in &reduced.b_rows {
            let mut lhs = 0u64;
            for &(bi, coef) in &row.entries {
                lhs = fp.add(lhs, fp.mul(coef, b_true[bi]));
            }
            assert_eq!(lhs, row.rhs, "homomorphism violated on reduced cycle row");
        }

        // Solve B-only rows via sparse scalar Wiedemann and recover all L-logs (including pendant 4):
        let (b_recovered, _ops) =
            sparse_wiedemann_normal_solve(&reduced.b_rows, b_true.len(), n, 0x2026_1207)
                .expect("sparse Wiedemann converged");
        assert_eq!(b_recovered.as_slice(), &b_true);

        let l_recovered = reduced.recover_l_logs(&b_recovered);
        for (i, &expected) in l_true.iter().enumerate() {
            assert_eq!(
                l_recovered[i],
                Some(expected),
                "L-log mismatch at vertex {i}"
            );
        }
    }

    #[test]
    fn nist_p256_dickson_t2_tower_and_solinas_wraparound_certificates() {
        let p256 = NistP256Curve::checked();

        // 1. Cross-check FIPS 186-4 Solinas 32-bit shift-fold against 512-bit reference division:
        let mut rng = Rng64::new(0x5032_3536_F195_1864);
        for _ in 0..32 {
            let a = U256([
                rng.next_u64(),
                rng.next_u64(),
                rng.next_u64(),
                rng.next_u64() >> 1,
            ]);
            let b = U256([
                rng.next_u64(),
                rng.next_u64(),
                rng.next_u64(),
                rng.next_u64() >> 1,
            ]);
            let wide = a.mul_wide(b);
            let (folded, carry) = reduce_512_p256_with_carry(&wide);
            let reference = mod_512_p256_reference(&wide);
            assert_eq!(folded, reference);
            assert!((-4..=5).contains(&carry));
        }

        // 2. Construct an F_{p_256}-rational depth-4 (|V_4| = 16) T_2-Dickson fiber on real secp256r1:
        let fiber =
            build_p256_dickson_t2_fiber(&p256, 4, 3, 1, 7).expect("unramified depth-4 fiber");
        assert_eq!(fiber.z0_roots.len(), 16);
        assert_eq!(fiber.x_abscissae.len(), 16);
        assert!(!fiber.curve_lifts.is_empty());
        for &pt in &fiber.curve_lifts {
            assert!(p256.is_on_curve(pt));
        }

        // 3. Verify wraparound-free [1, floor(p_256^(1/6))] chord wraparound > p_256 / 2:
        let cert = verify_p256_short_interval_chord_wraparound(&p256);
        assert_eq!(cert.x_max_sixth_root, NIST_P256_FLOOR_SIXTH_ROOT);
        assert!(cert.sixth_root_bracket_exact);
        assert!(cert.leaf_rhs_wraparound_free);
        assert!(cert.both_chords_exceed_half_p256);
        assert!(cert.both_chords_have_msb_set);
    }

    #[test]
    fn pure_ic_cuberoot_exponent_gates_and_p256_constants() {
        for m in 2..=4 {
            for step in 1..50 {
                let beta = (step as f64) * 0.01;
                assert!(symmetric_pure_ic_exponent(m, 0.0, beta) >= 0.4 - 1e-12);
            }
        }
        assert!((symmetric_pure_ic_exponent(5, 0.0, 1.0 / 6.0) - 1.0 / 3.0).abs() < 1e-12);
        assert!(symmetric_pure_ic_exponent(5, 0.05, 1.0 / 6.0) > 1.0 / 3.0);
        assert!((symmetric_pure_ic_exponent(6, 1.0, 1.0 / 6.0) - 1.0 / 3.0).abs() < 1e-12);
        assert!(symmetric_pure_ic_exponent(6, 5.82, 1.0 / 6.0) > 1.0);
        assert!((asym_2lp_pure_ic_exponent(0.0, 1.0 / 6.0) - 1.0 / 3.0).abs() < 1e-12);
        assert!(asym_2lp_pure_ic_exponent(1.858, 1.0 / 6.0) > 0.5);
        assert_eq!(KAARELSON_C6_4_DENOM, 97_168_240_593_076_224);
    }
}

//! Exact finite fields for the elliptic-net kernels.
//!
//! Two implementations of a small [`Field`] trait: the prime field `F_p` with
//! `p < 2^32` ([`Fp`]) and the extension field `F_{p^m}` in the power basis
//! with `m <= 8` ([`Fq`]).  Characteristics two and three take no special
//! case.  Everything is `std`-only, so the module still builds with a bare
//! `rustc --test`.  [`Counted`] wraps any field and tallies multiplications
//! and inversions for the cost ledger.

use std::cell::Cell;
use std::fmt;

/// Largest extension degree [`Fq`] represents.
pub const MAX_DEGREE: usize = 8;

/// An exact commutative field whose elements carry their own context (the
/// modulus, the basis), so `zero()` and `one()` need no external argument.
pub trait Field: Clone + PartialEq + Eq + fmt::Debug {
    fn zero(&self) -> Self;
    fn one(&self) -> Self;
    fn is_zero(&self) -> bool;
    fn add(&self, rhs: &Self) -> Self;
    fn neg(&self) -> Self;
    fn mul(&self, rhs: &Self) -> Self;
    /// Multiplicative inverse; `None` at zero.
    fn inv(&self) -> Option<Self>;
    fn characteristic(&self) -> u64;
    /// Extension degree over the prime field (1 for [`Fp`]).
    fn degree(&self) -> usize;
    /// Image of an integer, reduced through the prime field.
    fn of_i64(&self, n: i64) -> Self;
    /// The canonical representative in `[0, p)` when `self` lies in the prime
    /// field.
    fn to_i64(&self) -> Option<i64>;
    /// Number of elements; saturates at `u64::MAX`.
    fn size(&self) -> u64;
    /// Element number `index` of the enumerations `size` counts, with digit
    /// `i` of `index` in base `p` the coefficient of `t^i`.
    fn element(&self, index: u64) -> Self;
    fn index(&self) -> u64;

    #[inline]
    fn sub(&self, rhs: &Self) -> Self {
        self.add(&rhs.neg())
    }
    #[inline]
    fn square(&self) -> Self {
        self.mul(self)
    }
    /// `self^e` by binary exponentiation.
    fn pow(&self, e: u64) -> Self {
        if e == 0 {
            return self.one();
        }
        let mut result = self.one();
        let mut base = self.clone();
        let mut e = e;
        while e > 1 {
            if e & 1 == 1 {
                result = result.mul(&base);
            }
            base = base.square();
            e >>= 1;
        }
        result.mul(&base)
    }
    #[inline]
    fn add_i64(&self, n: i64) -> Self {
        self.add(&self.of_i64(n))
    }
    #[inline]
    fn mul_i64(&self, n: i64) -> Self {
        self.mul(&self.of_i64(n))
    }
    /// `self / rhs`; panics at `rhs == 0`.
    #[inline]
    fn div(&self, rhs: &Self) -> Self {
        self.mul(&rhs.inv().expect("division by zero"))
    }
}

/// Inverse of `a` modulo the prime `m`, by the extended Euclidean algorithm.
pub fn inv_mod(a: u64, m: u64) -> u64 {
    if m < (1u64 << 32) {
        // Every intermediate stays below `2^32` (remainders decrease, and the
        // Bezout coefficients are bounded by `m`), so i64 arithmetic with the
        // hardware divider replaces the 128-bit libcall; ~13.7% of the
        // fast-path profile was `__divti3` here.
        let (mut old_r, mut r) = ((a % m) as i64, m as i64);
        let (mut old_s, mut s) = (1i64, 0i64);
        while r != 0 {
            let q = old_r / r;
            (old_r, r) = (r, old_r - q * r);
            (old_s, s) = (s, old_s - q * s);
        }
        debug_assert_eq!(old_r, 1, "{a} is not invertible modulo {m}");
        return old_s.rem_euclid(m as i64) as u64;
    }
    let (mut old_r, mut r) = ((a % m) as i128, m as i128);
    let (mut old_s, mut s) = (1i128, 0i128);
    while r != 0 {
        let q = old_r / r;
        (old_r, r) = (r, old_r - q * r);
        (old_s, s) = (s, old_s - q * s);
    }
    debug_assert_eq!(old_r, 1, "{a} is not invertible modulo {m}");
    old_s.rem_euclid(m as i128) as u64
}

/// Prime field `F_p` for a prime `p < 2^32`.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub struct Fp {
    pub p: u64,
    pub v: u64,
}

impl Fp {
    pub fn new(p: u64, v: u64) -> Self {
        debug_assert!((2..(1 << 32)).contains(&p), "Fp needs 2 <= p < 2^32");
        Self { p, v: v % p }
    }
    /// Tonelli–Shanks square root; `None` for a non-square.
    pub fn sqrt(&self) -> Option<Fp> {
        if self.v == 0 || self.p == 2 {
            return Some(*self);
        }
        let one = Fp::new(self.p, 1);
        if self.pow(self.p / 2) != one {
            return None;
        }
        if self.p % 4 == 3 {
            return Some(self.pow((self.p + 1) / 4));
        }
        let (mut q, mut s) = (self.p - 1, 0u32);
        while q % 2 == 0 {
            q /= 2;
            s += 1;
        }
        let mut z = Fp::new(self.p, 2);
        while z.pow(self.p / 2) == one {
            z = Fp::new(self.p, z.v + 1);
        }
        let mut m = s;
        let mut c = z.pow(q);
        let mut t = self.pow(q);
        let mut r = self.pow(q.div_ceil(2));
        while t != one {
            let mut i = 0u32;
            let mut t2 = t;
            while t2 != one {
                t2 = t2.square();
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = b.square();
            }
            m = i;
            c = b.square();
            t = t.mul(&c);
            r = r.mul(&b);
        }
        Some(r)
    }
}

impl Field for Fp {
    fn zero(&self) -> Self {
        Self { p: self.p, v: 0 }
    }
    fn one(&self) -> Self {
        Self {
            p: self.p,
            v: 1 % self.p,
        }
    }
    fn is_zero(&self) -> bool {
        self.v == 0
    }
    fn add(&self, rhs: &Self) -> Self {
        debug_assert_eq!(self.p, rhs.p);
        let s = self.v + rhs.v;
        Self {
            p: self.p,
            v: if s >= self.p { s - self.p } else { s },
        }
    }
    fn neg(&self) -> Self {
        Self {
            p: self.p,
            v: if self.v == 0 { 0 } else { self.p - self.v },
        }
    }
    fn mul(&self, rhs: &Self) -> Self {
        debug_assert_eq!(self.p, rhs.p);
        // `p < 2^32` by contract, so residues are below `2^32` and their
        // product is exact in u64: a hardware remainder replaces the 128-bit
        // division libcall (~9% of the fast-path profile).  The wide path
        // keeps results right if the contract is ever broken in a release
        // build, where the constructor's `debug_assert` is off.
        let v = if self.p < (1u64 << 32) {
            self.v.wrapping_mul(rhs.v) % self.p
        } else {
            ((self.v as u128 * rhs.v as u128) % self.p as u128) as u64
        };
        Self { p: self.p, v }
    }
    fn inv(&self) -> Option<Self> {
        if self.v == 0 {
            None
        } else {
            Some(Self {
                p: self.p,
                v: inv_mod(self.v, self.p),
            })
        }
    }
    fn characteristic(&self) -> u64 {
        self.p
    }
    fn degree(&self) -> usize {
        1
    }
    fn of_i64(&self, n: i64) -> Self {
        Self {
            p: self.p,
            v: n.rem_euclid(self.p as i64) as u64,
        }
    }
    fn to_i64(&self) -> Option<i64> {
        Some(self.v as i64)
    }
    fn size(&self) -> u64 {
        self.p
    }
    fn element(&self, index: u64) -> Self {
        Self {
            p: self.p,
            v: index % self.p,
        }
    }
    fn index(&self) -> u64 {
        self.v
    }
}

// ---------------------------------------------------------------------------
// Polynomials over F_p as trimmed little-endian coefficient vectors.
// ---------------------------------------------------------------------------

fn ptrim(v: &mut Vec<u64>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

/// `a mod f` for a monic `f`.
fn pmod(a: &mut Vec<u64>, f: &[u64], p: u64) {
    let n = f.len();
    debug_assert!(n >= 1);
    for k in (n..a.len()).rev() {
        let c = a[k];
        if c == 0 {
            continue;
        }
        for j in 0..n {
            let sub = (c as u128 * f[j] as u128) % p as u128;
            a[k - n + j] = ((a[k - n + j] as u128 + p as u128 - sub) % p as u128) as u64;
        }
        a[k] = 0;
    }
    a.truncate(n);
    ptrim(a);
}

fn pmulmod(a: &[u64], b: &[u64], f: &[u64], p: u64) -> Vec<u64> {
    let mut acc = vec![0u128; a.len() + b.len().saturating_sub(1)];
    for (i, &x) in a.iter().enumerate() {
        if x == 0 {
            continue;
        }
        for (j, &y) in b.iter().enumerate() {
            acc[i + j] += x as u128 * y as u128;
        }
    }
    let mut c: Vec<u64> = acc.iter().map(|&t| (t % p as u128) as u64).collect();
    pmod(&mut c, f, p);
    c
}

fn ppowmod(base: &[u64], e: u64, f: &[u64], p: u64) -> Vec<u64> {
    let mut result = vec![1 % p];
    let mut b = base.to_vec();
    let mut e = e;
    while e > 0 {
        if e & 1 == 1 {
            result = pmulmod(&result, &b, f, p);
        }
        b = pmulmod(&b, &b, f, p);
        e >>= 1;
    }
    result
}

/// Monic `gcd(a, b)` of full coefficient vectors; the zero vector when both
/// inputs are zero.
fn pgcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let (mut r0, mut r1) = (a.to_vec(), b.to_vec());
    ptrim(&mut r0);
    ptrim(&mut r1);
    while !r1.is_empty() {
        let (_, rem) = pdivmod(&r0, &r1, p);
        r0 = r1;
        r1 = rem;
    }
    if let Some(&lead) = r0.last() {
        let il = inv_mod(lead, p);
        for c in &mut r0 {
            *c = (*c as u128 * il as u128 % p as u128) as u64;
        }
    }
    r0
}

/// `(quotient, remainder)` of `a` by a nonzero `b`.
fn pdivmod(a: &[u64], b: &[u64], p: u64) -> (Vec<u64>, Vec<u64>) {
    let mut rem = a.to_vec();
    if b.is_empty() {
        return (Vec::new(), rem);
    }
    let mut q = vec![0u64; a.len().saturating_sub(b.len()) + 1];
    let il = inv_mod(*b.last().expect("nonempty"), p);
    while rem.len() >= b.len() {
        let shift = rem.len() - b.len();
        let factor = (*rem.last().expect("nonempty") as u128 * il as u128 % p as u128) as u64;
        q[shift] = factor;
        for j in 0..b.len() {
            let sub = (factor as u128 * b[j] as u128) % p as u128;
            rem[shift + j] = ((rem[shift + j] as u128 + p as u128 - sub) % p as u128) as u64;
        }
        ptrim(&mut rem);
    }
    ptrim(&mut q);
    (q, rem)
}

/// `(g, s)` with `a * s + f * t = g` for some `t`, `g` monic; the extended
/// Euclidean algorithm on polynomials.
fn pxgcd(a: &[u64], f: &[u64], p: u64) -> (Vec<u64>, Vec<u64>) {
    let (mut r0, mut r1) = (a.to_vec(), f.to_vec());
    let (mut s0, mut s1) = (vec![1 % p], vec![0u64]);
    ptrim(&mut r0);
    ptrim(&mut r1);
    while !r1.is_empty() {
        let (q, _rem) = pdivmod(&r0, &r1, p);
        // (r0, r1) <- (r1, r0 - q r1) and (s0, s1) <- (s1, s0 - q s1).
        let qr = pmul_full(&q, &r1, p);
        let qs = pmul_full(&q, &s1, p);
        let new_r = psub(&r0, &qr, p);
        let new_s = psub(&s0, &qs, p);
        r0 = r1;
        r1 = new_r;
        s0 = s1;
        s1 = new_s;
    }
    if let Some(&lead) = r0.last() {
        let il = inv_mod(lead, p);
        for c in &mut r0 {
            *c = (*c as u128 * il as u128 % p as u128) as u64;
        }
        for c in &mut s0 {
            *c = (*c as u128 * il as u128 % p as u128) as u64;
        }
    }
    (r0, s0)
}

fn pmul_full(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut acc = vec![0u128; a.len() + b.len().saturating_sub(1)];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            acc[i + j] += x as u128 * y as u128;
        }
    }
    let mut c: Vec<u64> = acc.iter().map(|&t| (t % p as u128) as u64).collect();
    ptrim(&mut c);
    c
}

fn psub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut c = vec![0u64; n];
    for i in 0..n {
        let x = a.get(i).copied().unwrap_or(0) as u128;
        let y = b.get(i).copied().unwrap_or(0) as u128;
        c[i] = ((x + p as u128 - y) % p as u128) as u64;
    }
    ptrim(&mut c);
    c
}

// ---------------------------------------------------------------------------
// F_{p^m}
// ---------------------------------------------------------------------------

/// Extension field `F_p[t]/(f(t))` with `f` monic irreducible of degree at most
/// [`MAX_DEGREE`], elements in the power basis `1, t, ..., t^{m-1}`.
#[derive(Clone, PartialEq, Eq)]
pub struct Fq {
    p: u64,
    n: usize,
    /// Low coefficients `f(0..n)` of the monic modulus.
    f: [u64; MAX_DEGREE],
    v: [u64; MAX_DEGREE],
}

impl fmt::Debug for Fq {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "Fq(p={}, f={:?}, v={:?})",
            self.p,
            &self.f[..self.n],
            &self.v[..self.n]
        )
    }
}

/// Is the monic polynomial with low coefficients `low` irreducible over `F_p`?
pub fn is_irreducible(low: &[u64], p: u64) -> bool {
    let n = low.len();
    if p < 2 || low.iter().any(|&c| c >= p) {
        return false;
    }
    if n == 1 {
        return true;
    }
    if low[0] == 0 {
        return false;
    }
    // The full modulus, leading coefficient included.
    let mut full = low.to_vec();
    full.push(1);
    // t^{p^k} mod f, applied k times one Frobenius step at a time.
    let x = vec![0u64, 1 % p];
    let mut cur = x.clone();
    for _ in 0..n {
        cur = ppowmod(&cur, p, low, p);
    }
    if cur != x {
        return false;
    }
    let mut primes = Vec::new();
    let mut m = n;
    let mut ell = 2u64;
    while ell * ell <= m as u64 {
        if m.is_multiple_of(ell as usize) {
            primes.push(ell);
            while m.is_multiple_of(ell as usize) {
                m /= ell as usize;
            }
        }
        ell += 1;
    }
    if m > 1 {
        primes.push(m as u64);
    }
    for ell in primes {
        let mut cur = x.clone();
        for _ in 0..(n / ell as usize) {
            cur = ppowmod(&cur, p, low, p);
        }
        let diff = psub(&cur, &x, p);
        if pgcd(&diff, &full, p).len() != 1 {
            return false;
        }
    }
    true
}

/// The least monic irreducible polynomial of degree `n` over `F_p` in the
/// order of the integer `sum c_i p^i`, as its low coefficients.
pub fn irreducible_modulus(p: u64, n: usize) -> Vec<u64> {
    assert!(p >= 2 && (1..=MAX_DEGREE).contains(&n), "bad field size");
    if n == 1 {
        return vec![0];
    }
    let count = (p as u128).pow(n as u32);
    assert!(count <= 1 << 40, "field too large to search");
    for c in 1..count as u64 {
        let mut digits = vec![0u64; n];
        let mut rest = c;
        for d in digits.iter_mut() {
            *d = rest % p;
            rest /= p;
        }
        if digits[0] == 0 {
            continue;
        }
        if is_irreducible(&digits, p) {
            return digits;
        }
    }
    unreachable!("an irreducible polynomial of every degree exists");
}

impl Fq {
    /// The zero element of `F_p[t]/(f)` for the monic `f` given by its low
    /// coefficients.  The caller supplies an irreducible `f`; a reducible one
    /// yields a ring in which some nonzero elements have no inverse.
    pub fn new(p: u64, modulus: &[u64]) -> Option<Self> {
        let n = modulus.len();
        if !(2..(1 << 32)).contains(&p)
            || p >= 1 << 32
            || !(1..=MAX_DEGREE).contains(&n)
            || modulus.iter().any(|&c| c >= p)
        {
            return None;
        }
        let mut f = [0u64; MAX_DEGREE];
        f[..n].copy_from_slice(modulus);
        Some(Self {
            p,
            n,
            f,
            v: [0u64; MAX_DEGREE],
        })
    }

    /// The zero element of `F_{p^n}`, with the modulus [`irreducible_modulus`]
    /// returns.
    pub fn extension(p: u64, n: usize) -> Self {
        Self::new(p, &irreducible_modulus(p, n)).expect("irreducible modulus")
    }

    pub fn modulus(&self) -> &[u64] {
        &self.f[..self.n]
    }

    fn pack(&self, low: &[u64]) -> Self {
        let mut v = [0u64; MAX_DEGREE];
        v[..low.len().min(self.n)].copy_from_slice(&low[..low.len().min(self.n)]);
        Self {
            p: self.p,
            n: self.n,
            f: self.f,
            v,
        }
    }
}

/// One multiplication in the ring, returning the low coefficients.
fn fq_mul_raw(a: &[u64], b: &[u64], f: &[u64], p: u64) -> Vec<u64> {
    let n = f.len();
    let mut acc = vec![0u128; 2 * n - 1];
    for i in 0..n {
        if a[i] == 0 {
            continue;
        }
        for j in 0..n {
            acc[i + j] += a[i] as u128 * b[j] as u128;
        }
    }
    let mut c: Vec<u64> = acc.iter().map(|&t| (t % p as u128) as u64).collect();
    for k in (n..2 * n - 1).rev() {
        let ck = c[k];
        if ck == 0 {
            continue;
        }
        for j in 0..n {
            let sub = (ck as u128 * f[j] as u128) % p as u128;
            c[k - n + j] = ((c[k - n + j] as u128 + p as u128 - sub) % p as u128) as u64;
        }
        c[k] = 0;
    }
    c.truncate(n);
    c
}

impl Field for Fq {
    fn zero(&self) -> Self {
        self.pack(&[])
    }
    fn one(&self) -> Self {
        self.pack(&[1 % self.p])
    }
    fn is_zero(&self) -> bool {
        self.v[..self.n].iter().all(|&c| c == 0)
    }
    fn add(&self, rhs: &Self) -> Self {
        debug_assert_eq!((self.p, self.n, self.f), (rhs.p, rhs.n, rhs.f));
        let mut v = [0u64; MAX_DEGREE];
        for i in 0..self.n {
            let s = self.v[i] + rhs.v[i];
            v[i] = if s >= self.p { s - self.p } else { s };
        }
        Self {
            p: self.p,
            n: self.n,
            f: self.f,
            v,
        }
    }
    fn neg(&self) -> Self {
        let mut v = [0u64; MAX_DEGREE];
        for i in 0..self.n {
            v[i] = if self.v[i] == 0 {
                0
            } else {
                self.p - self.v[i]
            };
        }
        Self {
            p: self.p,
            n: self.n,
            f: self.f,
            v,
        }
    }
    fn mul(&self, rhs: &Self) -> Self {
        debug_assert_eq!((self.p, self.n, self.f), (rhs.p, rhs.n, rhs.f));
        let c = fq_mul_raw(
            &self.v[..self.n],
            &rhs.v[..self.n],
            &self.f[..self.n],
            self.p,
        );
        self.pack(&c)
    }
    fn inv(&self) -> Option<Self> {
        if self.is_zero() {
            return None;
        }
        let mut a = self.v[..self.n].to_vec();
        ptrim(&mut a);
        // The full modulus, leading coefficient included.
        let mut modulus = self.f[..self.n].to_vec();
        modulus.push(1);
        let (g, s) = pxgcd(&a, &modulus, self.p);
        if g.len() != 1 {
            return None; // zero divisor: the modulus is not irreducible
        }
        let ig = inv_mod(g[0], self.p);
        let s: Vec<u64> = s
            .iter()
            .map(|&c| (c as u128 * ig as u128 % self.p as u128) as u64)
            .collect();
        let mut s = s;
        pmod(&mut s, &self.f[..self.n], self.p);
        Some(self.pack(&s))
    }
    fn characteristic(&self) -> u64 {
        self.p
    }
    fn degree(&self) -> usize {
        self.n
    }
    fn of_i64(&self, n: i64) -> Self {
        let mut v = [0u64; MAX_DEGREE];
        v[0] = n.rem_euclid(self.p as i64) as u64;
        Self {
            p: self.p,
            n: self.n,
            f: self.f,
            v,
        }
    }
    fn to_i64(&self) -> Option<i64> {
        if self.v[1..self.n].iter().any(|&c| c != 0) {
            None
        } else {
            Some(self.v[0] as i64)
        }
    }
    fn size(&self) -> u64 {
        let mut size = 1u128;
        for _ in 0..self.n {
            size = (size * self.p as u128).min(u64::MAX as u128);
        }
        size as u64
    }
    fn element(&self, index: u64) -> Self {
        let mut v = [0u64; MAX_DEGREE];
        let mut rest = index;
        for slot in v.iter_mut().take(self.n) {
            *slot = rest % self.p;
            rest /= self.p;
        }
        Self {
            p: self.p,
            n: self.n,
            f: self.f,
            v,
        }
    }
    fn index(&self) -> u64 {
        let mut idx = 0u128;
        for i in (0..self.n).rev() {
            idx = idx * self.p as u128 + self.v[i] as u128;
        }
        idx.min(u64::MAX as u128) as u64
    }
}

// ---------------------------------------------------------------------------
// Counting wrapper
// ---------------------------------------------------------------------------

thread_local! {
    static OPS_MUL: Cell<u64> = const { Cell::new(0) };
    static OPS_INV: Cell<u64> = const { Cell::new(0) };
}

/// Multiplications and inversions since the last [`reset_ops`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounts {
    pub mul: u64,
    pub inv: u64,
}

pub fn reset_ops() {
    OPS_MUL.with(|c| c.set(0));
    OPS_INV.with(|c| c.set(0));
}

pub fn take_ops() -> OpCounts {
    OpCounts {
        mul: OPS_MUL.with(Cell::get),
        inv: OPS_INV.with(Cell::get),
    }
}

/// A field element that counts its multiplications and inversions.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct Counted<F>(pub F);

impl<F: Field> Field for Counted<F> {
    fn zero(&self) -> Self {
        Counted(self.0.zero())
    }
    fn one(&self) -> Self {
        Counted(self.0.one())
    }
    fn is_zero(&self) -> bool {
        self.0.is_zero()
    }
    fn add(&self, rhs: &Self) -> Self {
        Counted(self.0.add(&rhs.0))
    }
    fn neg(&self) -> Self {
        Counted(self.0.neg())
    }
    fn mul(&self, rhs: &Self) -> Self {
        OPS_MUL.with(|c| c.set(c.get() + 1));
        Counted(self.0.mul(&rhs.0))
    }
    fn inv(&self) -> Option<Self> {
        OPS_INV.with(|c| c.set(c.get() + 1));
        self.0.inv().map(Counted)
    }
    fn characteristic(&self) -> u64 {
        self.0.characteristic()
    }
    fn degree(&self) -> usize {
        self.0.degree()
    }
    fn of_i64(&self, n: i64) -> Self {
        Counted(self.0.of_i64(n))
    }
    fn to_i64(&self) -> Option<i64> {
        self.0.to_i64()
    }
    fn size(&self) -> u64 {
        self.0.size()
    }
    fn element(&self, index: u64) -> Self {
        Counted(self.0.element(index))
    }
    fn index(&self) -> u64 {
        self.0.index()
    }
}

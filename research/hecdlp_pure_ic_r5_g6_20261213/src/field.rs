//! Op-counted prime-field (`F_p`) arithmetic, overflow-safe `u128` modular arithmetic,
//! deterministic SplitMix64 PRNG, deterministic algebraic integer factoring (trial division + SQUFOF),
//! and lightweight pure-Rust multi-limb `BigInt` for multi-prime CRT rational reconstruction.

use std::cmp::Ordering;

/// Exact field- and linear-algebra-operation cost ledger.
/// Canonical weighted cost: `FPM = fmul + fsqr + 10 * finv`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounter {
    pub fmul: u64,
    pub fsqr: u64,
    pub fadd: u64,
    pub finv: u64,
    pub group_ops: u64,
    pub la_fmul: u64,
    pub la_finv: u64,
    pub la_mods: u64,
}

impl OpCounter {
    #[inline]
    pub fn new() -> Self {
        Self::default()
    }

    #[inline]
    pub fn fpm(&self) -> u64 {
        self.fmul
            .saturating_add(self.fsqr)
            .saturating_add(self.finv.saturating_mul(10))
    }

    #[inline]
    pub fn merge(&mut self, other: &OpCounter) {
        self.fmul = self.fmul.saturating_add(other.fmul);
        self.fsqr = self.fsqr.saturating_add(other.fsqr);
        self.fadd = self.fadd.saturating_add(other.fadd);
        self.finv = self.finv.saturating_add(other.finv);
        self.group_ops = self.group_ops.saturating_add(other.group_ops);
        self.la_fmul = self.la_fmul.saturating_add(other.la_fmul);
        self.la_finv = self.la_finv.saturating_add(other.la_finv);
        self.la_mods = self.la_mods.saturating_add(other.la_mods);
    }
}

/// Deterministic SplitMix64 PRNG for bit-identical reproducible runs.
#[derive(Clone, Debug)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
    pub fn new(seed: u64) -> Self {
        Self {
            state: seed ^ 0x9E37_79B9_7F4A_7C15,
        }
    }

    pub fn from_tagged(tag: &str, p: u64, seed: u64) -> Self {
        let mut h = 0xCBF2_9CE4_8422_2325u64 ^ p.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        for &b in tag.as_bytes() {
            h ^= b as u64;
            h = h.wrapping_mul(0x0000_0100_0000_01B3);
        }
        h ^= seed.wrapping_mul(0xBF58_476D_1CE4_E5B9);
        Self::new(h)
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
    pub fn next_u128(&mut self) -> u128 {
        let hi = self.next_u64() as u128;
        let lo = self.next_u64() as u128;
        (hi << 64) | lo
    }

    #[inline]
    pub fn range_u64(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        self.next_u64() % bound
    }

    #[inline]
    pub fn nonzero_mod_r(&mut self, r: u128) -> u128 {
        debug_assert!(r > 1);
        (self.next_u128() % (r - 1)) + 1
    }
}

// ── Prime-field F_p arithmetic (p < 2^62) ──────────────────────────────

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

#[inline]
pub fn fp_neg(a: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fmul += 1;
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn fp_sqr(a: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fsqr += 1;
    ((a as u128 * a as u128) % (p as u128)) as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64, ops: &mut OpCounter) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul(acc, base, p, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_sqr(base, p, ops);
        }
    }
    acc
}

pub fn fp_inv(a: u64, p: u64, ops: &mut OpCounter) -> u64 {
    assert!(a != 0, "fp_inv called on 0 mod {p}");
    ops.finv += 1;
    let mut t = 0i128;
    let mut new_t = 1i128;
    let mut r = p as i128;
    let mut new_r = (a % p) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    debug_assert_eq!(r, 1);
    if t < 0 {
        (t + p as i128) as u64
    } else {
        t as u64
    }
}

/// Montgomery batch inversion: `1 finv + 3*(k-1) fmul` for `k` nonzero elements (`0` stays `0`).
pub fn fp_batch_invert(vals: &[u64], p: u64, ops: &mut OpCounter) -> Vec<u64> {
    let n = vals.len();
    let mut out = vec![0u64; n];
    let mut nz_idx = Vec::with_capacity(n);
    let mut prefix = Vec::with_capacity(n);
    let mut acc = 1u64;
    for (i, &v) in vals.iter().enumerate() {
        if v != 0 {
            nz_idx.push(i);
            prefix.push(acc);
            acc = if prefix.len() == 1 {
                v % p
            } else {
                fp_mul(acc, v % p, p, ops)
            };
        }
    }
    if nz_idx.is_empty() {
        return out;
    }
    let mut inv_acc = fp_inv(acc, p, ops);
    for k in (0..nz_idx.len()).rev() {
        let idx = nz_idx[k];
        if k == 0 {
            out[idx] = inv_acc;
        } else {
            out[idx] = fp_mul(inv_acc, prefix[k], p, ops);
            inv_acc = fp_mul(inv_acc, vals[idx] % p, p, ops);
        }
    }
    out
}

/// Cold-charged inversion lookup table for `1..p` using 1 Montgomery batch inversion (`1 finv + 3(p-2) fmul`).
pub fn build_inv_table(p: u64, ops: &mut OpCounter) -> Vec<u64> {
    let vals: Vec<u64> = (0..p).collect();
    fp_batch_invert(&vals, p, ops)
}

/// Zero-`fmul` exact integer Jacobi symbol `(a / n)` for odd `n >= 3` via binary quadratic reciprocity.
/// Returns `+1`, `-1`, or `0` (if `gcd(a, n) > 1`). Charges zero field multiplications (`0 fmul`).
#[inline]
pub fn jacobi_u64(mut a: u64, mut n: u64) -> i8 {
    debug_assert!(n >= 3 && (n & 1) == 1);
    a %= n;
    let mut t = 1i8;
    while a != 0 {
        let tz = a.trailing_zeros();
        a >>= tz;
        if (tz & 1) == 1 {
            let r = n & 7;
            if r == 3 || r == 5 {
                t = -t;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (a & 3) == 3 && (n & 3) == 3 {
            t = -t;
        }
        a %= n;
    }
    if n == 1 {
        t
    } else {
        0
    }
}

#[inline]
pub fn fp_legendre(a: u64, p: u64, ops: &mut OpCounter) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = fp_pow(a, (p - 1) / 2, p, ops);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Cold-charged Legendre symbol table for small primes `p` (`O(p)` squarings).
pub fn build_legendre_table(p: u64, ops: &mut OpCounter) -> Vec<i8> {
    let mut tbl = vec![-1i8; p as usize];
    tbl[0] = 0;
    for x in 1..=((p - 1) / 2) {
        let sq = fp_sqr(x, p, ops);
        tbl[sq as usize] = 1;
    }
    tbl
}

/// Deterministic Tonelli-Shanks square root returning the canonical root `<= p/2`, or `None`.
pub fn fp_sqrt(a: u64, p: u64, ops: &mut OpCounter) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if fp_legendre(a, p, ops) != 1 {
        return None;
    }
    let root = if p % 4 == 3 {
        fp_pow(a, (p + 1) / 4, p, ops)
    } else {
        let mut q = p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while fp_legendre(z, p, ops) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = fp_pow(z, q, p, ops);
        let mut t = fp_pow(a, q, p, ops);
        let mut r = fp_pow(a, q.div_ceil(2), p, ops);
        while t != 1 {
            let mut i = 1u32;
            let mut tt = fp_sqr(t, p, ops);
            while tt != 1 {
                tt = fp_sqr(tt, p, ops);
                i += 1;
            }
            let b = fp_pow(c, 1u64 << (m - i - 1), p, ops);
            m = i;
            c = fp_sqr(b, p, ops);
            t = fp_mul(t, c, p, ops);
            r = fp_mul(r, b, p, ops);
        }
        r
    };
    let neg = if root == 0 { 0 } else { p - root };
    Some(root.min(neg))
}

// ── Overflow-safe u128 arithmetic modulo arbitrary odd/prime modulus m ─

#[inline]
pub fn mod_u128_mul_raw(mut a: u128, mut b: u128, m: u128) -> u128 {
    a %= m;
    b %= m;
    if let Some(prod) = a.checked_mul(b) {
        return prod % m;
    }
    // Fast 32-bit chunking when m < 2^95 (zero overflow since m * 2^32 < 2^127 < 2^128)
    if m < (1u128 << 95) {
        let mask = (1u128 << 32) - 1;
        let b2 = b >> 64;
        let b1 = (b >> 32) & mask;
        let b0 = b & mask;
        let mut res = (a * b2) % m;
        res = ((res << 32) % m + (a * b1) % m) % m;
        res = ((res << 32) % m + (a * b0) % m) % m;
        return res;
    }
    let mut res = 0u128;
    while b > 0 {
        if b & 1 == 1 {
            let diff = m - res;
            res = if a >= diff { a - diff } else { res + a };
        }
        b >>= 1;
        if b > 0 {
            let diff = m - a;
            a = if a >= diff { a - diff } else { a + a };
        }
    }
    res
}

#[inline]
pub fn mod_u128_pow_raw(mut base: u128, mut exp: u128, m: u128) -> u128 {
    base %= m;
    let mut acc = 1u128 % m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_u128_mul_raw(acc, base, m);
        }
        exp >>= 1;
        if exp > 0 {
            base = mod_u128_mul_raw(base, base, m);
        }
    }
    acc
}

pub fn mod_u128_inv_raw(a: u128, m: u128) -> Option<u128> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut r0 = m;
    let mut r1 = a;
    let mut t0 = 0u128;
    let mut t1 = 1u128;
    while r1 != 0 {
        let q = r0 / r1;
        let rem = r0 - q * r1;
        r0 = r1;
        r1 = rem;
        let qt = mod_u128_mul_raw(q, t1, m);
        let next_t = if t0 >= qt { t0 - qt } else { m - (qt - t0) };
        t0 = t1;
        t1 = next_t;
    }
    if r0 == 1 {
        Some(t0)
    } else {
        None
    }
}

#[inline]
pub fn r_add(a: u128, b: u128, r: u128, ops: &mut OpCounter) -> u128 {
    ops.fadd += 1;
    let diff = r - a;
    if b >= diff {
        b - diff
    } else {
        a + b
    }
}

#[inline]
pub fn r_sub(a: u128, b: u128, r: u128, ops: &mut OpCounter) -> u128 {
    ops.fadd += 1;
    if a >= b {
        a - b
    } else {
        r - (b - a)
    }
}

#[inline]
pub fn r_neg(a: u128, r: u128, ops: &mut OpCounter) -> u128 {
    ops.fadd += 1;
    if a == 0 {
        0
    } else {
        r - a
    }
}

#[inline]
pub fn r_mul(a: u128, b: u128, r: u128, ops: &mut OpCounter) -> u128 {
    ops.fmul += 1;
    ops.la_fmul += 1;
    ops.la_mods += 1;
    mod_u128_mul_raw(a, b, r)
}

/// Exact 256-bit unsigned accumulator (`hi * 2^128 + lo`) for CSR row-wise delayed modular reduction
/// in `R4-L4` `b = 8` Block Wiedemann over `Z/rZ`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct U256Acc {
    pub lo: u128,
    pub hi: u128,
}

impl U256Acc {
    #[inline]
    pub const fn zero() -> Self {
        Self { lo: 0, hi: 0 }
    }

    #[inline]
    pub fn add_u128(&mut self, v: u128) {
        let (lo, carry) = self.lo.overflowing_add(v);
        self.lo = lo;
        if carry {
            self.hi = self.hi.wrapping_add(1);
        }
    }

    #[inline]
    pub fn add_wide_mul(&mut self, a: u128, b: u128) {
        // Exact 128 x 128 -> 256-bit product via 64-bit limbs.
        let a0 = a as u64 as u128;
        let a1 = a >> 64;
        let b0 = b as u64 as u128;
        let b1 = b >> 64;
        let p00 = a0 * b0;
        let p01 = a0 * b1;
        let p10 = a1 * b0;
        let p11 = a1 * b1;

        let mid_lo = (p00 >> 64) + (p01 as u64 as u128) + (p10 as u64 as u128);
        let lo = (p00 & 0xFFFF_FFFF_FFFF_FFFF) | (mid_lo << 64);
        let hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid_lo >> 64);

        let (new_lo, c1) = self.lo.overflowing_add(lo);
        self.lo = new_lo;
        self.hi = self.hi.wrapping_add(hi).wrapping_add(u128::from(c1));
    }

    /// Reduce `hi * 2^128 + lo (mod r)` in ONE modular reduction per row/lane using precomputed
    /// `pow2_128_mod_r = (2^128) mod r`.
    #[inline]
    pub fn reduce_mod_r(self, r: u128, pow2_128_mod_r: u128, ops: &mut OpCounter) -> u128 {
        ops.la_mods += 1;
        if self.hi == 0 {
            return self.lo % r;
        }
        let lo_m = self.lo % r;
        let hi_m = mod_u128_mul_raw(self.hi % r, pow2_128_mod_r, r);
        let diff = r - lo_m;
        if hi_m >= diff {
            hi_m - diff
        } else {
            lo_m + hi_m
        }
    }
}

/// Compute `2^128 mod r` once per matrix solve for `U256Acc::reduce_mod_r`.
#[inline]
pub fn pow2_128_mod_u128(r: u128) -> u128 {
    let mut acc = 1u128 % r;
    for _ in 0..128 {
        let diff = r - acc;
        acc = if acc >= diff { acc - diff } else { acc + acc };
    }
    acc
}

#[inline]
pub fn r_inv(a: u128, r: u128, ops: &mut OpCounter) -> u128 {
    ops.finv += 1;
    ops.la_finv += 1;
    mod_u128_inv_raw(a, r).expect("r_inv requires unit mod r")
}

#[inline]
pub fn r_pow(mut base: u128, mut exp: u128, r: u128, ops: &mut OpCounter) -> u128 {
    base %= r;
    let mut acc = 1u128 % r;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = r_mul(acc, base, r, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = r_mul(base, base, r, ops);
        }
    }
    acc
}

pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Deterministic Miller-Rabin primality test exact for all `u64` and strong for `u128`.
pub fn is_prime_u128(n: u128) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u128; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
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
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = mod_u128_pow_raw(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mod_u128_mul_raw(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

fn isqrt_u128(n: u128) -> u128 {
    if n < 2 {
        return n;
    }
    let mut x = 1u128 << ((128 - n.leading_zeros()).div_ceil(2));
    loop {
        let nx = (x + n / x) >> 1;
        if nx >= x {
            return x;
        }
        x = nx;
    }
}

/// Shanks SQUFOF deterministic algebraic square-form factoring for odd composite `n < 2^96`.
fn squfof_factor_one(n: u128) -> Option<u128> {
    let s0 = isqrt_u128(n);
    if s0 * s0 == n {
        return Some(s0);
    }
    const MULT: [u128; 16] = [
        1, 3, 5, 7, 11, 15, 21, 33, 35, 55, 77, 105, 115, 165, 231, 385,
    ];
    for &k in &MULT {
        let Some(kn) = n.checked_mul(k) else {
            continue;
        };
        let skn = isqrt_u128(kn);
        if skn * skn == kn {
            let g = gcd_u128(skn, n);
            if g > 1 && g < n {
                return Some(g);
            }
            continue;
        }
        let mut p_prev = skn;
        let mut q_prev = 1u128;
        let mut q_cur = kn - skn * skn;
        if q_cur == 0 {
            continue;
        }
        let mut found_sq = None;
        for step in 1..=200_000u32 {
            let b = (skn + p_prev) / q_cur;
            let p_cur = b * q_cur - p_prev;
            let q_next = q_prev
                + b * (p_prev as i128 - p_cur as i128).unsigned_abs()
                    * if p_prev >= p_cur { 1 } else { 0 }
                - if p_prev < p_cur {
                    b * (p_cur - p_prev)
                } else {
                    0
                };
            if step % 2 == 0 {
                let sq = isqrt_u128(q_cur);
                if sq * sq == q_cur {
                    found_sq = Some((p_prev, sq));
                    break;
                }
            }
            p_prev = p_cur;
            q_prev = q_cur;
            q_cur = q_next;
            if q_cur == 0 {
                break;
            }
        }
        if let Some((p_sq, r_sq)) = found_sq {
            let b0 = (skn - p_sq) / r_sq;
            let mut p_a = b0 * r_sq + p_sq;
            let mut q_a = r_sq;
            let mut q_b = (kn - p_a * p_a) / q_a;
            for _ in 0..200_000u32 {
                let b = (skn + p_a) / q_b;
                let p_next = b * q_b - p_a;
                if p_next == p_a {
                    let g = gcd_u128(n, q_b);
                    if g > 1 && g < n {
                        return Some(g);
                    }
                    break;
                }
                let q_next = if p_a >= p_next {
                    q_a + b * (p_a - p_next)
                } else {
                    q_a - b * (p_next - p_a)
                };
                p_a = p_next;
                q_a = q_b;
                q_b = q_next;
                if q_b == 0 {
                    break;
                }
            }
        }
    }
    None
}

/// Deterministic Williams p-1 / smooth-order backup splitting if SQUFOF does not split a cofactor.
fn smooth_power_factor_one(n: u128) -> Option<u128> {
    for &base in &[2u128, 3, 5, 7, 11] {
        let mut a = base % n;
        for k in 2..=60_000u128 {
            a = mod_u128_pow_raw(a, k, n);
            if k % 64 == 0 {
                let g = gcd_u128(a.saturating_sub(1), n);
                if g > 1 && g < n {
                    return Some(g);
                }
            }
        }
        let g = gcd_u128(a.saturating_sub(1), n);
        if g > 1 && g < n {
            return Some(g);
        }
    }
    None
}

fn factor_recursive(n: u128, out: &mut Vec<u128>) {
    if n <= 1 {
        return;
    }
    if is_prime_u128(n) {
        out.push(n);
        return;
    }
    if let Some(d) = squfof_factor_one(n).or_else(|| smooth_power_factor_one(n)) {
        factor_recursive(d, out);
        factor_recursive(n / d, out);
        return;
    }
    // Exhaustive fallback for small remaining composites
    let mut d = 100_003u128;
    while d * d <= n {
        if n.is_multiple_of(d) {
            factor_recursive(d, out);
            factor_recursive(n / d, out);
            return;
        }
        d += 2;
    }
    out.push(n);
}

/// Deterministic prime factorization of `n > 0` into sorted `(prime, multiplicity)` pairs.
pub fn factor_u128(mut n: u128) -> Vec<(u128, u32)> {
    let mut primes = Vec::new();
    let mut d = 2u128;
    while d * d <= n && d <= 100_000 {
        while n.is_multiple_of(d) {
            primes.push(d);
            n /= d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        factor_recursive(n, &mut primes);
    }
    primes.sort_unstable();
    let mut out: Vec<(u128, u32)> = Vec::new();
    for p in primes {
        if let Some(last) = out.last_mut() {
            if last.0 == p {
                last.1 += 1;
                continue;
            }
        }
        out.push((p, 1));
    }
    out
}

// ── Lightweight Pure-Rust Multi-Limb BigUint / BigInt for CRT ──────────

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigUint {
    /// Little-endian base `2^64` limbs, no trailing zeros.
    pub limbs: Vec<u64>,
}

impl BigUint {
    pub fn zero() -> Self {
        Self { limbs: Vec::new() }
    }

    pub fn one() -> Self {
        Self { limbs: vec![1] }
    }

    pub fn from_u64(v: u64) -> Self {
        if v == 0 {
            Self::zero()
        } else {
            Self { limbs: vec![v] }
        }
    }

    pub fn from_u128(v: u128) -> Self {
        if v == 0 {
            Self::zero()
        } else if v <= u64::MAX as u128 {
            Self {
                limbs: vec![v as u64],
            }
        } else {
            Self {
                limbs: vec![v as u64, (v >> 64) as u64],
            }
        }
    }

    fn trim(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    pub fn to_u128(&self) -> Option<u128> {
        match self.limbs.len() {
            0 => Some(0),
            1 => Some(self.limbs[0] as u128),
            2 => Some((self.limbs[0] as u128) | ((self.limbs[1] as u128) << 64)),
            _ => None,
        }
    }

    pub fn bit_len(&self) -> usize {
        if let Some(&top) = self.limbs.last() {
            (self.limbs.len() - 1) * 64 + (64 - top.leading_zeros() as usize)
        } else {
            0
        }
    }

    pub fn add(&self, other: &Self) -> Self {
        let n = self.limbs.len().max(other.limbs.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u128;
        for i in 0..n {
            let a = *self.limbs.get(i).unwrap_or(&0) as u128;
            let b = *other.limbs.get(i).unwrap_or(&0) as u128;
            let s = a + b + carry;
            out.push(s as u64);
            carry = s >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    /// Requires `self >= other`.
    pub fn sub(&self, other: &Self) -> Self {
        debug_assert!(self >= other);
        let mut out = Vec::with_capacity(self.limbs.len());
        let mut borrow = 0i128;
        for (i, &limb) in self.limbs.iter().enumerate() {
            let a = limb as i128;
            let b = *other.limbs.get(i).unwrap_or(&0) as i128;
            let mut d = a - b - borrow;
            if d < 0 {
                d += 1i128 << 64;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(d as u64);
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn mul_u64(&self, k: u64) -> Self {
        if self.is_zero() || k == 0 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u128;
        for &l in &self.limbs {
            let prod = (l as u128) * (k as u128) + carry;
            out.push(prod as u64);
            carry = prod >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.limbs.len() + other.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let mut carry = 0u128;
            for (j, &b) in other.limbs.iter().enumerate() {
                let prod = (a as u128) * (b as u128) + (out[i + j] as u128) + carry;
                out[i + j] = prod as u64;
                carry = prod >> 64;
            }
            let mut pos = i + other.limbs.len();
            while carry > 0 {
                let s = (out[pos] as u128) + carry;
                out[pos] = s as u64;
                carry = s >> 64;
                pos += 1;
            }
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn rem_u64(&self, m: u64) -> u64 {
        let m128 = m as u128;
        let mut rem = 0u128;
        for &l in self.limbs.iter().rev() {
            rem = ((rem << 64) | (l as u128)) % m128;
        }
        rem as u64
    }

    /// Binary long division returning `(quotient, remainder)`.
    pub fn div_rem(&self, d: &Self) -> (Self, Self) {
        assert!(!d.is_zero(), "BigUint division by zero");
        if self < d {
            return (Self::zero(), self.clone());
        }
        let nbits = self.bit_len();
        let mut q = vec![0u64; self.limbs.len()];
        let mut r = Self::zero();
        for bit in (0..nbits).rev() {
            // r <<= 1
            let mut carry = (self.limbs[bit / 64] >> (bit % 64)) & 1;
            for l in &mut r.limbs {
                let next_c = *l >> 63;
                *l = (*l << 1) | carry;
                carry = next_c;
            }
            if carry != 0 {
                r.limbs.push(carry);
            }
            r.trim();
            if &r >= d {
                r = r.sub(d);
                q[bit / 64] |= 1u64 << (bit % 64);
            }
        }
        let mut q_big = Self { limbs: q };
        q_big.trim();
        (q_big, r)
    }

    pub fn isqrt(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let half_bits = self.bit_len().div_ceil(2);
        let mut x = Self::zero();
        let word = half_bits / 64;
        x.limbs.resize(word + 1, 0);
        x.limbs[word] = 1u64 << (half_bits % 64);
        loop {
            let (q, _) = self.div_rem(&x);
            let s = x.add(&q);
            // nx = s >> 1
            let mut nx_limbs = s.limbs;
            let mut carry = 0u64;
            for l in nx_limbs.iter_mut().rev() {
                let next_c = *l & 1;
                *l = (*l >> 1) | (carry << 63);
                carry = next_c;
            }
            let mut nx = Self { limbs: nx_limbs };
            nx.trim();
            if nx >= x {
                return x;
            }
            x = nx;
        }
    }

    pub fn gcd(&self, other: &Self) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b);
            a = b;
            b = r;
        }
        a
    }

    pub fn lcm(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let g = self.gcd(other);
        let (q, _) = self.div_rem(&g);
        q.mul(other)
    }
}

impl Ord for BigUint {
    fn cmp(&self, other: &Self) -> Ordering {
        self.limbs.len().cmp(&other.limbs.len()).then_with(|| {
            for (&a, &b) in self.limbs.iter().rev().zip(other.limbs.iter().rev()) {
                match a.cmp(&b) {
                    Ordering::Equal => continue,
                    non_eq => return non_eq,
                }
            }
            Ordering::Equal
        })
    }
}

impl PartialOrd for BigUint {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    pub neg: bool,
    pub mag: BigUint,
}

impl BigInt {
    pub fn zero() -> Self {
        Self {
            neg: false,
            mag: BigUint::zero(),
        }
    }

    pub fn from_biguint(mag: BigUint) -> Self {
        Self { neg: false, mag }
    }

    pub fn from_i64(v: i64) -> Self {
        if v < 0 {
            Self {
                neg: true,
                mag: BigUint::from_u64(v.unsigned_abs()),
            }
        } else {
            Self {
                neg: false,
                mag: BigUint::from_u64(v as u64),
            }
        }
    }

    pub fn neg(&self) -> Self {
        if self.mag.is_zero() {
            Self::zero()
        } else {
            Self {
                neg: !self.neg,
                mag: self.mag.clone(),
            }
        }
    }

    pub fn add(&self, other: &Self) -> Self {
        if self.neg == other.neg {
            let mag = self.mag.add(&other.mag);
            Self {
                neg: self.neg && !mag.is_zero(),
                mag,
            }
        } else if self.mag >= other.mag {
            let mag = self.mag.sub(&other.mag);
            Self {
                neg: self.neg && !mag.is_zero(),
                mag,
            }
        } else {
            let mag = other.mag.sub(&self.mag);
            Self {
                neg: other.neg && !mag.is_zero(),
                mag,
            }
        }
    }

    pub fn sub(&self, other: &Self) -> Self {
        self.add(&other.neg())
    }

    pub fn mul(&self, other: &Self) -> Self {
        let mag = self.mag.mul(&other.mag);
        Self {
            neg: (self.neg ^ other.neg) && !mag.is_zero(),
            mag,
        }
    }
}

/// Multi-prime CRT combining `(residue_i, prime_i)` pairs (`prime_i < 2^62`) into `(X, M)`.
pub fn crt_combine_u64(pairs: &[(u64, u64)]) -> (BigUint, BigUint) {
    let mut x = BigUint::zero();
    let mut m = BigUint::one();
    for &(ri, pi) in pairs {
        let x_mod_p = x.rem_u64(pi);
        let m_mod_p = m.rem_u64(pi);
        let diff = if ri >= x_mod_p {
            ri - x_mod_p
        } else {
            pi + ri - x_mod_p
        };
        let inv_m =
            mod_u128_inv_raw(m_mod_p as u128, pi as u128).expect("coprime CRT moduli") as u64;
        let k = ((diff as u128 * inv_m as u128) % (pi as u128)) as u64;
        x = x.add(&m.mul_u64(k));
        m = m.mul_u64(pi);
    }
    (x, m)
}

/// Wang / Euclidean rational reconstruction of `num / den == a (mod m)` with `|num|, den < bound`.
/// Returns `Some((num, den))` with `den > 0`, `gcd(|num|, den) == 1`, or `None`.
pub fn rational_reconstruct(a: &BigUint, m: &BigUint) -> Option<(BigInt, BigUint)> {
    let bound = m.isqrt();
    // Half-bound for uniqueness: 2 * |num| * den < m
    let mut r0 = m.clone();
    let mut r1 = a.clone();
    let mut t0 = BigInt::zero();
    let mut t1 = BigInt::from_i64(1);
    while r1 >= bound {
        let (q, r2) = r0.div_rem(&r1);
        let q_signed = BigInt::from_biguint(q);
        let t2 = t0.sub(&q_signed.mul(&t1));
        r0 = r1;
        r1 = r2;
        t0 = t1;
        t1 = t2;
        if r1.is_zero() {
            return None;
        }
    }
    let den = t1.mag.clone();
    if den.is_zero() || den >= bound {
        return None;
    }
    let num = if t1.neg {
        BigInt {
            neg: true,
            mag: r1.clone(),
        }
    } else {
        BigInt::from_biguint(r1.clone())
    };
    if num.mag.gcd(&den) != BigUint::one() {
        return None;
    }
    // Check 2 * |num| * den < m for guaranteed uniqueness
    let prod2 = num.mag.mul(&den).mul_u64(2);
    if &prod2 >= m {
        return None;
    }
    Some((num, den))
}

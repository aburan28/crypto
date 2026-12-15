//! Prime-field `F_p` arithmetic with exact op accounting (`FPM = fmul + fsqr + 10*finv`),
//! Montgomery batch inversion, overflow-safe `u128` arithmetic mod `r`, and compact arbitrary-
//! precision `BigUint` / `BigInt` for Kedlaya `Z/p^W Z` arithmetic and Order-Free CRT
//! rational reconstruction (zero external dependencies).

use std::cmp::Ordering;

/// Exact field-operation ledger charged across every cold stage of an index-calculus solver.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounter {
    pub fmul: u64,
    pub fsqr: u64,
    pub fadd: u64,
    pub finv: u64,
}

impl OpCounter {
    #[inline]
    pub fn fpm(&self) -> u64 {
        self.fmul + self.fsqr + 10 * self.finv
    }

    #[inline]
    pub fn total_field_ops(&self) -> u64 {
        self.fmul + self.fsqr + self.fadd + 10 * self.finv
    }

    #[inline]
    pub fn add_assign(&mut self, other: Self) {
        self.fmul += other.fmul;
        self.fsqr += other.fsqr;
        self.fadd += other.fadd;
        self.finv += other.finv;
    }
}

/// Deterministic SplitMix64 PRNG for reproducible campaigns and bitwise replay.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    #[inline]
    pub fn new(seed: u64) -> Self {
        Self {
            state: seed.wrapping_add(0x9E37_79B9_7F4A_7C15),
        }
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
    pub fn gen_range_u64(&mut self, upper: u64) -> u64 {
        debug_assert!(upper > 0);
        self.next_u64() % upper
    }

    #[inline]
    pub fn gen_range_usize(&mut self, upper: usize) -> usize {
        debug_assert!(upper > 0);
        (self.next_u64() as usize) % upper
    }
}

#[inline]
pub fn fp_add(p: u64, a: u64, b: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
pub fn fp_sub(p: u64, a: u64, b: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

#[inline]
pub fn fp_neg(p: u64, a: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn fp_mul(p: u64, a: u64, b: u64, ops: &mut OpCounter) -> u64 {
    ops.fmul += 1;
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn fp_sqr(p: u64, a: u64, ops: &mut OpCounter) -> u64 {
    ops.fsqr += 1;
    ((a as u128 * a as u128) % (p as u128)) as u64
}

#[inline]
pub fn fp_pow(p: u64, mut base: u64, mut exp: u64, ops: &mut OpCounter) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = fp_mul(p, acc, base, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_sqr(p, base, ops);
        }
    }
    acc
}

/// Extended-Euclidean inverse in `F_p`, charged as 1 `finv`.
#[inline]
pub fn fp_inv(p: u64, a: u64, ops: &mut OpCounter) -> u64 {
    debug_assert!(a > 0 && a < p);
    ops.finv += 1;
    inv_mod_u64_uncounted(a, p)
}

#[inline]
pub fn inv_mod_u64_uncounted(a: u64, m: u64) -> u64 {
    let mut t: i128 = 0;
    let mut newt: i128 = 1;
    let mut r: i128 = m as i128;
    let mut newr: i128 = (a % m) as i128;
    while newr != 0 {
        let q = r / newr;
        let tmp_t = t - q * newt;
        t = newt;
        newt = tmp_t;
        let tmp_r = r - q * newr;
        r = newr;
        newr = tmp_r;
    }
    debug_assert_eq!(r, 1);
    if t < 0 {
        (t + m as i128) as u64
    } else {
        t as u64
    }
}

/// Montgomery batch inversion: inverts all nonzero entries of `vals` using 1 `finv` and `3(k-1)` `fmul`.
pub fn fp_batch_inv(p: u64, vals: &[u64], ops: &mut OpCounter) -> Vec<u64> {
    let n = vals.len();
    let mut out = vec![0u64; n];
    if n == 0 {
        return out;
    }
    let mut nz_idx = Vec::with_capacity(n);
    let mut prefix = Vec::with_capacity(n);
    let mut acc = 1u64;
    for (i, &v) in vals.iter().enumerate() {
        if v != 0 {
            nz_idx.push(i);
            prefix.push(acc);
            acc = if prefix.len() == 1 {
                v
            } else {
                fp_mul(p, acc, v, ops)
            };
        }
    }
    if nz_idx.is_empty() {
        return out;
    }
    let mut inv_acc = fp_inv(p, acc, ops);
    for k in (0..nz_idx.len()).rev() {
        let idx = nz_idx[k];
        if k == 0 {
            out[idx] = inv_acc;
        } else {
            out[idx] = fp_mul(p, inv_acc, prefix[k], ops);
            inv_acc = fp_mul(p, inv_acc, vals[idx], ops);
        }
    }
    out
}

pub fn pow_mod_u64_uncounted(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u128;
    let mut b = (base % m) as u128;
    let mm = m as u128;
    let _ = &mut base;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = (acc * b) % mm;
        }
        exp >>= 1;
        if exp > 0 {
            b = (b * b) % mm;
        }
    }
    acc as u64
}

pub fn sqrt_mod_uncounted(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if pow_mod_u64_uncounted(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod_u64_uncounted(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod_u64_uncounted(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod_u64_uncounted(z, q, p);
    let mut t = pow_mod_u64_uncounted(a, q, p);
    let mut r = pow_mod_u64_uncounted(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = ((t as u128 * t as u128) % p as u128) as u64;
        while tt != 1 {
            tt = ((tt as u128 * tt as u128) % p as u128) as u64;
            i += 1;
        }
        let b = pow_mod_u64_uncounted(c, 1u64 << (m - i - 1), p);
        m = i;
        c = ((b as u128 * b as u128) % p as u128) as u64;
        t = ((t as u128 * c as u128) % p as u128) as u64;
        r = ((r as u128 * b as u128) % p as u128) as u64;
    }
    Some(r)
}

/// Precomputed quadratic-character & square-root tables over `F_p` (setup charged when built).
#[derive(Clone, Debug)]
pub struct FieldTables {
    pub p: u64,
    pub chi: Vec<i8>,
    pub sqrt: Vec<u32>,
    pub inv2: u64,
    pub non_residue: u64,
}

impl FieldTables {
    pub fn new(p: u64) -> Self {
        let mut chi = vec![-1i8; p as usize];
        let mut sqrt = vec![0u32; p as usize];
        chi[0] = 0;
        sqrt[0] = 0;
        for y in 1..=((p - 1) / 2) {
            let sq = ((y as u128 * y as u128) % (p as u128)) as usize;
            chi[sq] = 1;
            sqrt[sq] = y as u32;
        }
        let non_residue = (2..p).find(|&x| chi[x as usize] == -1).unwrap_or(2);
        Self {
            p,
            chi,
            sqrt,
            inv2: p.div_ceil(2),
            non_residue,
        }
    }

    #[inline]
    pub fn legendre_charged(&self, a: u64, ops: &mut OpCounter) -> i8 {
        ops.fmul += 1;
        self.chi[(a % self.p) as usize]
    }

    #[inline]
    pub fn sqrt_charged(&self, a: u64, ops: &mut OpCounter) -> Option<u64> {
        let idx = (a % self.p) as usize;
        ops.fmul += 2;
        if self.chi[idx] == -1 {
            None
        } else {
            Some(u64::from(self.sqrt[idx]))
        }
    }
}

// ============================================================================
// Overflow-safe `u128` modular arithmetic mod `r` (prime subgroup order)
// ============================================================================

#[inline]
pub fn mod_r_add(r: u128, a: u128, b: u128) -> u128 {
    let a = a % r;
    let b = b % r;
    if a >= r - b {
        a - (r - b)
    } else {
        a + b
    }
}

#[inline]
pub fn mod_r_sub(r: u128, a: u128, b: u128) -> u128 {
    let a = a % r;
    let b = b % r;
    if a >= b {
        a - b
    } else {
        a + (r - b)
    }
}

#[inline]
pub fn mod_r_neg(r: u128, a: u128) -> u128 {
    let a = a % r;
    if a == 0 {
        0
    } else {
        r - a
    }
}

/// Exact overflow-safe `(a * b) mod r` for arbitrary `u128` modulus `r`.
#[inline]
pub fn mod_r_mul(r: u128, mut a: u128, mut b: u128) -> u128 {
    a %= r;
    b %= r;
    if a == 0 || b == 0 {
        return 0;
    }
    if let Some(prod) = a.checked_mul(b) {
        return prod % r;
    }
    let mut res = 0u128;
    while b > 0 {
        if (b & 1) == 1 {
            res = mod_r_add(r, res, a);
        }
        b >>= 1;
        if b > 0 {
            a = mod_r_add(r, a, a);
        }
    }
    res
}

pub fn pow_mod_u128_uncounted(mut base: u128, mut exp: u128, m: u128) -> u128 {
    if m == 1 {
        return 0;
    }
    let mut acc = 1u128;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_r_mul(m, acc, base);
        }
        exp >>= 1;
        if exp > 0 {
            base = mod_r_mul(m, base, base);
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

pub fn mod_r_inv(r: u128, a: u128) -> Option<u128> {
    let a = a % r;
    if a == 0 {
        return None;
    }
    let mut old_r = r;
    let mut cur_r = a;
    let mut old_s: u128 = 0;
    let mut cur_s: u128 = 1;
    let mut old_neg = false;
    let mut cur_neg = false;
    while cur_r != 0 {
        let q = old_r / cur_r;
        let next_r = old_r - q * cur_r;
        old_r = cur_r;
        cur_r = next_r;
        let q_cur = mod_r_mul(r, q % r, cur_s);
        let (next_s, next_neg) = if old_neg == cur_neg {
            if old_s >= q_cur {
                (old_s - q_cur, old_neg)
            } else {
                (q_cur - old_s, !old_neg)
            }
        } else {
            (mod_r_add(r, old_s, q_cur), old_neg)
        };
        old_s = cur_s;
        old_neg = cur_neg;
        cur_s = next_s;
        cur_neg = next_neg;
    }
    if old_r != 1 {
        return None;
    }
    Some(if old_neg {
        mod_r_neg(r, old_s)
    } else {
        old_s % r
    })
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
        d /= 2;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod_u128_uncounted(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mod_r_mul(n, x, x);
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

/// Integer factorization helper (setup & order-free integer GCD factoring only — never used for DLP!).
fn brent_integer_split(n: u128, seed: u64) -> u128 {
    if n.is_multiple_of(2) {
        return 2;
    }
    let mut rng = SplitMix64::new(seed ^ (n as u64));
    for _ in 0..32 {
        let c = 1 + (rng.next_u64() as u128 % (n - 1));
        let mut y = 1 + (rng.next_u64() as u128 % (n - 1));
        let mut g = 1u128;
        let mut q = 1u128;
        let mut r_step = 1u64;
        let mut ys = y;
        let mut x = y;
        let m_batch = 64u64;
        while g == 1 {
            x = y;
            for _ in 0..r_step {
                y = mod_r_add(n, mod_r_mul(n, y, y), c);
            }
            let mut k = 0u64;
            while k < r_step && g == 1 {
                ys = y;
                let lim = m_batch.min(r_step - k);
                for _ in 0..lim {
                    y = mod_r_add(n, mod_r_mul(n, y, y), c);
                    let diff = x.abs_diff(y);
                    q = mod_r_mul(n, q, diff);
                }
                g = gcd_u128(q, n);
                k += lim;
            }
            r_step <<= 1;
            if r_step > (1 << 20) {
                break;
            }
        }
        if g == n {
            loop {
                ys = mod_r_add(n, mod_r_mul(n, ys, ys), c);
                let diff = x.abs_diff(ys);
                g = gcd_u128(diff, n);
                if g > 1 {
                    break;
                }
            }
        }
        if g > 1 && g < n {
            return g;
        }
    }
    n
}

pub fn factor_u128(mut n: u128) -> Vec<u128> {
    let mut out = Vec::new();
    if n <= 1 {
        return out;
    }
    let mut d = 2u128;
    while d * d <= n && d <= 10_000 {
        while n.is_multiple_of(d) {
            out.push(d);
            n /= d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n <= 1 {
        out.sort_unstable();
        return out;
    }
    let mut stack = vec![n];
    let mut seed = 0xD1B5_4A32_D192_ED03u64;
    while let Some(v) = stack.pop() {
        if v <= 1 {
            continue;
        }
        if is_prime_u128(v) {
            out.push(v);
            continue;
        }
        seed = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let f = brent_integer_split(v, seed);
        if f == v {
            out.push(v);
        } else {
            stack.push(f);
            stack.push(v / f);
        }
    }
    out.sort_unstable();
    out
}

pub fn largest_prime_factor_u128(n: u128) -> u128 {
    factor_u128(n).into_iter().max().unwrap_or(1)
}

// ============================================================================
// Compact pure-Rust arbitrary-precision `BigUint` / `BigInt` (for Kedlaya & CRT)
// ============================================================================

/// Little-endian base-`2^64` unsigned integer (trimmed so high limb is nonzero).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BigUint {
    pub limbs: Vec<u64>,
}

impl BigUint {
    pub fn zero() -> Self {
        Self { limbs: Vec::new() }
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

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    pub fn trim(&mut self) {
        while matches!(self.limbs.last(), Some(&0)) {
            self.limbs.pop();
        }
    }

    pub fn bit_len(&self) -> usize {
        if let Some(&hi) = self.limbs.last() {
            (self.limbs.len() - 1) * 64 + (64 - hi.leading_zeros() as usize)
        } else {
            0
        }
    }

    pub fn to_u128(&self) -> Option<u128> {
        match self.limbs.len() {
            0 => Some(0),
            1 => Some(self.limbs[0] as u128),
            2 => Some((self.limbs[0] as u128) | ((self.limbs[1] as u128) << 64)),
            _ => None,
        }
    }

    pub fn add(&self, rhs: &Self) -> Self {
        let n = self.limbs.len().max(rhs.limbs.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u128;
        for i in 0..n {
            let a = if i < self.limbs.len() {
                self.limbs[i] as u128
            } else {
                0
            };
            let b = if i < rhs.limbs.len() {
                rhs.limbs[i] as u128
            } else {
                0
            };
            let s = a + b + carry;
            out.push(s as u64);
            carry = s >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        Self { limbs: out }
    }

    /// Requires `self >= rhs`.
    pub fn sub(&self, rhs: &Self) -> Self {
        debug_assert!(self >= rhs);
        let mut out = Vec::with_capacity(self.limbs.len());
        let mut borrow = 0i128;
        for i in 0..self.limbs.len() {
            let a = self.limbs[i] as i128;
            let b = if i < rhs.limbs.len() {
                rhs.limbs[i] as i128
            } else {
                0
            };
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
        for &limb in &self.limbs {
            let p = (limb as u128) * (k as u128) + carry;
            out.push(p as u64);
            carry = p >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        Self { limbs: out }
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.limbs.len() + rhs.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let mut carry = 0u128;
            for (j, &b) in rhs.limbs.iter().enumerate() {
                let prod = (a as u128) * (b as u128) + (out[i + j] as u128) + carry;
                out[i + j] = prod as u64;
                carry = prod >> 64;
            }
            out[i + rhs.limbs.len()] = carry as u64;
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn div_rem_u64(&self, d: u64) -> (Self, u64) {
        debug_assert!(d > 0);
        if self.is_zero() {
            return (Self::zero(), 0);
        }
        let mut q = vec![0u64; self.limbs.len()];
        let mut rem = 0u128;
        let dd = d as u128;
        for i in (0..self.limbs.len()).rev() {
            let cur = (rem << 64) | (self.limbs[i] as u128);
            q[i] = (cur / dd) as u64;
            rem = cur % dd;
        }
        let mut res = Self { limbs: q };
        res.trim();
        (res, rem as u64)
    }

    pub fn shl1(&mut self) {
        let mut carry = 0u64;
        for limb in &mut self.limbs {
            let next_carry = *limb >> 63;
            *limb = (*limb << 1) | carry;
            carry = next_carry;
        }
        if carry != 0 {
            self.limbs.push(carry);
        }
    }

    pub fn shr_bits(&self, bits: usize) -> Self {
        let limb_shift = bits / 64;
        let bit_shift = bits % 64;
        if limb_shift >= self.limbs.len() {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() - limb_shift);
        for i in limb_shift..self.limbs.len() {
            let lo = self.limbs[i] >> bit_shift;
            let hi = if bit_shift > 0 && i + 1 < self.limbs.len() {
                self.limbs[i + 1] << (64 - bit_shift)
            } else {
                0
            };
            out.push(lo | hi);
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    /// Exact bitwise long division returning `(q, r)` with `self = q * rhs + r`, `0 <= r < rhs`.
    pub fn div_rem(&self, rhs: &Self) -> (Self, Self) {
        debug_assert!(!rhs.is_zero());
        if self < rhs {
            return (Self::zero(), self.clone());
        }
        if rhs.limbs.len() == 1 {
            let (q, r) = self.div_rem_u64(rhs.limbs[0]);
            return (q, Self::from_u64(r));
        }
        let nbits = self.bit_len();
        let mut q = vec![0u64; self.limbs.len()];
        let mut rem = Self::zero();
        for bit in (0..nbits).rev() {
            rem.shl1();
            let b = (self.limbs[bit / 64] >> (bit % 64)) & 1;
            if b == 1 {
                if rem.limbs.is_empty() {
                    rem.limbs.push(1);
                } else {
                    rem.limbs[0] |= 1;
                }
            }
            if rem >= *rhs {
                rem = rem.sub(rhs);
                q[bit / 64] |= 1u64 << (bit % 64);
            }
        }
        let mut q_big = Self { limbs: q };
        q_big.trim();
        (q_big, rem)
    }

    pub fn rem(&self, rhs: &Self) -> Self {
        self.div_rem(rhs).1
    }

    pub fn gcd(mut a: Self, mut b: Self) -> Self {
        while !b.is_zero() {
            let r = a.rem(&b);
            a = b;
            b = r;
        }
        a
    }

    pub fn pow_u32(&self, mut exp: u32) -> Self {
        let mut acc = Self::from_u64(1);
        let mut base = self.clone();
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(&base);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul(&base);
            }
        }
        acc
    }

    /// Integer square root `floor(sqrt(self))` via Newton iteration.
    pub fn isqrt(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let half_bits = self.bit_len().div_ceil(2);
        let mut x = Self::from_u64(1);
        for _ in 0..half_bits {
            x.shl1();
        }
        loop {
            let (q, _) = self.div_rem(&x);
            let next = x.add(&q).shr_bits(1);
            if next >= x {
                return x;
            }
            x = next;
        }
    }
}

impl Ord for BigUint {
    fn cmp(&self, other: &Self) -> Ordering {
        if self.limbs.len() != other.limbs.len() {
            return self.limbs.len().cmp(&other.limbs.len());
        }
        for i in (0..self.limbs.len()).rev() {
            if self.limbs[i] != other.limbs[i] {
                return self.limbs[i].cmp(&other.limbs[i]);
            }
        }
        Ordering::Equal
    }
}

impl PartialOrd for BigUint {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Signed arbitrary-precision integer for exact rational reconstruction in Order-Free CRT.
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

    pub fn from_u64(v: u64) -> Self {
        Self {
            neg: false,
            mag: BigUint::from_u64(v),
        }
    }

    pub fn from_biguint(mag: BigUint) -> Self {
        Self { neg: false, mag }
    }

    pub fn is_zero(&self) -> bool {
        self.mag.is_zero()
    }

    pub fn neg(&self) -> Self {
        if self.is_zero() {
            Self::zero()
        } else {
            Self {
                neg: !self.neg,
                mag: self.mag.clone(),
            }
        }
    }

    pub fn add(&self, rhs: &Self) -> Self {
        if self.neg == rhs.neg {
            let mag = self.mag.add(&rhs.mag);
            Self {
                neg: self.neg && !mag.is_zero(),
                mag,
            }
        } else {
            match self.mag.cmp(&rhs.mag) {
                Ordering::Equal => Self::zero(),
                Ordering::Greater => Self {
                    neg: self.neg,
                    mag: self.mag.sub(&rhs.mag),
                },
                Ordering::Less => Self {
                    neg: rhs.neg,
                    mag: rhs.mag.sub(&self.mag),
                },
            }
        }
    }

    pub fn sub(&self, rhs: &Self) -> Self {
        self.add(&rhs.neg())
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        let mag = self.mag.mul(&rhs.mag);
        if mag.is_zero() {
            Self::zero()
        } else {
            Self {
                neg: self.neg ^ rhs.neg,
                mag,
            }
        }
    }
}

/// Wang's rational reconstruction: given `0 <= a < m`, returns `(num, den)` with `den > 0`,
/// `|num| <= bound`, `den <= bound`, and `num == a * den (mod m)` where `bound = floor(sqrt(m/2))`.
pub fn rational_reconstruct(a: &BigUint, m: &BigUint) -> Option<(BigInt, BigUint)> {
    if a.is_zero() {
        return Some((BigInt::zero(), BigUint::from_u64(1)));
    }
    let half_m = m.shr_bits(1);
    let bound = half_m.isqrt();
    if bound.is_zero() {
        return None;
    }
    let mut r0 = m.clone();
    let mut r1 = a.clone();
    let mut t0 = BigInt::zero();
    let mut t1 = BigInt::from_u64(1);
    while r1 > bound {
        let (q, rem) = r0.div_rem(&r1);
        let q_signed = BigInt::from_biguint(q);
        let t2 = t0.sub(&q_signed.mul(&t1));
        r0 = r1;
        r1 = rem;
        t0 = t1;
        t1 = t2;
        if r1.is_zero() {
            return None;
        }
    }
    if t1.mag > bound || t1.is_zero() {
        return None;
    }
    let mut num = BigInt::from_biguint(r1);
    let den = t1.mag.clone();
    if t1.neg {
        num = num.neg();
    }
    if BigUint::gcd(num.mag.clone(), den.clone()) != BigUint::from_u64(1) {
        return None;
    }
    Some((num, den))
}

/// Zero-`fmul` binary integer Jacobi symbol `(a / n)` for odd `n >= 3`, returning `-1`, `0`, or `+1`.
/// Used by Lead R4-L1a Pellet-Stickelberger discriminant-parity prefiltering (`0 fmul`, `0 finv`).
#[inline]
pub fn jacobi_symbol_u64(mut a: u64, mut n: u64) -> i8 {
    debug_assert!(n >= 3 && (n & 1) == 1);
    a %= n;
    if a == 0 {
        return 0;
    }
    let mut t: i8 = 1;
    while a != 0 {
        let tz = a.trailing_zeros();
        a >>= tz;
        if (tz & 1) == 1 {
            let n8 = n & 7;
            if n8 == 3 || n8 == 5 {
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

/// Exact 256-bit unsigned accumulator `(lo, hi)` for CSR row-wise delayed modular reduction
/// in Lead R4-L4 Block Wiedemann (`b = 8` / `b = 4`). Accumulates exact products `a * b` across
/// all nonzeros in a sparse row and performs a SINGLE modular reduction mod `r` per row/lane.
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
    pub const fn is_zero(&self) -> bool {
        self.lo == 0 && self.hi == 0
    }

    /// Accumulate a `u128` value directly into `self` with ZERO multiplication (used by Round-5
    /// Sign-Split `+-1` Zero-Mul CSR Delayed-Reduction Block Wiedemann!).
    #[inline]
    pub fn add_u128(&mut self, a: u128) {
        let (new_lo, carry) = self.lo.overflowing_add(a);
        self.lo = new_lo;
        self.hi = self.hi.wrapping_add(carry as u128);
    }

    /// Accumulate exact 256-bit product `a * b` into `self` (valid whenever sum < 2^256).
    #[inline]
    pub fn add_mul_u128(&mut self, a: u128, b: u128) {
        let a_lo = a as u64 as u128;
        let a_hi = (a >> 64) as u64 as u128;
        let b_lo = b as u64 as u128;
        let b_hi = (b >> 64) as u64 as u128;

        let ll = a_lo * b_lo;
        let lh = a_lo * b_hi;
        let hl = a_hi * b_lo;
        let hh = a_hi * b_hi;

        let (mid, c_mid) = lh.overflowing_add(hl);
        let mid_lo = mid << 64;
        let mid_hi = (mid >> 64) + ((c_mid as u128) << 64);

        let (p_lo, c1) = ll.overflowing_add(mid_lo);
        let p_hi = hh + mid_hi + (c1 as u128);

        let (new_lo, c2) = self.lo.overflowing_add(p_lo);
        self.lo = new_lo;
        self.hi = self.hi.wrapping_add(p_hi).wrapping_add(c2 as u128);
    }

    /// Reduce the 256-bit accumulator modulo prime `r` using precomputed `two128_mod_r = 2^128 mod r`.
    #[inline]
    pub fn reduce_mod_r(&self, r: u128, two128_mod_r: u128) -> u128 {
        if self.hi == 0 {
            return self.lo % r;
        }
        let lo_m = self.lo % r;
        let hi_m = self.hi % r;
        if hi_m == 0 {
            return lo_m;
        }
        mod_r_add(r, lo_m, mod_r_mul(r, hi_m, two128_mod_r))
    }
}

/// Precompute `2^128 mod r` for `U256Acc::reduce_mod_r`.
#[inline]
pub fn precompute_two128_mod_r(r: u128) -> u128 {
    let rem_max = u128::MAX % r;
    if rem_max + 1 == r {
        0
    } else {
        rem_max + 1
    }
}

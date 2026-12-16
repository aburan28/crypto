//! Exact 256-bit unsigned integer arithmetic, arbitrary-precision `BigNat`/`BigInt`
//! for multi-prime CRT and Wang rational reconstruction, deterministic primality
//! testing, and trial-division + SQUFOF integer factorization (pure algebraic/arithmetic).

use core::cmp::Ordering;
use core::fmt;

/// Deterministic SplitMix64 pseudo-random generator used across setup,
/// Cantor-Zassenhaus, Wiedemann preconditioning, and deterministic replay.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Prng {
    state: u64,
}

impl Prng {
    pub const fn new(seed: u64) -> Self {
        Self {
            state: seed ^ 0x9E37_79B9_7F4A_7C15,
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
    pub fn next_u128(&mut self) -> u128 {
        (u128::from(self.next_u64()) << 64) | u128::from(self.next_u64())
    }

    /// Uniform draw in `0..bound` (`bound > 0`) by rejection sampling.
    pub fn next_u256_below(&mut self, bound: U256) -> U256 {
        assert!(!bound.is_zero(), "bound must be non-zero");
        let bits = bound.bits();
        if bits == 0 {
            return U256::ZERO;
        }
        loop {
            let mut limbs = [0u64; 4];
            let full_words = (bits / 64) as usize;
            let rem_bits = bits % 64;
            for limb in limbs.iter_mut().take(full_words) {
                *limb = self.next_u64();
            }
            if rem_bits > 0 && full_words < 4 {
                let mask = (1u64 << rem_bits) - 1;
                limbs[full_words] = self.next_u64() & mask;
            }
            let cand = U256(limbs);
            if cand < bound {
                return cand;
            }
        }
    }

    /// Uniform non-zero draw in `1..bound` (`bound >= 2`).
    pub fn next_nonzero_u256_below(&mut self, bound: U256) -> U256 {
        assert!(bound >= U256::from_u64(2), "bound must be >= 2");
        let span = bound.sub(U256::ONE);
        self.next_u256_below(span).add(U256::ONE)
    }
}

/// Little-endian 4-limb 256-bit unsigned integer (`limbs[0]` least significant).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct U256(pub [u64; 4]);

impl Ord for U256 {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        for i in (0..4).rev() {
            match self.0[i].cmp(&other.0[i]) {
                Ordering::Equal => continue,
                ord => return ord,
            }
        }
        Ordering::Equal
    }
}

impl PartialOrd for U256 {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl U256 {
    pub const ZERO: Self = Self([0, 0, 0, 0]);
    pub const ONE: Self = Self([1, 0, 0, 0]);

    #[inline]
    pub const fn from_u64(v: u64) -> Self {
        Self([v, 0, 0, 0])
    }

    #[inline]
    pub const fn from_u128(v: u128) -> Self {
        Self([v as u64, (v >> 64) as u64, 0, 0])
    }

    #[inline]
    pub const fn fits_u64(&self) -> bool {
        self.0[1] == 0 && self.0[2] == 0 && self.0[3] == 0
    }

    #[inline]
    pub const fn fits_u128(&self) -> bool {
        self.0[2] == 0 && self.0[3] == 0
    }

    #[inline]
    pub const fn as_u64_checked(&self) -> Option<u64> {
        if self.fits_u64() {
            Some(self.0[0])
        } else {
            None
        }
    }

    #[inline]
    pub const fn as_u128_checked(&self) -> Option<u128> {
        if self.fits_u128() {
            Some(self.0[0] as u128 | ((self.0[1] as u128) << 64))
        } else {
            None
        }
    }

    #[inline]
    pub const fn is_zero(&self) -> bool {
        (self.0[0] | self.0[1] | self.0[2] | self.0[3]) == 0
    }

    #[inline]
    pub const fn is_one(&self) -> bool {
        self.0[0] == 1 && self.0[1] == 0 && self.0[2] == 0 && self.0[3] == 0
    }

    #[inline]
    pub const fn is_even(&self) -> bool {
        (self.0[0] & 1) == 0
    }

    #[inline]
    pub fn bits(&self) -> u32 {
        for i in (0..4).rev() {
            if self.0[i] != 0 {
                return (i as u32) * 64 + (64 - self.0[i].leading_zeros());
            }
        }
        0
    }

    #[inline]
    pub fn bit(&self, idx: u32) -> bool {
        if idx >= 256 {
            return false;
        }
        let w = (idx / 64) as usize;
        let b = idx % 64;
        ((self.0[w] >> b) & 1) == 1
    }

    #[inline]
    pub fn set_bit(&mut self, idx: u32) {
        if idx < 256 {
            let w = (idx / 64) as usize;
            let b = idx % 64;
            self.0[w] |= 1u64 << b;
        }
    }

    #[inline]
    pub fn add_with_carry(self, rhs: Self) -> (Self, bool) {
        let mut out = [0u64; 4];
        let mut carry = 0u128;
        for (o, (&a, &b)) in out.iter_mut().zip(self.0.iter().zip(rhs.0.iter())) {
            let s = u128::from(a) + u128::from(b) + carry;
            *o = s as u64;
            carry = s >> 64;
        }
        (Self(out), carry != 0)
    }

    #[inline]
    #[allow(clippy::should_implement_trait)]
    pub fn add(self, rhs: Self) -> Self {
        let (res, overflow) = self.add_with_carry(rhs);
        debug_assert!(!overflow, "U256::add overflow");
        res
    }

    #[inline]
    pub fn sub_with_borrow(self, rhs: Self) -> (Self, bool) {
        let mut out = [0u64; 4];
        let mut borrow = 0u128;
        for (o, (&a, &b)) in out.iter_mut().zip(self.0.iter().zip(rhs.0.iter())) {
            let rhs_tot = u128::from(b) + borrow;
            if u128::from(a) >= rhs_tot {
                *o = (u128::from(a) - rhs_tot) as u64;
                borrow = 0;
            } else {
                *o = ((1u128 << 64) + u128::from(a) - rhs_tot) as u64;
                borrow = 1;
            }
        }
        (Self(out), borrow != 0)
    }

    #[inline]
    #[allow(clippy::should_implement_trait)]
    pub fn sub(self, rhs: Self) -> Self {
        let (res, borrow) = self.sub_with_borrow(rhs);
        debug_assert!(!borrow, "U256::sub underflow");
        res
    }

    #[inline]
    pub fn abs_diff(self, rhs: Self) -> Self {
        if self >= rhs {
            self.sub(rhs)
        } else {
            rhs.sub(self)
        }
    }

    #[inline]
    pub fn shl1(self) -> (Self, bool) {
        let mut out = [0u64; 4];
        let mut carry = 0u64;
        for (o, &w) in out.iter_mut().zip(self.0.iter()) {
            *o = (w << 1) | carry;
            carry = w >> 63;
        }
        (Self(out), carry != 0)
    }

    #[inline]
    pub fn shr1(self) -> Self {
        let mut out = [0u64; 4];
        let mut carry = 0u64;
        for (o, &w) in out.iter_mut().zip(self.0.iter()).rev() {
            *o = (w >> 1) | (carry << 63);
            carry = w & 1;
        }
        Self(out)
    }

    #[inline]
    pub fn mul_u64(self, rhs: u64) -> Self {
        let mut out = [0u64; 4];
        let mut carry = 0u128;
        for (o, &w) in out.iter_mut().zip(self.0.iter()) {
            let p = u128::from(w) * u128::from(rhs) + carry;
            *o = p as u64;
            carry = p >> 64;
        }
        debug_assert!(carry == 0, "U256::mul_u64 overflow");
        Self(out)
    }

    #[inline]
    pub fn mul_full(self, rhs: Self) -> [u64; 8] {
        let mut out = [0u64; 8];
        for i in 0..4 {
            let mut carry = 0u128;
            let a = u128::from(self.0[i]);
            for j in 0..4 {
                let acc = u128::from(out[i + j]) + a * u128::from(rhs.0[j]) + carry;
                out[i + j] = acc as u64;
                carry = acc >> 64;
            }
            out[i + 4] = carry as u64;
        }
        out
    }

    #[inline]
    pub fn mul_checked(self, rhs: Self) -> Option<Self> {
        let full = self.mul_full(rhs);
        if full[4] == 0 && full[5] == 0 && full[6] == 0 && full[7] == 0 {
            Some(Self([full[0], full[1], full[2], full[3]]))
        } else {
            None
        }
    }

    #[inline]
    pub fn div_rem_u64(self, d: u64) -> (Self, u64) {
        assert!(d != 0, "division by zero");
        let mut q = [0u64; 4];
        let mut rem = 0u128;
        for i in (0..4).rev() {
            let cur = (rem << 64) | u128::from(self.0[i]);
            q[i] = (cur / u128::from(d)) as u64;
            rem = cur % u128::from(d);
        }
        (Self(q), rem as u64)
    }

    #[inline]
    pub fn rem_u64(self, d: u64) -> u64 {
        self.div_rem_u64(d).1
    }

    pub fn div_rem(self, d: Self) -> (Self, Self) {
        assert!(!d.is_zero(), "U256 division by zero");
        if self < d {
            return (Self::ZERO, self);
        }
        if let (Some(a), Some(b)) = (self.as_u128_checked(), d.as_u128_checked()) {
            return (Self::from_u128(a / b), Self::from_u128(a % b));
        }
        let mut q = Self::ZERO;
        let mut r = Self::ZERO;
        let top = self.bits();
        for bit_idx in (0..top).rev() {
            let (mut r_sh, carry) = r.shl1();
            if self.bit(bit_idx) {
                r_sh.0[0] |= 1;
            }
            if carry || r_sh >= d {
                r = r_sh.sub_with_borrow(d).0;
                q.set_bit(bit_idx);
            } else {
                r = r_sh;
            }
        }
        (q, r)
    }

    #[inline]
    pub fn rem_u512(prod: [u64; 8], m: Self) -> Self {
        debug_assert!(!m.is_zero(), "modulus must be non-zero");
        if let Some(m64) = m.as_u64_checked() {
            let mut rem = 0u128;
            for &w in prod.iter().rev() {
                rem = ((rem << 64) | u128::from(w)) % u128::from(m64);
            }
            return Self::from_u64(rem as u64);
        }
        let mut top_word = 8usize;
        while top_word > 0 && prod[top_word - 1] == 0 {
            top_word -= 1;
        }
        if top_word == 0 {
            return Self::ZERO;
        }
        let top_bits = (top_word as u32 - 1) * 64 + (64 - prod[top_word - 1].leading_zeros());
        let mut r = Self::ZERO;
        for bit_idx in (0..top_bits).rev() {
            let w = (bit_idx / 64) as usize;
            let b = bit_idx % 64;
            let bit = ((prod[w] >> b) & 1) == 1;
            let (mut r_sh, carry) = r.shl1();
            if bit {
                r_sh.0[0] |= 1;
            }
            if carry || r_sh >= m {
                r = r_sh.sub_with_borrow(m).0;
            } else {
                r = r_sh;
            }
        }
        r
    }

    #[inline]
    pub fn add_mod(self, rhs: Self, m: Self) -> Self {
        let a = if self >= m { self.div_rem(m).1 } else { self };
        let b = if rhs >= m { rhs.div_rem(m).1 } else { rhs };
        let (s, carry) = a.add_with_carry(b);
        if carry || s >= m {
            s.sub_with_borrow(m).0
        } else {
            s
        }
    }

    #[inline]
    pub fn sub_mod(self, rhs: Self, m: Self) -> Self {
        let a = if self >= m { self.div_rem(m).1 } else { self };
        let b = if rhs >= m { rhs.div_rem(m).1 } else { rhs };
        if a >= b {
            a.sub(b)
        } else {
            m.sub(b.sub(a))
        }
    }

    #[inline]
    pub fn neg_mod(self, m: Self) -> Self {
        let a = if self >= m { self.div_rem(m).1 } else { self };
        if a.is_zero() {
            Self::ZERO
        } else {
            m.sub(a)
        }
    }

    #[inline]
    pub fn mul_mod(self, rhs: Self, m: Self) -> Self {
        if let (Some(a), Some(b), Some(mv)) = (
            self.as_u64_checked(),
            rhs.as_u64_checked(),
            m.as_u64_checked(),
        ) {
            return Self::from_u64(((u128::from(a) * u128::from(b)) % u128::from(mv)) as u64);
        }
        let full = self.mul_full(rhs);
        Self::rem_u512(full, m)
    }

    pub fn pow_mod(mut self, mut exp: Self, m: Self) -> Self {
        if m.is_one() {
            return Self::ZERO;
        }
        self = if self >= m { self.div_rem(m).1 } else { self };
        let mut acc = Self::ONE;
        while !exp.is_zero() {
            if !exp.is_even() {
                acc = acc.mul_mod(self, m);
            }
            exp = exp.shr1();
            if !exp.is_zero() {
                self = self.mul_mod(self, m);
            }
        }
        acc
    }

    pub fn gcd(mut a: Self, mut b: Self) -> Self {
        while !b.is_zero() {
            let r = a.div_rem(b).1;
            a = b;
            b = r;
        }
        a
    }

    pub fn inv_mod(self, m: Self) -> Option<Self> {
        if m <= Self::ONE {
            return None;
        }
        let a = if self >= m { self.div_rem(m).1 } else { self };
        if a.is_zero() {
            return None;
        }
        let mut r0 = m;
        let mut r1 = a;
        let mut t0 = Self::ZERO;
        let mut t1 = Self::ONE;
        while !r1.is_zero() {
            let (q, rem) = r0.div_rem(r1);
            let q_t1 = q.mul_mod(t1, m);
            let next_t = t0.sub_mod(q_t1, m);
            r0 = r1;
            r1 = rem;
            t0 = t1;
            t1 = next_t;
        }
        if r0.is_one() {
            Some(t0)
        } else {
            None
        }
    }

    #[inline]
    pub fn from_i64_mod(v: i64, m: Self) -> Self {
        if v >= 0 {
            let uv = Self::from_u64(v as u64);
            if uv >= m {
                uv.div_rem(m).1
            } else {
                uv
            }
        } else {
            let uv = Self::from_u64(v.unsigned_abs());
            let r = if uv >= m { uv.div_rem(m).1 } else { uv };
            r.neg_mod(m)
        }
    }

    /// Integer floor square root via Newton iteration.
    pub fn isqrt(self) -> Self {
        if self <= Self::ONE {
            return self;
        }
        let shift = self.bits().div_ceil(2);
        let mut x = Self::ZERO;
        x.set_bit(shift);
        loop {
            let q = self.div_rem(x).0;
            let next = x.add(q).shr1();
            if next >= x {
                return x;
            }
            x = next;
        }
    }

    pub fn to_dec_string(self) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let mut cur = self;
        let mut chunks = Vec::new();
        while !cur.is_zero() {
            let (q, r) = cur.div_rem_u64(1_000_000_000);
            chunks.push(r);
            cur = q;
        }
        let mut s = String::new();
        if let Some(&top) = chunks.last() {
            s.push_str(&top.to_string());
        }
        for &c in chunks.iter().rev().skip(1) {
            s.push_str(&format!("{c:09}"));
        }
        s
    }

    pub fn to_f64(self) -> f64 {
        let mut acc = 0.0f64;
        for &w in self.0.iter().rev() {
            acc = acc * 18_446_744_073_709_551_616.0 + (w as f64);
        }
        acc
    }
}

impl fmt::Display for U256 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.to_dec_string())
    }
}

// ---------------------------------------------------------------------------
// Deterministic primality testing (Miller-Rabin)
// ---------------------------------------------------------------------------

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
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
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod_u64_raw(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = ((u128::from(x) * u128::from(x)) % u128::from(n)) as u64;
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

#[inline]
fn pow_mod_u64_raw(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = ((u128::from(acc) * u128::from(base)) % u128::from(m)) as u64;
        }
        exp >>= 1;
        if exp > 0 {
            base = ((u128::from(base) * u128::from(base)) % u128::from(m)) as u64;
        }
    }
    acc
}

pub fn is_prime_u256(n: U256) -> bool {
    if let Some(n64) = n.as_u64_checked() {
        return is_prime_u64(n64);
    }
    if n.is_even() {
        return false;
    }
    const SMALL: [u64; 16] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53];
    for &p in &SMALL {
        if n.rem_u64(p) == 0 {
            return false;
        }
    }
    let nm1 = n.sub(U256::ONE);
    let mut d = nm1;
    let mut s = 0u32;
    while d.is_even() {
        d = d.shr1();
        s += 1;
    }
    for &a in &SMALL {
        let mut x = U256::from_u64(a).pow_mod(d, n);
        if x.is_one() || x == nm1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = x.mul_mod(x, n);
            if x == nm1 {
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

// ---------------------------------------------------------------------------
// Integer factorization: Trial division + Shanks SQUFOF + Williams p+1
// ---------------------------------------------------------------------------

#[inline]
fn isqrt_u128(n: u128) -> u128 {
    if n < 2 {
        return n;
    }
    let mut x = 1u128 << ((128 - n.leading_zeros()).div_ceil(2));
    loop {
        let next = (x + n / x) >> 1;
        if next >= x {
            return x;
        }
        x = next;
    }
}

#[inline]
fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

/// Shanks's Square Forms Factorization (SQUFOF) using pure continued fractions
/// of quadratic forms. Finds a non-trivial factor of composite `n < 2^120`.
fn squfof_factor_u128(n: u128) -> Option<u128> {
    if n.is_multiple_of(2) {
        return Some(2);
    }
    let s0 = isqrt_u128(n);
    if s0 * s0 == n {
        return Some(s0);
    }
    const MULTIPLIERS: [u128; 16] = [
        1, 3, 5, 7, 11, 15, 21, 33, 35, 55, 77, 105, 115, 165, 231, 385,
    ];
    for &k in &MULTIPLIERS {
        let kn = match n.checked_mul(k) {
            Some(v) => v,
            None => continue,
        };
        let s = isqrt_u128(kn);
        if s * s == kn {
            let g = gcd_u128(s, n);
            if g > 1 && g < n {
                return Some(g);
            }
            continue;
        }
        let mut p_prev = s;
        let mut q_prev = 1u128;
        let mut q_cur = kn - s * s;
        if q_cur == 0 {
            continue;
        }
        let bound = (4 * isqrt_u128(2 * s)).clamp(2000, 1_500_000);
        let mut found_r = None;
        for step in 1..=bound {
            let b = (s + p_prev) / q_cur;
            let p_next = b * q_cur - p_prev;
            let q_next = q_prev + b * (p_prev.abs_diff(p_next));
            // Wait: exact recurrence q_{i+1} = q_{i-1} + b * (p_{i-1} - p_i)
            // Note: p_prev - p_next can be negative, so compute via i128!
            let delta = (p_prev as i128) - (p_next as i128);
            let q_next_exact = ((q_prev as i128) + (b as i128) * delta) as u128;
            let _ = q_next;
            if step % 2 == 0 {
                let r = isqrt_u128(q_cur);
                if r * r == q_cur {
                    found_r = Some((r, p_prev));
                    break;
                }
            }
            p_prev = p_next;
            q_prev = q_cur;
            q_cur = q_next_exact;
            if q_cur == 0 {
                break;
            }
        }
        let Some((r, p_hit)) = found_r else {
            continue;
        };
        if r == 0 {
            continue;
        }
        let b0 = (s.saturating_sub(p_hit)) / r;
        let mut p_rev = b0 * r + p_hit;
        let mut q_rev_prev = r;
        let mut q_rev_cur = (kn - p_rev * p_rev) / r;
        if q_rev_cur == 0 {
            continue;
        }
        for _ in 0..=bound {
            let b = (s + p_rev) / q_rev_cur;
            let p_next = b * q_rev_cur - p_rev;
            let delta = (p_rev as i128) - (p_next as i128);
            let q_next = ((q_rev_prev as i128) + (b as i128) * delta) as u128;
            if p_next == p_rev {
                let g = gcd_u128(n, q_rev_cur);
                if g > 1 && g < n {
                    return Some(g);
                }
                break;
            }
            p_rev = p_next;
            q_rev_prev = q_rev_cur;
            q_rev_cur = q_next;
            if q_rev_cur == 0 {
                break;
            }
        }
    }
    None
}

/// Williams p+1 (Lucas sequence V_k) smooth-factor splitter for u128/U256
/// composites whose factors exceed SQUFOF's quick window.
fn williams_p_plus_1(n: U256) -> Option<U256> {
    const SEEDS: [u64; 6] = [5, 7, 11, 13, 17, 19];
    const PRIMES: [u64; 46] = [
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89,
        97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181,
        191, 193, 197, 199,
    ];
    let lucas_v = |p_val: U256, k: u64, m: U256| -> U256 {
        let two = U256::from_u64(2);
        let mut v0 = two;
        let mut v1 = p_val;
        let bits = 64 - k.leading_zeros();
        for bit in (0..bits).rev() {
            if ((k >> bit) & 1) == 1 {
                v0 = v0.mul_mod(v1, m).sub_mod(p_val, m);
                v1 = v1.mul_mod(v1, m).sub_mod(two, m);
            } else {
                v1 = v0.mul_mod(v1, m).sub_mod(p_val, m);
                v0 = v0.mul_mod(v0, m).sub_mod(two, m);
            }
        }
        v0
    };
    for &seed in &SEEDS {
        let mut v = U256::from_u64(seed);
        for &q in &PRIMES {
            let mut qe = q;
            while qe <= 4096 / q {
                qe *= q;
            }
            v = lucas_v(v, qe, n);
            let g = U256::gcd(v.sub_mod(U256::from_u64(2), n), n);
            if g > U256::ONE && g < n {
                return Some(g);
            }
        }
    }
    None
}

fn factor_recursive(n: U256, out: &mut Vec<U256>) {
    if n <= U256::ONE {
        return;
    }
    if is_prime_u256(n) {
        out.push(n);
        return;
    }
    // Check perfect square first
    let s = n.isqrt();
    if s.mul_checked(s) == Some(n) {
        factor_recursive(s, out);
        factor_recursive(s, out);
        return;
    }
    if let Some(n128) = n.as_u128_checked() {
        if let Some(d) = squfof_factor_u128(n128) {
            let du = U256::from_u128(d);
            let q = n.div_rem(du).0;
            factor_recursive(du, out);
            factor_recursive(q, out);
            return;
        }
    }
    if let Some(d) = williams_p_plus_1(n) {
        let q = n.div_rem(d).0;
        factor_recursive(d, out);
        factor_recursive(q, out);
        return;
    }
    // Extended trial division fallback
    let mut d = 100_003u64;
    let limit = if let Some(n128) = n.as_u128_checked() {
        isqrt_u128(n128).min(5_000_000) as u64
    } else {
        2_000_000
    };
    while d <= limit {
        if n.rem_u64(d) == 0 {
            let du = U256::from_u64(d);
            let q = n.div_rem(du).0;
            factor_recursive(du, out);
            factor_recursive(q, out);
            return;
        }
        d += 2;
    }
    // If still unfactored, push as residual cofactor
    out.push(n);
}

/// Complete prime factorization `(prime, multiplicity)` sorted ascending.
pub fn factor_u256(mut n: U256) -> Vec<(U256, u32)> {
    let mut raw = Vec::new();
    if n <= U256::ONE {
        return Vec::new();
    }
    while n.is_even() {
        raw.push(U256::from_u64(2));
        n = n.shr1();
    }
    let mut d = 3u64;
    while d <= 100_000 && !n.is_one() {
        while n.rem_u64(d) == 0 {
            raw.push(U256::from_u64(d));
            n = n.div_rem_u64(d).0;
        }
        d += 2;
        if let Some(n64) = n.as_u64_checked() {
            if u128::from(d) * u128::from(d) > u128::from(n64) {
                break;
            }
        }
    }
    if n > U256::ONE {
        factor_recursive(n, &mut raw);
    }
    raw.sort();
    let mut grouped: Vec<(U256, u32)> = Vec::new();
    for p in raw {
        if let Some(last) = grouped.last_mut() {
            if last.0 == p {
                last.1 += 1;
                continue;
            }
        }
        grouped.push((p, 1));
    }
    grouped
}

// ---------------------------------------------------------------------------
// Arbitrary-precision BigNat & BigInt (for R2-L4 Multi-Prime CRT & Wang RR)
// ---------------------------------------------------------------------------

/// Little-endian base-2^64 arbitrary-precision unsigned integer.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BigNat {
    pub limbs: Vec<u64>,
}

impl Ord for BigNat {
    fn cmp(&self, other: &Self) -> Ordering {
        match self.limbs.len().cmp(&other.limbs.len()) {
            Ordering::Equal => {
                for i in (0..self.limbs.len()).rev() {
                    match self.limbs[i].cmp(&other.limbs[i]) {
                        Ordering::Equal => continue,
                        ord => return ord,
                    }
                }
                Ordering::Equal
            }
            ord => ord,
        }
    }
}

impl PartialOrd for BigNat {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl BigNat {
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
        } else if (v >> 64) == 0 {
            Self {
                limbs: vec![v as u64],
            }
        } else {
            Self {
                limbs: vec![v as u64, (v >> 64) as u64],
            }
        }
    }

    pub fn from_u256(v: U256) -> Self {
        let mut s = Self {
            limbs: v.0.to_vec(),
        };
        s.trim();
        s
    }

    pub fn to_u256_checked(&self) -> Option<U256> {
        if self.limbs.len() > 4 {
            return None;
        }
        let mut arr = [0u64; 4];
        for (i, &w) in self.limbs.iter().enumerate() {
            arr[i] = w;
        }
        Some(U256(arr))
    }

    #[inline]
    fn trim(&mut self) {
        while matches!(self.limbs.last(), Some(&0)) {
            self.limbs.pop();
        }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    #[inline]
    pub fn is_one(&self) -> bool {
        self.limbs.len() == 1 && self.limbs[0] == 1
    }

    pub fn bits(&self) -> usize {
        match self.limbs.last() {
            None => 0,
            Some(&top) => (self.limbs.len() - 1) * 64 + (64 - top.leading_zeros() as usize),
        }
    }

    pub fn bit(&self, idx: usize) -> bool {
        let w = idx / 64;
        if w >= self.limbs.len() {
            return false;
        }
        ((self.limbs[w] >> (idx % 64)) & 1) == 1
    }

    pub fn set_bit(&mut self, idx: usize) {
        let w = idx / 64;
        if w >= self.limbs.len() {
            self.limbs.resize(w + 1, 0);
        }
        self.limbs[w] |= 1u64 << (idx % 64);
    }

    pub fn shl1(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u64;
        for &w in &self.limbs {
            out.push((w << 1) | carry);
            carry = w >> 63;
        }
        if carry != 0 {
            out.push(carry);
        }
        Self { limbs: out }
    }

    pub fn shr1(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.limbs.len()];
        let mut carry = 0u64;
        for i in (0..self.limbs.len()).rev() {
            out[i] = (self.limbs[i] >> 1) | (carry << 63);
            carry = self.limbs[i] & 1;
        }
        let mut r = Self { limbs: out };
        r.trim();
        r
    }

    pub fn add(&self, rhs: &Self) -> Self {
        let n = self.limbs.len().max(rhs.limbs.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u128;
        for i in 0..n {
            let a = *self.limbs.get(i).unwrap_or(&0) as u128;
            let b = *rhs.limbs.get(i).unwrap_or(&0) as u128;
            let s = a + b + carry;
            out.push(s as u64);
            carry = s >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        let mut r = Self { limbs: out };
        r.trim();
        r
    }

    pub fn sub(&self, rhs: &Self) -> Self {
        assert!(self >= rhs, "BigNat::sub underflow");
        let mut out = Vec::with_capacity(self.limbs.len());
        let mut borrow = 0u128;
        for (i, &limb) in self.limbs.iter().enumerate() {
            let a = limb as u128;
            let b = *rhs.limbs.get(i).unwrap_or(&0) as u128 + borrow;
            if a >= b {
                out.push((a - b) as u64);
                borrow = 0;
            } else {
                out.push(((1u128 << 64) + a - b) as u64);
                borrow = 1;
            }
        }
        let mut r = Self { limbs: out };
        r.trim();
        r
    }

    pub fn mul_u64(&self, rhs: u64) -> Self {
        if self.is_zero() || rhs == 0 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u128;
        for &w in &self.limbs {
            let p = u128::from(w) * u128::from(rhs) + carry;
            out.push(p as u64);
            carry = p >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        let mut r = Self { limbs: out };
        r.trim();
        r
    }

    pub fn add_u64(&self, rhs: u64) -> Self {
        self.add(&Self::from_u64(rhs))
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.limbs.len() + rhs.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let mut carry = 0u128;
            for (j, &b) in rhs.limbs.iter().enumerate() {
                let acc = u128::from(out[i + j]) + u128::from(a) * u128::from(b) + carry;
                out[i + j] = acc as u64;
                carry = acc >> 64;
            }
            out[i + rhs.limbs.len()] = carry as u64;
        }
        let mut r = Self { limbs: out };
        r.trim();
        r
    }

    pub fn div_rem_u64(&self, d: u64) -> (Self, u64) {
        assert!(d != 0, "BigNat division by zero");
        if self.is_zero() {
            return (Self::zero(), 0);
        }
        let mut q = vec![0u64; self.limbs.len()];
        let mut rem = 0u128;
        for i in (0..self.limbs.len()).rev() {
            let cur = (rem << 64) | u128::from(self.limbs[i]);
            q[i] = (cur / u128::from(d)) as u64;
            rem = cur % u128::from(d);
        }
        let mut qn = Self { limbs: q };
        qn.trim();
        (qn, rem as u64)
    }

    pub fn rem_u64(&self, d: u64) -> u64 {
        self.div_rem_u64(d).1
    }

    pub fn div_rem(&self, d: &Self) -> (Self, Self) {
        assert!(!d.is_zero(), "BigNat division by zero");
        if self < d {
            return (Self::zero(), self.clone());
        }
        if d.limbs.len() == 1 {
            let (q, r) = self.div_rem_u64(d.limbs[0]);
            return (q, Self::from_u64(r));
        }
        let mut q = Self::zero();
        let mut r = Self::zero();
        let top = self.bits();
        for bit_idx in (0..top).rev() {
            r = r.shl1();
            if self.bit(bit_idx) {
                if r.limbs.is_empty() {
                    r.limbs.push(1);
                } else {
                    r.limbs[0] |= 1;
                }
            }
            if &r >= d {
                r = r.sub(d);
                q.set_bit(bit_idx);
            }
        }
        q.trim();
        r.trim();
        (q, r)
    }

    pub fn gcd(mut a: Self, mut b: Self) -> Self {
        while !b.is_zero() {
            let r = a.div_rem(&b).1;
            a = b;
            b = r;
        }
        a
    }

    pub fn lcm(a: &Self, b: &Self) -> Self {
        if a.is_zero() || b.is_zero() {
            return Self::zero();
        }
        let g = Self::gcd(a.clone(), b.clone());
        a.div_rem(&g).0.mul(b)
    }

    pub fn isqrt(&self) -> Self {
        if self.bits() <= 1 {
            return self.clone();
        }
        let mut x = Self::zero();
        x.set_bit(self.bits().div_ceil(2));
        loop {
            let q = self.div_rem(&x).0;
            let next = x.add(&q).shr1();
            if next >= x {
                return x;
            }
            x = next;
        }
    }

    pub fn to_dec_string(&self) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let mut cur = self.clone();
        let mut chunks = Vec::new();
        while !cur.is_zero() {
            let (q, r) = cur.div_rem_u64(1_000_000_000);
            chunks.push(r);
            cur = q;
        }
        let mut s = String::new();
        if let Some(&top) = chunks.last() {
            s.push_str(&top.to_string());
        }
        for &c in chunks.iter().rev().skip(1) {
            s.push_str(&format!("{c:09}"));
        }
        s
    }
}

/// Signed arbitrary-precision integer for exact rational reconstruction & lattice checks.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BigInt {
    pub neg: bool,
    pub mag: BigNat,
}

impl BigInt {
    pub fn zero() -> Self {
        Self {
            neg: false,
            mag: BigNat::zero(),
        }
    }

    pub fn one() -> Self {
        Self {
            neg: false,
            mag: BigNat::one(),
        }
    }

    pub fn from_i64(v: i64) -> Self {
        if v == 0 {
            Self::zero()
        } else {
            Self {
                neg: v < 0,
                mag: BigNat::from_u64(v.unsigned_abs()),
            }
        }
    }

    pub fn from_bignat(mag: BigNat, neg: bool) -> Self {
        if mag.is_zero() {
            Self::zero()
        } else {
            Self { neg, mag }
        }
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
            Self::from_bignat(self.mag.add(&rhs.mag), self.neg)
        } else {
            match self.mag.cmp(&rhs.mag) {
                Ordering::Greater => Self::from_bignat(self.mag.sub(&rhs.mag), self.neg),
                Ordering::Less => Self::from_bignat(rhs.mag.sub(&self.mag), rhs.neg),
                Ordering::Equal => Self::zero(),
            }
        }
    }

    pub fn sub(&self, rhs: &Self) -> Self {
        self.add(&rhs.neg())
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            Self::zero()
        } else {
            Self::from_bignat(self.mag.mul(&rhs.mag), self.neg ^ rhs.neg)
        }
    }

    pub fn mul_bignat(&self, rhs: &BigNat) -> Self {
        if self.is_zero() || rhs.is_zero() {
            Self::zero()
        } else {
            Self::from_bignat(self.mag.mul(rhs), self.neg)
        }
    }

    pub fn mul_i64(&self, rhs: i64) -> Self {
        if self.is_zero() || rhs == 0 {
            Self::zero()
        } else {
            Self::from_bignat(self.mag.mul_u64(rhs.unsigned_abs()), self.neg ^ (rhs < 0))
        }
    }

    /// Reduce `self mod m` into `U256` in `0..m`.
    pub fn rem_u256(&self, m: U256) -> U256 {
        let mb = BigNat::from_u256(m);
        let r = self
            .mag
            .div_rem(&mb)
            .1
            .to_u256_checked()
            .expect("remainder < m fits in U256");
        if self.neg {
            r.neg_mod(m)
        } else {
            r
        }
    }
}

/// Extend a CRT residue `(acc, prod)` with a new prime congruence `x == r (mod q)`.
/// Returns `(new_acc, prod * q)` with `0 <= new_acc < prod * q`.
pub fn crt_step_u64(acc: &BigNat, prod: &BigNat, r: u64, q: u64) -> (BigNat, BigNat) {
    let acc_mod_q = acc.rem_u64(q);
    let prod_mod_q = prod.rem_u64(q);
    let diff = if r >= acc_mod_q {
        r - acc_mod_q
    } else {
        r + q - acc_mod_q
    };
    let prod_inv = inv_mod_u64_prime(prod_mod_q, q);
    let k = ((u128::from(diff) * u128::from(prod_inv)) % u128::from(q)) as u64;
    let new_acc = acc.add(&prod.mul_u64(k));
    let new_prod = prod.mul_u64(q);
    (new_acc, new_prod)
}

#[inline]
fn inv_mod_u64_prime(a: u64, p: u64) -> u64 {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(p);
    let mut new_r: i128 = i128::from(a % p);
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "not invertible mod prime");
    if t < 0 {
        (t + i128::from(p)) as u64
    } else {
        t as u64
    }
}

/// Wang's Rational Reconstruction: given `0 <= u < modulus`, find `(num, den)`
/// with `den > 0`, `|num| <= bound`, `den <= bound`, `gcd(|num|, den) = 1`,
/// and `num == u * den (mod modulus)` where `bound = floor(sqrt(modulus / 2))`.
pub fn wang_rational_reconstruct(u: &BigNat, modulus: &BigNat) -> Option<(BigInt, BigNat)> {
    if u.is_zero() {
        return Some((BigInt::zero(), BigNat::one()));
    }
    let bound = modulus.shr1().isqrt();
    if bound.is_zero() {
        return None;
    }
    let mut r0 = modulus.clone();
    let mut r1 = u.clone();
    let mut t0 = BigInt::zero();
    let mut t1 = BigInt::one();

    while r1 > bound {
        let (q, rem) = r0.div_rem(&r1);
        let q_signed = BigInt::from_bignat(q, false);
        let next_t = t0.sub(&q_signed.mul(&t1));
        r0 = r1;
        r1 = rem;
        t0 = t1;
        t1 = next_t;
        if r1.is_zero() {
            return None;
        }
    }
    if t1.is_zero() || t1.mag > bound {
        return None;
    }
    // Make denominator positive
    let (num, den) = if t1.neg {
        (BigInt::from_bignat(r1, true), t1.mag)
    } else {
        (BigInt::from_bignat(r1, false), t1.mag)
    };
    if BigNat::gcd(num.mag.clone(), den.clone()).is_one() {
        Some((num, den))
    } else {
        None
    }
}

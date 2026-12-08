//! Exact 256-bit unsigned integer arithmetic, modular operations, primality
//! testing, and integer factorization for Genus-8 Jacobian group orders.

use core::cmp::Ordering;
use core::fmt;

/// Deterministic SplitMix64 pseudo-random generator used across setup, walks,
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

    /// Exact quotient and remainder `self = q * d + r`, `0 <= r < d`.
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
        let mut acc = Self::ONE;
        self = self.div_rem(m).1;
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

    /// Modular inverse of `self` modulo `m` (`None` if `gcd(self, m) != 1`).
    pub fn inv_mod(self, m: Self) -> Option<Self> {
        if m.is_zero() || m.is_one() {
            return None;
        }
        let mut r0 = m;
        let mut r1 = self.div_rem(m).1;
        if r1.is_zero() {
            return None;
        }
        // Track t0, t1 directly in Z/mZ so they never go negative or exceed m!
        let mut t0 = Self::ZERO;
        let mut t1 = Self::ONE;
        while !r1.is_zero() {
            let (q, r2) = r0.div_rem(r1);
            r0 = r1;
            r1 = r2;
            let q_mod = if q >= m { q.div_rem(m).1 } else { q };
            let qt1 = q_mod.mul_mod(t1, m);
            let t2 = t0.sub_mod(qt1, m);
            t0 = t1;
            t1 = t2;
        }
        if r0.is_one() {
            Some(t0)
        } else {
            None
        }
    }

    pub fn parse_dec(s: &str) -> Option<Self> {
        let mut acc = Self::ZERO;
        if s.is_empty() {
            return None;
        }
        for b in s.bytes() {
            if !b.is_ascii_digit() {
                return None;
            }
            acc = acc.mul_checked(Self::from_u64(10))?;
            let (next, overflow) = acc.add_with_carry(Self::from_u64(u64::from(b - b'0')));
            if overflow {
                return None;
            }
            acc = next;
        }
        Some(acc)
    }
}

impl fmt::Display for U256 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.is_zero() {
            return f.write_str("0");
        }
        let mut cur = *self;
        let mut digits = [0u8; 80];
        let mut len = 0usize;
        while !cur.is_zero() {
            let (q, r) = cur.div_rem_u64(10);
            digits[len] = b'0' + (r as u8);
            len += 1;
            cur = q;
        }
        digits[..len].reverse();
        let s = core::str::from_utf8(&digits[..len]).expect("ascii digits");
        f.write_str(s)
    }
}

/// Strong Miller-Rabin primality test on `U256` with 16 deterministic bases
/// (exact below `2^64` and negligible `< 4^-16` error above `2^64`).
pub fn is_prime_u256(n: U256) -> bool {
    if let Some(v) = n.as_u64_checked() {
        if v < 2 {
            return false;
        }
        for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
            if v == p {
                return true;
            }
            if v % p == 0 {
                return false;
            }
        }
    } else if n.is_even() {
        return false;
    }

    const SMALL_PRIMES: [u64; 16] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53];
    for &p in &SMALL_PRIMES {
        let pu = U256::from_u64(p);
        if n == pu {
            return true;
        }
        if n.rem_u64(p) == 0 {
            return false;
        }
    }

    let n_minus_1 = n.sub(U256::ONE);
    let mut d = n_minus_1;
    let mut s = 0u32;
    while d.is_even() {
        d = d.shr1();
        s += 1;
    }

    for &a_raw in &SMALL_PRIMES {
        let a = U256::from_u64(a_raw).div_rem(n).1;
        if a.is_zero() {
            continue;
        }
        let mut x = a.pow_mod(d, n);
        if x.is_one() || x == n_minus_1 {
            continue;
        }
        let mut passed = false;
        for _ in 1..s {
            x = x.mul_mod(x, n);
            if x == n_minus_1 {
                passed = true;
                break;
            }
        }
        if !passed {
            return false;
        }
    }
    true
}

#[inline]
pub fn is_prime_u64(n: u64) -> bool {
    is_prime_u256(U256::from_u64(n))
}

fn brent_factor_u256(n: U256, rng: &mut Prng) -> U256 {
    if n.is_even() {
        return U256::from_u64(2);
    }
    loop {
        let mut y = rng.next_nonzero_u256_below(n);
        let c = rng.next_nonzero_u256_below(n);
        let m_step = 64u32;
        let mut g = U256::ONE;
        let mut r = 1u32;
        let mut q = U256::ONE;
        let mut ys = y;
        let mut x = y;
        while g.is_one() {
            x = y;
            for _ in 0..r {
                y = y.mul_mod(y, n).add_mod(c, n);
            }
            let mut k = 0u32;
            while k < r && g.is_one() {
                ys = y;
                let lim = m_step.min(r - k);
                for _ in 0..lim {
                    y = y.mul_mod(y, n).add_mod(c, n);
                    let diff = x.abs_diff(y);
                    if !diff.is_zero() {
                        q = q.mul_mod(diff, n);
                    }
                }
                g = U256::gcd(q, n);
                k += m_step;
            }
            r = r.saturating_mul(2);
            if r > (1 << 22) {
                break;
            }
        }
        if g == n {
            loop {
                ys = ys.mul_mod(ys, n).add_mod(c, n);
                g = U256::gcd(x.abs_diff(ys), n);
                if g > U256::ONE {
                    break;
                }
            }
        }
        if g > U256::ONE && g < n {
            return g;
        }
    }
}

fn factor_rec(n: U256, out: &mut Vec<U256>, rng: &mut Prng) {
    if n <= U256::ONE {
        return;
    }
    if is_prime_u256(n) {
        out.push(n);
        return;
    }
    let d = brent_factor_u256(n, rng);
    let q = n.div_rem(d).0;
    factor_rec(d, out, rng);
    factor_rec(q, out, rng);
}

/// Complete prime factorization `(prime, multiplicity)` sorted ascending, used
/// during curve setup to isolate certified multiplicity-1 prime subgroups `r | #J`.
pub fn factor_u256(mut n: U256) -> Vec<(U256, u32)> {
    assert!(!n.is_zero(), "cannot factor 0");
    let mut raw = Vec::new();
    while !n.is_zero() && n.is_even() {
        raw.push(U256::from_u64(2));
        n = n.shr1();
    }
    let mut d = 3u64;
    while d <= 50_000 && U256::from_u64(d * d) <= n {
        while n.rem_u64(d) == 0 {
            raw.push(U256::from_u64(d));
            n = n.div_rem_u64(d).0;
        }
        d += 2;
    }
    if n > U256::ONE {
        let mut rng = Prng::new(0x00FA_C708_2026_1204);
        factor_rec(n, &mut raw, &mut rng);
    }
    raw.sort_unstable();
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

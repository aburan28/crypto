//! Exact 256-bit unsigned integers (`U256`), arbitrary-precision `BigUint` for CRT determinant
//! reconstruction, `ModR` with `Mont128` fast path, deterministic `Rng64`, and deterministic
//! integer factorization (trial division + Shanks SQUFOF + Miller-Rabin).

use std::cmp::Ordering;
use std::fmt;

/// Little-endian 256-bit unsigned integer (`limbs[0]` is least significant).
#[derive(Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct U256(pub [u64; 4]);

impl fmt::Debug for U256 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.to_dec_string())
    }
}

impl fmt::Display for U256 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.to_dec_string())
    }
}

impl Ord for U256 {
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
    pub const fn as_u128_checked(&self) -> Option<u128> {
        if self.0[2] == 0 && self.0[3] == 0 {
            Some((self.0[0] as u128) | ((self.0[1] as u128) << 64))
        } else {
            None
        }
    }

    #[inline]
    pub const fn as_u64_checked(&self) -> Option<u64> {
        if self.0[1] == 0 && self.0[2] == 0 && self.0[3] == 0 {
            Some(self.0[0])
        } else {
            None
        }
    }

    #[inline]
    pub const fn is_zero(&self) -> bool {
        (self.0[0] | self.0[1] | self.0[2] | self.0[3]) == 0
    }

    #[inline]
    pub const fn is_odd(&self) -> bool {
        (self.0[0] & 1) == 1
    }

    pub fn bits(&self) -> usize {
        for i in (0..4).rev() {
            if self.0[i] != 0 {
                return i * 64 + (64 - self.0[i].leading_zeros() as usize);
            }
        }
        0
    }

    #[inline]
    pub fn bit(&self, idx: usize) -> bool {
        if idx >= 256 {
            return false;
        }
        ((self.0[idx / 64] >> (idx % 64)) & 1) == 1
    }

    #[inline]
    pub fn set_bit(&mut self, idx: usize) {
        if idx < 256 {
            self.0[idx / 64] |= 1u64 << (idx % 64);
        }
    }

    #[inline]
    pub fn add_with_carry(&self, rhs: &Self) -> (Self, bool) {
        let mut out = [0u64; 4];
        let mut carry = 0u128;
        for (i, slot) in out.iter_mut().enumerate() {
            let s = (self.0[i] as u128) + (rhs.0[i] as u128) + carry;
            *slot = s as u64;
            carry = s >> 64;
        }
        (Self(out), carry != 0)
    }

    #[inline]
    pub fn wrapping_add(&self, rhs: &Self) -> Self {
        self.add_with_carry(rhs).0
    }

    #[inline]
    pub fn sub_with_borrow(&self, rhs: &Self) -> (Self, bool) {
        let mut out = [0u64; 4];
        let mut borrow = 0u128;
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.0[i] as u128;
            let b = (rhs.0[i] as u128) + borrow;
            if a >= b {
                *slot = (a - b) as u64;
                borrow = 0;
            } else {
                *slot = ((1u128 << 64) + a - b) as u64;
                borrow = 1;
            }
        }
        (Self(out), borrow != 0)
    }

    #[inline]
    pub fn wrapping_sub(&self, rhs: &Self) -> Self {
        self.sub_with_borrow(rhs).0
    }

    #[inline]
    pub fn shl1_with_carry(&self) -> (Self, bool) {
        let c = (self.0[3] >> 63) != 0;
        let out = [
            self.0[0] << 1,
            (self.0[1] << 1) | (self.0[0] >> 63),
            (self.0[2] << 1) | (self.0[1] >> 63),
            (self.0[3] << 1) | (self.0[2] >> 63),
        ];
        (Self(out), c)
    }

    #[inline]
    pub fn shr1(&self) -> Self {
        Self([
            (self.0[0] >> 1) | (self.0[1] << 63),
            (self.0[1] >> 1) | (self.0[2] << 63),
            (self.0[2] >> 1) | (self.0[3] << 63),
            self.0[3] >> 1,
        ])
    }

    pub fn mul_u64(&self, rhs: u64) -> Self {
        let mut out = [0u64; 4];
        let mut carry = 0u128;
        for (i, slot) in out.iter_mut().enumerate() {
            let p = (self.0[i] as u128) * (rhs as u128) + carry;
            *slot = p as u64;
            carry = p >> 64;
        }
        assert_eq!(carry, 0, "U256::mul_u64 overflow");
        Self(out)
    }

    pub fn mul_wide(&self, rhs: &Self) -> [u64; 8] {
        let mut out = [0u64; 8];
        for i in 0..4 {
            let mut carry = 0u128;
            for j in 0..4 {
                let p = (self.0[i] as u128) * (rhs.0[j] as u128) + (out[i + j] as u128) + carry;
                out[i + j] = p as u64;
                carry = p >> 64;
            }
            out[i + 4] = carry as u64;
        }
        out
    }

    pub fn div_rem(&self, divisor: &Self) -> (Self, Self) {
        assert!(!divisor.is_zero(), "U256 division by zero");
        if self < divisor {
            return (Self::ZERO, *self);
        }
        if let (Some(a), Some(b)) = (self.as_u128_checked(), divisor.as_u128_checked()) {
            return (Self::from_u128(a / b), Self::from_u128(a % b));
        }
        let mut q = Self::ZERO;
        let mut r = Self::ZERO;
        for i in (0..self.bits()).rev() {
            r = r.shl1_with_carry().0;
            if self.bit(i) {
                r.0[0] |= 1;
            }
            if &r >= divisor {
                r = r.wrapping_sub(divisor);
                q.set_bit(i);
            }
        }
        (q, r)
    }

    pub fn rem_wide(prod: &[u64; 8], modulus: &Self) -> Self {
        assert!(!modulus.is_zero(), "U256::rem_wide zero modulus");
        let mut r = Self::ZERO;
        let top_limb = (0..8).rev().find(|&i| prod[i] != 0);
        let Some(top) = top_limb else {
            return Self::ZERO;
        };
        let top_bits = top * 64 + (64 - prod[top].leading_zeros() as usize);
        for bit_idx in (0..top_bits).rev() {
            let (mut shifted, carry) = r.shl1_with_carry();
            if ((prod[bit_idx / 64] >> (bit_idx % 64)) & 1) == 1 {
                shifted.0[0] |= 1;
            }
            if carry || &shifted >= modulus {
                shifted = shifted.wrapping_sub(modulus);
            }
            r = shifted;
        }
        r
    }

    pub fn gcd(mut a: Self, mut b: Self) -> Self {
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b);
            a = b;
            b = r;
        }
        a
    }

    pub fn to_dec_string(&self) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        if let Some(v) = self.as_u128_checked() {
            return v.to_string();
        }
        let ten = Self::from_u64(10);
        let mut cur = *self;
        let mut digits = Vec::with_capacity(78);
        while !cur.is_zero() {
            let (q, r) = cur.div_rem(&ten);
            digits.push((b'0' + r.0[0] as u8) as char);
            cur = q;
        }
        digits.reverse();
        digits.into_iter().collect()
    }
}

/// Arbitrary-precision little-endian unsigned integer for exact Multi-Prime CRT determinant
/// reconstruction in Order-Free HECDLP (`R2-L4`).
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct BigUint {
    pub limbs: Vec<u64>,
}

impl Ord for BigUint {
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

impl PartialOrd for BigUint {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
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

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    fn trim(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
    }

    pub fn bits(&self) -> usize {
        if let Some(&top) = self.limbs.last() {
            (self.limbs.len() - 1) * 64 + (64 - top.leading_zeros() as usize)
        } else {
            0
        }
    }

    pub fn bit(&self, idx: usize) -> bool {
        let w = idx / 64;
        if w >= self.limbs.len() {
            return false;
        }
        ((self.limbs[w] >> (idx % 64)) & 1) == 1
    }

    pub fn to_u256_checked(&self) -> Option<U256> {
        if self.limbs.len() > 4 {
            return None;
        }
        let mut arr = [0u64; 4];
        for (i, &l) in self.limbs.iter().enumerate() {
            arr[i] = l;
        }
        Some(U256(arr))
    }

    pub fn add(&self, rhs: &Self) -> Self {
        let n = self.limbs.len().max(rhs.limbs.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u128;
        for i in 0..n {
            let a = self.limbs.get(i).copied().unwrap_or(0) as u128;
            let b = rhs.limbs.get(i).copied().unwrap_or(0) as u128;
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

    pub fn sub(&self, rhs: &Self) -> Self {
        assert!(self >= rhs, "BigUint::sub underflow");
        let mut out = Vec::with_capacity(self.limbs.len());
        let mut borrow = 0u128;
        for (i, &limb) in self.limbs.iter().enumerate() {
            let a = limb as u128;
            let b = (rhs.limbs.get(i).copied().unwrap_or(0) as u128) + borrow;
            if a >= b {
                out.push((a - b) as u64);
                borrow = 0;
            } else {
                out.push(((1u128 << 64) + a - b) as u64);
                borrow = 1;
            }
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn mul_u64(&self, rhs: u64) -> Self {
        if self.is_zero() || rhs == 0 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u128;
        for &l in &self.limbs {
            let p = (l as u128) * (rhs as u128) + carry;
            out.push(p as u64);
            carry = p >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        Self { limbs: out }
    }

    pub fn rem_u64(&self, m: u64) -> u64 {
        assert!(m > 0);
        let mut rem = 0u128;
        let m128 = m as u128;
        for &l in self.limbs.iter().rev() {
            let hi = (rem << 64) | (l as u128);
            rem = hi % m128;
        }
        rem as u64
    }

    pub fn shr1(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.limbs.len()];
        let mut carry = 0u64;
        for i in (0..self.limbs.len()).rev() {
            out[i] = (self.limbs[i] >> 1) | carry;
            carry = self.limbs[i] << 63;
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn shl1(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u64;
        for &l in &self.limbs {
            out.push((l << 1) | carry);
            carry = l >> 63;
        }
        if carry != 0 {
            out.push(carry);
        }
        Self { limbs: out }
    }

    pub fn div_rem(&self, divisor: &Self) -> (Self, Self) {
        assert!(!divisor.is_zero(), "BigUint division by zero");
        if self < divisor {
            return (Self::zero(), self.clone());
        }
        let n_bits = self.bits();
        let mut q = Self {
            limbs: vec![0u64; n_bits.div_ceil(64)],
        };
        let mut r = Self::zero();
        for idx in (0..n_bits).rev() {
            r = r.shl1();
            if self.bit(idx) {
                if r.limbs.is_empty() {
                    r.limbs.push(1);
                } else {
                    r.limbs[0] |= 1;
                }
            }
            if &r >= divisor {
                r = r.sub(divisor);
                q.limbs[idx / 64] |= 1u64 << (idx % 64);
            }
        }
        q.trim();
        r.trim();
        (q, r)
    }

    pub fn gcd(mut a: Self, mut b: Self) -> Self {
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b);
            a = b;
            b = r;
        }
        a
    }

    /// Reconstruct signed integer `x` with `|x| < (prod q_i)/2` from residues `(rem_i, q_i)`
    /// via Garner-style mixed-radix CRT, returning `|x|` as `BigUint`.
    pub fn crt_signed_abs(residues: &[(u64, u64)]) -> Self {
        let mut prod = Self::from_u64(1);
        let mut acc = Self::zero();
        for &(rem, q) in residues {
            let cur_mod = acc.rem_u64(q);
            let diff = if rem >= cur_mod {
                rem - cur_mod
            } else {
                q - (cur_mod - rem)
            };
            let prod_mod = prod.rem_u64(q);
            let inv_p = inv_u64_mod(prod_mod, q);
            let k = (((diff as u128) * (inv_p as u128)) % (q as u128)) as u64;
            acc = acc.add(&prod.mul_u64(k));
            prod = prod.mul_u64(q);
        }
        let half = prod.shr1();
        if acc > half {
            prod.sub(&acc)
        } else {
            acc
        }
    }
}

#[inline]
fn inv_u64_mod(a: u64, m: u64) -> u64 {
    let mut r0 = m as i128;
    let mut r1 = (a % m) as i128;
    let mut t0 = 0i128;
    let mut t1 = 1i128;
    while r1 != 0 {
        let q = r0 / r1;
        let nr = r0 - q * r1;
        r0 = r1;
        r1 = nr;
        let nt = t0 - q * t1;
        t0 = t1;
        t1 = nt;
    }
    assert_eq!(r0, 1, "inv_u64_mod non-invertible");
    t0.rem_euclid(m as i128) as u64
}

/// Exact modular arithmetic modulo an odd prime/composite order `r` (`U256`).
#[derive(Clone, Copy, Debug)]
pub struct ModR {
    pub r: U256,
    fast_u64: Option<u64>,
    mont128: Option<Mont128>,
}

#[derive(Clone, Copy, Debug)]
struct Mont128 {
    n0: u64,
    n1: u64,
    n_inv_neg: u64,
    r2_mod_n: [u64; 2],
}

impl Mont128 {
    fn new(n_u128: u128) -> Self {
        let n0 = n_u128 as u64;
        let n1 = (n_u128 >> 64) as u64;
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(n0.wrapping_mul(inv)));
        }
        let n_inv_neg = inv.wrapping_neg();
        let prod = [0u64, 0, 0, 0, 1, 0, 0, 0];
        let r2 = U256::rem_wide(&prod, &U256::from_u128(n_u128));
        Self {
            n0,
            n1,
            n_inv_neg,
            r2_mod_n: [r2.0[0], r2.0[1]],
        }
    }

    #[inline]
    fn mont_mul(&self, a: [u64; 2], b: [u64; 2]) -> [u64; 2] {
        let n0 = self.n0 as u128;
        let n1 = self.n1 as u128;
        let mut t0 = 0u64;
        let mut t1 = 0u64;
        let mut t2 = 0u64;

        for &ai_u64 in &a {
            let ai = ai_u64 as u128;
            let p0 = ai * (b[0] as u128) + (t0 as u128);
            t0 = p0 as u64;
            let p1 = ai * (b[1] as u128) + (t1 as u128) + (p0 >> 64);
            t1 = p1 as u64;
            let p2 = (t2 as u128) + (p1 >> 64);
            t2 = p2 as u64;

            let m = t0.wrapping_mul(self.n_inv_neg) as u128;
            let q0 = m * n0 + (t0 as u128);
            let q1 = m * n1 + (t1 as u128) + (q0 >> 64);
            t0 = q1 as u64;
            let q2 = (t2 as u128) + (q1 >> 64);
            t1 = q2 as u64;
            t2 = (q2 >> 64) as u64;
        }
        let t_u128 = (t0 as u128) | ((t1 as u128) << 64);
        let n_u128 = (self.n0 as u128) | ((self.n1 as u128) << 64);
        let res = if t2 != 0 || t_u128 >= n_u128 {
            t_u128.wrapping_sub(n_u128)
        } else {
            t_u128
        };
        [res as u64, (res >> 64) as u64]
    }

    #[inline]
    fn mul_mod(&self, a: [u64; 2], b: [u64; 2]) -> [u64; 2] {
        let ab_r_inv = self.mont_mul(a, b);
        self.mont_mul(ab_r_inv, self.r2_mod_n)
    }
}

impl ModR {
    pub fn new(r: U256) -> Self {
        assert!(!r.is_zero(), "ModR modulus must be nonzero");
        let fast_u64 = r.as_u64_checked();
        let mont128 = if fast_u64.is_none() && r.is_odd() && r.bits() <= 126 {
            r.as_u128_checked().map(Mont128::new)
        } else {
            None
        };
        Self {
            r,
            fast_u64,
            mont128,
        }
    }

    #[inline]
    pub fn reduce(&self, x: U256) -> U256 {
        if x < self.r {
            x
        } else {
            x.div_rem(&self.r).1
        }
    }

    #[inline]
    pub fn from_u64(&self, v: u64) -> U256 {
        if let Some(m) = self.fast_u64 {
            U256::from_u64(v % m)
        } else {
            self.reduce(U256::from_u64(v))
        }
    }

    #[inline]
    pub fn from_i64(&self, v: i64) -> U256 {
        if v >= 0 {
            self.from_u64(v as u64)
        } else {
            self.neg(self.from_u64(v.unsigned_abs()))
        }
    }

    #[inline]
    pub fn add(&self, a: U256, b: U256) -> U256 {
        if let Some(m) = self.fast_u64 {
            let s = (a.0[0] as u128) + (b.0[0] as u128);
            let rm = m as u128;
            return U256::from_u64((if s >= rm { s - rm } else { s }) as u64);
        }
        let (sum, carry) = a.add_with_carry(&b);
        if carry || sum >= self.r {
            sum.wrapping_sub(&self.r)
        } else {
            sum
        }
    }

    #[inline]
    pub fn sub(&self, a: U256, b: U256) -> U256 {
        if let Some(m) = self.fast_u64 {
            let av = a.0[0];
            let bv = b.0[0];
            return U256::from_u64(if av >= bv { av - bv } else { m - (bv - av) });
        }
        if a >= b {
            a.wrapping_sub(&b)
        } else {
            self.r.wrapping_sub(&b.wrapping_sub(&a))
        }
    }

    #[inline]
    pub fn neg(&self, a: U256) -> U256 {
        if a.is_zero() {
            U256::ZERO
        } else {
            self.r.wrapping_sub(&a)
        }
    }

    #[inline]
    pub fn mul(&self, a: U256, b: U256) -> U256 {
        if let Some(m) = self.fast_u64 {
            return U256::from_u64((((a.0[0] as u128) * (b.0[0] as u128)) % (m as u128)) as u64);
        }
        if let Some(mont) = self.mont128 {
            let res = mont.mul_mod([a.0[0], a.0[1]], [b.0[0], b.0[1]]);
            return U256([res[0], res[1], 0, 0]);
        }
        let prod = a.mul_wide(&b);
        U256::rem_wide(&prod, &self.r)
    }

    pub fn pow(&self, mut base: U256, mut exp: U256) -> U256 {
        base = self.reduce(base);
        let mut acc = self.reduce(U256::ONE);
        while !exp.is_zero() {
            if exp.is_odd() {
                acc = self.mul(acc, base);
            }
            base = self.mul(base, base);
            exp = exp.shr1();
        }
        acc
    }

    pub fn inv(&self, a: U256) -> Option<U256> {
        let a = self.reduce(a);
        if a.is_zero() {
            return None;
        }
        let mut r0 = self.r;
        let mut r1 = a;
        let mut t0 = U256::ZERO;
        let mut t1 = U256::ONE;
        while !r1.is_zero() {
            let (q, rem) = r0.div_rem(&r1);
            r0 = r1;
            r1 = rem;
            let qt1 = self.mul(self.reduce(q), t1);
            let next_t = self.sub(t0, qt1);
            t0 = t1;
            t1 = next_t;
        }
        if r0 != U256::ONE {
            None
        } else {
            Some(t0)
        }
    }
}

/// Deterministic SplitMix64 PRNG.
#[derive(Clone, Copy, Debug)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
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
    pub fn next_bounded(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        self.next_u64() % bound
    }

    pub fn next_mod_r(&mut self, r: &U256) -> U256 {
        let raw = U256([
            self.next_u64(),
            self.next_u64(),
            self.next_u64(),
            self.next_u64(),
        ]);
        raw.div_rem(r).1
    }

    pub fn next_nonzero_mod_r(&mut self, r: &U256) -> U256 {
        assert!(*r > U256::ONE);
        let r_minus_1 = r.wrapping_sub(&U256::ONE);
        self.next_mod_r(&r_minus_1).wrapping_add(&U256::ONE)
    }
}

/// Deterministic 12-base Miller-Rabin primality test (exact for all integers `< 3.317e24`).
pub fn is_prime_u256(n: U256) -> bool {
    if let Some(small) = n.as_u64_checked() {
        if small < 2 {
            return false;
        }
        for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
            if small == p {
                return true;
            }
            if small.is_multiple_of(p) {
                return false;
            }
        }
    } else if !n.is_odd() {
        return false;
    }

    let n_minus_1 = n.wrapping_sub(&U256::ONE);
    let mut d = n_minus_1;
    let mut s = 0usize;
    while !d.is_odd() {
        d = d.shr1();
        s += 1;
    }
    let mr = ModR::new(n);
    for a_u64 in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let a = mr.from_u64(a_u64);
        if a.is_zero() {
            continue;
        }
        let mut x = mr.pow(a, d);
        if x == U256::ONE || x == n_minus_1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mr.mul(x, x);
            if x == n_minus_1 {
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

fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Deterministic Shanks SQUFOF integer factorization helper for 64-bit / 96-bit composites
/// (used exclusively to factor certified algebraic integer orders `#Jac(C_9)(F_p)`).
fn squfof_factor_u128(n: u128) -> u128 {
    if n.is_multiple_of(2) {
        return 2;
    }
    let sr = isqrt_u128(n);
    if sr * sr == n {
        return sr;
    }
    const MULTS: [u128; 16] = [
        1, 3, 5, 7, 11, 15, 21, 33, 35, 55, 77, 105, 115, 165, 231, 385,
    ];
    for &k in &MULTS {
        let Some(kn) = n.checked_mul(k) else {
            continue;
        };
        let p0 = isqrt_u128(kn);
        if p0 * p0 == kn {
            let g = gcd_u128(p0, n);
            if g > 1 && g < n {
                return g;
            }
            continue;
        }
        let mut p_prev = p0;
        let mut q_prev = 1u128;
        let mut q_curr = kn - p0 * p0;
        if q_curr == 0 {
            continue;
        }
        let bound = 4 * isqrt_u128(2 * p0) + 64;
        for step in 1..=bound {
            let b = (p0 + p_prev) / q_curr;
            let p_next = b * q_curr - p_prev;
            let q_next = q_prev + b * (p_prev.abs_diff(p_next));
            // Wait: standard identity is q_next = q_prev + b*(p_prev - p_next) signed;
            // compute exact (kn - p_next^2) / q_curr directly!
            let q_exact = (kn - p_next * p_next) / q_curr;
            let _ = q_next;
            q_prev = q_curr;
            q_curr = q_exact;
            p_prev = p_next;
            if (step & 1) == 0 {
                let r = isqrt_u128(q_prev);
                if r * r == q_prev && r > 1 {
                    // Reverse cycle starting from (p_inv, r).
                    let b0 = (p0 - p_prev % r) / r;
                    let mut rp_prev = b0 * r + (p_prev % r);
                    let mut rq_prev = r;
                    let mut rq_curr = (kn - rp_prev * rp_prev) / r;
                    if rq_curr == 0 {
                        continue;
                    }
                    for _ in 0..=bound {
                        let rb = (p0 + rp_prev) / rq_curr;
                        let rp_next = rb * rq_curr - rp_prev;
                        if rp_next == rp_prev {
                            let g = gcd_u128(n, rq_curr);
                            if g > 1 && g < n {
                                return g;
                            }
                            break;
                        }
                        let rq_next = (kn - rp_next * rp_next) / rq_curr;
                        rq_prev = rq_curr;
                        rq_curr = rq_next;
                        rp_prev = rp_next;
                    }
                    let _ = rq_prev;
                }
            }
        }
    }
    // Fallback deterministic trial division from 10_001 upward (rare, only if all 16 SQUFOF multipliers missed).
    let mut d = 10_001u128;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return d;
        }
        d += 2;
    }
    n
}

/// Complete prime factorization `(prime, exponent)` of an integer `n` (`<= 2^{96}`) in ascending order.
pub fn factor_u256(mut n: U256) -> Vec<(U256, u32)> {
    assert!(!n.is_zero());
    let mut raw_primes = Vec::new();
    let mut d = 2u64;
    while d <= 10_000 && n > U256::ONE {
        let du = U256::from_u64(d);
        if du.mul_u64(d) > n {
            break;
        }
        loop {
            let (q, rem) = n.div_rem(&du);
            if rem.is_zero() {
                raw_primes.push(du);
                n = q;
            } else {
                break;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }

    let mut stack = Vec::new();
    if n > U256::ONE {
        stack.push(n);
    }
    while let Some(cur) = stack.pop() {
        if cur <= U256::ONE {
            continue;
        }
        if is_prime_u256(cur) {
            raw_primes.push(cur);
        } else if let Some(val) = cur.as_u128_checked() {
            let f = squfof_factor_u128(val);
            if f == val {
                raw_primes.push(cur);
            } else {
                stack.push(U256::from_u128(f));
                stack.push(U256::from_u128(val / f));
            }
        } else {
            raw_primes.push(cur);
        }
    }
    raw_primes.sort_unstable();
    let mut out: Vec<(U256, u32)> = Vec::new();
    for p in raw_primes {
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

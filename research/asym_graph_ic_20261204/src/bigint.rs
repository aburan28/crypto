//! Minimal unsigned big integer (little-endian u64 limbs), no external crates.
//!
//! Just enough for the secp256k1 sampling-ledger certificate: add, sub, mul,
//! schoolbook long division, integer 5th root, shifts and comparison. Correctness
//! is pinned by unit tests against `u128` on values that fit.

use std::cmp::Ordering;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigUint {
    /// Little-endian limbs, normalized: no trailing zero limbs. Zero is `[]`.
    limbs: Vec<u64>,
}

impl BigUint {
    pub fn zero() -> Self {
        BigUint { limbs: Vec::new() }
    }

    pub fn one() -> Self {
        BigUint { limbs: vec![1] }
    }

    pub fn from_u64(x: u64) -> Self {
        let mut b = BigUint { limbs: vec![x] };
        b.normalize();
        b
    }

    pub fn from_u128(x: u128) -> Self {
        let lo = x as u64;
        let hi = (x >> 64) as u64;
        let mut b = BigUint {
            limbs: vec![lo, hi],
        };
        b.normalize();
        b
    }

    /// Parse a hexadecimal string (optionally `0x`-prefixed).
    pub fn from_hex(s: &str) -> Self {
        let s = s.strip_prefix("0x").unwrap_or(s);
        let mut acc = BigUint::zero();
        let sixteen = BigUint::from_u64(16);
        for c in s.chars() {
            if c == '_' {
                continue;
            }
            let d = c.to_digit(16).expect("invalid hex digit") as u64;
            acc = acc.mul(&sixteen).add(&BigUint::from_u64(d));
        }
        acc
    }

    fn normalize(&mut self) {
        while let Some(&last) = self.limbs.last() {
            if last == 0 {
                self.limbs.pop();
            } else {
                break;
            }
        }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    /// Number of significant bits (0 for zero).
    pub fn bit_len(&self) -> usize {
        match self.limbs.last() {
            None => 0,
            Some(&top) => (self.limbs.len() - 1) * 64 + (64 - top.leading_zeros() as usize),
        }
    }

    pub fn bit(&self, i: usize) -> bool {
        let limb = i / 64;
        if limb >= self.limbs.len() {
            return false;
        }
        (self.limbs[limb] >> (i % 64)) & 1 == 1
    }

    pub fn set_bit(&mut self, i: usize) {
        let limb = i / 64;
        if limb >= self.limbs.len() {
            self.limbs.resize(limb + 1, 0);
        }
        self.limbs[limb] |= 1u64 << (i % 64);
    }

    /// Multiply by two in place.
    fn shl1_inplace(&mut self) {
        let mut carry = 0u64;
        for limb in self.limbs.iter_mut() {
            let new_carry = *limb >> 63;
            *limb = (*limb << 1) | carry;
            carry = new_carry;
        }
        if carry != 0 {
            self.limbs.push(carry);
        }
    }

    pub fn shr_bits(&self, k: usize) -> BigUint {
        let limb_shift = k / 64;
        let bit_shift = k % 64;
        if limb_shift >= self.limbs.len() {
            return BigUint::zero();
        }
        let mut out = vec![0u64; self.limbs.len() - limb_shift];
        for (i, slot) in out.iter_mut().enumerate() {
            let src = i + limb_shift;
            let mut v = self.limbs[src] >> bit_shift;
            if bit_shift != 0 && src + 1 < self.limbs.len() {
                v |= self.limbs[src + 1] << (64 - bit_shift);
            }
            *slot = v;
        }
        let mut b = BigUint { limbs: out };
        b.normalize();
        b
    }

    pub fn shl_bits(&self, k: usize) -> BigUint {
        if self.is_zero() {
            return BigUint::zero();
        }
        let limb_shift = k / 64;
        let bit_shift = k % 64;
        let mut out = vec![0u64; self.limbs.len() + limb_shift + 1];
        for (i, &limb) in self.limbs.iter().enumerate() {
            let dst = i + limb_shift;
            out[dst] |= limb << bit_shift;
            if bit_shift != 0 {
                out[dst + 1] |= limb >> (64 - bit_shift);
            }
        }
        let mut b = BigUint { limbs: out };
        b.normalize();
        b
    }

    pub fn add(&self, other: &BigUint) -> BigUint {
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
        let mut r = BigUint { limbs: out };
        r.normalize();
        r
    }

    /// `self - other`; requires `self >= other`.
    pub fn sub(&self, other: &BigUint) -> BigUint {
        debug_assert!(self.cmp(other) != Ordering::Less, "sub underflow");
        let mut out = Vec::with_capacity(self.limbs.len());
        let mut borrow = 0i128;
        for i in 0..self.limbs.len() {
            let a = self.limbs[i] as i128;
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
        let mut r = BigUint { limbs: out };
        r.normalize();
        r
    }

    pub fn mul(&self, other: &BigUint) -> BigUint {
        if self.is_zero() || other.is_zero() {
            return BigUint::zero();
        }
        let mut out = vec![0u64; self.limbs.len() + other.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let mut carry = 0u128;
            for (j, &b) in other.limbs.iter().enumerate() {
                let cur = out[i + j] as u128 + (a as u128) * (b as u128) + carry;
                out[i + j] = cur as u64;
                carry = cur >> 64;
            }
            out[i + other.limbs.len()] += carry as u64;
        }
        let mut r = BigUint { limbs: out };
        r.normalize();
        r
    }

    /// Returns `(quotient, remainder)` with `self = quotient*d + remainder`, bit-by-bit.
    pub fn divmod(&self, d: &BigUint) -> (BigUint, BigUint) {
        assert!(!d.is_zero(), "division by zero");
        let mut q = BigUint::zero();
        let mut r = BigUint::zero();
        for i in (0..self.bit_len()).rev() {
            r.shl1_inplace();
            if self.bit(i) {
                r.set_bit(0);
            }
            if r.cmp(d) != Ordering::Less {
                r = r.sub(d);
                q.set_bit(i);
            }
        }
        q.normalize();
        r.normalize();
        (q, r)
    }

    /// `ceil(self / d)`.
    pub fn div_ceil(&self, d: &BigUint) -> BigUint {
        let (q, r) = self.divmod(d);
        if r.is_zero() {
            q
        } else {
            q.add(&BigUint::one())
        }
    }

    pub fn pow(&self, e: u32) -> BigUint {
        let mut acc = BigUint::one();
        for _ in 0..e {
            acc = acc.mul(self);
        }
        acc
    }

    /// Value as `u64` if it fits, else `None`.
    pub fn to_u64(&self) -> Option<u64> {
        match self.limbs.len() {
            0 => Some(0),
            1 => Some(self.limbs[0]),
            _ => None,
        }
    }

    /// Base-10 string.
    pub fn to_decimal(&self) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let mut x = self.clone();
        let ten = BigUint::from_u64(10);
        let mut digits = Vec::new();
        while !x.is_zero() {
            let (q, r) = x.divmod(&ten);
            let d = r.to_u64().unwrap_or(0) as u8;
            digits.push((b'0' + d) as char);
            x = q;
        }
        digits.iter().rev().collect()
    }

    /// Largest `m` with `m^k <= self` (integer k-th root), by binary search.
    pub fn iroot(&self, k: u32) -> BigUint {
        assert!(k >= 1);
        if self.is_zero() {
            return BigUint::zero();
        }
        let mut lo = BigUint::zero();
        let mut hi = BigUint::one().shl_bits(self.bit_len() / (k as usize) + 2);
        while lo.cmp(&hi) == Ordering::Less {
            // mid = ceil((lo+hi+1)/2) -> use (lo+hi+1)>>1
            let mid = lo.add(&hi).add(&BigUint::one()).shr_bits(1);
            if mid.pow(k).cmp(self) != Ordering::Greater {
                lo = mid;
            } else {
                hi = mid.sub(&BigUint::one());
            }
        }
        lo
    }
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip_u128() {
        for &x in &[0u128, 1, 255, 1 << 64, (1u128 << 100) + 12345, u128::MAX] {
            let b = BigUint::from_u128(x);
            // reconstruct low 128 bits
            let lo = *b.limbs().first().unwrap_or(&0) as u128;
            let hi = *b.limbs().get(1).unwrap_or(&0) as u128;
            assert_eq!(lo + (hi << 64), x, "x={x}");
        }
    }

    #[test]
    fn add_sub_mul_against_u128() {
        let cases = [
            (0u128, 0u128),
            (1, 2),
            (12345, 67890),
            (1u128 << 60, 1u128 << 61),
            ((1u128 << 63) + 7, (1u128 << 63) + 11),
        ];
        for &(a, b) in &cases {
            let ba = BigUint::from_u128(a);
            let bb = BigUint::from_u128(b);
            assert_eq!(ba.add(&bb), BigUint::from_u128(a + b));
            if a >= b {
                assert_eq!(ba.sub(&bb), BigUint::from_u128(a - b));
            }
        }
        // multiplication can exceed u128, check a few that fit
        assert_eq!(
            BigUint::from_u64(1_000_000_007).mul(&BigUint::from_u64(998_244_353)),
            BigUint::from_u128(1_000_000_007u128 * 998_244_353u128)
        );
    }

    #[test]
    fn divmod_against_u128() {
        let cases = [(100u128, 7u128), (1u128 << 100, 3), (999999, 1000), (5, 9)];
        for &(a, d) in &cases {
            let (q, r) = BigUint::from_u128(a).divmod(&BigUint::from_u128(d));
            assert_eq!(q, BigUint::from_u128(a / d), "q a={a} d={d}");
            assert_eq!(r, BigUint::from_u128(a % d), "r a={a} d={d}");
        }
    }

    #[test]
    fn hex_and_shifts() {
        assert_eq!(BigUint::from_hex("0xff"), BigUint::from_u64(255));
        assert_eq!(BigUint::from_hex("100"), BigUint::from_u64(256));
        let x = BigUint::from_u64(1);
        assert_eq!(x.shl_bits(200).bit_len(), 201);
        assert_eq!(x.shl_bits(200).shr_bits(200), x);
    }

    #[test]
    fn iroot_small() {
        assert_eq!(BigUint::from_u64(32).iroot(5), BigUint::from_u64(2));
        assert_eq!(BigUint::from_u64(31).iroot(5), BigUint::from_u64(1));
        assert_eq!(BigUint::from_u64(243).iroot(5), BigUint::from_u64(3));
        assert_eq!(BigUint::from_u64(1024).iroot(5), BigUint::from_u64(4));
        // (2^50)^5 = 2^250; iroot5(2^250) == 2^50
        let big = BigUint::one().shl_bits(250);
        assert_eq!(big.iroot(5), BigUint::one().shl_bits(50));
    }

    impl BigUint {
        pub(crate) fn limbs(&self) -> &[u64] {
            &self.limbs
        }
    }
}

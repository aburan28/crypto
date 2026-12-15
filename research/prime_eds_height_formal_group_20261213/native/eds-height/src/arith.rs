//! Exact arithmetic in Z/p^K Z (p^K < 2^95) with 256-bit intermediate products. No floating point.

use std::cell::Cell;

thread_local! {
    static MULS: Cell<u64> = const { Cell::new(0) };
    static INVS: Cell<u64> = const { Cell::new(0) };
}

/// Reset and read the thread-local operation counters (mul, inv). `inv` also counts its inner muls in `mul`.
pub fn counters() -> (u64, u64) {
    (MULS.with(|c| c.get()), INVS.with(|c| c.get()))
}
pub fn reset_counters() {
    MULS.with(|c| c.set(0));
    INVS.with(|c| c.set(0));
}

/// Little-endian 256-bit product of two u128 values.
fn mul_wide(a: u128, b: u128) -> [u64; 4] {
    let (a0, a1) = (a as u64 as u128, a >> 64);
    let (b0, b1) = (b as u64 as u128, b >> 64);
    let p00 = a0 * b0;
    let p01 = a0 * b1;
    let p10 = a1 * b0;
    let p11 = a1 * b1;
    let mid1 = (p00 >> 64) + (p01 as u64 as u128) + (p10 as u64 as u128);
    let mid2 = (mid1 >> 64) + (p01 >> 64) + (p10 >> 64) + (p11 as u64 as u128);
    [p00 as u64, mid1 as u64, mid2 as u64, ((mid2 >> 64) + (p11 >> 64)) as u64]
}

/// 256-bit value mod m, m < 2^95, by 32-bit chunks (rem < 2^95, shifted by 32 stays below 2^127).
fn rem_wide(v: [u64; 4], m: u128) -> u128 {
    let mut rem = 0u128;
    for limb in v.iter().rev() {
        for half in [limb >> 32, limb & 0xffff_ffff] {
            rem = ((rem << 32) | u128::from(half)) % m;
        }
    }
    rem
}

#[derive(Clone, Copy, Debug)]
pub struct ModPK {
    pub p: u64,
    pub k: u32,
    pub pk: u128,
}

impl ModPK {
    pub fn new(p: u64, k: u32) -> Self {
        let mut pk = 1u128;
        for _ in 0..k {
            pk = pk.checked_mul(u128::from(p)).expect("p^k fits u128");
        }
        assert!(pk < (1u128 << 95), "p^k must be below 2^95");
        ModPK { p, k, pk }
    }
    #[inline]
    pub fn add(self, a: u128, b: u128) -> u128 {
        let s = a + b;
        if s >= self.pk { s - self.pk } else { s }
    }
    #[inline]
    pub fn sub(self, a: u128, b: u128) -> u128 {
        if a >= b { a - b } else { a + self.pk - b }
    }
    #[inline]
    pub fn neg(self, a: u128) -> u128 {
        if a == 0 { 0 } else { self.pk - a }
    }
    #[inline]
    pub fn mul(self, a: u128, b: u128) -> u128 {
        MULS.with(|c| c.set(c.get() + 1));
        rem_wide(mul_wide(a, b), self.pk)
    }
    pub fn pow(self, mut b: u128, mut e: u128) -> u128 {
        let mut r = 1u128;
        b %= self.pk;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, b);
            }
            b = self.mul(b, b);
            e >>= 1;
        }
        r
    }
    /// Inverse of a unit: inverse mod p (Fermat), then Newton lifting x <- x (2 - a x).
    pub fn inv(self, a: u128) -> Option<u128> {
        INVS.with(|c| c.set(c.get() + 1));
        let a = a % self.pk;
        if a.is_multiple_of(u128::from(self.p)) {
            return None;
        }
        let pp = u128::from(self.p);
        let (mut inv_p, mut base, mut e) = (1u128, a % pp, self.p - 2);
        while e > 0 {
            if e & 1 == 1 {
                inv_p = inv_p * base % pp;
            }
            base = base * base % pp;
            e >>= 1;
        }
        let mut x = inv_p;
        let mut step = 1u32;
        while step < self.k {
            let ax = self.mul(a, x);
            x = self.mul(x, self.sub(2, ax));
            step *= 2;
        }
        debug_assert_eq!(self.mul(a, x), 1);
        Some(x)
    }
    /// Hensel (Newton) lift of a square root of `a` mod p^k from `y0` mod p, y0 != 0.
    pub fn sqrt_hensel(self, a: u128, y0: u64) -> u128 {
        let mut y = u128::from(y0);
        let mut step = 1u32;
        while step < self.k {
            let diff = self.sub(self.mul(y, y), a % self.pk);
            let inv2y = self.inv(self.add(y, y)).expect("2y unit");
            y = self.sub(y, self.mul(diff, inv2y));
            step *= 2;
        }
        assert_eq!(self.mul(y, y), a % self.pk, "Hensel sqrt failed");
        y
    }
    /// p-adic logarithm of a unit: log(u^{p-1}) / (p-1) mod p^k, series truncated at j = k
    /// (exact for p > k+3: terms t^j/j with t in pZ and j > k vanish mod p^k).
    pub fn padic_log(self, u: u128) -> u128 {
        assert!(!u.is_multiple_of(u128::from(self.p)), "log_p needs a unit");
        assert!(u64::from(self.k) + 3 < self.p, "series truncation needs p > k+3");
        let t = self.sub(self.pow(u, u128::from(self.p - 1)), 1);
        debug_assert_eq!(t % u128::from(self.p), 0);
        let (mut sum, mut tp) = (0u128, t);
        for j in 1..=u128::from(self.k) {
            let term = self.mul(tp, self.inv(j).expect("j unit"));
            sum = if j % 2 == 1 { self.add(sum, term) } else { self.sub(sum, term) };
            tp = self.mul(tp, t);
        }
        self.mul(sum, self.inv(u128::from(self.p - 1)).expect("p-1 unit"))
    }
    /// p-adic valuation of a residue, capped at k.
    pub fn valuation(self, a: u128) -> u32 {
        if a.is_multiple_of(self.pk) {
            return self.k;
        }
        let (mut v, mut x) = (0u32, a);
        while x % u128::from(self.p) == 0 {
            x /= u128::from(self.p);
            v += 1;
        }
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn mulmod_matches_naive_for_large_modulus() {
        let m = ModPK::new(3001, 7);
        let (a, b) = (m.pk - 12345, m.pk / 3 + 99);
        // Check via double-and-add in u128 (no overflow below 2^96 * 2).
        let mut acc = 0u128;
        for bit in (0..96).rev() {
            acc = m.add(acc, acc);
            if (b >> bit) & 1 == 1 {
                acc = m.add(acc, a);
            }
        }
        assert_eq!(m.mul(a, b), acc);
    }
    #[test]
    fn inverse_and_hensel_sqrt() {
        let m = ModPK::new(1009, 7);
        let a = 123_456_789u128;
        assert_eq!(m.mul(a, m.inv(a).unwrap()), 1);
        // 4 is a square; y0 = 2 lifts to 2.
        assert_eq!(m.sqrt_hensel(4, 2), 2);
    }
    #[test]
    fn padic_log_is_additive() {
        let m = ModPK::new(101, 7);
        let (u, v) = (17u128, 4243u128);
        assert_eq!(m.padic_log(m.mul(u, v)), m.add(m.padic_log(u), m.padic_log(v)));
    }
}

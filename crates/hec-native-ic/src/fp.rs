//! Prime field `F_p`, `2 < p < 2^62`, residues in `[0, p)` as `u64`.

// `Fp::inv` calls on this thread (feature `count-inv` only).
#[cfg(feature = "count-inv")]
thread_local! {
    pub static INV_CALLS: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

/// `Fp::inv` calls on this thread so far; 0 without feature `count-inv`.
pub fn inv_calls() -> u64 {
    #[cfg(feature = "count-inv")]
    return INV_CALLS.with(|c| c.get());
    #[cfg(not(feature = "count-inv"))]
    0
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp {
    pub p: u64,
    /// `−p^{-1} mod 2^64` (Montgomery).
    pinv: u64,
    /// `2^128 mod p`.
    r2: u64,
}

impl Fp {
    pub fn new(p: u64) -> Self {
        assert!(
            p > 2 && p < (1u64 << 62) && p % 2 == 1,
            "Fp: need odd 2 < p < 2^62"
        );
        // Newton iteration for p^{-1} mod 2^64 (each step doubles the bits).
        let mut inv = p;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(inv)));
        }
        debug_assert_eq!(p.wrapping_mul(inv), 1);
        let r = ((1u128 << 64) % p as u128) as u128;
        let r2 = ((r * r) % p as u128) as u64;
        Fp {
            p,
            pinv: inv.wrapping_neg(),
            r2,
        }
    }

    /// Montgomery reduction: `t·2^{-64} mod p` for `t < p·2^64`.
    #[inline(always)]
    fn redc(&self, t: u128) -> u64 {
        let m = (t as u64).wrapping_mul(self.pinv);
        let s = (t + m as u128 * self.p as u128) >> 64;
        let s = s as u64;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    /// `t mod p` for `t < p·2^64` (in particular any `t < 4p²`), in
    /// standard representation: two reductions, no 128-bit division.
    #[inline(always)]
    pub fn reduce128(&self, t: u128) -> u64 {
        self.redc(self.redc(t) as u128 * self.r2 as u128)
    }

    #[inline(always)]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline(always)]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline(always)]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline(always)]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        self.reduce128(a as u128 * b as u128)
    }
    /// `b·R mod p`, for [`Fp::mul_pre`]: a factor used many times costs one
    /// REDC per product instead of two.
    #[inline]
    pub fn pre(&self, b: u64) -> u64 {
        self.redc(b as u128 * self.r2 as u128)
    }
    /// `a·b mod p` given `bm = pre(b)`; `a, b < p`.
    #[inline]
    pub fn mul_pre(&self, a: u64, bm: u64) -> u64 {
        self.redc(a as u128 * bm as u128)
    }

    /// Reduce a signed integer.
    #[inline]
    pub fn from_i64(&self, a: i64) -> u64 {
        a.rem_euclid(self.p as i64) as u64
    }

    pub fn pow(&self, mut b: u64, mut e: u64) -> u64 {
        let mut r = 1u64;
        b %= self.p;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, b);
            }
            b = self.mul(b, b);
            e >>= 1;
        }
        r
    }

    /// Inverse by the extended Euclidean algorithm on `u64` remainders with
    /// `i64` cofactors (S3; it was i128).  The cofactors stay within `±p`
    /// and `|q·t₁| ≤ |t₀| + |t₂| ≤ 2p < 2^63`, so nothing overflows for
    /// `p < 2^62`.  Panics on zero.
    pub fn inv(&self, a: u64) -> u64 {
        #[cfg(feature = "count-inv")]
        INV_CALLS.with(|c| c.set(c.get() + 1));
        let a = a % self.p;
        assert!(a != 0, "Fp::inv(0)");
        let (mut r0, mut r1) = (self.p, a);
        let (mut t0, mut t1) = (0i64, 1i64);
        while r1 != 0 {
            let q = r0 / r1;
            (r0, r1) = (r1, r0 - q * r1);
            (t0, t1) = (t1, t0 - q as i64 * t1);
        }
        debug_assert_eq!(r0, 1);
        if t0 < 0 {
            (t0 + self.p as i64) as u64
        } else {
            t0 as u64
        }
    }

    /// Legendre symbol: 0, 1 or −1.
    pub fn legendre(&self, a: u64) -> i32 {
        let a = a % self.p;
        if a == 0 {
            return 0;
        }
        if self.pow(a, (self.p - 1) / 2) == 1 {
            1
        } else {
            -1
        }
    }

    /// A square root (Tonelli–Shanks), or `None` for a non-residue.
    pub fn sqrt(&self, a: u64) -> Option<u64> {
        let p = self.p;
        let a = a % p;
        if a == 0 {
            return Some(0);
        }
        if self.legendre(a) != 1 {
            return None;
        }
        if p % 4 == 3 {
            return Some(self.pow(a, (p + 1) / 4));
        }
        let mut q = p - 1;
        let mut s = 0u32;
        while q % 2 == 0 {
            q /= 2;
            s += 1;
        }
        let mut z = 2u64;
        while self.legendre(z) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, (q + 1) / 2);
        while t != 1 {
            let mut i = 0u32;
            let mut tt = t;
            while tt != 1 {
                tt = self.mul(tt, tt);
                i += 1;
            }
            let b = self.pow(c, 1u64 << (m - i - 1));
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }

    /// Reduce a value modulo p (compatibility method).
    #[inline]
    pub fn canon(&self, a: u64) -> u64 {
        a % self.p
    }

    /// Get the prime p (compatibility method).
    #[inline]
    pub fn p(&self) -> u64 {
        self.p
    }

    /// Check if this is a prime field (always true for Fp).
    #[inline]
    pub fn is_prime_field(&self) -> bool {
        true
    }

    /// Generate a random field element.
    pub fn random<R: rand::RngCore>(&self, rng: &mut R) -> u64 {
        (rng.next_u64() % (self.p - 1)) + 1
    }

    /// Get field element (compatibility with cryptanalysis API).
    #[inline]
    pub fn element(&self, a: u64) -> u64 {
        a % self.p
    }

    /// Get field order as u64 (compatibility with cryptanalysis API).
    #[inline]
    pub fn q_u64(&self) -> u64 {
        self.p
    }

    /// Get field order as BigUint (compatibility with cryptanalysis API).
    #[inline]
    pub fn q_big(&self) -> num_bigint::BigUint {
        num_bigint::BigUint::from(self.p)
    }

    /// Frobenius endomorphism (x -> x^p, which is identity in F_p).
    #[inline]
    pub fn frobenius(&self, a: u64) -> u64 {
        a % self.p  // Identity in prime field
    }

    /// Reduce a polynomial (compatibility with cryptanalysis Fq API).
    /// In prime field, this is identity.
    #[inline]
    pub fn reduce(&self, p: &crate::poly::Poly) -> crate::poly::Poly {
        *p  // Identity reduction in F_p
    }

    /// Get field name (compatibility with cryptanalysis API).
    #[inline]
    pub fn name(&self) -> String {
        format!("F_{}", self.p)
    }

    /// Reduce a BigUint modulo p (compatibility with cryptanalysis API).
    pub fn reduce_big(&self, a: &num_bigint::BigUint) -> u64 {
        use num_bigint::BigUint;
        use num_traits::Zero;
        
        if a.is_zero() {
            return 0;
        }
        
        // Convert to u64 by taking modulo p
        let p_u64 = self.p;
        let mut result: u64 = 0;
        let mut base: u64 = 1;
        let p_squared = (p_u64 as u128) * (p_u64 as u128);
        
        // Process the number in chunks
        let bytes = a.to_bytes_le();
        for &byte in bytes.iter() {
            result = ((result as u128 + (byte as u128 * base as u128)) % p_squared as u128) as u64;
            base = ((base as u128 * 256) % p_squared as u128) as u64;
        }
        
        result % p_u64
    }

    /// Create a new field element (compatibility with cryptanalysis Fq API).
    /// For prime fields, the modulus parameter is ignored.
    #[inline]
    pub fn new_with_modulus(p: u64, _modulus: Option<crate::poly::Poly>) -> Self {
        Self::new(p)
    }

    /// Create from an existing field and modulus (compatibility with cryptanalysis Fq API).
    /// For prime fields, returns a clone of the input field.
    #[inline]
    pub fn from_field_with_modulus(field: &Self, _modulus: Option<crate::poly::Poly>) -> Self {
        field.clone()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inverse_and_sqrt() {
        for &p in &[13u64, 17, 101, 65537, 1_000_003, (1u64 << 61) - 1] {
            let f = Fp::new(p);
            for a in 1..200u64.min(p) {
                assert_eq!(f.mul(a, f.inv(a)), 1);
                match f.sqrt(a) {
                    Some(r) => assert_eq!(f.mul(r, r), a),
                    None => assert_eq!(f.legendre(a), -1),
                }
            }
        }
    }

    /// The pre-S3 inverse (i128 extended Euclid), kept as G7's reference.
    fn inv_ref(f: &Fp, a: u64) -> u64 {
        let (mut r0, mut r1) = (f.p as i128, (a % f.p) as i128);
        let (mut t0, mut t1) = (0i128, 1i128);
        while r1 != 0 {
            let q = r0 / r1;
            (r0, r1) = (r1, r0 - q * r1);
            (t0, t1) = (t1, t0 - q * t1);
        }
        t0.rem_euclid(f.p as i128) as u64
    }

    /// G7 (PLAN.md §9): the u64 inverse equals the i128 one on every row
    /// prime and on primes near 2^31, 2^32, 2^61 and 2^62.
    #[test]
    fn inv_matches_reference() {
        let primes = [
            31u64,
            61,
            101,
            211,
            251,
            401,
            503,
            1009,
            2003,
            4001,
            65537,
            (1u64 << 31) - 1,
            (1u64 << 32) - 5,
            (1u64 << 61) - 1,
            (1u64 << 62) - 57,
        ];
        let mut rng = crate::rng::Rng::new(20261115);
        for &p in &primes {
            let f = Fp::new(p);
            let edge = [1, 2, 3, p - 1, p - 2, p / 2, p / 2 + 1];
            let rand = (0..20_000).map(|_| 1 + rng.below(p - 1));
            for a in edge.into_iter().chain(rand) {
                let x = f.inv(a);
                assert_eq!(x, inv_ref(&f, a), "p={p} a={a}");
                assert_eq!(f.mul(a, x), 1, "p={p} a={a}");
            }
            // Arguments ≥ p reduce first, as before.
            assert_eq!(f.inv(p + 2), inv_ref(&f, p + 2));
        }
    }
}

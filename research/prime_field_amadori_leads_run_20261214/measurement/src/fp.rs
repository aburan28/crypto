//! Independent modular arithmetic for the replay checker.
//!
//! Written from scratch for this crate: no code is shared with
//! `../native` or with the root `crypto` crate, so a replay pass is an
//! independent re-implementation of the field the protocols charge.
//!
//! Every fixture in the run has `p < 2^32` (largest: `P32a`, 4_294_967_291),
//! so a product of two residues fits in `u128` with room to spare; all
//! arithmetic is done in `u128` and reduced by the modulus.

/// A field element mod `p`, represented as a `u128` residue.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Fp {
    v: u128,
    p: u128,
}

impl Fp {
    pub fn new(p: u64) -> Self {
        assert!(p > 1 && p < (1u64 << 63), "modulus out of supported range");
        Fp { v: 0, p: p as u128 }
    }

    pub fn p(&self) -> u64 {
        self.p as u64
    }

    #[inline]
    pub fn of(&self, x: u64) -> Self {
        Fp { v: (x as u128) % self.p, p: self.p }
    }

    #[inline]
    pub fn to_u64(&self) -> u64 {
        self.v as u64
    }

    #[inline]
    pub fn add(&self, o: &Self) -> Self {
        debug_assert_eq!(self.p, o.p);
        Fp { v: (self.v + o.v) % self.p, p: self.p }
    }

    #[inline]
    pub fn sub(&self, o: &Self) -> Self {
        debug_assert_eq!(self.p, o.p);
        Fp { v: (self.v + self.p - o.v) % self.p, p: self.p }
    }

    #[inline]
    pub fn neg(&self) -> Self {
        Fp { v: (self.p - self.v) % self.p, p: self.p }
    }

    #[inline]
    pub fn mul(&self, o: &Self) -> Self {
        debug_assert_eq!(self.p, o.p);
        Fp { v: (self.v * o.v) % self.p, p: self.p }
    }

    #[inline]
    pub fn sq(&self) -> Self {
        self.mul(self)
    }

    /// Modular inverse via Fermat: x^-1 = x^(p-2) (`p` prime in every
    /// fixture the run uses; primality is re-checked independently before
    /// any division).
    pub fn inv(&self) -> Self {
        assert!(self.v != 0, "inverse of zero");
        self.pow((self.p - 2) as u64)
    }

    pub fn pow(&self, e: u64) -> Self {
        let mut r = Fp { v: 1 % self.p, p: self.p };
        let mut b = *self;
        let mut e = e;
        while e > 0 {
            if e & 1 == 1 {
                r = r.mul(&b);
            }
            b = b.sq();
            e >>= 1;
        }
        r
    }

    /// Legendre symbol exponentiation result: true iff `self` is a nonzero QR.
    pub fn is_qr(&self) -> bool {
        if self.is_zero() {
            return false;
        }
        let one = Fp { v: 1 % self.p, p: self.p };
        self.pow(((self.p - 1) / 2) as u64) == one
    }

    pub fn is_zero(&self) -> bool {
        self.v == 0
    }

    pub fn val(&self) -> u128 {
        self.v
    }
}

/// Independent primality test by trial division (all fixture moduli are
/// < 2^32, so the trial-division bound is < 2^16).
pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n < 4 {
        return true;
    }
    if n % 2 == 0 {
        return false;
    }
    let mut d = 3u64;
    while d.saturating_mul(d) <= n {
        if n % d == 0 {
            return false;
        }
        d += 2;
    }
    true
}
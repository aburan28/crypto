//! Prime field F_p for Mersenne p = 2^K - 1 (K <= 61).

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp {
    pub k: u32,
    pub p: u64,
}

impl Fp {
    pub fn new(k: u32) -> Fp {
        assert!((2..=61).contains(&k), "K must be in 2..=61");
        Fp { k, p: (1u64 << k) - 1 }
    }

    /// Multiplication: u128 product, then Mersenne fold twice and a conditional subtract.
    #[inline(always)]
    pub fn mul(self, a: u64, b: u64) -> u64 {
        let v = (a as u128) * (b as u128);
        let lo = (v as u64) & self.p;
        let hi = (v >> self.k) as u64;
        let t = lo + hi;
        let t = (t & self.p) + (t >> self.k);
        if t >= self.p {
            t - self.p
        } else {
            t
        }
    }

    #[inline(always)]
    pub fn sqr(self, a: u64) -> u64 {
        self.mul(a, a)
    }

    #[inline(always)]
    pub fn add(self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline(always)]
    pub fn sub(self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline(always)]
    pub fn neg(self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    pub fn pow(self, a: u64, mut e: u64) -> u64 {
        let mut base = a;
        let mut acc = 1u64;
        while e > 0 {
            if e & 1 == 1 {
                acc = self.mul(acc, base);
            }
            base = self.sqr(base);
            e >>= 1;
        }
        acc
    }

    /// Fermat inversion a^(p-2). a must be nonzero.
    pub fn inv(self, a: u64) -> u64 {
        debug_assert!(a != 0);
        self.pow(a, self.p - 2)
    }

    /// Square root by a^((p+1)/4) (p = 3 mod 4), verified. None for non-residues.
    pub fn sqrt(self, a: u64) -> Option<u64> {
        if a == 0 {
            return Some(0);
        }
        let s = self.pow(a, (self.p + 1) / 4);
        if self.sqr(s) == a {
            Some(s)
        } else {
            None
        }
    }

    pub fn half(self) -> u64 {
        (self.p - 1) / 2
    }

    /// Returns the representative with y <= (p-1)/2.
    pub fn canon_y(self, y: u64) -> u64 {
        if y > self.half() {
            self.p - y
        } else {
            y
        }
    }

    /// y-parity bit of the protocol: 0 if y <= (p-1)/2, else 1.
    pub fn parity(self, y: u64) -> u8 {
        u8::from(y > self.half())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Xs64;

    #[test]
    fn inverse_and_sqrt() {
        for &k in &[17u32, 19, 31, 61] {
            let f = Fp::new(k);
            let mut r = Xs64::new(99).unwrap();
            for _ in 0..2000 {
                let a = r.next() % f.p;
                if a == 0 {
                    continue;
                }
                assert_eq!(f.mul(a, f.inv(a)), 1);
                let s = f.sqr(a);
                let q = f.sqrt(s).expect("square has a root");
                assert!(q == a || q == f.neg(a));
                // p = 3 mod 4: -1 is a non-residue, so exactly one of s, -s is a square
                assert!(f.sqrt(f.neg(s)).is_none());
            }
            assert_eq!(f.mul(f.p - 1, f.p - 1), 1);
        }
    }
}

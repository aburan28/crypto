//! xorshift64* stream as fixed by the task card.

pub const GOLD: u64 = 0x9E37_79B9_7F4A_7C15;

#[derive(Clone, Debug)]
pub struct Xs64 {
    s: u64,
}

impl Xs64 {
    pub fn new(seed: u64) -> Result<Xs64, String> {
        if seed == 0 {
            return Err("seed must be nonzero".into());
        }
        let s = seed ^ GOLD;
        if s == 0 {
            return Err("seed ^ 0x9E3779B97F4A7C15 must be nonzero".into());
        }
        Ok(Xs64 { s })
    }

    #[inline]
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> u64 {
        let mut x = self.s;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.s = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    /// Uniform in [0, n) by rejection on the top bits.
    pub fn below(&mut self, n: u64) -> u64 {
        assert!(n > 0);
        if n == 1 {
            return 0;
        }
        let bits = 64 - (n - 1).leading_zeros();
        loop {
            let v = self.next() >> (64 - bits);
            if v < n {
                return v;
            }
        }
    }

    /// Uniform in [1, m-1].
    pub fn range1(&mut self, m: u64) -> u64 {
        assert!(m >= 2);
        1 + self.below(m - 1)
    }
}

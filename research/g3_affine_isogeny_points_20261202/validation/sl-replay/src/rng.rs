//! SplitMix64, the frozen PRNG of DESIGN.md section 4.

pub struct SplitMix64(pub u64);

impl SplitMix64 {
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    /// `next_u64() % n` (frozen convention; the modulo bias is irrelevant for n <= 2^31).
    pub fn below(&mut self, n: u64) -> u64 {
        self.next_u64() % n
    }
}

/// One stream per row: state0 = seed ^ ((row + 1) * 0x9E3779B97F4A7C15), wrapping.
pub fn row_stream(seed: u64, row: usize) -> SplitMix64 {
    SplitMix64(seed ^ ((row as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)))
}

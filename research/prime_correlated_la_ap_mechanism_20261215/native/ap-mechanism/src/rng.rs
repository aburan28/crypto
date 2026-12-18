// Vendored unchanged from isogeny-labs/crypto#8170 `research/prime_correlated_la_ap_followup_20261214/native/apctl/src/rng.rs` (with credit).

//! splitmix64 PRNG and the frozen child-stream derivation (SEEDS.json, experiment-seeds/v1).
use crate::sha256::sha256;

#[derive(Clone)]
pub struct Rng(pub u64);

impl Rng {
    pub fn new(seed: u64) -> Rng {
        Rng(seed)
    }
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    /// Uniform in [0, n) by rejection (no modulo bias).
    pub fn below(&mut self, n: u64) -> u64 {
        assert!(n > 0);
        let zone = u64::MAX - (u64::MAX % n);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % n;
            }
        }
    }
    /// In-place Fisher-Yates shuffle.
    pub fn shuffle<T>(&mut self, v: &mut [T]) {
        for i in (1..v.len()).rev() {
            let j = self.below(i as u64 + 1) as usize;
            v.swap(i, j);
        }
    }
}

/// child_seed = first 8 bytes big-endian of SHA256(stream-name || root-string), per SEEDS.json.
pub fn child_seed(stream: &str, root: &str) -> u64 {
    let mut m = Vec::with_capacity(stream.len() + root.len());
    m.extend_from_slice(stream.as_bytes());
    m.extend_from_slice(root.as_bytes());
    let d = sha256(&m);
    u64::from_be_bytes([d[0], d[1], d[2], d[3], d[4], d[5], d[6], d[7]])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn child_seed_is_deterministic_and_separated() {
        let a = child_seed("targets|p=16381|m=2|rep=0", "0x20261214AFCE0001");
        let b = child_seed("targets|p=16381|m=2|rep=1", "0x20261214AFCE0001");
        let c = child_seed("targets|p=16381|m=2|rep=0", "0x20261214AFCE0001");
        assert_eq!(a, c);
        assert_ne!(a, b);
    }

    #[test]
    fn below_is_in_range_and_unbiased_enough() {
        let mut r = Rng::new(12345);
        let mut counts = [0usize; 7];
        for _ in 0..70_000 {
            let v = r.below(7) as usize;
            assert!(v < 7);
            counts[v] += 1;
        }
        for c in counts {
            assert!(c > 9_000 && c < 11_000, "bucket {} out of range", c);
        }
    }

    #[test]
    fn shuffle_is_a_permutation() {
        let mut r = Rng::new(99);
        let mut v: Vec<usize> = (0..1000).collect();
        r.shuffle(&mut v);
        let mut s = v.clone();
        s.sort_unstable();
        assert_eq!(s, (0..1000).collect::<Vec<_>>());
        assert_ne!(v, s);
    }
}

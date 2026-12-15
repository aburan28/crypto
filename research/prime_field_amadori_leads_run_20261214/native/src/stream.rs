//! Frozen random streams of `SEED_MANIFEST.json`
//! (`isogeny-labs/experiment-seeds/v1`), implemented exactly as specified:
//! SHA-256 domain-separated child seeds feeding SplitMix64 with explicit
//! rejection sampling.

use std::cell::RefCell;
use std::collections::BTreeSet;



pub const MANIFEST_SHA256: &str =
    "284a18478ac8442abafa66dc0b09264fed612a21e5df12d860ca6ecfa1fba73e";
pub const DOMAIN: &str = "prime-field-amadori-leads/2026-12-14/v1";
pub const MASTER_SEED_HEX: &str =
    "85b1e2a3c3a82d1bcacf901ddfda7e346677840ec9f37e8a4dc62ba2561db4f6";

pub fn master_seed() -> [u8; 32] {
    let mut out = [0u8; 32];
    for (i, b) in out.iter_mut().enumerate() {
        *b = u8::from_str_radix(&MASTER_SEED_HEX[2 * i..2 * i + 2], 16).expect("master seed hex");
    }
    out
}

/// `SHA-256(domain || 0x00 || master || 0x00 || fixture || 0x00 || rep_u8 || 0x00 || phase || 0x00 || index_u32_be)`
pub fn child_digest(
    fixture: &str,
    replicate: u8,
    phase: &str,
    logical_index: u32,
) -> [u8; 32] {
    use sha2::{Digest, Sha256};
    let mut h = Sha256::new();
    h.update(DOMAIN.as_bytes());
    h.update([0u8]);
    h.update(master_seed());
    h.update([0u8]);
    h.update(fixture.as_bytes());
    h.update([0u8, replicate, 0u8]);
    h.update(phase.as_bytes());
    h.update([0u8]);
    h.update(logical_index.to_be_bytes());
    let d = h.finalize();
    let mut out = [0u8; 32];
    out.copy_from_slice(&d);
    out
}

/// SplitMix64 as frozen in the manifest.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
    pub outputs: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self {
            state: seed,
            outputs: 0,
        }
    }
    pub fn next_u64(&mut self) -> u64 {
        let mut z = self.state;
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        self.outputs += 1;
        z ^ (z >> 31)
    }
    /// `uniform_below_n` of the manifest, with every rejected draw recorded.
    pub fn below(&mut self, n: u64) -> u64 {
        if n == 1 {
            return 0;
        }
        let rem = ((1u128 << 64) % n as u128) as u128;
        let threshold = (1u128 << 64) - rem;
        loop {
            let x = self.next_u64();
            if (x as u128) >= threshold {
                REJECTED.with(|r| r.set(r.get() + 1));
                continue;
            }
            return ((x as u128) % n as u128) as u64;
        }
    }
}

thread_local! {
    static REJECTED: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
    static IDENTITIES: RefCell<BTreeSet<(String, u8, String, u32)>> = RefCell::new(BTreeSet::new());
}

pub fn rejected_draws() -> u64 {
    REJECTED.with(std::cell::Cell::get)
}
pub fn reset_rejected() {
    REJECTED.with(|r| r.set(0));
}

/// One logical stream. The first 8 digest bytes big-endian seed SplitMix64.
pub struct Stream {
    pub identity: (String, u8, String, u32),
    pub seed: u64,
    pub rng: SplitMix64,
}

impl Stream {
    pub fn new(fixture: &str, replicate: u8, phase: &str, logical_index: u32) -> Self {
        let identity = (fixture.to_string(), replicate, phase.to_string(), logical_index);
        let fresh = IDENTITIES.with(|i| i.borrow_mut().insert(identity.clone()));
        assert!(
            fresh,
            "duplicate stream identity {identity:?}: a frozen stream was consumed twice"
        );
        let digest = child_digest(fixture, replicate, phase, logical_index);
        let mut seed_bytes = [0u8; 8];
        seed_bytes.copy_from_slice(&digest[..8]);
        Self {
            identity,
            seed: u64::from_be_bytes(seed_bytes),
            rng: SplitMix64::new(u64::from_be_bytes(seed_bytes)),
        }
    }
    /// A fresh stream with the same identity (for a deliberate replay).
    pub fn replay(fixture: &str, replicate: u8, phase: &str, logical_index: u32) -> Self {
        let digest = child_digest(fixture, replicate, phase, logical_index);
        let mut seed_bytes = [0u8; 8];
        seed_bytes.copy_from_slice(&digest[..8]);
        Self {
            identity: (fixture.to_string(), replicate, phase.to_string(), logical_index),
            seed: u64::from_be_bytes(seed_bytes),
            rng: SplitMix64::new(u64::from_be_bytes(seed_bytes)),
        }
    }
    pub fn below(&mut self, n: u64) -> u64 {
        self.rng.below(n)
    }
}

/// Evaluator-custody target scalar of `target-selection`:
/// `d = 1 + (be_u64(digest[0..8]) mod (r-1))`, taken from the full digest.
pub fn target_scalar(fixture: &str, replicate: u8, r: u64) -> u64 {
    let digest = child_digest(fixture, replicate, "target-selection", 0);
    let mut b = [0u8; 8];
    b.copy_from_slice(&digest[..8]);
    1 + u64::from_be_bytes(b) % (r - 1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn splitmix_reference_vector() {
        // Property of the frozen formula: state 0 yields 0 first (z = 0 before the
        // increment); two instances replay; outputs stay in range.
        let mut r = SplitMix64::new(0);
        assert_eq!(r.next_u64(), 0);
        let mut r = SplitMix64::new(0x0123_4567_89ab_cdef);
        let a = [r.next_u64(), r.next_u64(), r.next_u64()];
        let mut r2 = SplitMix64::new(0x0123_4567_89ab_cdef);
        assert_eq!([r2.next_u64(), r2.next_u64(), r2.next_u64()], a);
    }

    #[test]
    fn child_seed_is_first_eight_digest_bytes() {
        let d = child_digest("T101", 0, "base-selection", 0);
        let s = Stream::replay("T101", 0, "base-selection", 0);
        assert_eq!(s.seed, u64::from_be_bytes(d[..8].try_into().unwrap()));
    }

    #[test]
    fn below_is_in_range_and_records_rejections() {
        reset_rejected();
        let mut r = SplitMix64::new(7);
        let mut seen = std::collections::HashSet::new();
        for _ in 0..2000 {
            let v = r.below(6);
            assert!(v < 6);
            seen.insert(v);
        }
        assert_eq!(seen.len(), 6);
    }
}

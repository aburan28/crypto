use std::collections::BTreeSet;

use crate::sha256::sha256;

pub const DOMAIN: &str = "prime-field-amadori-leads/2026-12-14/v1";
pub const MASTER_PREIMAGE: &str = "isogeny-labs/crypto/prime-field-amadori-leads/2026-12-14/v1";
pub const MASTER_HEX: &str = "85b1e2a3c3a82d1bcacf901ddfda7e346677840ec9f37e8a4dc62ba2561db4f6";

pub fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{:02x}", b)).collect()
}

pub fn master_bytes() -> [u8; 32] {
    sha256(MASTER_PREIMAGE.as_bytes())
}

pub fn child_seed(master: &[u8; 32], fixture: &str, rep: u8, phase: &str, idx: u32) -> u64 {
    let mut buf: Vec<u8> = Vec::new();
    buf.extend_from_slice(DOMAIN.as_bytes());
    buf.push(0);
    buf.extend_from_slice(master);
    buf.push(0);
    buf.extend_from_slice(fixture.as_bytes());
    buf.push(0);
    buf.push(rep);
    buf.push(0);
    buf.extend_from_slice(phase.as_bytes());
    buf.push(0);
    buf.extend_from_slice(&idx.to_be_bytes());
    let d = sha256(&buf);
    u64::from_be_bytes(d[0..8].try_into().unwrap())
}

pub struct SplitMix {
    state: u64,
}

impl SplitMix {
    pub fn new(seed: u64) -> Self {
        SplitMix { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        let mut z = self.state;
        self.state = self.state.wrapping_add(0x9E3779B97F4A7C15);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }

    /// Rejection sampling exactly as in SEED_MANIFEST.json `uniform_below_n`.
    pub fn uniform_below(&mut self, n: u64, rejected: &mut u64) -> u64 {
        if n == 1 {
            return 0;
        }
        let n128 = n as u128;
        let rem = (1u128 << 64) % n128;
        let threshold = (1u128 << 64) - rem;
        loop {
            let x = self.next_u64();
            if (x as u128) >= threshold {
                *rejected += 1;
                continue;
            }
            return ((x as u128) % n128) as u64;
        }
    }
}

pub struct Streams {
    master: [u8; 32],
    seen: BTreeSet<String>,
    pub log: Vec<(String, u8, String, u32, u64)>,
}

impl Streams {
    pub fn new(master: [u8; 32]) -> Self {
        Streams { master, seen: BTreeSet::new(), log: Vec::new() }
    }

    pub fn open(&mut self, fixture: &str, rep: u8, phase: &str, idx: u32) -> Result<SplitMix, String> {
        let key = format!("{}|{}|{}|{}", fixture, rep, phase, idx);
        if !self.seen.insert(key.clone()) {
            return Err(format!("duplicate stream identity rejected: {}", key));
        }
        let seed = child_seed(&self.master, fixture, rep, phase, idx);
        self.log.push((fixture.to_string(), rep, phase.to_string(), idx, seed));
        Ok(SplitMix::new(seed))
    }
}

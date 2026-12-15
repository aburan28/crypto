use crate::sha256::sha256;

pub const DOMAIN: &str = "prime-field-amadori-leads/2026-12-14/v1";
pub const MASTER_DERIVATION: &str = "isogeny-labs/crypto/prime-field-amadori-leads/2026-12-14/v1";

pub fn master_seed() -> [u8; 32] {
    sha256(MASTER_DERIVATION.as_bytes())
}

pub struct Stream {
    state: u64,
    pub digest: [u8; 32],
    pub identity: String,
}

pub fn child(fixture: &str, rep: u8, phase: &str, idx: u32) -> Stream {
    let m = master_seed();
    let mut inp = Vec::new();
    inp.extend_from_slice(DOMAIN.as_bytes());
    inp.push(0);
    inp.extend_from_slice(&m);
    inp.push(0);
    inp.extend_from_slice(fixture.as_bytes());
    inp.push(0);
    inp.push(rep);
    inp.push(0);
    inp.extend_from_slice(phase.as_bytes());
    inp.push(0);
    inp.extend_from_slice(&idx.to_be_bytes());
    let digest = sha256(&inp);
    let state = u64::from_be_bytes(digest[0..8].try_into().unwrap());
    Stream {
        state,
        digest,
        identity: format!("{}|{}|{}|{}", fixture, rep, phase, idx),
    }
}

impl Stream {
    /// Manifest mixing: z is taken from the pre-increment state.
    pub fn next_u64(&mut self) -> u64 {
        let mut z = self.state;
        self.state = self.state.wrapping_add(0x9E3779B97F4A7C15);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }

    /// Uniform in [0,n) with the manifest rejection rule; returns (value, rejected draws).
    pub fn below(&mut self, n: u64) -> (u64, u64) {
        if n == 1 {
            return (0, 0);
        }
        let rem = (1u128 << 64) % n as u128;
        let threshold = (1u128 << 64) - rem;
        let mut rej = 0u64;
        loop {
            let x = self.next_u64();
            if (x as u128) >= threshold {
                rej += 1;
                continue;
            }
            return ((x as u128 % n as u128) as u64, rej);
        }
    }
}

/// Evaluator-custody target scalar d = 1 + (be_u64(digest[0..8]) mod (r-1)).
pub fn target_d(fixture: &str, rep: u8, r: u64) -> (u64, [u8; 32]) {
    let s = child(fixture, rep, "target-selection", 0);
    let be = u64::from_be_bytes(s.digest[0..8].try_into().unwrap());
    (1 + be % (r - 1), s.digest)
}

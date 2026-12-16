use serde::Serialize;
use sha2::{Digest, Sha256};

pub const MASTER_SEED: &str = "05f5cb1c267f5c7280e6d05a496b1ca0473e5b135e870a573fa0f737fb25600f";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StreamKey {
    pub lane: u8,
    pub split: u8,
    pub replicate: u16,
    pub case: u32,
    pub stream: u16,
}

#[derive(Debug, Clone, Serialize, PartialEq, Eq)]
pub struct DerivedSeed {
    pub lane: u8,
    pub split: u8,
    pub replicate: u16,
    pub case: u32,
    pub stream: u16,
    pub seed_u64: u64,
    pub digest_sha256: String,
}

pub fn derive(key: StreamKey) -> DerivedSeed {
    let mut hasher = Sha256::new();
    hasher.update(b"prime-field-new-leads-execution/stream/v1");
    hasher.update([0]);
    hasher.update(hex_master());
    hasher.update([key.lane, key.split]);
    hasher.update(key.replicate.to_be_bytes());
    hasher.update(key.case.to_be_bytes());
    hasher.update(key.stream.to_be_bytes());
    let digest: [u8; 32] = hasher.finalize().into();
    let seed_u64 = u64::from_be_bytes(digest[..8].try_into().expect("eight digest bytes"));
    DerivedSeed {
        lane: key.lane,
        split: key.split,
        replicate: key.replicate,
        case: key.case,
        stream: key.stream,
        seed_u64,
        digest_sha256: digest.iter().map(|b| format!("{b:02x}")).collect(),
    }
}

fn hex_master() -> [u8; 32] {
    let mut out = [0u8; 32];
    for (i, byte) in out.iter_mut().enumerate() {
        *byte = u8::from_str_radix(&MASTER_SEED[2 * i..2 * i + 2], 16)
            .expect("master seed is hexadecimal");
    }
    out
}

pub fn emit_panel(path: &std::path::Path) -> std::io::Result<()> {
    let mut rows = Vec::new();
    let panels = [(1u8, 3u8), (2, 3), (3, 3), (4, 3), (5, 64)];
    for (lane, development_cases) in panels {
        for (split, replicates, cases) in [
            (0u8, vec![1u16, 2, 3], development_cases),
            (
                1,
                vec![101, 102],
                if lane == 5 { 32 } else { development_cases },
            ),
            (2, vec![201], 1),
        ] {
            for replicate in replicates {
                for case in 0..u32::from(cases) {
                    for stream in 1u16..=6 {
                        rows.push(derive(StreamKey {
                            lane,
                            split,
                            replicate,
                            case,
                            stream,
                        }));
                    }
                }
            }
        }
    }
    for replicate in 1u16..=5 {
        rows.push(derive(StreamKey {
            lane: 255,
            split: 0,
            replicate,
            case: 0,
            stream: 5,
        }));
    }
    let mut seen = std::collections::BTreeSet::new();
    for row in &rows {
        let logical = (row.lane, row.split, row.replicate, row.case, row.stream);
        assert!(seen.insert(logical), "duplicate logical stream");
    }
    let mut unique_seeds = std::collections::BTreeMap::new();
    for row in &rows {
        let logical = (row.lane, row.split, row.replicate, row.case, row.stream);
        if let Some(previous) = unique_seeds.insert(row.seed_u64, logical) {
            panic!("duplicate derived seed between {previous:?} and {logical:?}");
        }
    }
    let mut output = String::new();
    for row in rows {
        output.push_str(&serde_json::to_string(&row).expect("seed serialization"));
        output.push('\n');
    }
    std::fs::write(path, output)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn derivation_is_stable_and_domain_separated() {
        let key = StreamKey {
            lane: 1,
            split: 0,
            replicate: 1,
            case: 0,
            stream: 1,
        };
        let first = derive(key);
        assert_eq!(first, derive(key));
        assert_ne!(
            first.seed_u64,
            derive(StreamKey { stream: 2, ..key }).seed_u64
        );
        assert_ne!(
            first.seed_u64,
            derive(StreamKey { lane: 2, ..key }).seed_u64
        );
        assert_eq!(first.digest_sha256.len(), 64);
    }
}

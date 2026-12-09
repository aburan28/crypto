//! Frozen SHA-256 child-seed derivation and source-defined SplitMix64.

use serde::Deserialize;
use sha2::{Digest, Sha256};
use std::collections::BTreeSet;

const SEED_MANIFEST_JSON: &str = include_str!("../../seed-manifest.json");

#[derive(Debug, Deserialize)]
struct SeedManifest {
    master_seed: MasterSeed,
    streams: Vec<Stream>,
}

#[derive(Debug, Deserialize)]
struct MasterSeed {
    hex: String,
}

#[derive(Debug, Deserialize)]
struct Stream {
    id: String,
    domain: String,
}

pub fn stream_domain(id: &str) -> Result<String, String> {
    let manifest = manifest()?;
    manifest
        .streams
        .into_iter()
        .find(|stream| stream.id == id)
        .map(|stream| stream.domain)
        .ok_or_else(|| format!("seed manifest has no stream {id:?}"))
}

pub fn derive_u64(domain: &str, logical_id: u64) -> Result<u64, String> {
    let manifest = manifest()?;
    let master = decode_master(&manifest.master_seed.hex)?;
    let mut hash = Sha256::new();
    hash.update(domain.as_bytes());
    hash.update([0]);
    hash.update(master);
    hash.update(logical_id.to_be_bytes());
    let digest = hash.finalize();
    Ok(u64::from_be_bytes(
        digest[..8].try_into().expect("eight bytes"),
    ))
}

pub fn validate_f127_seed_set() -> Result<(), String> {
    let domain = stream_domain("toy-f127-witness-samples")?;
    let mut seen = BTreeSet::new();
    for logical_id in 0..4096 {
        let seed = derive_u64(&domain, logical_id)?;
        if !seen.insert(seed) {
            return Err(format!("duplicate child seed at logical id {logical_id}"));
        }
    }
    Ok(())
}

pub fn sampled_b2_assignment(logical_id: u64) -> Result<u16, String> {
    let domain = stream_domain("toy-f127-witness-samples")?;
    let mut state = derive_u64(&domain, logical_id)?;
    Ok(splitmix64(&mut state) as u16)
}

pub fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut value = *state;
    value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^ (value >> 31)
}

fn manifest() -> Result<SeedManifest, String> {
    serde_json::from_str(SEED_MANIFEST_JSON)
        .map_err(|error| format!("parse seed-manifest.json: {error}"))
}

fn decode_master(hex: &str) -> Result<[u8; 32], String> {
    if hex.len() != 64 {
        return Err("master seed is not 32 bytes".into());
    }
    let mut output = [0u8; 32];
    for (index, byte) in output.iter_mut().enumerate() {
        *byte = u8::from_str_radix(&hex[2 * index..2 * index + 2], 16)
            .map_err(|_| "master seed is not lowercase hexadecimal")?;
    }
    if hex.bytes().any(|byte| byte.is_ascii_uppercase()) {
        return Err("master seed is not lowercase hexadecimal".into());
    }
    Ok(output)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frozen_seed_derivation_is_unique_and_deterministic() {
        validate_f127_seed_set().unwrap();
        let domain = stream_domain("toy-f127-witness-samples").unwrap();
        assert_eq!(
            derive_u64(&domain, 0).unwrap(),
            derive_u64(&domain, 0).unwrap()
        );
        assert_ne!(
            derive_u64(&domain, 0).unwrap(),
            derive_u64(&domain, 1).unwrap()
        );
        assert_eq!(
            sampled_b2_assignment(7).unwrap(),
            sampled_b2_assignment(7).unwrap()
        );
    }
}

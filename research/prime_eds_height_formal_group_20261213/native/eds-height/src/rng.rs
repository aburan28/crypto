//! splitmix64 (version 1, as frozen in SEEDS.json) and stream-key derivation.

use crate::sha256::{hex, sha256};

pub struct SplitMix64(pub u64);

impl SplitMix64 {
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}

/// SHA256(utf8(name) || utf8(lowercase hex root)) as 64 lowercase hex characters.
pub fn stream_key_hex(name: &str, root_hex: &str) -> String {
    let mut buf = name.as_bytes().to_vec();
    buf.extend_from_slice(root_hex.as_bytes());
    hex(&sha256(&buf))
}

/// Cell generator: first 8 key bytes (big endian) ^ p*golden ^ lift*odd constant.
pub fn cell_rng(key_hex: &str, p: u64, lift: u64) -> SplitMix64 {
    let mut first = 0u64;
    for i in 0..8 {
        first = (first << 8) | u64::from(u8::from_str_radix(&key_hex[2 * i..2 * i + 2], 16).expect("hex"));
    }
    SplitMix64(first ^ p.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ lift.wrapping_mul(0xD1B5_4A32_D192_ED03))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn splitmix_reference_vector() {
        // Published splitmix64 stream for seed 0.
        let mut r = SplitMix64(0);
        assert_eq!(r.next_u64(), 0xE220_A839_7B1D_CDAF);
        assert_eq!(r.next_u64(), 0x6E78_9E6A_A1B9_65F4);
    }
    #[test]
    fn manifest_stream_keys_match_derivation() {
        let root = "e2468e52c2e061c99290769db7627af46c5f4c2dd7a3c3f7cead94525fe031c0";
        assert_eq!(
            stream_key_hex("pairs_random", root),
            "62eebffcff3cc4a4e054ded171f03cc95a2a7652760edcadeb5645150a9722a2"
        );
    }
}

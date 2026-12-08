//! Generate a domain-separated, fixed S4 replay manifest.
#[allow(dead_code)]
#[path = "sha256.rs"]
mod sha256;
use std::{collections::BTreeSet, fmt::Write};
fn main() {
    let mut unique = BTreeSet::new();
    println!("prime\twidth\treplicate\tseed_hex\tsha256");
    for p in [4099u64, 8191, 65519, 2147483647, 4294967291] {
        for width in [4usize, 6, 8, 11, 16, 32, 48, 58] {
            let key = format!("split-domain-axis-source-holdout-v1|master=a5d91f23c47b086e|prime={p}|width={width}|replicate=0|stream=fixture");
            let digest = sha256::sha256(key.as_bytes());
            let mut hex = String::new();
            for byte in digest {
                write!(hex, "{byte:02x}").unwrap();
            }
            let seed = &hex[..16];
            assert!(unique.insert(seed.to_owned()), "duplicate seed");
            println!("{p}\t{width}\t0\t{seed}\t{hex}");
        }
    }
}

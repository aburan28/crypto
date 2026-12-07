//! Generate domain-separated public seeds for the axis-order panel.
use sha2::{Digest, Sha256};
use std::collections::BTreeSet;
fn main() {
    let mut unique = BTreeSet::new();
    println!("prime\twidth\treplicate\tseed_hex\tsha256");
    for p in [4099u64, 8191, 65519, 2147483647, 4294967291] {
        for width in [4usize, 6, 8, 11] {
            let key = format!("split-domain-axis-confirm-v1|master=71a8f3c26de90b45|prime={p}|width={width}|replicate=0|stream=fixture");
            let digest = format!("{:x}", Sha256::digest(key.as_bytes()));
            let seed = &digest[..16];
            assert!(unique.insert(seed.to_owned()), "duplicate seed");
            println!("{p}\t{width}\t0\t{seed}\t{digest}");
        }
    }
}

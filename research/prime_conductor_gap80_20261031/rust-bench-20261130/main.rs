//! Focused production Mont4/rho/BSGS bindings, plus an explicitly bounded IC arm.
/// The production hook is disabled during input validation. No validation
/// exponentiation counts are claimed; all timed algorithms retain their own
/// actual counters. Independent PARI checks establish field/subgroup primality.
pub mod jv_bitops {
    pub fn hook_pow(_modulus: u64, _exponent: u64) {}
}
#[allow(dead_code, clippy::all)]
pub mod contracts {
    include!(concat!(env!("OUT_DIR"), "/contracts.rs"));
}
#[allow(dead_code, clippy::all)]
pub mod residual {
    include!(concat!(env!("OUT_DIR"), "/primality.rs"));
}
#[allow(dead_code)]
pub mod canonical {
    include!(concat!(env!("OUT_DIR"), "/canonical.rs"));
}
/// Exact production metadata type only; no binary-curve execution adapter.
#[allow(dead_code)]
pub mod binary_ecc {
    include!(concat!(env!("OUT_DIR"), "/binary_metadata.rs"));
}
pub mod hash {
    pub mod sha256 {
        use sha2::Digest;
        pub fn sha256(bytes: &[u8]) -> [u8; 32] {
            sha2::Sha256::digest(bytes).into()
        }
    }
}
#[allow(dead_code, clippy::needless_range_loop)]
#[path = "../../../src/ecc/mont_vt.rs"]
pub mod mont;
pub mod ecc {
    pub use crate::mont as mont_vt;
}
#[allow(dead_code, clippy::all)]
#[path = "../../../src/cryptanalysis/curve_id.rs"]
pub mod curve_id;
#[allow(dead_code, clippy::all)]
#[path = "../../../src/cryptanalysis/ecbench/generic.rs"]
pub mod generic;
#[allow(dead_code, clippy::all)]
#[path = "../../../src/cryptanalysis/ecbench/isolation.rs"]
pub mod isolation;
#[allow(dead_code, clippy::all)]
#[path = "../../../src/cryptanalysis/ecbench/prime_mont4.rs"]
pub mod prime_mont4;
#[allow(dead_code)]
#[path = "../../../src/cryptanalysis/ecbench/signals.rs"]
pub mod signals;
pub mod cryptanalysis {
    pub use crate::contracts as ic_boundary;
    pub use crate::curve_id;
    pub use crate::residual as residual_walk;
    pub mod ecbench {
        pub use crate::{canonical, generic, isolation, prime_mont4, signals};
    }
}
mod harness;
mod ic;
fn main() {
    harness::main();
}

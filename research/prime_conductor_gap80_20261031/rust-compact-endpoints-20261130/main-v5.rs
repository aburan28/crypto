//! Frozen production backend plus a separately qualified wide cofactor adapter.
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
include!(concat!(env!("OUT_DIR"), "/direct_bindings.rs"));
pub mod ecc {
    pub use crate::mont as mont_vt;
}
pub mod cryptanalysis {
    pub use crate::contracts as ic_boundary;
    pub use crate::curve_id;
    pub use crate::residual as residual_walk;
    pub mod ecbench {
        pub use crate::{canonical, generic, isolation, prime_mont4, signals};
    }
}
mod compact_qualify;
#[path = "harness-v5.rs"]
mod harness;
mod ic;
#[allow(dead_code, clippy::all)]
mod miller_core;
mod wide;
fn main() {
    let args: Vec<_> = std::env::args().collect();
    if args.get(1).map(String::as_str) == Some("resume-prepare-control") {
        assert_eq!(args.len(), 3);
        harness::prepare_resume_control(&args[2]);
    } else if args.get(1).map(String::as_str) == Some("resume-control-prefix") {
        assert_eq!(args.len(), 5);
        harness::make_resume_control_prefix(&args[2], &args[3], &args[4]);
    } else if args.get(1).map(String::as_str) == Some("resume-check-control") {
        assert_eq!(args.len(), 6);
        harness::check_resume_control(&args[2], &args[3], &args[4], &args[5]);
    } else if args.get(1).map(String::as_str) == Some("compact-resume") {
        assert_eq!(args.len(), 5);
        harness::compact_resume(&args[2], &args[3], &args[4]);
    } else if args.get(1).map(String::as_str) == Some("compact-prepare") {
        assert_eq!(args.len(), 4);
        harness::compact_prepare(&args[2], &args[3]);
    } else if args.get(1).map(String::as_str) == Some("compact-bench") {
        assert_eq!(args.len(), 4);
        harness::compact_benchmark(&args[2], &args[3]);
    } else if args.get(1).map(String::as_str) == Some("point-qualify") {
        assert_eq!(args.len(), 4, "point-qualify fixture.json new-output-dir");
        if let Err(e) = compact_qualify::run(&args[2], &args[3]) {
            eprintln!("ERROR: {e}");
            std::process::exit(2);
        }
    } else if args.get(1).map(String::as_str) == Some("project-qualify") {
        assert_eq!(args.len(), 4, "project-qualify fixture.json new-output-dir");
        if let Err(e) = wide::qualify(&args[2], &args[3]) {
            eprintln!("ERROR: {e}");
            std::process::exit(2);
        }
    } else {
        harness::main();
    }
}

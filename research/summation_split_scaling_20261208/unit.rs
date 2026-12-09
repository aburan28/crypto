//! Compile the exact production source with cached crate helpers for focused tests.
use crypto_lib::cryptanalysis::f4_fp::{normalise, Ordering, Poly};
mod gcd {
    pub use crypto_lib::gcd::int;
}
mod cryptanalysis {
    pub mod challenge_ladder {
        pub use crypto_lib::cryptanalysis::challenge_ladder::is_prime_u64;
    }
    pub mod f4_fp {
        pub use crypto_lib::cryptanalysis::f4_fp::{f4, reduce, F4Options};
    }
}
#[path = "../../src/cryptanalysis/f4_fp/split_domain_scaled/mod.rs"]
mod candidate;

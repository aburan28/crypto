//! Differential replay of larger, planted S4 systems.
//!
//! This includes the current production module as a sibling so the same
//! checker can be compiled against a cached helper library. A complete Cargo
//! build is still required to validate the linked production crate.
use crypto_lib::cryptanalysis::f4_fp::{normalise, Ordering, Poly};

mod gcd {
    pub use crypto_lib::gcd::int;
}
mod cryptanalysis {
    pub mod challenge_ladder {
        pub use crypto_lib::cryptanalysis::challenge_ladder::is_prime_u64;
    }
    #[cfg(test)]
    pub mod f4_fp {
        pub use crypto_lib::cryptanalysis::f4_fp::{f4, reduce, F4Options};
    }
}
#[allow(dead_code)]
#[path = "../research/summation_split_scaling_20261208/baseline.rs"]
mod baseline;
#[path = "../src/cryptanalysis/f4_fp/split_domain_scaled/mod.rs"]
mod candidate;
#[allow(dead_code)]
#[path = "../research/summation_split_scaling_20261208/generator.rs"]
mod generator;

fn main() {
    println!("prime,width,target,grid_cells,points,basis_polynomials");
    for p in [65_519u64, 4_294_967_291] {
        for width in [11usize, 32, 64, 96, 128, 160] {
            let (target, domain, polynomial) = generator::fixture(p, width);
            let polynomial: Poly = polynomial
                .into_iter()
                .map(|(exponents, coefficient)| (exponents.to_vec(), coefficient))
                .collect();
            let domains = vec![domain; 3];
            let original = baseline::basis(&polynomial, &domains, p);
            let scaled =
                candidate::basis_with_limits(&polynomial, &domains, p, candidate::Limits::scaled());
            assert_eq!(scaled, original, "mismatch at p={p}, width={width}");
            if width >= 64 {
                assert_eq!(
                    candidate::basis(&polynomial, &domains, p),
                    Err("grid too large")
                );
            }
            let (basis, points) = scaled.expect("fixture should fit the scaled limits");
            assert!(points >= 6, "planted relation missing");
            println!(
                "{p},{width},{target},{},{points},{}",
                width.pow(3),
                basis.len()
            );
        }
    }
}

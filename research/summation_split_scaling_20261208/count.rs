//! Operation accounting for counter-only copies of the actual source modules.
use crypto_lib::cryptanalysis::f4_fp::{normalise, Ordering, Poly};
use std::sync::atomic::Ordering as AtomicOrdering;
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
mod generator {
    include!("generator.rs");
}
#[allow(dead_code)]
mod baseline {
    include!(concat!(env!("SPLIT_COUNT_DIR"), "/baseline.rs"));
}
#[allow(dead_code)]
mod candidate {
    include!(concat!(env!("SPLIT_COUNT_DIR"), "/candidate.rs"));
}
fn read(c: &std::sync::atomic::AtomicU64) -> u64 {
    c.load(AtomicOrdering::Relaxed)
}
fn main() {
    println!("prime,width,cells,points,basis_polynomials,baseline_grid_mul,baseline_grid_add,baseline_grid_rem,candidate_grid_mul,candidate_grid_add,candidate_grid_rem,baseline_updates,candidate_updates,candidate_skips,baseline_elim_ops,candidate_elim_ops");
    for p in [65_519u64, 4_294_967_291] {
        for width in [64usize, 128, 160] {
            let (_, domain, raw) = generator::fixture(p, width);
            let input: Poly = raw.into_iter().map(|(e, c)| (e.to_vec(), c)).collect();
            let domains = vec![domain; 3];
            let expected = baseline::basis(&input, &domains, p);
            let actual =
                candidate::basis_with_limits(&input, &domains, p, candidate::Limits::scaled());
            assert_eq!(actual, expected, "basis mismatch p={p} width={width}");
            let (basis, points) = actual.unwrap();
            let n = points as u64;
            let cols = n + basis.len() as u64;
            let norm = n * cols - n * (n - 1) / 2;
            let bu = read(&baseline::UPDATES);
            let cu = read(&candidate::UPDATES);
            assert_eq!(bu, (n - 1) * norm);
            assert!(cu <= bu);
            println!(
                "{p},{width},{},{points},{},{},{},{},{},{},{},{bu},{cu},{},{},{}",
                width.pow(3),
                basis.len(),
                read(&baseline::GRID_MULS),
                read(&baseline::GRID_ADDS),
                read(&baseline::GRID_REMS),
                read(&candidate::GRID_MULS),
                read(&candidate::GRID_ADDS),
                read(&candidate::GRID_REMS),
                read(&candidate::SKIPS),
                2 * norm + 4 * bu,
                2 * norm + 4 * cu
            );
        }
    }
}

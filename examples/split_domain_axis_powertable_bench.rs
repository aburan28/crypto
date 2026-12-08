//! Three-arm native comparison of tensor contraction block size.
//!
//! Build in release mode, then run under `tools/isolated_bench.py`. The output
//! contains the full-basis digest for each fixture and paired nanosecond rows.
//! The polynomial, domains, preparation boundary, and solver limits are equal.
use crypto_lib::cryptanalysis::f4_fp::{normalise, Ordering, Poly};
use sha2::{Digest, Sha256};
use std::collections::BTreeSet;
use std::hint::black_box;
use std::time::Instant;

#[path = "../research/summation_split_axis_blocked_20261207/reordered.rs"]
mod reordered;

// The experimental copy uses the production field and normalization helpers.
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
#[path = "../research/summation_split_axis_blocked_20261207/baseline.rs"]
mod baseline;

type Output = Result<(Vec<Poly>, usize), &'static str>;
type Solver = fn(&Poly, &[Vec<u64>], u64) -> Output;

struct Fixture {
    seed: u64,
    p: u64,
    domains: Vec<Vec<u64>>,
    polynomial: Poly,
}

fn parse_fixture(line: &str) -> Fixture {
    let fields: Vec<_> = line.split('\t').collect();
    assert_eq!(fields.len(), 5);
    let domains = fields[3]
        .split(';')
        .map(|domain| domain.split(',').map(|x| x.parse().unwrap()).collect())
        .collect();
    let polynomial = fields[4]
        .split(';')
        .map(|term| {
            let (exponents, coefficient) = term.split_once(':').expect("term separator");
            (
                exponents.split(',').map(|x| x.parse().unwrap()).collect(),
                coefficient.parse().unwrap(),
            )
        })
        .collect();
    Fixture {
        seed: fields[0].parse().unwrap(),
        p: fields[2].parse().unwrap(),
        domains,
        polynomial,
    }
}

fn digest(basis: &[Poly], points: usize) -> String {
    let mut hash = Sha256::new();
    hash.update((points as u64).to_le_bytes());
    hash.update((basis.len() as u64).to_le_bytes());
    for polynomial in basis {
        hash.update((polynomial.len() as u64).to_le_bytes());
        for (exponents, coefficient) in polynomial {
            hash.update((exponents.len() as u64).to_le_bytes());
            for exponent in exponents {
                hash.update(exponent.to_le_bytes());
            }
            hash.update(coefficient.to_le_bytes());
        }
    }
    format!("{:x}", hash.finalize())
}

#[path = "../research/summation_split_axis_powertable_20261207/powertable.rs"]
mod blocked;

fn main() {
    let mut arguments = std::env::args().skip(1);
    let argument = arguments.next().expect("trial count or --verify-only");
    let input =
        std::fs::read_to_string(arguments.next().expect("fixture path")).expect("read fixture");
    assert!(arguments.next().is_none(), "too many arguments");
    eprintln!("fixture_sha256={:x}", Sha256::digest(input.as_bytes()));
    let fixtures: Vec<_> = input.lines().map(parse_fixture).collect();
    assert!(!fixtures.is_empty());
    let seeds: BTreeSet<_> = fixtures.iter().map(|f| f.seed).collect();
    assert_eq!(seeds.len(), fixtures.len(), "duplicate seeds");
    let verify_only = argument == "--verify-only";
    let repetitions: usize = if verify_only {
        0
    } else {
        argument.parse().unwrap()
    };
    assert!(verify_only || repetitions > 0);
    let solvers: [(&str, Solver); 3] = [
        ("baseline", baseline::basis),
        ("reordered", reordered::basis),
        ("blocked", blocked::basis),
    ];
    println!("kind,seed,trial,solver,wall_ns,points,basis_sha256");
    for fixture in &fixtures {
        let expected = baseline::basis(&fixture.polynomial, &fixture.domains, fixture.p)
            .expect("baseline failed");
        for (name, solve) in solvers.iter().skip(1) {
            assert_eq!(
                solve(&fixture.polynomial, &fixture.domains, fixture.p).expect("candidate failed"),
                expected,
                "basis mismatch for {} {name}",
                fixture.seed
            );
        }
        let hash = digest(&expected.0, expected.1);
        println!("verified,{},0,both,0,{},{}", fixture.seed, expected.1, hash);
        if verify_only {
            continue;
        }
        for trial in 0..=repetitions {
            for offset in 0..solvers.len() {
                let (name, solve) =
                    solvers[(offset + trial + fixture.seed as usize) % solvers.len()];
                let start = Instant::now();
                let result = solve(
                    black_box(&fixture.polynomial),
                    black_box(&fixture.domains),
                    fixture.p,
                );
                let elapsed = start.elapsed().as_nanos();
                assert_eq!(
                    result.expect("timed solve failed"),
                    expected,
                    "basis mismatch for {} {name}",
                    fixture.seed
                );
                println!(
                    "sample,{},{},{},{},{},{}",
                    fixture.seed, trial, name, elapsed, expected.1, hash
                );
            }
        }
    }
}
#[cfg(test)]
mod table_boundary_tests {
    use super::*;
    #[test]
    fn table_and_fallback_match_reference_for_both_accumulation_paths() {
        for p in [10007, 4294967291] {
            for width in [80, 82] {
                let polynomial = vec![(vec![1, 100], 1), (vec![0, 0], 1)];
                let domains = vec![vec![1, 2], (0..width).collect()];
                assert_eq!(
                    blocked::basis(&polynomial, &domains, p),
                    baseline::basis(&polynomial, &domains, p)
                );
            }
        }
    }
}

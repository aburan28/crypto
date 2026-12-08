//! Paired native comparison against the frozen split-domain implementation.
//!
//! Build in release mode, then run under `tools/isolated_bench.py`. The output
//! contains the full-basis digest for each fixture and paired nanosecond rows.
//! The polynomial, domains, preparation boundary, and solver limits are equal.
use crypto_lib::cryptanalysis::f4_fp::{normalise, split_domain, Ordering, Poly};
use sha2::{Digest, Sha256};
use std::collections::BTreeSet;
use std::hint::black_box;
use std::time::Instant;

// The frozen implementation uses these same production helpers. The module
// paths preserve its original crate-relative imports without changing its code.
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
#[path = "../research/summation_split_groebner_20261207/native-benchmark/baseline.rs"]
mod baseline;

const FIXTURES: &str =
    include_str!("../research/summation_split_groebner_20261207/native-benchmark/fixtures.tsv");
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

// Count the source-level remainder operations in the tensor contractions.
// This excludes input preparation, interpolation and compiler effects.
fn contraction_remainders(fixture: &Fixture) -> (u128, u128) {
    let mut shape = vec![1usize; fixture.domains.len()];
    for (exponents, _) in &fixture.polynomial {
        for (size, &exponent) in shape.iter_mut().zip(exponents) {
            *size = (*size).max(exponent as usize + 1);
        }
    }
    let mut baseline = 0u128;
    let mut candidate = 0u128;
    for axis in 0..shape.len() {
        let before: u128 = shape[..axis].iter().map(|&n| n as u128).product();
        let after: u128 = shape[axis + 1..].iter().map(|&n| n as u128).product();
        let old = shape[axis] as u128;
        let new = fixture.domains[axis].len() as u128;
        let max_product = (fixture.p - 1) as u128 * (fixture.p - 1) as u128;
        let batch_safe = max_product * old <= u64::MAX as u128;
        baseline += before * new * (2 * old * after + old);
        candidate += before
            * new
            * (if batch_safe {
                after + old
            } else {
                old * after + old
            });
        shape[axis] = new as usize;
    }
    (baseline, candidate)
}

fn main() {
    let mut arguments = std::env::args().skip(1);
    let argument = arguments.next();
    let input = match arguments.next() {
        Some(path) => std::fs::read_to_string(path).expect("read fixture file"),
        None => FIXTURES.to_owned(),
    };
    assert!(arguments.next().is_none(), "too many arguments");
    eprintln!("fixture_sha256={:x}", Sha256::digest(input.as_bytes()));
    let fixtures: Vec<_> = input.lines().map(parse_fixture).collect();
    assert!(!fixtures.is_empty(), "fixture file is empty");
    let seeds: BTreeSet<_> = fixtures.iter().map(|f| f.seed).collect();
    assert_eq!(
        seeds.len(),
        fixtures.len(),
        "fixture seeds must be distinct"
    );
    let verify_only = argument.as_deref() == Some("--verify-only");
    let aa_only = argument.as_deref() == Some("--aa");
    let repetitions = if verify_only {
        0
    } else if aa_only {
        9
    } else {
        argument.map_or(9, |n| n.parse().unwrap())
    };
    assert!(
        verify_only || repetitions > 0,
        "timing requires a positive repetition count"
    );
    let candidate: (&str, Solver) = if aa_only {
        ("baseline_aa", baseline::basis)
    } else {
        ("candidate", split_domain::basis)
    };
    let solvers: [(&str, Solver); 2] = [("baseline", baseline::basis), candidate];
    println!("kind,seed,trial,solver,wall_ns,points,basis_sha256");
    for fixture in &fixtures {
        let expected = baseline::basis(&fixture.polynomial, &fixture.domains, fixture.p)
            .expect("baseline failed");
        let candidate = (candidate.1)(&fixture.polynomial, &fixture.domains, fixture.p)
            .expect("candidate failed");
        assert_eq!(candidate, expected, "basis mismatch for {}", fixture.seed);
        let (basis, points) = &expected;
        let hash = digest(basis, *points);
        println!("verified,{},0,both,0,{},{}", fixture.seed, points, hash);
        let (old_remainders, new_remainders) = contraction_remainders(fixture);
        let new_remainders = if aa_only {
            old_remainders
        } else {
            new_remainders
        };
        eprintln!(
            "tensor_source_remainders,{},{},{}",
            fixture.seed, old_remainders, new_remainders
        );
        if verify_only {
            continue;
        }
        for trial in 0..=repetitions {
            for offset in 0..solvers.len() {
                let (name, solve) = solvers[(offset + trial + fixture.seed as usize) % 2];
                let start = Instant::now();
                let result = solve(
                    black_box(&fixture.polynomial),
                    black_box(&fixture.domains),
                    fixture.p,
                );
                let elapsed = start.elapsed().as_nanos();
                let result = result.expect("timed solve failed");
                assert_eq!(
                    result, expected,
                    "timed result changed for {}",
                    fixture.seed
                );
                println!(
                    "sample,{},{},{},{},{},{}",
                    fixture.seed, trial, name, elapsed, points, hash
                );
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn contraction_count_matches_small_manual_case() {
        let fixture = Fixture {
            seed: 1,
            p: 101,
            domains: vec![vec![0, 1], vec![0, 1]],
            polynomial: vec![],
        };
        assert_eq!(contraction_remainders(&fixture), (18, 12));
    }

    #[test]
    fn contraction_count_covers_overflow_fallback() {
        let mut fixture = Fixture {
            seed: 1,
            p: 101,
            domains: vec![vec![0, 1], vec![0, 1]],
            polynomial: vec![(vec![1, 0], 1)],
        };
        assert_eq!(contraction_remainders(&fixture), (24, 14));
        fixture.p = 4_294_967_291;
        assert_eq!(contraction_remainders(&fixture), (24, 16));
    }

    #[test]
    fn frozen_fixture_counts_match_instrumented_replay() {
        let totals = FIXTURES.lines().map(parse_fixture).fold(
            (0u128, 0u128),
            |(baseline, candidate), fixture| {
                let (a, b) = contraction_remainders(&fixture);
                (baseline + a, candidate + b)
            },
        );
        assert_eq!(totals, (261_375, 112_154));
    }
}

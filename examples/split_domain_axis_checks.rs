//! Deterministic differential and grid checks for the tensor loop order.
use crypto_lib::cryptanalysis::f4_fp::{normalise, Ordering, Poly};
use sha2::{Digest, Sha256};
use std::collections::BTreeSet;
#[path = "../research/summation_split_axis_20261207/baseline.rs"]
mod baseline;
#[path = "../src/cryptanalysis/f4_fp/split_domain/mod.rs"]
mod optimized;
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
const MASTER: u64 = 0x92ac_4fe1_3b77_05d9;
const PER_FIELD: u64 = 512;
const FIELDS: [u64; 5] = [2, 3, 101, 65519, 4_294_967_291];
fn next(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}
fn evaluate(poly: &Poly, point: &[u64], p: u64) -> u64 {
    let mut sum = 0u128;
    for (exponents, coefficient) in poly {
        let mut term = *coefficient as u128;
        for (&x, &exponent) in point.iter().zip(exponents) {
            for _ in 0..exponent {
                term = term * x as u128 % p as u128;
            }
        }
        sum = (sum + term) % p as u128;
    }
    sum as u64
}
fn hash_poly(hash: &mut Sha256, poly: &Poly) {
    hash.update((poly.len() as u64).to_le_bytes());
    for (exponents, coefficient) in poly {
        hash.update((exponents.len() as u64).to_le_bytes());
        for exponent in exponents {
            hash.update(exponent.to_le_bytes());
        }
        hash.update(coefficient.to_le_bytes());
    }
}
fn case(p: u64, index: u64) -> (Vec<Vec<u64>>, Poly) {
    let mut state = MASTER ^ p.rotate_left(17) ^ index.wrapping_mul(0xd134_2543_de82_ef95);
    let n = (next(&mut state) % 4 + 1) as usize;
    let mut domains = Vec::new();
    for _ in 0..n {
        let width = (next(&mut state) % p.min(3) + 1) as usize;
        let mut domain = Vec::new();
        let mut seen = BTreeSet::new();
        while domain.len() < width {
            let x = match next(&mut state) % 4 {
                0 => 0,
                1 => 1,
                2 => p - 1,
                _ => next(&mut state) % p,
            };
            if seen.insert(x) {
                domain.push(x);
            }
        }
        domains.push(domain);
    }
    let mut poly = Vec::new();
    match index % 4 {
        0 => {}
        1 => poly.push((vec![0; n], 1)),
        2 => {
            let root = domains[0][(next(&mut state) as usize) % domains[0].len()];
            for _ in 0..4 {
                let mut e: Vec<u32> = (0..n).map(|_| (next(&mut state) % 3) as u32).collect();
                let c = next(&mut state) % p;
                let constant = ((c as u128 * root as u128) % p as u128) as u64;
                poly.push((e.clone(), if constant == 0 { 0 } else { p - constant }));
                e[0] += 1;
                poly.push((e, c));
            }
        }
        _ => {
            for _ in 0..8 {
                let e = (0..n).map(|_| (next(&mut state) % 4) as u32).collect();
                poly.push((e, next(&mut state) % p));
            }
        }
    }
    (domains, poly)
}
fn main() {
    println!("prime,cases,accepted,empty,nonempty,grid_points,solution_points,refusals,sha256");
    for p in FIELDS {
        let mut accepted = 0u64;
        let mut empty = 0u64;
        let mut nonempty = 0u64;
        let mut grid_total = 0u64;
        let mut solution_total = 0u64;
        let mut digest = Sha256::new();
        for i in 0..PER_FIELD {
            let (domains, poly) = case(p, i);
            let n = domains.len();
            let expected = baseline::basis(&poly, &domains, p);
            let actual = optimized::basis(&poly, &domains, p);
            assert_eq!(actual, expected, "differential mismatch p={p} case={i}");
            let (basis, count) = actual.expect("valid bounded case refused");
            let grid: usize = domains.iter().map(Vec::len).product();
            let mut zero = 0usize;
            for mut k in 0..grid {
                let mut point = vec![0; n];
                for axis in (0..n).rev() {
                    point[axis] = domains[axis][k % domains[axis].len()];
                    k /= domains[axis].len();
                }
                if evaluate(&poly, &point, p) == 0 {
                    zero += 1;
                    assert!(
                        basis.iter().all(|f| evaluate(f, &point, p) == 0),
                        "basis excludes a solution p={p} case={i}"
                    );
                }
            }
            assert_eq!(count, zero, "point count p={p} case={i}");
            digest.update(p.to_le_bytes());
            digest.update(i.to_le_bytes());
            digest.update((n as u64).to_le_bytes());
            for d in &domains {
                digest.update((d.len() as u64).to_le_bytes());
                for x in d {
                    digest.update(x.to_le_bytes());
                }
            }
            hash_poly(&mut digest, &poly);
            digest.update((count as u64).to_le_bytes());
            digest.update((basis.len() as u64).to_le_bytes());
            for f in &basis {
                hash_poly(&mut digest, f);
            }
            accepted += 1;
            grid_total += grid as u64;
            solution_total += zero as u64;
            if zero == 0 {
                empty += 1;
            } else {
                nonempty += 1;
            }
        }
        let bad: Vec<(Poly, Vec<Vec<u64>>, u64)> = vec![
            (vec![], vec![], p),
            (vec![], vec![vec![]], p),
            (vec![], vec![vec![0, 0]], p),
            (vec![], vec![vec![p]], p),
            (vec![(vec![0, 0], 1)], vec![vec![0]], p),
            (vec![], vec![vec![0]], 4),
        ];
        for (poly, domains, field) in &bad {
            let a = baseline::basis(poly, domains, *field);
            let b = optimized::basis(poly, domains, *field);
            assert_eq!(a, b);
            assert!(a.is_err());
        }
        println!(
            "{p},{PER_FIELD},{accepted},{empty},{nonempty},{grid_total},{solution_total},{},{:x}",
            bad.len(),
            digest.finalize()
        );
    }
}

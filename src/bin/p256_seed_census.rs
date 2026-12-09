//! `p256_seed_census`: feature table for the X9.62 candidates of the P-256 run.
//!
//! Reads the order census produced by `p256_seed_selection` + PARI `ellcard`
//! (`i \t principal_prime \t twist_prime \t n`) and prints, for every candidate
//! whose curve has prime order, the arithmetic features a 1997 generator could
//! have tested.  The published candidate is marked `PUB`.
//!
//! Purpose: Anthropic's 2026-10-16 note reports that P-256's published seed is
//! candidate 1842 of run `t = 871696354` but that candidate 876 "also gives a
//! prime-order curve".  We verified that (n876 is prime, 256 bits, and
//! `ellorder = n876`).  This binary asks what, if anything, separates the
//! published prime-order candidates from the skipped ones.
//!
//! ```text
//! cargo run --release --bin p256_seed_census -- /tmp/p256all.txt
//! ```

use num_bigint::{BigInt, BigUint, Sign};
use num_integer::Integer;
use num_traits::Zero;

const P256: &str = "ffffffff00000001000000000000000000000000ffffffffffffffffffffffff";
const N_PUBLISHED: &str =
    "ffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551";
const PUBLISHED_INDEX: u32 = 1842;

fn hex(s: &str) -> BigUint {
    BigUint::parse_bytes(s.as_bytes(), 16).expect("hex")
}

fn v2(mut n: BigUint) -> u32 {
    let mut k = 0;
    let two = BigUint::from(2u32);
    while (&n % &two).is_zero() {
        n /= &two;
        k += 1;
    }
    k
}

/// Distinct prime factors of `n` below `bound`.
fn small_factors(mut n: BigUint, bound: u32) -> Vec<u32> {
    let mut out = Vec::new();
    let mut q = 2u32;
    let one = BigUint::from(1u32);
    while q <= bound && n > one {
        let bq = BigUint::from(q);
        if (&n % &bq).is_zero() {
            out.push(q);
            while (&n % &bq).is_zero() {
                n /= &bq;
            }
        }
        q += if q == 2 { 1 } else { 2 };
    }
    out
}

fn main() {
    let path = std::env::args().nth(1).expect("path to census");
    let text = std::fs::read_to_string(&path).expect("read census");
    let p = hex(P256);
    let n_pub = hex(N_PUBLISHED);
    println!(
        "i\tPP\tTP\tn%4\tv2(n-1)\tn%3\tn%8\t|t|bits\tfactors(n-1<1e4)\tfactors(twist<1e4)\tPUB"
    );
    let mut skipped = 0u32;
    let mut published = 0u32;
    let mut rows: Vec<(u32, String)> = Vec::new();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 4 {
            continue;
        }
        let Ok(i) = f[0].parse::<u32>() else { continue };
        if f[1] != "1" {
            continue;
        }
        let n = BigUint::parse_bytes(f[3].trim().as_bytes(), 10).expect("decimal order");
        let publ = i == PUBLISHED_INDEX && n == n_pub;
        if publ {
            published += 1;
        } else {
            skipped += 1;
        }
        let p1 = &p + 1u32;
        let t = BigInt::from_biguint(Sign::Plus, p1) - BigInt::from_biguint(Sign::Plus, n.clone());
        let t_abs = t.magnitude().clone();
        let tw = &p * 2u32 + 2u32 - &n;
        let row = format!(
            "{i}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:?}\t{:?}\t{}",
            f[1],
            f[2],
            &n % 4u32,
            v2(&n - 1u32),
            &n % 3u32,
            &n % 8u32,
            t_abs.bits(),
            small_factors(&n - 1u32, 10_000),
            small_factors(tw, 10_000),
            if publ { "PUB" } else { "" }
        );
        rows.push((i, row));
    }
    rows.sort_by_key(|r| r.0);
    for (_, r) in &rows {
        println!("{r}");
    }
    eprintln!(
        "published prime-order rows: {published}, skipped prime-order rows: {skipped} \
         (of {} prime-order candidates)",
        rows.len()
    );
    // A predicate is "consistent" if it holds on every published row and on no
    // skipped row.  With one published row here, only the skipped side bites.
    let _ = Integer::is_even(&BigUint::zero());
}

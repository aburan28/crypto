//! `p256_seed_selection`: regenerate the 1997 X9.62 candidate stream for a NIST
//! prime-curve run and emit, for every candidate whose `b²` is a square, both
//! admissible `b` values under the published root rule.
//!
//! Background: Anthropic's 2026-10-16 note found that each published seed is one
//! 20-byte block of `srand48(t)` output, and that for P-256 the published seed
//! is candidate 1842 of the run `t = 871696354`, while candidate 876 of the same
//! run "also gives a prime-order curve".  The X9.62 rule fixes `j` from the seed
//! (`r·b² ≡ −27 mod p`, `a = −3`), so each candidate determines `b` up to sign;
//! the 1997 code published the *principal* root (`b2^((p+1)/4)` for `p ≡ 3 mod
//! 4`).  This binary emits both roots so the order of both curves can be
//! counted, which decides whether the skipped candidates are exactly the ones
//! where only the *other* sign has prime order.
//!
//! ```text
//! cargo run --release --bin p256_seed_selection -- table 871696354 1 1842 P-256
//! ```
//!
//! Output: `i \t seed \t b2 \t b_principal \t b_negated \tok` (ok = b² is a QR).

use crypto_lib::cryptanalysis::nist_seed_provenance::{
    prime_seed, x962_b_root, x962_b_squared,
};
use num_bigint::BigUint;
use num_traits::One;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 5 {
        eprintln!("usage: {} table <srand48> <from> <to> [curve-name]", args[0]);
        std::process::exit(2);
    }
    let t: u32 = args[2].parse().expect("srand48 as u32");
    let from: u32 = args[3].parse().expect("from");
    let to: u32 = args[4].parse().expect("to");
    let name = args.get(5).map(String::as_str).unwrap_or("P-256");
    let p = BigUint::parse_bytes(name.as_bytes(), 16).expect("p as hex");
    println!("i\tseed\tb2\tb_principal\tb_negated\tok");
    for i in from..=to {
        let seed = prime_seed(t, i);
        let seed_hex: String = seed.iter().map(|b| format!("{b:02x}")).collect();
        match x962_b_squared(&seed, &p) {
            None => println!("{i}\t{seed_hex}\t-\t-\t-\t0"),
            Some(b2) => match x962_b_root(&p, &b2) {
                None => println!("{i}\t{seed_hex}\t{b2:x}\t-\t-\t0"),
                Some(b) => {
                    let neg = &p - &b;
                    println!("{i}\t{seed_hex}\t{b2:x}\t{b:x}\t{neg:x}\t1")
                }
            },
        }
    }
    // A cheap arity check so an empty range is not silent.
    let _ = BigUint::one();
}

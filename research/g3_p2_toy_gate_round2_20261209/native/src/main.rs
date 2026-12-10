//! Genus-3 P2 toy gate ROUND 2 — native Rust infrastructure.
//!
//! Increment 1 (this file): the counting/zeta chain of the frozen p = 47 toy
//! instance, rebuilt natively (the Python `verify_p47.py` stays as frozen P1
//! evidence; the round-2 execution path is Rust, per AGENTS.md "no Python").
//!
//! `g3p2round2 verify-p47` recomputes
//!   #C(F_47^k), #X(F_47^k) for k = 1..3, the genus-3 Frobenius
//!   characteristic polynomial and #J(F_47) = #Jac(X)(F_47),
//! and compares every value against the frozen P1 receipt
//! (`research/g3_affine_isogeny_points_20261202/data/verify_p47.json`).
//!
//! Later increments add: Mumford arithmetic on J(C), the explicit affine
//! (2,2,2) kernel K, independent Jac(X) arithmetic, the evaluation map Psi
//! (Route A theta / Route B correspondence), and the fake-resistant gate
//! T1-T6 per `research/g3_p2_toy_gate_20261206/PROTOCOL.md`.

mod count;
mod ff;
mod instance;
mod model;
mod json;
mod tables;
mod theta;
mod jacx;
mod quartic;
mod tower;
mod kernel;
mod lattice;
mod poly;
mod roots;
mod zeta;
mod correspondence;
mod isogeny;

use count::{count_hyperelliptic, count_quartic_fibre};
use ff::{El3, Field, PrimeField, SmallExt};
use instance::{x_terms, C_F, EXPECTED_COUNTS, EXPECTED_J_ORDER, EXPECTED_L, P};
use zeta::zeta_from_counts;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let cmd = args.get(1).map(|s| s.as_str()).unwrap_or("verify-p47");
    match cmd {
        "verify-p47" => verify_p47(),
        _ => {
            eprintln!("usage: g3p2round2 <verify-p47>");
            std::process::exit(2);
        }
    }
}

/// Recompute the full P1 chain for the frozen instance and compare with the
/// frozen receipt. Returns true iff every value matches.
fn verify_p47_run(verbose: bool) -> bool {
    if verbose {
        println!("== g3p2round2 verify-p47 (native recomputation of the P1 chain) ==");
        println!("instance: research/g3_affine_isogeny_20261123 RESULTS.md, kernel 0, label Jacobian");
    }
    let pf = PrimeField::new(P);

    // C: y^2 = f(x) over F_47, embedded in F_{47^k} for k = 1..3.
    let mut c_counts = [0u64; 3];
    let mut x_counts = [0u64; 3];
    for k in 1..=3usize {
        let fld = SmallExt::new(&pf, k);
        let f: Vec<El3> = C_F.iter().map(|&c| fld.from_u64(c)).collect();
        c_counts[k - 1] = count_hyperelliptic(&fld, &f);
        x_counts[k - 1] = count_quartic_fibre(&fld, &x_terms());
        if verbose {
            println!(
                "k = {k}: #C(F_{P}^{k}) = {}   #X(F_{P}^{k}) = {}   (frozen: {})",
                c_counts[k - 1],
                x_counts[k - 1],
                EXPECTED_COUNTS[k - 1]
            );
        }
    }
    let counts_ok = c_counts == EXPECTED_COUNTS && x_counts == EXPECTED_COUNTS;
    if verbose {
        println!("counts match frozen P1: {counts_ok}");
    }

    // Zeta chain on C's counts (P_X = P_J is checked by the count match above).
    let z = zeta_from_counts(
        P as i128,
        [
            c_counts[0] as i128,
            c_counts[1] as i128,
            c_counts[2] as i128,
        ],
    );
    if verbose {
        println!("s = {:?}", z.s);
        println!("e = {:?}", z.e);
        println!("L = {:?}", z.l);
        println!("#J(F_{P}) = #Jac(X)(F_{P}) = {} (frozen: {})", z.order, EXPECTED_J_ORDER);
    }
    let zeta_ok = z.s == [7, -57, 355] && z.l == EXPECTED_L && z.order == EXPECTED_J_ORDER;
    if verbose {
        println!("zeta matches frozen P1: {zeta_ok}");
    }

    // Primality of #J (the toy gate needs a prime-order group; trial division,
    // order ~ 10^5).
    let n = z.order;
    let mut prime = n > 1;
    let mut d = 2i128;
    while d * d <= n {
        if n % d == 0 {
            prime = false;
            break;
        }
        d += 1;
    }
    if verbose {
        println!("#J prime: {prime}");
    }

    counts_ok && zeta_ok && prime
}

fn verify_p47() {
    if verify_p47_run(true) {
        println!("VERIFY-P47: PASS (native chain reproduces the frozen P1 receipt)");
    } else {
        println!("VERIFY-P47: FAIL");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn verify_p47_passes() {
        assert!(verify_p47_run(false));
    }

    #[test]
    fn counts_are_individually_pinned() {
        // Separate pins so a future regression localises to one side.
        let pf = PrimeField::new(P);
        let fld = SmallExt::new(&pf, 1);
        let f: Vec<El3> = C_F.iter().map(|&c| fld.from_u64(c)).collect();
        assert_eq!(count_hyperelliptic(&fld, &f), EXPECTED_COUNTS[0]);
        assert_eq!(count_quartic_fibre(&fld, &x_terms()), EXPECTED_COUNTS[0]);
    }
}

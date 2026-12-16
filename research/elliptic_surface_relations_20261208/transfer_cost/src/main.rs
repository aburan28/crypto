//! Asymptotic cost of the elliptic-surface Ulmer lane's own reference.
//!
//! Every fiber of the lane's panel has embedding degree exactly four
//! (`ulmer_trace/pairing_transfer.cpp` measures it by search), so the
//! discrete logarithm in its order-`r` subgroup transfers into
//! `mu_r ⊂ F_(p^4)*`. This tool prices that destination against the
//! square-root baseline the lane's entries compare against, and reports
//! the size at which the transfer overtakes it.
//!
//! ## Model
//!
//! * transfer: the discrete logarithm in `F_(p^k)*` with `k = 4`, at the
//!   general number field sieve estimate
//!   `ln L_N[1/3, c] = c (ln N)^{1/3} (ln ln N)^{2/3}`, with `N = p^k` and
//!   `c = (64/9)^{1/3}` — the constant `docs/cost-to-break/gen_table.rs`
//!   already uses for finite-field discrete logarithms. The constant is a
//!   command-line parameter so a different analysis can be substituted.
//! * baseline: Pollard rho on the order-`r` subgroup at the repository's
//!   flat `S ≈ 1.3`, that is `1.3 * sqrt(r)` group operations.
//! * subgroup: `r = p / cofactor`. The lane's toy panel runs at cofactor
//!   about eight (`#E(F_p) = 8r` on most rows), so the cofactor is swept
//!   rather than fixed.
//!
//! The pairing overhead that `ulmer_trace/pairing_transfer.cpp` measures —
//! Miller loops and the final exponentiation — is polynomial in `log p` and
//! is deliberately not included here. It dominates at toy sizes, which is
//! why the measured panel ratio is large, and it is negligible against an
//! `L(1/3)` destination at cryptographic sizes. The two numbers answer
//! different questions and must not be compared directly.
//!
//! This is a model, not a measurement. Every figure it prints is an
//! estimate from the stated constants, and the repository's rules on
//! transfer prices apply: it is a lead, never a measured speedup.

use std::f64::consts::LN_2;

/// `c` in `ln L_N[1/3, c]`. `(64/9)^{1/3}` by default.
fn nfs_constant(c: f64, field_bits: f64) -> f64 {
    c * (field_bits * LN_2).powf(1.0 / 3.0) * (field_bits * LN_2).ln().powf(2.0 / 3.0)
}

/// log2 of the transfer cost for a field of `field_bits` bits.
fn log2_transfer(c: f64, field_bits: f64) -> f64 {
    nfs_constant(c, field_bits) / LN_2
}

/// log2 of the rho baseline for a subgroup of `log2_r` bits.
fn log2_rho(log2_r: f64) -> f64 {
    1.3f64.log2() + 0.5 * log2_r
}

/// Smallest `log2 p` at which the transfer is cheaper than rho, for the
/// given embedding degree and cofactor. Bisection on a monotone difference.
fn crossover(c: f64, k: f64, log2_cofactor: f64) -> f64 {
    let mut lo = 8.0f64;
    let mut hi = 4096.0f64;
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        let transfer = log2_transfer(c, k * mid);
        let rho = log2_rho(mid - log2_cofactor);
        if transfer < rho {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    0.5 * (lo + hi)
}

fn main() {
    let mut c = (64.0f64 / 9.0).powf(1.0 / 3.0);
    let mut k = 4.0f64;
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--nfs-constant" => {
                c = args[i + 1].parse().expect("--nfs-constant takes a float");
                i += 2;
            }
            "--embedding-degree" => {
                k = args[i + 1].parse().expect("--embedding-degree takes a float");
                i += 2;
            }
            other => {
                eprintln!("usage: transfer_cost [--nfs-constant C] [--embedding-degree K]");
                eprintln!("unknown argument: {other}");
                std::process::exit(2);
            }
        }
    }

    println!("model: k = {k}, c = {c:.6}, rho = 1.3*sqrt(r), r = p/cofactor");
    println!();
    println!("crossover, by cofactor:");
    println!("{:<10} {:<12} {:<12} {:<14}", "cofactor", "log2 p", "log2 r", "field bits");
    for cofactor in [1.0f64, 2.0, 4.0, 8.0, 16.0, 32.0] {
        let lc = cofactor.log2();
        let x = crossover(c, k, lc);
        println!(
            "{:<10.0} {:<12.1} {:<12.1} {:<14.0}",
            cofactor,
            x,
            x - lc,
            k * x
        );
    }
    println!();
    println!("cost by size, cofactor 8 (the lane's toy panel runs at cofactor about 8):");
    println!(
        "{:<8} {:<8} {:<11} {:<12} {:<10} {:<9}",
        "log2 p", "log2 r", "field bits", "transfer", "rho", "winner"
    );
    for bits in [64.0f64, 96.0, 112.0, 120.0, 128.0, 136.0, 160.0, 192.0, 224.0, 256.0, 384.0, 512.0] {
        let log2_r = bits - 3.0;
        let transfer = log2_transfer(c, k * bits);
        let rho = log2_rho(log2_r);
        let regime = if k * bits >= 512.0 { "" } else { "  (estimate not operative)" };
        println!(
            "{:<8.0} {:<8.1} {:<11.0} {:<12.1} {:<10.1} {:<9}{}",
            bits,
            log2_r,
            k * bits,
            transfer,
            rho,
            if transfer < rho { "transfer" } else { "rho" },
            regime
        );
    }
    println!();
    println!(
        "At the lane's toy panel size (log2 p about 9.8, r = 113) the field is about 40 bits and"
    );
    println!("the L(1/3) estimate is not the operative algorithm; the measured panel ratio in");
    println!("ulmer_trace/transfer.expected is pairing overhead, not this model.");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_constant_is_the_repository_constant() {
        let c = (64.0f64 / 9.0).powf(1.0 / 3.0);
        assert!((c - 1.922_999_427_0).abs() < 1e-9, "c = {c}");
    }

    #[test]
    fn l_gnfs_matches_the_documented_formula() {
        // ln L_N[1/3, c] = c (ln N)^{1/3} (ln ln N)^{2/3} at N = 2^1024.
        let bits = 1024.0f64;
        let c = (64.0f64 / 9.0).powf(1.0 / 3.0);
        let ln_n = bits * LN_2;
        let expected = c * ln_n.powf(1.0 / 3.0) * ln_n.ln().powf(2.0 / 3.0);
        assert!((nfs_constant(c, bits) - expected).abs() < 1e-9);
        // and its log2 value at that size, pinned to a tenth of a bit.
        assert!((log2_transfer(c, bits) - 86.8).abs() < 0.05);
    }

    #[test]
    fn transfer_cost_grows_with_field_size() {
        let c = (64.0f64 / 9.0).powf(1.0 / 3.0);
        let mut last = 0.0;
        for bits in [256.0f64, 512.0, 1024.0, 2048.0] {
            let v = log2_transfer(c, bits);
            assert!(v > last, "not monotone at {bits} bits");
            last = v;
        }
    }

    #[test]
    fn rho_baseline_matches_the_flat_s_constant() {
        // S = 1.3 at r = 2^256.
        assert!((log2_rho(256.0) - (1.3f64.log2() + 128.0)).abs() < 1e-9);
    }

    #[test]
    fn crossover_is_where_the_two_arms_meet() {
        let c = (64.0f64 / 9.0).powf(1.0 / 3.0);
        let x = crossover(c, 4.0, 0.0);
        // At the crossover the two arms agree to within the bisection width.
        let transfer = log2_transfer(c, 4.0 * x);
        let rho = log2_rho(x);
        assert!((transfer - rho).abs() < 1e-6, "x = {x}, {transfer} vs {rho}");
        // and the published value for cofactor 1 is stable.
        assert!((x - 126.4).abs() < 0.1, "x = {x}");
    }

    #[test]
    fn a_larger_cofactor_moves_the_crossover_up() {
        let c = (64.0f64 / 9.0).powf(1.0 / 3.0);
        let mut last = 0.0;
        for cofactor in [1.0f64, 2.0, 4.0, 8.0, 16.0] {
            let x = crossover(c, 4.0, cofactor.log2());
            assert!(x > last, "not monotone at cofactor {cofactor}");
            last = x;
        }
    }
}

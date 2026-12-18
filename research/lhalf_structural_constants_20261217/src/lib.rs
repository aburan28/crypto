//! Concrete constants of the `L[1/2]` ECDLP construction of Kiltz (2026),
//! *ECDLP in L[1/2, 2] Time* (hexagon `2612.03048v1`), and the bit length at
//! which its time bound is below rho once they are counted.
//!
//! The time bound is `T = D* Y^alpha n^{d/2}` with `D* = 2^{O(sqrt n)}`.
//! `O(sqrt n)` hides constants that the construction fixes as numbers. This
//! crate computes them from the paper's own statements, exactly where they
//! fit in 128 bits ([`ledger`]), and evaluates the crossover with rho under
//! three readings of how they enter `D*` ([`crossover`]).
//!
//! Nothing here is a theorem. Each constant cites the statement it is read
//! from, and the readings are named so that a different one can be priced.

/// The fixed data of the embedding: `g0 = dim A = 4`, `N = 4`.
pub const G0: u64 = 4;
/// `N`, the level of the line bundle.
pub const N: u64 = 4;
/// `b = N^{g0}`: the number of coordinates of `F`.
pub const B: u64 = 256;
/// `a* = 49`, the monomial degree of Lemma 5.1.
pub const A_STAR: u64 = 49;

/// `n!`.
pub fn factorial(n: u64) -> u128 {
    (1..=n).fold(1u128, |acc, k| acc * k as u128)
}

/// `x^e`, exact; panics on overflow above `2^128`.
pub fn pow_u128(x: u128, e: u32) -> u128 {
    (0..e).fold(1u128, |acc, _| {
        acc.checked_mul(x).expect("overflow in 2^128")
    })
}

/// `log2(x)` for a `u128`.
pub fn log2_u128(x: u128) -> f64 {
    let leading = 128 - x.leading_zeros();
    if leading <= 53 {
        (x as f64).log2()
    } else {
        let shift = leading - 53;
        ((x >> shift) as f64).log2() + shift as f64
    }
}

/// Every constant, with `log2` where the number does not fit.
#[derive(Clone, Debug, PartialEq)]
pub struct Ledger {
    /// `delta = g0! N^{g0}`, the degree of the finite projection (Section 4).
    pub delta: u128,
    /// `Jmax = N (delta + a* + g0 + 5)` of (5.4).
    pub j_max: u128,
    /// The bound of (5.4): `m0 > g0! Jmax^{g0}`. The least prime above it is
    /// not computed; this is the bound.
    pub m0_bound: u128,
    pub log2_m0_bound: f64,
    /// Rank of the two-sum addition tensor (5.1): `(2N)^{2 g0}`.
    pub rank_two_sum: u128,
    /// `det((a* + 1) I3 + 11^T)`: eigenvalues `a* + 1` twice, `a* + 4` once.
    pub det_triple: u128,
    /// Rank of the triple-sum tensor (5.3): `N^{3 g0} det(...) ^{g0}`.
    pub rank_triple: u128,
    /// `L0 = N m0^2` with `m0` at its bound: the level of the theta constants
    /// of Section 10.2.
    pub log2_l0: f64,
    /// `L0^{g0}`: the number of theta constants.
    pub log2_theta_constants: f64,
    /// Rank of the auxiliary torsion algebra (23.4): `(m^2 - 1)^2`, `m >= m0`.
    pub log2_torsion_algebra: f64,
}

/// The constants from the paper's statements.
pub fn ledger() -> Ledger {
    // delta = g0! N^{g0} = 24 * 256 = 6144.
    let delta = factorial(G0) * pow_u128(N as u128, G0 as u32);
    // Jmax = N (delta + a* + g0 + 5) = 4 * 6202 = 24808.
    let j_max = N as u128 * (delta + A_STAR as u128 + G0 as u128 + 5);
    // m0 > g0! Jmax^{g0} = 24 * 24808^4.
    let m0_bound = factorial(G0) * pow_u128(j_max, G0 as u32);
    // (2N)^{2 g0} = 8^8.
    let rank_two_sum = pow_u128(2 * N as u128, (2 * G0) as u32);
    // det((a*+1) I3 + 11^T) = (a*+1)^2 (a*+4).
    let det_triple = (A_STAR as u128 + 1).pow(2) * (A_STAR as u128 + 4);
    // N^{3 g0} det^{g0} = 4^12 * 132500^4.
    let rank_triple = pow_u128(N as u128, (3 * G0) as u32) * pow_u128(det_triple, G0 as u32);
    let log2_m0 = log2_u128(m0_bound);
    // L0 = N m0^2; the theta constants are indexed by (Z/L0Z)^{g0}, so there are L0^{g0}.
    let log2_l0 = (N as f64).log2() + 2.0 * log2_m0;
    let log2_theta = G0 as f64 * log2_l0;
    // (m^2 - 1)^2 ~ m^4 with m >= m0.
    let log2_torsion = 4.0 * log2_m0;
    Ledger {
        delta,
        j_max,
        m0_bound,
        log2_m0_bound: log2_m0,
        rank_two_sum,
        det_triple,
        rank_triple,
        log2_l0,
        log2_theta_constants: log2_theta,
        log2_torsion_algebra: log2_torsion,
    }
}

/// How the fixed constants enter `D*`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Reading {
    /// Only the auxiliary torsion algebra: `log2 D* >= 4 log2 m0`.
    Torsion,
    /// The entries of the two addition tensors as indeterminates of the
    /// interpolation, one monomial of degree at most one each:
    /// `log2 D* >= log2 rank_triple`.
    TensorRank,
    /// The monomials of degree at most two in `v` entries, `v (v + 1) / 2`:
    /// `log2 D* >= 2 log2 v - 1`. The degree bound `D1` of Section 9 is far
    /// larger than two at any `n`, so this is a floor.
    MonomialsDegreeTwo,
}

impl Reading {
    pub fn log2_d_star(&self, l: &Ledger) -> f64 {
        match self {
            Reading::Torsion => l.log2_torsion_algebra,
            Reading::TensorRank => log2_u128(l.rank_triple),
            Reading::MonomialsDegreeTwo => 2.0 * log2_u128(l.rank_triple) - 1.0,
        }
    }
}

/// The leading term `alpha n / d + d log2(2 + n/d + log2 n)`, minimized over
/// the integer `d`, with `C0 = 1`: the part of Appendix J that does not
/// depend on the fixed constants.
pub fn leading(n: u64, alpha: f64) -> (u64, f64) {
    let nf = n as f64;
    let mut best = (1u64, f64::INFINITY);
    for d in 1..=(nf.sqrt() * 2.0) as u64 {
        let s = nf / d as f64;
        let cost = alpha * s + d as f64 * (2.0 + s + nf.log2()).log2();
        if cost < best.1 {
            best = (d, cost);
        }
    }
    best
}

/// log2 of the bound under a reading: `log2 D* + leading`.
pub fn log2_bound(n: u64, alpha: f64, reading: Reading) -> f64 {
    reading.log2_d_star(&ledger()) + leading(n, alpha).1
}

/// The least `n` on `lo, lo + step, ...` with the bound below `n / 2`.
pub fn crossover(alpha: f64, reading: Reading, lo: u64, step: u64, hi: u64) -> Option<u64> {
    (lo..=hi)
        .step_by(step as usize)
        .find(|&n| log2_bound(n, alpha, reading) < n as f64 / 2.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_fixed_data() {
        assert_eq!(factorial(4), 24);
        assert_eq!(pow_u128(4, 4), 256);
        assert_eq!(B, 256);
    }

    #[test]
    fn the_constants_match_the_paper() {
        let l = ledger();
        assert_eq!(l.delta, 6144, "delta = 4! 4^4");
        assert_eq!(l.j_max, 24808, "Jmax = 4 (6144 + 49 + 4 + 5)");
        assert_eq!(l.m0_bound, 24 * 24808u128.pow(4));
        assert_eq!(l.rank_two_sum, 8u128.pow(8));
        assert_eq!(l.rank_two_sum, 16_777_216);
        assert_eq!(l.det_triple, 132_500, "50^2 * 53");
        assert_eq!(l.rank_triple, 4u128.pow(12) * 132_500u128.pow(4));
        // The determinant by its eigenvalues, and directly.
        let direct: i128 = {
            // det(50 I + J) for the 3x3 all-ones J.
            let m = [[51i128, 1, 1], [1, 51, 1], [1, 1, 51]];
            m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
                - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
        };
        assert_eq!(direct as u128, l.det_triple);
        println!("delta = {}", l.delta);
        println!("Jmax = {}", l.j_max);
        println!("m0 bound = {} (log2 = {:.2})", l.m0_bound, l.log2_m0_bound);
        println!("rank, two-sum tensor = 2^{:.0}", log2_u128(l.rank_two_sum));
        println!(
            "rank, triple-sum tensor = 2^{:.2}",
            log2_u128(l.rank_triple)
        );
        println!(
            "L0 = 2^{:.1}; theta constants = 2^{:.0}",
            l.log2_l0, l.log2_theta_constants
        );
        println!("torsion algebra rank = 2^{:.0}", l.log2_torsion_algebra);
        assert!(l.m0_bound > 9_000_000_000_000_000_000 && l.m0_bound < 9_200_000_000_000_000_000);
        assert!(l.log2_m0_bound > 62.9 && l.log2_m0_bound < 63.1);
        assert!(log2_u128(l.rank_triple) > 92.0 && log2_u128(l.rank_triple) < 92.2);
    }

    #[test]
    fn leading_term_reproduces_two_sqrt_of_two_n_log_n() {
        for n in [1024u64, 4096, 16384] {
            let (_, c2) = leading(n, 2.0);
            let x = (n as f64 * (n as f64).log2()).sqrt();
            assert!(c2 > 1.9 * x && c2 < 2.3 * x, "n={n}: {c2} vs {x}");
            let (_, c1) = leading(n, 1.0);
            assert!(c1 < c2);
        }
    }

    #[test]
    fn the_crossover_under_each_reading() {
        println!("| reading | log2 D* at least | alpha = 2 | alpha = 1 |");
        println!("|:--|--:|--:|--:|");
        let l = ledger();
        for reading in [
            Reading::Torsion,
            Reading::TensorRank,
            Reading::MonomialsDegreeTwo,
        ] {
            let cells: Vec<String> = [2.0f64, 1.0]
                .iter()
                .map(|&a| match crossover(a, reading, 64, 16, 1 << 20) {
                    Some(n) => format!("{n}"),
                    None => "none below 2^20".to_string(),
                })
                .collect();
            println!(
                "| {reading:?} | {:.0} | {} | {} |",
                reading.log2_d_star(&l),
                cells[0],
                cells[1]
            );
        }
        // Larger floor, later crossover.
        let c = |r: Reading| crossover(2.0, r, 64, 16, 1 << 20).expect("a crossover");
        assert!(c(Reading::TensorRank) < c(Reading::MonomialsDegreeTwo));
        assert!(c(Reading::MonomialsDegreeTwo) < c(Reading::Torsion));
        // Without the constants the leading term alone is below rho much sooner.
        let bare = (64..1u64 << 20)
            .step_by(16)
            .find(|&n| leading(n, 2.0).1 < n as f64 / 2.0);
        println!(
            "| leading term only | 0 | {:?} | {:?} |",
            bare,
            (64..1u64 << 20)
                .step_by(16)
                .find(|&n| leading(n, 1.0).1 < n as f64 / 2.0)
        );
        assert!(bare.unwrap() < c(Reading::Torsion));
        // The bound at 256 bits under each reading.
        for reading in [
            Reading::Torsion,
            Reading::TensorRank,
            Reading::MonomialsDegreeTwo,
        ] {
            let b = log2_bound(256, 2.0, reading);
            println!("n = 256, {reading:?}, alpha = 2: log2 T >= {b:.0} against rho 128");
            assert!(b > 128.0);
        }
    }
}

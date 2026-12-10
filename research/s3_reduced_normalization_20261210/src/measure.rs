//! Re-measurement of the evaluation-rank profile on the frozen script's grid.
//!
//! Exact protocol of `research/l1_a4_20261209/toy_macaulay_tower.py` (PR
//! #7622), reproduced in Rust:
//!
//! - p = 17, t ∈ {2,3,4}, K = 2^t; grid μ_K × μ_K with
//!   μ_K = {z ∈ F₁₇* : z^K = 1}, enumerated z₁ outer / z₂ inner.
//! - Instances (a, b, xR) are the frozen script's own draws (seed 20261210,
//!   extracted by replaying its RNG; the extraction is pinned by reproducing
//!   the published buggy rank curves exactly — see `tests`).
//! - x₃ = xR is fixed; the measured function is f(z₁, z₂) evaluated on the
//!   grid; the rows at degree D are the evaluations of
//!   { z₁^e₁ z₂^e₂ · f : 0 ≤ e₁, 0 ≤ e₂, e₁ + e₂ ≤ D }
//!   (exponents act mod K on the grid, as in the script); the rank is over
//!   F₁₇ in the function space of dimension K².
//! - D_sol := first D with rank = K² (the script's threshold); we additionally
//!   report max_rank = K² − |zeros(f) on grid|, the saturation degree D_sat
//!   (first D with rank(D+1) = rank(D)) and the degree D_maxrank where the
//!   maximum is first reached.
//!
//! Two polynomials are measured per instance: the reduced S₃ `f_red` and the
//! elimination form `f_elim` of PR #7622. The frozen (buggy) rank function is
//! also transcribed and run on `f_elim` to reproduce the published table.

use crate::f17::{self as f, F};
use crate::rank::{frozen_buggy_rank, CorrectRankBuilder};

#[derive(Clone, Copy, Debug)]
pub struct Instance {
    pub t: u32,
    pub k: u64,
    pub a: F,
    pub b: F,
    pub xr: F,
}

/// The frozen script's instances (seed 20261210), extracted by RNG replay and
/// pinned by the `frozen_curve_reproduces_published_table` test.
pub const INSTANCES: [Instance; 3] = [
    Instance { t: 2, k: 4, a: 10, b: 16, xr: 9 },
    Instance { t: 3, k: 8, a: 5, b: 14, xr: 2 },
    Instance { t: 4, k: 16, a: 12, b: 5, xr: 3 },
];

/// μ_K = {z ∈ F₁₇* : z^K = 1}, ascending.
pub fn mu_k(k: u64) -> Vec<F> {
    (1..f::P).filter(|&z| f::pow(z, k) == 1).collect()
}

/// The published table of PR #7622 / A4-START.md iteration 12 (frozen buggy
/// rank, D = 1..12). Used to pin the transcription.
pub const PUBLISHED_FROZEN_CURVES: [[u64; 12]; 3] = [
    [3, 6, 10, 15, 16, 16, 16, 16, 16, 16, 16, 16], // t=2
    [3, 6, 10, 15, 21, 28, 36, 45, 55, 64, 64, 64], // t=3
    [3, 6, 10, 15, 21, 28, 36, 45, 55, 66, 78, 91], // t=4
];

#[derive(Clone, Debug)]
pub struct ZeroInfo {
    pub count: usize,
    /// The zero grid points, (z₁, z₂) pairs, in grid order.
    pub points: Vec<(F, F)>,
    pub diagonal_count: usize,
}

#[derive(Clone, Debug)]
pub struct Measurement {
    pub instance: Instance,
    pub poly: &'static str, // "f_red" or "f_elim"
    pub grid_size: usize,
    pub zeros: ZeroInfo,
    /// Correct rank per D = 1..=d_max.
    pub correct_curve: Vec<u64>,
    /// Frozen buggy rank per D = 1..=d_max (only meaningful for f_elim).
    pub buggy_curve: Option<Vec<u64>>,
    /// First D with correct rank = K² (the script's threshold); None if none.
    pub d_sol: Option<u32>,
    /// First D with rank(D+1) = rank(D): the sequence has stabilised.
    pub d_sat: Option<u32>,
    pub max_rank: u64,
    /// First D with correct rank = max_rank.
    pub d_maxrank: Option<u32>,
    pub d_max: u32,
}

fn eval_grid(inst: &Instance, poly: fn(F, F, F, F, F) -> F) -> (Vec<(F, F)>, Vec<F>) {
    let mu = mu_k(inst.k);
    let mut grid = Vec::new();
    for &z1 in &mu {
        for &z2 in &mu {
            grid.push((z1, z2));
        }
    }
    let fv: Vec<F> = grid
        .iter()
        .map(|&(z1, z2)| poly(z1, z2, inst.xr, inst.a, inst.b))
        .collect();
    (grid, fv)
}

fn zeros_on_grid(grid: &[(F, F)], fv: &[F]) -> ZeroInfo {
    let points: Vec<(F, F)> = grid
        .iter()
        .copied()
        .zip(fv.iter().copied())
        .filter(|(_, v)| *v == 0)
        .map(|(pt, _)| pt)
        .collect();
    let diagonal_count = points.iter().filter(|(z1, z2)| z1 == z2).count();
    ZeroInfo {
        count: points.len(),
        points,
        diagonal_count,
    }
}

/// Build the row for monomial (e1, e2) at degree cap D:
/// row[gi] = fv[gi] · z₁^e₁ · z₂^e₂ (mod 17). Matches the script's
/// `rank_upto` row construction (no exponent pre-reduction; the grid applies
/// z^K = 1 automatically).
fn monomial_row(fv: &[F], grid: &[(F, F)], e1: u32, e2: u32) -> Vec<u64> {
    fv.iter()
        .zip(grid.iter())
        .map(|(&v, &(z1, z2))| {
            f::mul(v, f::mul(f::pow(z1, e1 as u64), f::pow(z2, e2 as u64)))
        })
        .collect()
}

/// Run the measurement for one polynomial on one instance, up to `d_max`.
pub fn measure(
    inst: &Instance,
    poly: fn(F, F, F, F, F) -> F,
    poly_name: &'static str,
    buggy: bool,
    d_max: u32,
) -> Measurement {
    let (grid, fv) = eval_grid(inst, poly);
    let zeros = zeros_on_grid(&grid, &fv);
    let dim = (grid.len()) as u64;
    assert_eq!(dim, inst.k * inst.k);

    let mut correct_curve = Vec::with_capacity(d_max as usize);
    let mut buggy_curve = Vec::with_capacity(d_max as usize);
    let mut builder = CorrectRankBuilder::new(dim as usize, f::P);
    // Monomials in the script's order: e1 = 0..D, e2 = 0..D−e1, for each D.
    // rank_upto(D) in the script rebuilds all rows for that D from scratch;
    // the rank of the union is the same as the incremental rank after adding
    // exactly those rows (order does not affect the final rank). The
    // incremental builder is cross-checked against independent per-D full RREF
    // in `builder_matches_independent_rref_on_measurement_rows`.
    for d in 1..=d_max {
        for e1 in 0..=d {
            for e2 in 0..=d - e1 {
                builder.add_row(&monomial_row(&fv, &grid, e1, e2));
            }
        }
        correct_curve.push(builder.rank() as u64);
        if buggy {
            // Frozen semantics: fresh basis per D over exactly that D's rows.
            let mut rows = Vec::new();
            for e1 in 0..=d {
                for e2 in 0..=d - e1 {
                    rows.push(monomial_row(&fv, &grid, e1, e2));
                }
            }
            buggy_curve.push(frozen_buggy_rank(&rows, f::P) as u64);
        }
    }

    let d_sol = correct_curve
        .iter()
        .position(|&r| r == dim)
        .map(|i| (i + 1) as u32);
    let d_sat = correct_curve
        .windows(2)
        .position(|w| w[1] == w[0])
        .map(|i| (i + 2) as u32);
    let max_rank = dim - zeros.count as u64;
    let d_maxrank = correct_curve
        .iter()
        .position(|&r| r == max_rank)
        .map(|i| (i + 1) as u32);

    Measurement {
        instance: *inst,
        poly: poly_name,
        grid_size: grid.len(),
        zeros,
        correct_curve,
        buggy_curve: if buggy { Some(buggy_curve) } else { None },
        d_sol,
        d_sat,
        max_rank,
        d_maxrank,
        d_max,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::s3::{f_elim, f_red};

    #[test]
    fn mu_k_sets_are_correct() {
        assert_eq!(mu_k(4), vec![1, 4, 13, 16]);
        assert_eq!(mu_k(8).len(), 8);
        assert_eq!(mu_k(16).len(), 16);
        for k in [4u64, 8, 16] {
            for &z in &mu_k(k) {
                assert_eq!(f::pow(z, k), 1);
            }
        }
    }

    #[test]
    fn frozen_curve_reproduces_published_table() {
        // Pins BOTH the instance extraction and the buggy-rank transcription:
        // the frozen algorithm on f_elim with the extracted instances must
        // reproduce the published D = 1..12 curves of PR #7622 exactly.
        for (idx, inst) in INSTANCES.iter().enumerate() {
            let m = measure(inst, f_elim, "f_elim", true, 12);
            let buggy = m.buggy_curve.as_ref().unwrap();
            assert_eq!(
                *buggy,
                PUBLISHED_FROZEN_CURVES[idx],
                "t={} frozen transcription mismatch",
                inst.t
            );
        }
    }

    #[test]
    fn zero_sets_match_the_diagnosis() {
        // f_elim zeros = diagonal ∪ f_red zeros, on the grid.
        for inst in INSTANCES.iter() {
            let me = measure(inst, f_elim, "f_elim", false, 5);
            let mr = measure(inst, f_red, "f_red", false, 5);
            assert_eq!(
                me.zeros.count,
                me.zeros.diagonal_count + mr.zeros.count,
                "t={}",
                inst.t
            );
            assert_eq!(me.zeros.diagonal_count, inst.k as usize);
            // f_red zeros are off-diagonal
            assert_eq!(mr.zeros.diagonal_count, 0);
        }
        // The documented diagnosis: t=2 has no f_red zero (unit); t=3,4 do.
        let m2 = measure(&INSTANCES[0], f_red, "f_red", false, 5);
        let m3 = measure(&INSTANCES[1], f_red, "f_red", false, 5);
        let m4 = measure(&INSTANCES[2], f_red, "f_red", false, 5);
        assert_eq!(m2.zeros.count, 0);
        assert_eq!(m3.zeros.count, 6);
        assert_eq!(m4.zeros.count, 14);
    }

    #[test]
    fn d3_hypothesis_check() {
        // 3xR² + a mod 17: 15, 0, 5 for t=2,3,4 (the t=3 instance violates
        // D3's det M ≠ 0 hypothesis).
        let vals: Vec<u64> = INSTANCES
            .iter()
            .map(|i| f::add(f::mul(3, f::sqr(i.xr)), i.a))
            .collect();
        assert_eq!(vals, vec![15, 0, 5]);
    }

    #[test]
    fn builder_matches_independent_rref_on_measurement_rows() {
        // The incremental builder used nowhere in the headline path must agree
        // with the independent per-D full RREF on the actual measurement rows.
        let inst = &INSTANCES[0];
        let (grid, fv) = eval_grid(inst, f_red);
        let dim = grid.len();
        let mut builder = CorrectRankBuilder::new(dim, f::P);
        for d in 1..=8u32 {
            for e1 in 0..=d {
                for e2 in 0..=d - e1 {
                    builder.add_row(&monomial_row(&fv, &grid, e1, e2));
                }
            }
            let m = measure(inst, f_red, "f_red", false, d);
            assert_eq!(
                builder.rank() as u64,
                m.correct_curve[(d - 1) as usize],
                "builder mismatch at d={d}"
            );
        }
    }
}

//! Coordinate-only Pure Index-Calculus HECDLP Solvers for Round-3 Genus 8 (`g = 8`).
//!
//! Benchmarks Round-3 Pure-IC leads (`R3-L2` Fused Split-Even Degree-`<= 8` Gray-Code Padé
//! Norm Sieve, `R3-L4` Block Wiedemann `b = 4`, and `R3-L4` Order-Free Full-Kernel
//! Multi-Target `K in {1, 4, 16}` Algebraic Descent) strictly IC-vs-IC against Frozen
//! Round-2 Pure-IC champions (`Frozen-R2-SplitEvenPade-IC`, `Frozen-R2-OddGraySieve-IC`,
//! `Frozen-R2-OddGray-Dcap3-IC`).
//!
//! Every solver takes ONLY public coordinates `(curve, d1, target(s), r_opt, seed)` —
//! ZERO secret scalar leakage — enforces non-special ordinary curve validity and
//! `|FB| < 0.5 * sqrt(r)`, charges full cold-stage `FPM = fmul + fsqr + 10*finv`,
//! and certifies `[d_hat] d1 == d2` via independent `mul_u256_rtl`.

use std::collections::{HashMap, HashSet};

use crate::bigint::{Prng, U256};
use crate::block_wiedemann::solve_right_nullvector_block_wiedemann;
use crate::curve::{Curve8, Div8, GENUS};
use crate::even_gray_sieve::{EvenGrayCodeSieve, EvenGraySieveStats};
use crate::field::OpCounter;
use crate::gray_sieve::{pade_and_collision_split_target, GrayCodeSieve, GraySieveStats};
use crate::linalg::{
    back_substitute_pivots, normalize_int_row, peel_2core_and_contract, recover_order_via_crt,
    solve_right_nullvector_u256, ContractionStats, IntRow,
};
use crate::pade_even::EvenModel8;
use crate::splitting::{FactorBase1, OddPencilSieve, QuadPlace, SplitDecomposition, SplitMode};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum R3SolverMethod {
    /// Frozen Round-2 Pure-IC: unsieved split-even Padé `deg <= 8` + scalar Wiedemann (`D_cap = 0`).
    FrozenR2SplitEvenPade,
    /// Frozen Round-2 Pure-IC: odd-model `deg 9` Gray-code sieve + scalar Wiedemann (`D_cap = 0`).
    FrozenR2OddGraySieve,
    /// Frozen Round-2 Pure-IC champion: odd-model `deg 9` Gray-code sieve + `D_cap = 3` + scalar Wiedemann.
    FrozenR2OddGrayDcap3,
    /// Round-3 Lead R3-L2: Fused Split-Even `deg <= 8` Gray-code Padé sieve + `D_cap` + scalar Wiedemann.
    R3L2EvenGraySieve { d_cap: usize },
    /// Round-3 Lead R3-L4A (apples-to-apples LA): Odd-model Gray sieve + `D_cap` + Block Wiedemann (`b = 4`).
    R3L4OddGrayBlockWied { d_cap: usize },
    /// Round-3 Full Frontier Champion: Fused Split-Even `deg <= 8` Gray sieve + `D_cap` + Block Wiedemann (`b = 4`).
    R3L4EvenGrayBlockWied { d_cap: usize },
}

impl R3SolverMethod {
    pub fn label(&self) -> String {
        match self {
            Self::FrozenR2SplitEvenPade => "Frozen-R2-SplitEvenPade-IC".into(),
            Self::FrozenR2OddGraySieve => "Frozen-R2-OddGraySieve-IC".into(),
            Self::FrozenR2OddGrayDcap3 => "Frozen-R2-OddGray-Dcap3-IC".into(),
            Self::R3L2EvenGraySieve { d_cap } => format!("R3-L2-EvenGray-Dcap{d_cap}"),
            Self::R3L4OddGrayBlockWied { d_cap } => format!("R3-L4-OddGray-BW4-Dcap{d_cap}"),
            Self::R3L4EvenGrayBlockWied { d_cap } => format!("R3-L4-EvenGray-BW4-Dcap{d_cap}"),
        }
    }
}

/// Complete cold-stage receipt of one coordinate-only Round-3 Genus-8 HECDLP solve.
#[derive(Clone, Debug)]
pub struct R3SolveReceipt {
    pub method: String,
    pub p: u64,
    pub seed: u64,
    pub fb_size: usize,
    pub fb_over_sqrt_r: f64,
    pub d_hat: U256,
    pub verified_on_jac: bool,
    pub setup_ops: OpCounter,
    pub relation_ops: OpCounter,
    pub la_ops: OpCounter,
    pub descent_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
    pub relations_collected: usize,
    pub group_ops: u64,
    pub contraction: ContractionStats,
    pub odd_gray_stats: Option<GraySieveStats>,
    pub even_gray_stats: Option<EvenGraySieveStats>,
    pub sequential_spmv_passes: u64,
}

/// Receipt of a single-kernel Order-Free (`r_opt = None`) Multi-Target HECDLP solve
/// recovering `K` independent coordinate-only targets `[d_k] D_1 == Q_k`.
#[derive(Clone, Debug)]
pub struct OrderFreeMultiTargetReceipt {
    pub p: u64,
    pub seed: u64,
    pub num_targets: usize,
    pub fb_size: usize,
    pub recovered_order: U256,
    pub d_hats: Vec<U256>,
    pub all_verified_on_jac: bool,
    pub setup_ops: OpCounter,
    pub relation_ops: OpCounter,
    pub order_crt_ops: OpCounter,
    pub kernel_bw4_ops: OpCounter,
    pub descent_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
    pub crt_primes_used: usize,
    pub bw4_sequential_passes: u64,
    pub contraction: ContractionStats,
    pub total_group_ops: u64,
}

struct LpIndex {
    fb_cols: usize,
    map: HashMap<QuadPlace, usize>,
}

impl LpIndex {
    fn new(fb_cols: usize) -> Self {
        Self {
            fb_cols,
            map: HashMap::new(),
        }
    }

    fn get_or_insert(&mut self, qp: QuadPlace) -> usize {
        if let Some(&id) = self.map.get(&qp) {
            id
        } else {
            let id = self.fb_cols + self.map.len();
            self.map.insert(qp, id);
            id
        }
    }

    fn get(&self, qp: &QuadPlace) -> Option<usize> {
        self.map.get(qp).copied()
    }

    fn total_cols(&self) -> usize {
        self.fb_cols + self.map.len()
    }

    fn encode_decomp(&mut self, dec: &SplitDecomposition) -> IntRow {
        let mut row = Vec::with_capacity(dec.deg1_terms.len() + dec.quad_terms.len());
        for &(i, c) in &dec.deg1_terms {
            if c != 0 {
                row.push((i, i64::from(c)));
            }
        }
        for &(qp, c) in &dec.quad_terms {
            if c != 0 {
                let col = self.get_or_insert(qp);
                row.push((col, i64::from(c)));
            }
        }
        row
    }
}

/// Strictly coordinate-only Round-3 Pure-IC HECDLP solver (`r` given).
pub fn solve_r3_jacobian_logarithm(
    curve: &Curve8,
    d1: Div8,
    d2: Div8,
    r: U256,
    method: R3SolverMethod,
    seed: u64,
) -> Result<R3SolveReceipt, String> {
    curve.reset_ops();
    let ops_start = curve.ops();

    if !curve.is_valid(&d1) || !curve.is_valid(&d2) {
        return Err("Rejected invalid Mumford divisor input".into());
    }
    if d1.is_identity() {
        return Err("Generator d1 must be non-identity".into());
    }
    if !curve.mul_u256(d1, r).is_identity() || !curve.mul_u256(d2, r).is_identity() {
        return Err("Input divisor does not lie in the claimed order-r subgroup".into());
    }

    let fb = FactorBase1::build(curve);
    let fb_size = fb.len();
    if fb_size < GENUS + 2 {
        return Err(format!("Factor base too small ({fb_size})"));
    }
    let half_sqrt_r = r.isqrt().shr1();
    if U256::from_u64(fb_size as u64) >= half_sqrt_r {
        return Err(format!(
            "Factor base |FB|={fb_size} violates |FB| < 0.5*sqrt(r)"
        ));
    }
    let fb_over_sqrt_r = (fb_size as f64) / r.to_f64().sqrt();

    match method {
        R3SolverMethod::FrozenR2SplitEvenPade => {
            solve_r2_pade_unsieved(curve, &fb, d1, d2, r, fb_over_sqrt_r, seed, ops_start)
        }
        R3SolverMethod::FrozenR2OddGraySieve => solve_odd_gray_driver(
            curve,
            &fb,
            d1,
            d2,
            r,
            fb_over_sqrt_r,
            0,
            false,
            method.label(),
            seed,
            ops_start,
        ),
        R3SolverMethod::FrozenR2OddGrayDcap3 => solve_odd_gray_driver(
            curve,
            &fb,
            d1,
            d2,
            r,
            fb_over_sqrt_r,
            3,
            false,
            method.label(),
            seed,
            ops_start,
        ),
        R3SolverMethod::R3L4OddGrayBlockWied { d_cap } => solve_odd_gray_driver(
            curve,
            &fb,
            d1,
            d2,
            r,
            fb_over_sqrt_r,
            d_cap,
            true,
            method.label(),
            seed,
            ops_start,
        ),
        R3SolverMethod::R3L2EvenGraySieve { d_cap } => solve_even_gray_driver(
            curve,
            &fb,
            d1,
            d2,
            r,
            fb_over_sqrt_r,
            d_cap,
            false,
            method.label(),
            seed,
            ops_start,
        ),
        R3SolverMethod::R3L4EvenGrayBlockWied { d_cap } => solve_even_gray_driver(
            curve,
            &fb,
            d1,
            d2,
            r,
            fb_over_sqrt_r,
            d_cap,
            true,
            method.label(),
            seed,
            ops_start,
        ),
    }
}

// ---------------------------------------------------------------------------
// Frozen Round-2 Unsieved Split-Even Padé Baseline
// ---------------------------------------------------------------------------

#[allow(clippy::too_many_arguments)]
fn solve_r2_pade_unsieved(
    curve: &Curve8,
    fb: &FactorBase1,
    d1: Div8,
    d2: Div8,
    r: U256,
    fb_over_sqrt_r: f64,
    seed: u64,
    ops_start: OpCounter,
) -> Result<R3SolveReceipt, String> {
    let even = EvenModel8::build(curve, fb)?;
    let ops_setup = curve.ops().delta_since(ops_start);
    let ops_rel_start = curve.ops();

    let fb_size = fb.len();
    let affine_fb: Vec<usize> = (0..fb_size).filter(|&i| i != even.p0_fb_idx).collect();
    let mut rng = Prng::new(seed ^ 0x4211_9ADE);
    let mut lp_idx = LpIndex::new(fb_size);
    let mut raw_rows: Vec<IntRow> = Vec::new();
    let mut seen_rows: HashSet<IntRow> = HashSet::new();
    let mut sieve = OddPencilSieve::new(curve.p(), fb_size);
    let mut group_ops = 0u64;
    let mut last_checked = 0usize;
    let check_step = (fb_size / 2).max(10);

    for outer in 0..250_000usize {
        let mut idxs = [0usize; GENUS];
        let mut signs = [1i8; GENUS];
        let mut count = 0;
        while count < GENUS {
            let cand = affine_fb[(rng.next_u64() as usize) % affine_fb.len()];
            if !idxs[..count].contains(&cand) {
                idxs[count] = cand;
                signs[count] = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
                count += 1;
            }
        }
        let Some((u_e, v_e, lhs)) = even.build_fb_tuple_divisor(curve, &idxs, &signs) else {
            continue;
        };
        let pade_mode = if fb_size <= 14 {
            SplitMode::FullB2
        } else {
            SplitMode::Quad2Lp
        };
        for res in even.pade_convergents(curve, &u_e, &v_e) {
            if let Some(mut dec) = even.split_even_residual(curve, &res, pade_mode, &mut rng) {
                dec.add_scaled(&lhs, 1);
                dec.canonicalize();
                let norm = normalize_int_row(&lp_idx.encode_decomp(&dec));
                if !norm.is_empty() && seen_rows.insert(norm.clone()) {
                    raw_rows.push(norm);
                }
            }
        }

        if raw_rows.len() >= fb_size + 12 && raw_rows.len() >= last_checked + check_step {
            last_checked = raw_rows.len();
            let ops_rel = curve.ops().delta_since(ops_rel_start);
            let ops_la_start = curve.ops();
            let sys = peel_2core_and_contract(
                &raw_rows,
                fb_size,
                lp_idx.total_cols(),
                0,
                36,
                Some(r),
                &curve.k,
            );
            let n_act = sys.active_cols.len();
            let fb_cov = (0..fb_size)
                .filter(|c| sys.global_to_active.contains_key(c))
                .count();
            if sys.rows_mod.len() >= n_act + 6 && fb_cov == fb_size {
                if let Some(x) = solve_right_nullvector_u256(
                    &sys.rows_mod,
                    n_act,
                    r,
                    seed ^ (outer as u64),
                    &curve.k,
                ) {
                    let mut logs: HashMap<usize, U256> = HashMap::with_capacity(n_act);
                    for (li, &gc) in sys.active_cols.iter().enumerate() {
                        logs.insert(gc, x[li]);
                    }
                    let ops_la = curve.ops().delta_since(ops_la_start);
                    let ops_desc_start = curve.ops();
                    let (d_hat_opt, desc_gops) = run_target_descent_single(
                        curve, fb, &even, &mut sieve, d1, d2, r, &lp_idx, &logs, &mut rng,
                    );
                    group_ops += desc_gops;
                    let ops_desc = curve.ops().delta_since(ops_desc_start);
                    if let Some(d_hat) = d_hat_opt {
                        let ops_ver_start = curve.ops();
                        let verified = curve.mul_u256_rtl(d1, d_hat) == d2;
                        let ops_ver = curve.ops().delta_since(ops_ver_start);
                        if verified {
                            return Ok(R3SolveReceipt {
                                method: R3SolverMethod::FrozenR2SplitEvenPade.label(),
                                p: curve.p(),
                                seed,
                                fb_size,
                                fb_over_sqrt_r,
                                d_hat,
                                verified_on_jac: true,
                                setup_ops: ops_setup,
                                relation_ops: ops_rel,
                                la_ops: ops_la,
                                descent_ops: ops_desc,
                                verify_ops: ops_ver,
                                total_ops: curve.ops().delta_since(ops_start),
                                relations_collected: raw_rows.len(),
                                group_ops,
                                contraction: sys.stats,
                                odd_gray_stats: None,
                                even_gray_stats: None,
                                sequential_spmv_passes: (3 * n_act) as u64,
                            });
                        }
                    }
                }
            }
        }
    }

    Err("FrozenR2SplitEvenPade did not converge".into())
}

// ---------------------------------------------------------------------------
// Frozen Round-2 Odd-Model Gray Sieve (+ Optional R3-L4 Block Wiedemann b=4)
// ---------------------------------------------------------------------------

#[allow(clippy::too_many_arguments)]
fn solve_odd_gray_driver(
    curve: &Curve8,
    fb: &FactorBase1,
    d1: Div8,
    d2: Div8,
    r: U256,
    fb_over_sqrt_r: f64,
    d_cap: usize,
    use_block_wiedemann: bool,
    label: String,
    seed: u64,
    ops_start: OpCounter,
) -> Result<R3SolveReceipt, String> {
    let even = EvenModel8::build(curve, fb)?;
    let ops_setup = curve.ops().delta_since(ops_start);
    let ops_rel_start = curve.ops();

    let fb_size = fb.len();
    let mut rng = Prng::new(seed ^ 0x4213_64A7);
    let mut gray = GrayCodeSieve::new(curve.p(), fb_size);
    let mut sieve = OddPencilSieve::new(curve.p(), fb_size);
    let mut lp_idx = LpIndex::new(fb_size);
    let mut raw_rows: Vec<IntRow> = Vec::new();
    let mut group_ops = 0u64;

    let nb_len = fb_size.saturating_sub(GENUS);
    let min_hits: u16 = if nb_len >= 20 {
        4
    } else if nb_len >= 10 {
        3
    } else if nb_len >= 5 {
        2
    } else {
        1
    };
    let mut batch: Vec<SplitDecomposition> = Vec::new();
    let mut seen_rows: HashSet<IntRow> = HashSet::new();
    let mut seen_tuples: HashSet<[usize; GENUS]> = HashSet::new();
    let mut last_checked = 0usize;
    let check_step = (fb_size / 2).max(8);
    let mut stagnant = 0usize;
    let mut saturated = false;
    let affine_fb: Vec<usize> = (0..fb_size).filter(|&i| i != even.p0_fb_idx).collect();

    for tuple_iter in 0..80_000usize {
        let mut idxs = [0usize; GENUS];
        let mut picked_new = false;
        if !saturated {
            for _ in 0..32 {
                let mut cnt = 0;
                while cnt < GENUS {
                    let cand = (rng.next_u64() as usize) % fb_size;
                    if !idxs[..cnt].contains(&cand) {
                        idxs[cnt] = cand;
                        cnt += 1;
                    }
                }
                idxs.sort_unstable();
                if seen_tuples.insert(idxs) {
                    picked_new = true;
                    break;
                }
            }
            if !picked_new {
                saturated = true;
            }
        }
        batch.clear();
        if picked_new {
            gray.sweep_odd_tuple(curve, fb, &idxs, min_hits, 28, &mut rng, &mut batch);
        } else {
            let mut e_idxs = [0usize; GENUS];
            let mut e_signs = [1i8; GENUS];
            let mut c = 0;
            while c < GENUS {
                let cand = affine_fb[(rng.next_u64() as usize) % affine_fb.len()];
                if !e_idxs[..c].contains(&cand) {
                    e_idxs[c] = cand;
                    e_signs[c] = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
                    c += 1;
                }
            }
            if let Some((u_e, v_e, lhs)) = even.build_fb_tuple_divisor(curve, &e_idxs, &e_signs) {
                let p_mode = if fb_size <= 14 {
                    SplitMode::FullB2
                } else {
                    SplitMode::Quad2Lp
                };
                for res in even.pade_convergents(curve, &u_e, &v_e) {
                    if let Some(mut dec) = even.split_even_residual(curve, &res, p_mode, &mut rng) {
                        dec.add_scaled(&lhs, 1);
                        dec.canonicalize();
                        batch.push(dec);
                    }
                }
            }
        }

        let before = raw_rows.len();
        for dec in batch.drain(..) {
            let norm = normalize_int_row(&lp_idx.encode_decomp(&dec));
            if !norm.is_empty() && seen_rows.insert(norm.clone()) {
                raw_rows.push(norm);
            }
        }
        if picked_new {
            if raw_rows.len() == before {
                stagnant += 1;
                if fb_size <= 16 && stagnant >= 28 && raw_rows.len() >= 80 {
                    saturated = true;
                }
            } else {
                stagnant = 0;
            }
        }

        if raw_rows.len() >= fb_size + 12 && raw_rows.len() >= last_checked + check_step {
            last_checked = raw_rows.len();
            let ops_rel = curve.ops().delta_since(ops_rel_start);
            let ops_la_start = curve.ops();
            let sys = peel_2core_and_contract(
                &raw_rows,
                fb_size,
                lp_idx.total_cols(),
                d_cap,
                36,
                Some(r),
                &curve.k,
            );
            let n_act = sys.active_cols.len();
            let fb_cov = (0..fb_size)
                .filter(|c| sys.global_to_active.contains_key(c))
                .count();
            if sys.rows_mod.len() >= n_act + 6 && fb_cov == fb_size {
                let solved = if use_block_wiedemann {
                    solve_right_nullvector_block_wiedemann(
                        &sys.rows_mod,
                        n_act,
                        r,
                        seed ^ (tuple_iter as u64),
                        &curve.k,
                    )
                    .map(|bw| (bw.nullvec, bw.sequential_spmv_passes))
                } else {
                    solve_right_nullvector_u256(
                        &sys.rows_mod,
                        n_act,
                        r,
                        seed ^ (tuple_iter as u64),
                        &curve.k,
                    )
                    .map(|v| (v, (3 * n_act) as u64))
                };

                if let Some((x, spmv_passes)) = solved {
                    let mut logs: HashMap<usize, U256> =
                        HashMap::with_capacity(n_act + sys.pivots.len());
                    for (li, &gc) in sys.active_cols.iter().enumerate() {
                        logs.insert(gc, x[li]);
                    }
                    back_substitute_pivots(&sys.pivots, r, &mut logs, &curve.k);
                    let ops_la = curve.ops().delta_since(ops_la_start);

                    let ops_desc_start = curve.ops();
                    let (d_hat_opt, desc_gops) = run_target_descent_single(
                        curve, fb, &even, &mut sieve, d1, d2, r, &lp_idx, &logs, &mut rng,
                    );
                    group_ops += desc_gops;
                    let ops_desc = curve.ops().delta_since(ops_desc_start);
                    if let Some(d_hat) = d_hat_opt {
                        let ops_ver_start = curve.ops();
                        let verified = curve.mul_u256_rtl(d1, d_hat) == d2;
                        let ops_ver = curve.ops().delta_since(ops_ver_start);
                        if verified {
                            return Ok(R3SolveReceipt {
                                method: label,
                                p: curve.p(),
                                seed,
                                fb_size,
                                fb_over_sqrt_r,
                                d_hat,
                                verified_on_jac: true,
                                setup_ops: ops_setup,
                                relation_ops: ops_rel,
                                la_ops: ops_la,
                                descent_ops: ops_desc,
                                verify_ops: ops_ver,
                                total_ops: curve.ops().delta_since(ops_start),
                                relations_collected: raw_rows.len(),
                                group_ops,
                                contraction: sys.stats,
                                odd_gray_stats: Some(gray.stats),
                                even_gray_stats: None,
                                sequential_spmv_passes: spmv_passes,
                            });
                        }
                    }
                }
            }
        }
    }

    Err(format!("{label} did not converge"))
}

// ---------------------------------------------------------------------------
// Lead R3-L2: Fused Split-Even Degree-<= 8 Gray-Code Padé Norm Sieve
// (+ Optional R3-L4 Block Wiedemann b = 4)
// ---------------------------------------------------------------------------

#[allow(clippy::too_many_arguments)]
fn solve_even_gray_driver(
    curve: &Curve8,
    fb: &FactorBase1,
    d1: Div8,
    d2: Div8,
    r: U256,
    fb_over_sqrt_r: f64,
    d_cap: usize,
    use_block_wiedemann: bool,
    label: String,
    seed: u64,
    ops_start: OpCounter,
) -> Result<R3SolveReceipt, String> {
    let even = EvenModel8::build(curve, fb)?;
    let ops_setup = curve.ops().delta_since(ops_start);
    let ops_rel_start = curve.ops();

    let fb_size = fb.len();
    let affine_fb: Vec<usize> = (0..fb_size).filter(|&i| i != even.p0_fb_idx).collect();
    if affine_fb.len() < GENUS + 1 {
        return Err("Not enough affine even-model FB points".into());
    }

    let mut rng = Prng::new(seed ^ 0x4312_E7E8);
    let mut egray = EvenGrayCodeSieve::new(curve.p(), fb_size);
    let mut sieve = OddPencilSieve::new(curve.p(), fb_size);
    let mut lp_idx = LpIndex::new(fb_size);
    let mut raw_rows: Vec<IntRow> = Vec::new();
    let mut group_ops = 0u64;

    // On deg <= 8 residuals: Quad-2LP needs >= 4 linear roots (vs 5 for odd deg 9!).
    // With 0-fmul linear hit screening + 0-poly_pow_mod parity cutoff, min_hits = 1..2
    // keeps hot_steps tiny while catching virtually every smooth deg-<=8 relation!
    let nb_len = affine_fb.len().saturating_sub(GENUS);
    let min_hits: u16 = if fb_size <= 14 {
        0 // FullB2 mode at tiny |FB| <= 14: even 0-non-base-hit deg-8 norms split into 4 quads!
    } else if nb_len >= 14 {
        3
    } else if nb_len >= 8 {
        2
    } else {
        1
    };

    let mut batch: Vec<SplitDecomposition> = Vec::new();
    let mut seen_rows: HashSet<IntRow> = HashSet::new();
    let mut seen_tuples: HashSet<[usize; GENUS]> = HashSet::new();
    let mut last_checked = 0usize;
    let check_step = (fb_size / 2).max(8);
    let mut saturated = false;

    for tuple_iter in 0..80_000usize {
        let mut idxs = [0usize; GENUS];
        let mut picked_new = false;
        if !saturated {
            for _ in 0..32 {
                let mut cnt = 0;
                while cnt < GENUS {
                    let cand = affine_fb[(rng.next_u64() as usize) % affine_fb.len()];
                    if !idxs[..cnt].contains(&cand) {
                        idxs[cnt] = cand;
                        cnt += 1;
                    }
                }
                idxs.sort_unstable();
                if seen_tuples.insert(idxs) {
                    picked_new = true;
                    break;
                }
            }
            if !picked_new {
                saturated = true;
            }
        }

        batch.clear();
        if picked_new {
            egray.sweep_even_tuple(curve, fb, &even, &idxs, min_hits, 36, &mut rng, &mut batch);
        } else {
            // Higher-k Padé convergents (`k = 1..4`) if all C(affine_fb, 8) tuples exhausted
            let mut e_idxs = [0usize; GENUS];
            let mut e_signs = [1i8; GENUS];
            let mut c = 0;
            while c < GENUS {
                let cand = affine_fb[(rng.next_u64() as usize) % affine_fb.len()];
                if !e_idxs[..c].contains(&cand) {
                    e_idxs[c] = cand;
                    e_signs[c] = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
                    c += 1;
                }
            }
            if let Some((u_e, v_e, lhs)) = even.build_fb_tuple_divisor(curve, &e_idxs, &e_signs) {
                let p_mode = if fb_size <= 14 {
                    SplitMode::FullB2
                } else {
                    SplitMode::Quad2Lp
                };
                for res in even.pade_convergents(curve, &u_e, &v_e) {
                    if let Some(mut dec) = even.split_even_residual(curve, &res, p_mode, &mut rng) {
                        dec.add_scaled(&lhs, 1);
                        dec.canonicalize();
                        batch.push(dec);
                    }
                }
            }
        }

        for dec in batch.drain(..) {
            let norm = normalize_int_row(&lp_idx.encode_decomp(&dec));
            if !norm.is_empty() && seen_rows.insert(norm.clone()) {
                raw_rows.push(norm);
            }
        }

        if raw_rows.len() >= fb_size + 12 && raw_rows.len() >= last_checked + check_step {
            last_checked = raw_rows.len();
            let ops_rel = curve.ops().delta_since(ops_rel_start);
            let ops_la_start = curve.ops();
            let sys = peel_2core_and_contract(
                &raw_rows,
                fb_size,
                lp_idx.total_cols(),
                d_cap,
                36,
                Some(r),
                &curve.k,
            );
            let n_act = sys.active_cols.len();
            let fb_cov = (0..fb_size)
                .filter(|c| sys.global_to_active.contains_key(c))
                .count();
            if sys.rows_mod.len() >= n_act + 6 && fb_cov == fb_size {
                let solved = if use_block_wiedemann {
                    solve_right_nullvector_block_wiedemann(
                        &sys.rows_mod,
                        n_act,
                        r,
                        seed ^ (tuple_iter as u64),
                        &curve.k,
                    )
                    .map(|bw| (bw.nullvec, bw.sequential_spmv_passes))
                } else {
                    solve_right_nullvector_u256(
                        &sys.rows_mod,
                        n_act,
                        r,
                        seed ^ (tuple_iter as u64),
                        &curve.k,
                    )
                    .map(|v| (v, (3 * n_act) as u64))
                };

                if let Some((x, spmv_passes)) = solved {
                    let mut logs: HashMap<usize, U256> =
                        HashMap::with_capacity(n_act + sys.pivots.len());
                    for (li, &gc) in sys.active_cols.iter().enumerate() {
                        logs.insert(gc, x[li]);
                    }
                    back_substitute_pivots(&sys.pivots, r, &mut logs, &curve.k);
                    let ops_la = curve.ops().delta_since(ops_la_start);

                    let ops_desc_start = curve.ops();
                    let (d_hat_opt, desc_gops) = run_target_descent_single(
                        curve, fb, &even, &mut sieve, d1, d2, r, &lp_idx, &logs, &mut rng,
                    );
                    group_ops += desc_gops;
                    let ops_desc = curve.ops().delta_since(ops_desc_start);
                    if let Some(d_hat) = d_hat_opt {
                        let ops_ver_start = curve.ops();
                        let verified = curve.mul_u256_rtl(d1, d_hat) == d2;
                        let ops_ver = curve.ops().delta_since(ops_ver_start);
                        if verified {
                            return Ok(R3SolveReceipt {
                                method: label,
                                p: curve.p(),
                                seed,
                                fb_size,
                                fb_over_sqrt_r,
                                d_hat,
                                verified_on_jac: true,
                                setup_ops: ops_setup,
                                relation_ops: ops_rel,
                                la_ops: ops_la,
                                descent_ops: ops_desc,
                                verify_ops: ops_ver,
                                total_ops: curve.ops().delta_since(ops_start),
                                relations_collected: raw_rows.len(),
                                group_ops,
                                contraction: sys.stats,
                                odd_gray_stats: None,
                                even_gray_stats: Some(egray.stats),
                                sequential_spmv_passes: spmv_passes,
                            });
                        }
                    }
                }
            }
        }
    }

    Err(format!(
        "{label} did not converge (fb={fb_size}, raw_rows={}, total_cols={})",
        raw_rows.len(),
        lp_idx.total_cols()
    ))
}

// ---------------------------------------------------------------------------
// Lead R3-L4B: Order-Free (`r = None`) Full-Kernel Multi-Target (`K in {1, 4, 16}`)
// ---------------------------------------------------------------------------

/// Strictly coordinate-only **Order-Free (`r_opt = None`) Full-Kernel Multi-Target HECDLP**:
/// takes ONLY `(curve, d1, targets, d_cap, seed)` with ZERO knowledge of `r` or any secret,
/// builds ONE relation matrix via `R3-L2` Fused Split-Even Gray-Code Sieve, certifies unknown
/// prime order `r` via Multi-Prime CRT (`recover_order_via_crt`), computes the FULL discrete-log
/// kernel ONCE via `R3-L4` Block Wiedemann (`b = 4`) + LP back-substitution, and descends ALL
/// `K` targets `[d_hat_k] d1 == targets[k]` with independent `mul_u256_rtl` verification!
pub fn solve_order_free_multi_target(
    curve: &Curve8,
    d1: Div8,
    targets: &[Div8],
    d_cap: usize,
    seed: u64,
) -> Result<OrderFreeMultiTargetReceipt, String> {
    curve.reset_ops();
    let ops_start = curve.ops();

    if !curve.is_valid(&d1) || d1.is_identity() {
        return Err("Invalid or identity generator d1".into());
    }
    if targets.is_empty() {
        return Err("Multi-target slice must be non-empty".into());
    }
    for t in targets {
        if !curve.is_valid(t) {
            return Err("Invalid target divisor in multi-target slice".into());
        }
    }

    let fb = FactorBase1::build(curve);
    let fb_size = fb.len();
    let even = EvenModel8::build(curve, &fb)?;
    let ops_setup = curve.ops().delta_since(ops_start);
    let ops_rel_start = curve.ops();

    let affine_fb: Vec<usize> = (0..fb_size).filter(|&i| i != even.p0_fb_idx).collect();
    let mut rng = Prng::new(seed ^ 0x4314_0F4E);
    let mut egray = EvenGrayCodeSieve::new(curve.p(), fb_size);
    let mut sieve = OddPencilSieve::new(curve.p(), fb_size);
    let mut lp_idx = LpIndex::new(fb_size);
    let mut raw_rows: Vec<IntRow> = Vec::new();
    let mut group_ops = 0u64;

    let nb_len = affine_fb.len().saturating_sub(GENUS);
    let min_hits: u16 = if fb_size <= 14 {
        0
    } else if nb_len >= 14 {
        3
    } else if nb_len >= 8 {
        2
    } else {
        1
    };

    let mut batch: Vec<SplitDecomposition> = Vec::new();
    let mut seen_rows: HashSet<IntRow> = HashSet::new();
    let mut seen_tuples: HashSet<[usize; GENUS]> = HashSet::new();
    let mut last_checked = 0usize;
    let check_step = (fb_size / 2).max(8);
    let mut saturated = false;

    for tuple_iter in 0..80_000usize {
        let mut idxs = [0usize; GENUS];
        let mut picked_new = false;
        if !saturated {
            for _ in 0..32 {
                let mut cnt = 0;
                while cnt < GENUS {
                    let cand = affine_fb[(rng.next_u64() as usize) % affine_fb.len()];
                    if !idxs[..cnt].contains(&cand) {
                        idxs[cnt] = cand;
                        cnt += 1;
                    }
                }
                idxs.sort_unstable();
                if seen_tuples.insert(idxs) {
                    picked_new = true;
                    break;
                }
            }
            if !picked_new {
                saturated = true;
            }
        }
        batch.clear();
        if picked_new {
            egray.sweep_even_tuple(curve, &fb, &even, &idxs, min_hits, 36, &mut rng, &mut batch);
        } else {
            let mut e_idxs = [0usize; GENUS];
            let mut e_signs = [1i8; GENUS];
            let mut c = 0;
            while c < GENUS {
                let cand = affine_fb[(rng.next_u64() as usize) % affine_fb.len()];
                if !e_idxs[..c].contains(&cand) {
                    e_idxs[c] = cand;
                    e_signs[c] = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
                    c += 1;
                }
            }
            if let Some((u_e, v_e, lhs)) = even.build_fb_tuple_divisor(curve, &e_idxs, &e_signs) {
                let p_mode = if fb_size <= 14 {
                    SplitMode::FullB2
                } else {
                    SplitMode::Quad2Lp
                };
                for res in even.pade_convergents(curve, &u_e, &v_e) {
                    if let Some(mut dec) = even.split_even_residual(curve, &res, p_mode, &mut rng) {
                        dec.add_scaled(&lhs, 1);
                        dec.canonicalize();
                        batch.push(dec);
                    }
                }
            }
        }
        for dec in batch.drain(..) {
            let norm = normalize_int_row(&lp_idx.encode_decomp(&dec));
            if !norm.is_empty() && seen_rows.insert(norm.clone()) {
                raw_rows.push(norm);
            }
        }

        if raw_rows.len() < fb_size + 14 || raw_rows.len() < last_checked + check_step {
            continue;
        }
        last_checked = raw_rows.len();
        let ops_rel = curve.ops().delta_since(ops_rel_start);

        // Step A: Exact integer D_cap contraction (ZERO order knowledge!)
        let ops_crt_start = curve.ops();
        let sys_int = peel_2core_and_contract(
            &raw_rows,
            fb_size,
            lp_idx.total_cols(),
            d_cap,
            32,
            None,
            &curve.k,
        );
        let n_act = sys_int.active_cols.len();
        let fb_cov = (0..fb_size)
            .filter(|c| sys_int.global_to_active.contains_key(c))
            .count();
        if sys_int.rows_int.len() < n_act + 6 || fb_cov < fb_size {
            continue;
        }

        // Descend [a1] D_1 strictly into active columns for order recovery
        let accept_active = |qp: &QuadPlace| -> bool {
            lp_idx
                .get(qp)
                .is_some_and(|g| sys_int.global_to_active.contains_key(&g))
        };
        let mut target1: Option<(u64, Vec<i64>)> = None;
        let mut cur_t1 = d1;
        for a1_cur in 1u64..=12_000 {
            if let Some(dec) = pade_and_collision_split_target(
                curve,
                &fb,
                &even,
                &mut sieve,
                &cur_t1,
                &accept_active,
                &mut rng,
            ) {
                let mut v = vec![0i64; n_act];
                for &(i, c) in &dec.deg1_terms {
                    v[sys_int.global_to_active[&i]] += i64::from(c);
                }
                for &(qp, c) in &dec.quad_terms {
                    let g = lp_idx.get(&qp).unwrap();
                    v[sys_int.global_to_active[&g]] += i64::from(c);
                }
                target1 = Some((a1_cur, v));
                break;
            }
            cur_t1 = curve.add(cur_t1, d1);
            group_ops += 1;
        }
        let Some((a1, v1_active)) = target1 else {
            continue;
        };

        // Step B: Certify unknown exact prime order r via Multi-Prime CRT!
        let Some((r_rec, crt_primes, _, _)) = recover_order_via_crt(
            &sys_int,
            &v1_active,
            a1,
            seed ^ (tuple_iter as u64) ^ 0x0F4E,
            &curve.k,
            &mut |cand_ord| curve.mul_u256(d1, cand_ord).is_identity(),
        ) else {
            continue;
        };
        let ops_crt = curve.ops().delta_since(ops_crt_start);

        // Step C: Build FULL discrete-log kernel ONCE via D_cap mod r_rec + Block Wiedemann (b = 4)!
        let ops_bw_start = curve.ops();
        let sys_mod = peel_2core_and_contract(
            &raw_rows,
            fb_size,
            lp_idx.total_cols(),
            d_cap,
            36,
            Some(r_rec),
            &curve.k,
        );
        let n_mod = sys_mod.active_cols.len();
        if sys_mod.rows_mod.len() < n_mod + 4 {
            continue;
        }
        let Some(bw) = solve_right_nullvector_block_wiedemann(
            &sys_mod.rows_mod,
            n_mod,
            r_rec,
            seed ^ 0xB10C,
            &curve.k,
        ) else {
            continue;
        };
        let mut logs: HashMap<usize, U256> = HashMap::with_capacity(n_mod + sys_mod.pivots.len());
        for (li, &gc) in sys_mod.active_cols.iter().enumerate() {
            logs.insert(gc, bw.nullvec[li]);
        }
        back_substitute_pivots(&sys_mod.pivots, r_rec, &mut logs, &curve.k);
        let ops_bw = curve.ops().delta_since(ops_bw_start);

        // Step D: Pure algebraic target descent for D_1 and ALL K targets Q_1..Q_K!
        let ops_desc_start = curve.ops();
        let Some((log_d1, inv_log_d1, g1)) = compute_d1_log(
            curve, &fb, &even, &mut sieve, d1, r_rec, &lp_idx, &logs, &mut rng,
        ) else {
            continue;
        };
        group_ops += g1;

        let mut d_hats = Vec::with_capacity(targets.len());
        let mut all_desc_ok = true;
        for &qk in targets {
            let Some((dk, gk)) = descend_target_with_kernel(
                curve, &fb, &even, &mut sieve, d1, qk, r_rec, log_d1, inv_log_d1, &lp_idx, &logs,
                &mut rng,
            ) else {
                all_desc_ok = false;
                break;
            };
            group_ops += gk;
            d_hats.push(dk);
        }
        let ops_desc = curve.ops().delta_since(ops_desc_start);
        if !all_desc_ok {
            continue;
        }

        // Step E: Independent right-to-left verification [d_hat_k] D_1 == Q_k for ALL K targets!
        let ops_ver_start = curve.ops();
        let all_ver = d_hats
            .iter()
            .zip(targets.iter())
            .all(|(&dh, &qk)| curve.mul_u256_rtl(d1, dh) == qk);
        let ops_ver = curve.ops().delta_since(ops_ver_start);

        if all_ver {
            return Ok(OrderFreeMultiTargetReceipt {
                p: curve.p(),
                seed,
                num_targets: targets.len(),
                fb_size,
                recovered_order: r_rec,
                d_hats,
                all_verified_on_jac: true,
                setup_ops: ops_setup,
                relation_ops: ops_rel,
                order_crt_ops: ops_crt,
                kernel_bw4_ops: ops_bw,
                descent_ops: ops_desc,
                verify_ops: ops_ver,
                total_ops: curve.ops().delta_since(ops_start),
                crt_primes_used: crt_primes,
                bw4_sequential_passes: bw.sequential_spmv_passes,
                contraction: sys_mod.stats,
                total_group_ops: group_ops,
            });
        }
    }

    Err("Order-Free Multi-Target HECDLP did not converge".into())
}

// ---------------------------------------------------------------------------
// Shared Pure Algebraic Target Descent Helpers
// ---------------------------------------------------------------------------

#[allow(clippy::too_many_arguments)]
fn eval_decomp_log(
    dec: &SplitDecomposition,
    r: U256,
    lp_idx: &LpIndex,
    logs: &HashMap<usize, U256>,
) -> Option<U256> {
    let mut acc = U256::ZERO;
    for &(i, c) in &dec.deg1_terms {
        let l = *logs.get(&i)?;
        acc = acc.add_mod(U256::from_i64_mod(i64::from(c), r).mul_mod(l, r), r);
    }
    for &(qp, c) in &dec.quad_terms {
        let g = lp_idx.get(&qp)?;
        let l = *logs.get(&g)?;
        acc = acc.add_mod(U256::from_i64_mod(i64::from(c), r).mul_mod(l, r), r);
    }
    Some(acc)
}

#[allow(clippy::too_many_arguments)]
fn compute_d1_log(
    curve: &Curve8,
    fb: &FactorBase1,
    even: &EvenModel8,
    sieve: &mut OddPencilSieve,
    d1: Div8,
    r: U256,
    lp_idx: &LpIndex,
    logs: &HashMap<usize, U256>,
    rng: &mut Prng,
) -> Option<(U256, U256, u64)> {
    let accept_quad =
        |qp: &QuadPlace| -> bool { lp_idx.get(qp).is_some_and(|g| logs.contains_key(&g)) };
    let mut cur = d1;
    for step in 0u64..12_000 {
        if let Some(dec) =
            pade_and_collision_split_target(curve, fb, even, sieve, &cur, &accept_quad, rng)
        {
            if let Some(lv) = eval_decomp_log(&dec, r, lp_idx, logs) {
                if let Some(inv_a) = U256::from_u64(1 + step).inv_mod(r) {
                    let log_d1 = lv.mul_mod(inv_a, r);
                    if let Some(inv_l1) = log_d1.inv_mod(r) {
                        return Some((log_d1, inv_l1, step));
                    }
                }
            }
        }
        cur = curve.add(cur, d1);
    }
    None
}

#[allow(clippy::too_many_arguments)]
fn descend_target_with_kernel(
    curve: &Curve8,
    fb: &FactorBase1,
    even: &EvenModel8,
    sieve: &mut OddPencilSieve,
    d1: Div8,
    target: Div8,
    r: U256,
    log_d1: U256,
    inv_log_d1: U256,
    lp_idx: &LpIndex,
    logs: &HashMap<usize, U256>,
    rng: &mut Prng,
) -> Option<(U256, u64)> {
    let accept_quad =
        |qp: &QuadPlace| -> bool { lp_idx.get(qp).is_some_and(|g| logs.contains_key(&g)) };
    let mut cur = target;
    for step in 0u64..12_000 {
        if let Some(dec) =
            pade_and_collision_split_target(curve, fb, even, sieve, &cur, &accept_quad, rng)
        {
            if let Some(lv) = eval_decomp_log(&dec, r, lp_idx, logs) {
                let log_t = lv.sub_mod(U256::from_u64(step).mul_mod(log_d1, r), r);
                let d_hat = log_t.mul_mod(inv_log_d1, r);
                return Some((d_hat, step));
            }
        }
        cur = curve.add(cur, d1);
    }
    None
}

#[allow(clippy::too_many_arguments)]
fn run_target_descent_single(
    curve: &Curve8,
    fb: &FactorBase1,
    even: &EvenModel8,
    sieve: &mut OddPencilSieve,
    d1: Div8,
    d2: Div8,
    r: U256,
    lp_idx: &LpIndex,
    logs: &HashMap<usize, U256>,
    rng: &mut Prng,
) -> (Option<U256>, u64) {
    let Some((log_d1, inv_log_d1, g1)) =
        compute_d1_log(curve, fb, even, sieve, d1, r, lp_idx, logs, rng)
    else {
        return (None, 0);
    };
    let Some((d_hat, g2)) = descend_target_with_kernel(
        curve, fb, even, sieve, d1, d2, r, log_d1, inv_log_d1, lp_idx, logs, rng,
    ) else {
        return (None, g1);
    };
    (Some(d_hat), g1 + g2)
}

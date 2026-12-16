//! Coordinate-only Pure Index-Calculus HECDLP Solvers for Round-4 Genus 8 (`g = 8`).
//!
//! Benchmarks Round-4 Pure-IC leads strictly IC-vs-IC against Frozen Round-3 champions
//! (`Frozen-R3-OddGray-BW4-Dcap3` and `Frozen-R3-EvenGray-BW4-Dcap3`, PR `#7592`):
//! - `R4-L3-BiGray-BW4-Dcap3`: 2D Bi-Gray Split-Even Sieve (`t=0` `deg <= 8` + `t != 0` `deg 9`
//!   + Pellet early abort) isolated against Frozen-R3 OddGray/EvenGray.
//! - `R4-L4-OddGray-SGE-BW8-ZeroWalk`: OddGray + Unimodular `+-1` Markowitz SGE + Delayed-Reduction
//!   `b = 8`/`b = 4` Block Wiedemann + Zero-Walk Algebraic Tree Target Descent.
//! - `R4-L4-BiGray-SGE-BW8-ZeroWalk`: Full Round-4 Champion (2D Bi-Gray + Pellet + Unimodular
//!   Markowitz SGE + Delayed-Reduction `b = 8`/`b = 4` BW + Zero-Walk Algebraic Tree Descent).
//! - `solve_r4_order_free_multi_target`: Unimodular-SGE Order-Free (`r_opt = None`) Multi-Target
//!   Algebraic Descent up to `K in {1, 4, 16, 32}`!
//!
//! Every solver takes ONLY public coordinates `(curve, d1, target(s), r_opt, seed)` — ZERO secret
//! leakage — asserts `|FB| < 0.5 * sqrt(r)` and non-special ordinary curve validity, charges full
//! cold-stage `FPM = fmul + fsqr + 10*finv`, and verifies `[d_hat] d1 == d2` via `mul_u256_rtl`.

use std::collections::{HashMap, HashSet};

use crate::bi_gray_sge::{
    backsubstitute_sge_logs, project_target_to_sge_core, unimodular_markowitz_sge, BiGrayEvenSieve,
    BiGrayStats, MarkowitzSgeStats,
};
use crate::bigint::{Prng, U256};
use crate::block_wiedemann::solve_right_nullvector_block_wiedemann;
use crate::block_wiedemann_r4::solve_right_nullvector_bw_r4;
use crate::curve::{Curve8, Div8, GENUS};
use crate::even_gray_sieve::EvenGrayCodeSieve;
use crate::field::{OpCounter, Poly};
use crate::gray_sieve::{pade_and_collision_split_target, GrayCodeSieve};
use crate::linalg::{
    back_substitute_pivots, normalize_int_row, peel_2core_and_contract, recover_order_via_crt,
    ContractionStats, IntRow,
};
use crate::pade_even::EvenModel8;
use crate::sign_split_bw_r5::solve_right_nullvector_sign_split_adaptive;
use crate::splitting::{FactorBase1, OddPencilSieve, QuadPlace, SplitDecomposition, SplitMode};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum R4SolverMethod {
    /// Frozen Round-3 Champion (won p=43, 59, 71): OddGray + D_cap=3 + BW4 + R3 descent.
    FrozenR3OddGrayBw4Dcap3,
    /// Frozen Round-3 Champion (won p=23): EvenGray + D_cap=3 + BW4 + R3 descent.
    FrozenR3EvenGrayBw4Dcap3,
    /// Round-4 L3 Isolation Arm: 2D Bi-Gray Split-Even Sieve + D_cap=3 + BW4 + R3 descent.
    R4L3BiGrayBw4Dcap3,
    /// Round-4 L4 Arm (OddGray): OddGray + Unimodular Markowitz SGE + Delayed BW8/BW4 + Zero-Walk Tree Descent.
    R4L4OddGraySgeBw8ZeroWalk,
    /// Round-4 Full Champion: 2D Bi-Gray + Pellet + Unimodular Markowitz SGE + Delayed BW8/BW4 + Zero-Walk Tree Descent.
    R4L4BiGraySgeBw8ZeroWalk,
    /// Round-5 Odd-Gray + Unimodular Markowitz SGE + Sign-Split +-1 Zero-Mul CSR Adaptive BW + Zero-Walk Tree Descent.
    R5OddGraySgeSignSplitAdaptiveBw,
    /// Round-5 Bi-Gray + Unimodular Markowitz SGE + Sign-Split +-1 Zero-Mul CSR Adaptive BW + Zero-Walk Tree Descent.
    R5BiGraySgeSignSplitAdaptiveBw,
}

impl R4SolverMethod {
    pub fn label(&self) -> &'static str {
        match self {
            Self::FrozenR3OddGrayBw4Dcap3 => "Frozen-R3-OddGray-BW4-Dcap3",
            Self::FrozenR3EvenGrayBw4Dcap3 => "Frozen-R3-EvenGray-BW4-Dcap3",
            Self::R4L3BiGrayBw4Dcap3 => "R4-L3-BiGray-BW4-Dcap3",
            Self::R4L4OddGraySgeBw8ZeroWalk => "R4-L4-OddGray-SGE-BW8-ZeroWalk",
            Self::R4L4BiGraySgeBw8ZeroWalk => "R4-L4-BiGray-SGE-BW8-ZeroWalk",
            Self::R5OddGraySgeSignSplitAdaptiveBw => "R5-OddGray-SGE-SignSplitBW",
            Self::R5BiGraySgeSignSplitAdaptiveBw => "R5-BiGray-SGE-SignSplitBW",
        }
    }
}

/// Complete cold-stage receipt of one coordinate-only Round-4 Genus-8 HECDLP solve.
#[derive(Clone, Debug)]
pub struct R4SolveReceipt {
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
    pub tree_1lp_resolutions: u64,
    pub contraction: ContractionStats,
    pub sge_stats: Option<MarkowitzSgeStats>,
    pub bi_gray_stats: Option<BiGrayStats>,
    pub bw_block_size: usize,
    pub sequential_spmv_passes: u64,
}

/// Receipt of an Order-Free (`r_opt = None`) Multi-Target HECDLP solve (`K in {1, 4, 16, 32}`).
#[derive(Clone, Debug)]
pub struct R4OrderFreeMultiTargetReceipt {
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
    pub kernel_bw_ops: OpCounter,
    pub descent_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
    pub crt_primes_used: usize,
    pub bw_block_size: usize,
    pub bw_sequential_passes: u64,
    pub sge_stats: MarkowitzSgeStats,
    pub total_group_ops: u64,
    pub tree_1lp_resolutions: u64,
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
        normalize_int_row(&row)
    }
}

fn eval_decomp_log(
    dec: &SplitDecomposition,
    r: U256,
    lp_idx: &LpIndex,
    logs: &HashMap<usize, U256>,
) -> Option<U256> {
    let mut acc = U256::ZERO;
    for &(i, c) in &dec.deg1_terms {
        let &lv = logs.get(&i)?;
        acc = acc.add_mod(U256::from_i64_mod(i64::from(c), r).mul_mod(lv, r), r);
    }
    for &(qp, c) in &dec.quad_terms {
        let col = lp_idx.get(&qp)?;
        let &lv = logs.get(&col)?;
        acc = acc.add_mod(U256::from_i64_mod(i64::from(c), r).mul_mod(lv, r), r);
    }
    Some(acc)
}

fn count_2core_surplus(
    rows: &[IntRow],
    fb_cols: usize,
    total_cols: usize,
) -> (usize, usize, usize) {
    let mut alive = vec![true; rows.len()];
    loop {
        let mut deg = vec![0usize; total_cols];
        for (ri, r) in rows.iter().enumerate() {
            if !alive[ri] {
                continue;
            }
            for &(c, _) in r {
                deg[c] += 1;
            }
        }
        let mut changed = false;
        for (ri, r) in rows.iter().enumerate() {
            if !alive[ri] {
                continue;
            }
            if r.iter().any(|&(c, _)| c >= fb_cols && deg[c] <= 1) {
                alive[ri] = false;
                changed = true;
            }
        }
        if !changed {
            let active_rows = alive.iter().filter(|&&a| a).count();
            let active_cols = deg.iter().filter(|&&d| d > 0).count();
            let fb_cov = deg.iter().take(fb_cols).filter(|&&d| d > 0).count();
            return (active_rows, active_cols, fb_cov);
        }
    }
}

fn validate_inputs(
    curve: &Curve8,
    d1: &Div8,
    d2: &Div8,
    r: U256,
    fb_size: usize,
) -> Result<f64, String> {
    if d1.is_identity() {
        return Err("generator D_1 cannot be identity".to_string());
    }
    if !curve.is_valid(d1) || !curve.is_valid(d2) {
        return Err("invalid Mumford divisor coordinates".to_string());
    }
    if !curve.mul_u256_rtl(*d1, r).is_identity() {
        return Err("D_1 is not in the r-torsion subgroup".to_string());
    }
    if !curve.mul_u256_rtl(*d2, r).is_identity() {
        return Err("D_2 is not in the r-torsion subgroup".to_string());
    }
    let fb_ratio = (fb_size as f64) / (r.to_f64().sqrt());
    if fb_ratio >= 0.5 {
        return Err(format!(
            "factor base violates |B| < 0.5*sqrt(r): {:.4}",
            fb_ratio
        ));
    }
    Ok(fb_ratio)
}

// ================================================================================================
// Relation Collectors (Frozen-R3 OddGray / EvenGray + Round-4 2D Bi-Gray Split-Even Sieve)
// ================================================================================================

fn collect_bi_gray_relations(
    curve: &Curve8,
    fb: &FactorBase1,
    even: &EvenModel8,
    target_surplus: usize,
    seed: u64,
) -> (Vec<IntRow>, LpIndex, BiGrayStats) {
    let fb_size = fb.len();
    let mut lp_idx = LpIndex::new(fb_size);
    let mut rows: Vec<IntRow> = Vec::with_capacity(fb_size * 5);
    let mut seen_rows: HashSet<IntRow> = HashSet::with_capacity(fb_size * 6);
    let mut rng = Prng::new(seed ^ 0xB16A_2D08);

    let affine_fb: Vec<usize> = (0..fb_size)
        .filter(|&i| i != even.p0_fb_idx && even.fb_even_xy[i].is_some())
        .collect();
    let nb_len = affine_fb.len().saturating_sub(GENUS);
    let (min_hits_deg8, min_hits_deg9): (u16, u16) = if fb_size <= 14 {
        (0, 10)
    } else if fb_size <= 16 {
        (1, 10)
    } else if nb_len >= 14 {
        (3, 5)
    } else {
        (2, 4)
    };

    let mut bigray = BiGrayEvenSieve::new(curve.k.p, fb_size);
    let mut batch: Vec<SplitDecomposition> = Vec::with_capacity(64);
    let mut seen_tuples: HashSet<[usize; GENUS]> = HashSet::new();
    let mut iters = 0usize;
    let mut saturated = false;

    while iters < 100_000 {
        iters += 1;
        let mut idxs = [0usize; GENUS];
        let mut picked_new = false;
        if !saturated {
            for _ in 0..48 {
                let mut c = 0;
                while c < GENUS {
                    let cand = affine_fb[(rng.next_u64() as usize) % affine_fb.len()];
                    if !idxs[..c].contains(&cand) {
                        idxs[c] = cand;
                        c += 1;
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
            bigray.sweep_2d_tuple(
                curve,
                fb,
                even,
                &idxs,
                min_hits_deg8,
                min_hits_deg9,
                36,
                &mut rng,
                &mut batch,
            );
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
                        if !dec.deg1_terms.is_empty() || !dec.quad_terms.is_empty() {
                            batch.push(dec);
                        }
                    }
                }
            }
        }
        for dec in &batch {
            let row = lp_idx.encode_decomp(dec);
            if !row.is_empty() && seen_rows.insert(row.clone()) {
                rows.push(row);
            }
        }
        if rows.len() >= fb_size + target_surplus && (iters.is_multiple_of(2) || !batch.is_empty())
        {
            let (ar, ac, fb_cov) = count_2core_surplus(&rows, fb_size, lp_idx.total_cols());
            if fb_cov == fb_size && ar >= ac + target_surplus {
                break;
            }
        }
    }
    (rows, lp_idx, bigray.stats)
}

// ================================================================================================
// Zero-Walk Algebraic Tree Target Descent (R4-L4) vs Frozen-R3 Target Descent
// ================================================================================================

/// Build degree-1 Mumford divisor for factor-base point `P_idx = (x, y)` (for cheap `O(g^2)`
/// algebraic FB-basis shifts, ZERO `D_1` group walk!).
#[inline]
fn fb_point_div(curve: &Curve8, fb: &FactorBase1, idx: usize, sign: i8) -> Div8 {
    let pl = &fb.places[idx];
    let y = if sign >= 0 {
        pl.y_canon
    } else {
        curve.k.neg(pl.y_canon)
    };
    let u = Poly::from_slice(&[curve.k.neg(pl.x), 1]);
    let v = Poly::from_slice(&[y]);
    curve.pack(&u, &v)
}

/// Build degree-2 Mumford divisor for a canonical quadratic place `qp = [x^2 + q1 x + q0, v1 x + v0]`.
#[inline]
fn quad_place_div(curve: &Curve8, qp: &QuadPlace) -> Div8 {
    let u = Poly::from_slice(&[qp.q0, qp.q1, 1]);
    let v = Poly::from_slice(&[qp.v0_canon, qp.v1_canon]);
    curve.pack(&u, &v)
}

/// Level-2 algebraic `1LP` tree resolver: given an unseen irreducible quadratic place `Q_out`
/// NOT in `logs`, combines `Q_out` with 6 known-log FB points into a degree-8 divisor and runs
/// algebraic Padé + collision-pencil splitting to express `log(Q_out)` over known `FB + LP`!
#[allow(clippy::too_many_arguments)]
fn resolve_unseen_quad_1lp_algebraic(
    curve: &Curve8,
    fb: &FactorBase1,
    even: &EvenModel8,
    sieve: &mut OddPencilSieve,
    qp: &QuadPlace,
    r: U256,
    lp_idx: &LpIndex,
    logs: &HashMap<usize, U256>,
    known_fb: &[usize],
    rng: &mut Prng,
) -> Option<(U256, u64)> {
    if known_fb.len() < 6 {
        return None;
    }
    let accept_known =
        |q: &QuadPlace| -> bool { lp_idx.get(q).is_some_and(|g| logs.contains_key(&g)) };
    let q_div = quad_place_div(curve, qp);
    let mut gops = 0u64;

    // Try 1 fast algebraic 6-FB-point completion of Q_out (degree 2 + 6 = 8)!
    for _ in 0..1 {
        let mut cur = q_div;
        let mut shift_log = U256::ZERO;
        let mut used = [usize::MAX; 6];
        let mut cnt = 0;
        while cnt < 6 {
            let pick = known_fb[(rng.next_u64() as usize) % known_fb.len()];
            if !used[..cnt].contains(&pick) {
                used[cnt] = pick;
                let sgn: i8 = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
                let pd = fb_point_div(curve, fb, pick, sgn);
                cur = curve.add(cur, pd);
                gops += 1;
                let plog = logs[&pick];
                shift_log = if sgn > 0 {
                    shift_log.add_mod(plog, r)
                } else {
                    shift_log.sub_mod(plog, r)
                };
                cnt += 1;
            }
        }
        if let Some(dec) =
            pade_and_collision_split_target(curve, fb, even, sieve, &cur, &accept_known, rng)
        {
            if let Some(lv) = eval_decomp_log(&dec, r, lp_idx, logs) {
                // Q_out + S == dec -> log(Q_out) = log(dec) - log(S)
                return Some((lv.sub_mod(shift_log, r), gops));
            }
        }
    }
    None
}

/// Zero-Walk Algebraic Tree Target Descent (`R4-L4`):
/// Given ANY reduced divisor `target` on `Jac(C_8)`, recovers `log(target) mod r` with:
/// - **ZERO `D_1` group walks** (uses cheap degree-1 known-log FB-point basis shifts `T + sum e_j P_j`!),
/// - Direct Split-Even Padé (`deg <= 8`) + Odd Collision-Pencil splitting, AND
/// - **2-Level Algebraic `1LP` Tree Descent**: if a candidate leaves 1 unseen quadratic place
///   `Q_out` not in `logs`, immediately descends `Q_out` into known `FB + LP` via Padé/collision!
#[allow(clippy::too_many_arguments)]
fn zero_walk_descend_divisor_log(
    curve: &Curve8,
    fb: &FactorBase1,
    even: &EvenModel8,
    sieve: &mut OddPencilSieve,
    target: Div8,
    r: U256,
    lp_idx: &LpIndex,
    logs: &HashMap<usize, U256>,
    rng: &mut Prng,
) -> Option<(U256, u64, u64)> {
    let known_fb: Vec<usize> = (0..fb.len()).filter(|i| logs.contains_key(i)).collect();
    if known_fb.is_empty() {
        return None;
    }
    let accept_any = |_qp: &QuadPlace| -> bool { true };

    let mut cur = target;
    let mut shift_log = U256::ZERO;
    let mut gops = 0u64;
    let mut tree_1lp_hits = 0u64;
    let mut local_quad_cache: HashMap<QuadPlace, U256> = HashMap::new();

    for step in 0u64..12_000 {
        // Single-pass algebraic Padé + collision-pencil: handles Level-1 (all known) AND
        // Level-2 (1 unseen Quad-1LP -> algebraic tree descent) without duplicate work!
        if let Some(dec) =
            pade_and_collision_split_target(curve, fb, even, sieve, &cur, &accept_any, rng)
        {
            if dec.deg1_terms.iter().all(|&(i, _)| logs.contains_key(&i)) {
                let mut missing: Vec<QuadPlace> = Vec::new();
                for &(qp, _) in &dec.quad_terms {
                    let in_known = lp_idx.get(&qp).is_some_and(|g| logs.contains_key(&g))
                        || local_quad_cache.contains_key(&qp);
                    if !in_known {
                        missing.push(qp);
                    }
                }
                if missing.is_empty() {
                    let mut acc = U256::ZERO;
                    for &(i, c) in &dec.deg1_terms {
                        acc = acc
                            .add_mod(U256::from_i64_mod(i64::from(c), r).mul_mod(logs[&i], r), r);
                    }
                    for &(qp, c) in &dec.quad_terms {
                        let lv = lp_idx
                            .get(&qp)
                            .and_then(|g| logs.get(&g).copied())
                            .unwrap_or_else(|| local_quad_cache[&qp]);
                        acc = acc.add_mod(U256::from_i64_mod(i64::from(c), r).mul_mod(lv, r), r);
                    }
                    return Some((acc.sub_mod(shift_log, r), gops, tree_1lp_hits));
                }
                if missing.len() == 1 && step % 4 == 0 && fb.len() >= 24 {
                    let q_out = missing[0];
                    if let Some((q_log, sub_gops)) = resolve_unseen_quad_1lp_algebraic(
                        curve, fb, even, sieve, &q_out, r, lp_idx, logs, &known_fb, rng,
                    ) {
                        gops += sub_gops;
                        tree_1lp_hits += 1;
                        local_quad_cache.insert(q_out, q_log);
                        let mut acc = U256::ZERO;
                        for &(i, c) in &dec.deg1_terms {
                            acc = acc.add_mod(
                                U256::from_i64_mod(i64::from(c), r).mul_mod(logs[&i], r),
                                r,
                            );
                        }
                        for &(qp, c) in &dec.quad_terms {
                            let lv = lp_idx
                                .get(&qp)
                                .and_then(|g| logs.get(&g).copied())
                                .unwrap_or_else(|| local_quad_cache[&qp]);
                            acc =
                                acc.add_mod(U256::from_i64_mod(i64::from(c), r).mul_mod(lv, r), r);
                        }
                        return Some((acc.sub_mod(shift_log, r), gops, tree_1lp_hits));
                    }
                }
            }
        }

        // Pure algebraic degree-1 FB-point basis shift (O(g^2) Cantor add, ZERO D_1 walk!)
        let pick = known_fb[(rng.next_u64() as usize) % known_fb.len()];
        let sgn: i8 = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
        let pd = fb_point_div(curve, fb, pick, sgn);
        cur = curve.add(cur, pd);
        gops += 1;
        let plog = logs[&pick];
        shift_log = if sgn > 0 {
            shift_log.add_mod(plog, r)
        } else {
            shift_log.sub_mod(plog, r)
        };
    }
    None
}

// Frozen-R3 Target Descent (kept verbatim for strict apples-to-apples Frozen-R3 baselines!)
#[allow(clippy::too_many_arguments)]
fn frozen_r3_compute_d1_log(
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
fn frozen_r3_descend_target(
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

// ================================================================================================
// Main Coordinate-Only Single-Target Known-Order Solver (Frozen-R3 vs Round-4 Frontier)
// ================================================================================================

pub fn solve_r4_jacobian_logarithm(
    curve: &Curve8,
    d1: Div8,
    d2: Div8,
    r: U256,
    method: R4SolverMethod,
    seed: u64,
) -> Result<R4SolveReceipt, String> {
    let k = &curve.k;
    let ops_total_start = k.ops();

    // 1. Setup: Factor base + split-even model
    let ops_setup_start = k.ops();
    let fb = FactorBase1::build(curve);
    let fb_size = fb.len();
    let fb_over_sqrt_r = validate_inputs(curve, &d1, &d2, r, fb_size)?;
    let even = EvenModel8::build(curve, &fb)?;
    let mut odd_sieve = OddPencilSieve::new(k.p, fb_size);
    let setup_ops = k.ops().delta_since(ops_setup_start);

    // 2. Monotonic incremental relation harvesting + LA + target descent (matches Round-3 exactly!)
    let ops_rel_start = k.ops();
    let mut lp_idx = LpIndex::new(fb_size);
    let mut raw_rows: Vec<IntRow> = Vec::with_capacity(fb_size * 6);
    let mut seen_rows: HashSet<IntRow> = HashSet::with_capacity(fb_size * 8);
    let mut seen_tuples: HashSet<[usize; GENUS]> = HashSet::new();
    let mut batch: Vec<SplitDecomposition> = Vec::with_capacity(64);
    let affine_fb: Vec<usize> = (0..fb_size)
        .filter(|&i| i != even.p0_fb_idx && even.fb_even_xy[i].is_some())
        .collect();

    let use_odd = matches!(
        method,
        R4SolverMethod::FrozenR3OddGrayBw4Dcap3
            | R4SolverMethod::R4L4OddGraySgeBw8ZeroWalk
            | R4SolverMethod::R5OddGraySgeSignSplitAdaptiveBw
    );
    let use_even = matches!(method, R4SolverMethod::FrozenR3EvenGrayBw4Dcap3);
    let use_bigray = matches!(
        method,
        R4SolverMethod::R4L3BiGrayBw4Dcap3
            | R4SolverMethod::R4L4BiGraySgeBw8ZeroWalk
            | R4SolverMethod::R5BiGraySgeSignSplitAdaptiveBw
    );
    let use_r4_la_desc = matches!(
        method,
        R4SolverMethod::R4L4OddGraySgeBw8ZeroWalk
            | R4SolverMethod::R4L4BiGraySgeBw8ZeroWalk
            | R4SolverMethod::R5OddGraySgeSignSplitAdaptiveBw
            | R4SolverMethod::R5BiGraySgeSignSplitAdaptiveBw
    );
    let use_r5_sign_split = matches!(
        method,
        R4SolverMethod::R5OddGraySgeSignSplitAdaptiveBw
            | R4SolverMethod::R5BiGraySgeSignSplitAdaptiveBw
    );

    let nb_odd = fb_size.saturating_sub(GENUS);
    let odd_min_hits: u16 = if nb_odd >= 20 {
        4
    } else if nb_odd >= 10 {
        3
    } else if nb_odd >= 5 {
        2
    } else {
        1
    };
    let nb_even = affine_fb.len().saturating_sub(GENUS);
    let even_min_hits: u16 = if fb_size <= 14 {
        0
    } else if nb_even >= 14 {
        3
    } else if nb_even >= 8 {
        2
    } else {
        1
    };
    let bi_min_d9: u16 = if fb_size <= 16 {
        10
    } else if nb_even >= 14 {
        5
    } else {
        4
    };

    let mut rng = Prng::new(
        seed ^ if use_odd {
            0x4213_64A7
        } else if use_even || fb_size <= 16 {
            0x4312_E7E8
        } else {
            0xB16A_2D08
        },
    );
    let mut odd_gray = GrayCodeSieve::new(k.p, fb_size);
    let mut even_gray = EvenGrayCodeSieve::new(k.p, fb_size);
    let mut bi_gray = BiGrayEvenSieve::new(k.p, fb_size);
    let mut saturated = false;
    let mut last_checked = 0usize;
    let check_step = (fb_size / 2).max(8);

    for tuple_iter in 0..80_000usize {
        let mut idxs = [0usize; GENUS];
        let mut picked_new = false;
        if !saturated {
            for _ in 0..32 {
                let mut c = 0;
                while c < GENUS {
                    let cand = if use_odd {
                        (rng.next_u64() as usize) % fb_size
                    } else {
                        affine_fb[(rng.next_u64() as usize) % affine_fb.len()]
                    };
                    if !idxs[..c].contains(&cand) {
                        idxs[c] = cand;
                        c += 1;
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
            if use_odd {
                odd_gray.sweep_odd_tuple(curve, &fb, &idxs, odd_min_hits, 28, &mut rng, &mut batch);
            } else if use_even {
                even_gray.sweep_even_tuple(
                    curve,
                    &fb,
                    &even,
                    &idxs,
                    even_min_hits,
                    36,
                    &mut rng,
                    &mut batch,
                );
            } else {
                bi_gray.sweep_2d_tuple(
                    curve,
                    &fb,
                    &even,
                    &idxs,
                    even_min_hits,
                    bi_min_d9,
                    36,
                    &mut rng,
                    &mut batch,
                );
            }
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
                        if !dec.deg1_terms.is_empty() || !dec.quad_terms.is_empty() {
                            batch.push(dec);
                        }
                    }
                }
            }
        }

        for dec in batch.drain(..) {
            let row = lp_idx.encode_decomp(&dec);
            if !row.is_empty() && seen_rows.insert(row.clone()) {
                raw_rows.push(row);
            }
        }

        if raw_rows.len() < fb_size + 12 || raw_rows.len() < last_checked + check_step {
            continue;
        }
        last_checked = raw_rows.len();
        let relation_ops = k.ops().delta_since(ops_rel_start);

        let ops_la_start = k.ops();
        let la_res = if !use_r4_la_desc {
            let sys =
                peel_2core_and_contract(&raw_rows, fb_size, lp_idx.total_cols(), 3, 36, Some(r), k);
            let n_act = sys.active_cols.len();
            let fb_cov = (0..fb_size)
                .filter(|c| sys.global_to_active.contains_key(c))
                .count();
            if sys.rows_mod.len() >= n_act + 6 && fb_cov == fb_size {
                solve_right_nullvector_block_wiedemann(
                    &sys.rows_mod,
                    n_act,
                    r,
                    seed ^ (tuple_iter as u64),
                    k,
                )
                .map(|bw| {
                    let mut logs: HashMap<usize, U256> =
                        HashMap::with_capacity(n_act + sys.pivots.len());
                    for (&gc, &val) in sys.active_cols.iter().zip(bw.nullvec.iter()) {
                        logs.insert(gc, val);
                    }
                    back_substitute_pivots(&sys.pivots, r, &mut logs, k);
                    (logs, sys.stats, None, 4usize, bw.sequential_spmv_passes)
                })
            } else {
                None
            }
        } else {
            let min_core = if use_r5_sign_split {
                (fb_size / 3).max(8)
            } else {
                (fb_size / 2).max(12)
            };
            let sge = unimodular_markowitz_sge(
                &raw_rows,
                fb_size,
                lp_idx.total_cols(),
                4,
                4,
                min_core,
                Some(r),
                k,
            );
            let n_core = sge.contracted.active_cols.len();
            let fb_cov = (0..fb_size)
                .filter(|c| sge.recoverable_cols.contains(c))
                .count();
            if sge.contracted.rows_int.len() >= n_core + 6 && fb_cov == fb_size {
                if use_r5_sign_split {
                    solve_right_nullvector_sign_split_adaptive(
                        &sge.contracted.rows_int,
                        n_core,
                        r,
                        seed ^ (tuple_iter as u64),
                        k,
                    )
                    .map(|bw| {
                        let logs = backsubstitute_sge_logs(&sge, &bw.nullvec, r, k);
                        (
                            logs,
                            sge.contracted.stats,
                            Some(sge.sge_stats),
                            bw.block_size,
                            bw.sequential_spmv_passes,
                        )
                    })
                } else {
                    solve_right_nullvector_bw_r4(
                        &sge.contracted.rows_int,
                        n_core,
                        r,
                        seed ^ (tuple_iter as u64),
                        n_core >= 48,
                        k,
                    )
                    .map(|bw| {
                        let logs = backsubstitute_sge_logs(&sge, &bw.nullvec, r, k);
                        (
                            logs,
                            sge.contracted.stats,
                            Some(sge.sge_stats),
                            bw.block_size,
                            bw.sequential_spmv_passes,
                        )
                    })
                }
            } else {
                None
            }
        };

        let Some((logs, contraction, sge_stats, bw_block_size, sequential_spmv_passes)) = la_res
        else {
            continue;
        };
        let la_ops = k.ops().delta_since(ops_la_start);

        let ops_desc_start = k.ops();
        let mut desc_rng = Prng::new(seed ^ 0xDE5C_4444 ^ (tuple_iter as u64));
        let desc_res = if !use_r4_la_desc {
            frozen_r3_compute_d1_log(
                curve,
                &fb,
                &even,
                &mut odd_sieve,
                d1,
                r,
                &lp_idx,
                &logs,
                &mut desc_rng,
            )
            .and_then(|(log_d1, inv_l1, g1)| {
                frozen_r3_descend_target(
                    curve,
                    &fb,
                    &even,
                    &mut odd_sieve,
                    d1,
                    d2,
                    r,
                    log_d1,
                    inv_l1,
                    &lp_idx,
                    &logs,
                    &mut desc_rng,
                )
                .map(|(dh, g2)| (dh, g1 + g2, 0u64))
            })
        } else {
            zero_walk_descend_divisor_log(
                curve,
                &fb,
                &even,
                &mut odd_sieve,
                d1,
                r,
                &lp_idx,
                &logs,
                &mut desc_rng,
            )
            .and_then(|(log_d1, g1, t1)| {
                log_d1.inv_mod(r).and_then(|inv_l1| {
                    zero_walk_descend_divisor_log(
                        curve,
                        &fb,
                        &even,
                        &mut odd_sieve,
                        d2,
                        r,
                        &lp_idx,
                        &logs,
                        &mut desc_rng,
                    )
                    .map(|(log_d2, g2, t2)| (log_d2.mul_mod(inv_l1, r), g1 + g2, t1 + t2))
                })
            })
        };
        let Some((d_hat, group_ops, tree_1lp_resolutions)) = desc_res else {
            continue;
        };
        let descent_ops = k.ops().delta_since(ops_desc_start);

        let ops_ver_start = k.ops();
        let verified_on_jac = curve.mul_u256_rtl(d1, d_hat) == d2;
        let verify_ops = k.ops().delta_since(ops_ver_start);
        let total_ops = k.ops().delta_since(ops_total_start);

        if verified_on_jac {
            return Ok(R4SolveReceipt {
                method: method.label().to_string(),
                p: k.p,
                seed,
                fb_size,
                fb_over_sqrt_r,
                d_hat,
                verified_on_jac,
                setup_ops,
                relation_ops,
                la_ops,
                descent_ops,
                verify_ops,
                total_ops,
                relations_collected: raw_rows.len(),
                group_ops,
                tree_1lp_resolutions,
                contraction,
                sge_stats,
                bi_gray_stats: if use_bigray {
                    Some(bi_gray.stats)
                } else {
                    None
                },
                bw_block_size,
                sequential_spmv_passes,
            });
        }
    }

    Err(format!(
        "{} exhausted relation budget without full-rank verification",
        method.label()
    ))
}

// ================================================================================================
// Round-4 Unimodular-SGE Order-Free (`r_opt = None`) Multi-Target Solver (`K in {1, 4, 16, 32}`)
// ================================================================================================

pub fn solve_r4_order_free_multi_target(
    curve: &Curve8,
    d1: Div8,
    targets: &[Div8],
    seed: u64,
) -> Result<R4OrderFreeMultiTargetReceipt, String> {
    if d1.is_identity() || targets.is_empty() {
        return Err("invalid Order-Free multi-target inputs".to_string());
    }
    if !curve.is_valid(&d1) || targets.iter().any(|t| !curve.is_valid(t)) {
        return Err("invalid Mumford divisor coordinates in multi-target batch".to_string());
    }
    let k = &curve.k;
    let ops_total_start = k.ops();

    // 1. Setup
    let ops_setup_start = k.ops();
    let fb = FactorBase1::build(curve);
    let fb_size = fb.len();
    let even = EvenModel8::build(curve, &fb)?;
    let mut odd_sieve = OddPencilSieve::new(k.p, fb_size);
    let setup_ops = k.ops().delta_since(ops_setup_start);

    // 2. 2D Bi-Gray Split-Even Relation Harvesting
    let ops_rel_start = k.ops();
    let target_surplus = 14usize;
    let (rows, lp_idx, _) = collect_bi_gray_relations(curve, &fb, &even, target_surplus, seed);
    let relation_ops = k.ops().delta_since(ops_rel_start);

    // 3. Unimodular `+-1` Markowitz SGE over Z (`r_opt = None`, ZERO spurious primes!)
    let ops_crt_start = k.ops();
    let min_core = (fb_size / 2).max(12);
    let sge =
        unimodular_markowitz_sge(&rows, fb_size, lp_idx.total_cols(), 4, 4, min_core, None, k);
    let n_core = sge.contracted.active_cols.len();
    if sge.contracted.rows_int.len() < n_core + 2 {
        return Err("Order-Free SGE core relation deficit".to_string());
    }

    // Decompose D_1 over `sge.recoverable_cols` via Zero-Walk FB-point shifts (no r needed!)
    let mut desc_rng = Prng::new(seed ^ 0xDE5C_F00D);
    let rec_fb: Vec<usize> = (0..fb_size)
        .filter(|i| sge.recoverable_cols.contains(i))
        .collect();
    if rec_fb.is_empty() {
        return Err("Order-Free SGE has no recoverable FB columns".to_string());
    }
    let accept_rec = |qp: &QuadPlace| -> bool {
        lp_idx
            .get(qp)
            .is_some_and(|g| sge.recoverable_cols.contains(&g))
    };
    let mut cur_d1 = d1;
    let mut shift_terms: Vec<(usize, i64)> = Vec::new();
    let mut g1_terms_opt: Option<Vec<(usize, i64)>> = None;
    let mut g1_ops = 0u64;
    for _ in 0u64..12_000 {
        if let Some(dec) = pade_and_collision_split_target(
            curve,
            &fb,
            &even,
            &mut odd_sieve,
            &cur_d1,
            &accept_rec,
            &mut desc_rng,
        ) {
            if dec
                .deg1_terms
                .iter()
                .all(|&(i, _)| sge.recoverable_cols.contains(&i))
            {
                let mut terms: Vec<(usize, i64)> = Vec::new();
                for &(i, c) in &dec.deg1_terms {
                    terms.push((i, i64::from(c)));
                }
                for &(qp, c) in &dec.quad_terms {
                    if let Some(g) = lp_idx.get(&qp) {
                        terms.push((g, i64::from(c)));
                    }
                }
                for &(i, c) in &shift_terms {
                    terms.push((i, -c));
                }
                g1_terms_opt = Some(terms);
                break;
            }
        }
        let pick = rec_fb[(desc_rng.next_u64() as usize) % rec_fb.len()];
        let sgn: i8 = if (desc_rng.next_u64() & 1) == 0 {
            1
        } else {
            -1
        };
        cur_d1 = curve.add(cur_d1, fb_point_div(curve, &fb, pick, sgn));
        shift_terms.push((pick, i64::from(sgn)));
        g1_ops += 1;
    }
    let g1_terms = g1_terms_opt.ok_or("Order-Free Zero-Walk decomposition of D_1 failed")?;
    let v1_core = project_target_to_sge_core(&sge, &g1_terms)
        .ok_or("Order-Free unimodular projection of D_1 failed")?;

    // Certify unknown prime subgroup order `r` via Multi-Prime CRT on the compressed unimodular core!
    let (recovered_order, crt_primes_used, _, _) = recover_order_via_crt(
        &sge.contracted,
        &v1_core,
        1,
        seed ^ 0x0F44,
        k,
        &mut |cand_ord| curve.mul_u256_rtl(d1, cand_ord).is_identity(),
    )
    .ok_or("Order-Free Unimodular-SGE CRT failed to recover subgroup order r")?;
    let order_crt_ops = k.ops().delta_since(ops_crt_start);

    // Assert |B| < 0.5 * sqrt(r) now that r is certified!
    let fb_ratio = (fb_size as f64) / recovered_order.to_f64().sqrt();
    if fb_ratio >= 0.5 {
        return Err(format!(
            "Order-Free factor base exceeds 0.5*sqrt(r): {fb_ratio:.4}"
        ));
    }

    // 4. Single Full-Kernel Build via Delayed-Reduction `b = 8`/`b = 4` BW + Reverse Back-Sub
    let ops_bw_start = k.ops();
    let bw = solve_right_nullvector_bw_r4(
        &sge.contracted.rows_int,
        n_core,
        recovered_order,
        seed ^ 0xB8FF,
        n_core >= 48,
        k,
    )
    .ok_or("Order-Free Delayed-Reduction BW full-kernel build failed")?;
    let logs = backsubstitute_sge_logs(&sge, &bw.nullvec, recovered_order, k);
    let kernel_bw_ops = k.ops().delta_since(ops_bw_start);

    // 5. Evaluate log(D_1) directly from g1_terms + Zero-Walk Algebraic Tree Descent for ALL K targets!
    let ops_desc_start = k.ops();
    let mut log_d1 = U256::ZERO;
    for &(gc, c) in &g1_terms {
        let &lv = logs.get(&gc).ok_or("Order-Free missing log in D_1 terms")?;
        log_d1 = log_d1.add_mod(
            U256::from_i64_mod(c, recovered_order).mul_mod(lv, recovered_order),
            recovered_order,
        );
    }
    let inv_l1 = log_d1
        .inv_mod(recovered_order)
        .ok_or("Order-Free log(D_1) not invertible mod r")?;
    let mut total_group_ops = g1_ops;
    let mut tree_1lp_resolutions = 0u64;
    let mut d_hats = Vec::with_capacity(targets.len());

    for &tgt in targets {
        let (log_t, gt, tt) = zero_walk_descend_divisor_log(
            curve,
            &fb,
            &even,
            &mut odd_sieve,
            tgt,
            recovered_order,
            &lp_idx,
            &logs,
            &mut desc_rng,
        )
        .ok_or("Order-Free Zero-Walk descent failed on a target")?;
        total_group_ops += gt;
        tree_1lp_resolutions += tt;
        d_hats.push(log_t.mul_mod(inv_l1, recovered_order));
    }
    let descent_ops = k.ops().delta_since(ops_desc_start);

    // 6. Verify 100% of K targets `[d_hat_k] D_1 == Q_k`
    let ops_ver_start = k.ops();
    let mut all_verified = true;
    for (&tgt, &dh) in targets.iter().zip(d_hats.iter()) {
        if curve.mul_u256_rtl(d1, dh) != tgt {
            all_verified = false;
            break;
        }
    }
    let verify_ops = k.ops().delta_since(ops_ver_start);
    let total_ops = k.ops().delta_since(ops_total_start);

    if !all_verified {
        return Err("Order-Free multi-target verification failed on Jac(C_8)".to_string());
    }

    Ok(R4OrderFreeMultiTargetReceipt {
        p: k.p,
        seed,
        num_targets: targets.len(),
        fb_size,
        recovered_order,
        d_hats,
        all_verified_on_jac: all_verified,
        setup_ops,
        relation_ops,
        order_crt_ops,
        kernel_bw_ops,
        descent_ops,
        verify_ops,
        total_ops,
        crt_primes_used,
        bw_block_size: bw.block_size,
        bw_sequential_passes: bw.sequential_spmv_passes,
        sge_stats: sge.sge_stats,
        total_group_ops,
        tree_1lp_resolutions,
    })
}

//! Coordinate-only Pure Index-Calculus HECDLP Solvers for Genus 8 (`g = 8`).
//!
//! Every solver takes ONLY public coordinates `(curve, d1, d2, r_opt, method, seed)`
//! — ZERO access to any planted secret scalar — enforces `is_valid`, subgroup order,
//! and `|FB| < 0.5 * sqrt(r)`, charges full cold-stage `FPM = fmul + fsqr + 10*finv`
//! (setup, FB/tree build, relation collection, 2-core/D_cap LA, target descent, and
//! verification), and certifies `[d_hat] d1 == d2` via independent `mul_u256_rtl`.
//!
//! Strictly Pure Index Calculus: zero generic collision-walk or non-IC code anywhere.

use std::collections::{HashMap, HashSet};

use crate::bernstein_tree::{bernstein_batch_split_even, FactorBaseProductTree};
use crate::bigint::{Prng, U256};
use crate::curve::{Curve8, Div8, GENUS};
use crate::field::{OpCounter, Poly};
use crate::gray_sieve::{pade_and_collision_split_target, GrayCodeSieve, GraySieveStats};
use crate::linalg::{
    back_substitute_pivots, normalize_int_row, peel_2core_and_contract,
    solve_order_free_crt_wiedemann, solve_right_nullvector_u256, ContractionStats, IntRow,
};
use crate::pade_even::EvenModel8;
use crate::splitting::{
    collision_pencil_split_target, split_divisor, FactorBase1, OddPencilSieve, QuadPlace,
    SplitDecomposition, SplitMode,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolverMethod {
    /// Frozen Round-1 Pure-IC: Cantor walk + modular-composition Quad-2LP + 2-core Wiedemann.
    FrozenR1Quad2Lp,
    /// Frozen Round-1 Pure-IC: degree-9 odd-model pencil sieve + walk target descent.
    FrozenR1OddPencilSieve,
    /// Frozen Round-1 Pure-IC champion: degree-9 odd-model pencil sieve + collision-pencil target.
    FrozenR1CollisionTarget,
    /// Round-2 Lead 1: Split even-model Y^2 = F_{18}(X) + Half-GCD/Padé deg-<=8 splitting.
    R2L1SplitEvenPade,
    /// Round-2 Lead 2: Bernstein remainder tree (P_B mod T_U) batch-screening Padé deg-<=8 candidates.
    R2L2BernsteinTree { batch_size: usize },
    /// Round-2 Lead 3: Rank-1 Gray-code sliding-window sieve + Padé/Collision target descent.
    R2L3GraySieveCollision,
    /// Round-2 Lead 4A: Rank-1 Gray-code sieve + Bounded-degree D_cap 2-core graph contraction.
    R2L4DcapContracted { d_cap: usize },
    /// Round-2 Lead 4B: Order-Free Multi-Prime CRT Sparse Wiedemann (`r_opt = None`!).
    R2L4OrderFreeCrt { d_cap: usize },
}

impl SolverMethod {
    pub fn label(&self) -> String {
        match self {
            Self::FrozenR1Quad2Lp => "Frozen-R1-Quad2LP-IC".into(),
            Self::FrozenR1OddPencilSieve => "Frozen-R1-OddPencilSieve-IC".into(),
            Self::FrozenR1CollisionTarget => "Frozen-R1-CollisionTarget-IC".into(),
            Self::R2L1SplitEvenPade => "R2-L1-SplitEvenPade".into(),
            Self::R2L2BernsteinTree { batch_size } => format!("R2-L2-BernsteinTree-M{batch_size}"),
            Self::R2L3GraySieveCollision => "R2-L3-GraySieve-Collision".into(),
            Self::R2L4DcapContracted { d_cap } => format!("R2-L4-Dcap{d_cap}-Contracted"),
            Self::R2L4OrderFreeCrt { d_cap } => format!("R2-L4-OrderFree-CRT-Dcap{d_cap}"),
        }
    }
}

/// Complete stage-by-stage cold-accounting receipt of one coordinate-only HECDLP solve.
#[derive(Clone, Debug)]
pub struct SolveReceipt {
    pub method: String,
    pub p: u64,
    pub seed: u64,
    pub fb_size: usize,
    pub fb_over_sqrt_r: Option<f64>,
    pub d_hat: U256,
    pub recovered_order: Option<U256>,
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
    pub gray_stats: Option<GraySieveStats>,
    pub crt_primes_used: usize,
    pub bernstein_setup_fpm: u64,
}

/// Helper: maps `QuadPlace` to global column IDs starting at `fb_cols`.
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

/// Strictly coordinate-only Pure-IC Genus-8 HECDLP solver.
/// - Takes ONLY `(curve, d1, d2, r_opt, method, seed)` — ZERO secret scalar!
/// - For `R2L4OrderFreeCrt`, `r_opt` may be `None` (the solver discovers `r` itself!).
/// - For all other arms, `r_opt` must be `Some(r)` and `[r] d1 == O`, `[r] d2 == O`,
///   `|FB| < 0.5 * sqrt(r)` are programmatically validated.
pub fn solve_jacobian_logarithm(
    curve: &Curve8,
    d1: Div8,
    d2: Div8,
    r_opt: Option<U256>,
    method: SolverMethod,
    seed: u64,
) -> Result<SolveReceipt, String> {
    curve.reset_ops();
    let ops_start = curve.ops();

    // 1. Validate inputs strictly on coordinates
    if !curve.is_valid(&d1) || !curve.is_valid(&d2) {
        return Err("Rejected invalid Mumford divisor input".into());
    }
    if d1.is_identity() {
        return Err("Generator d1 must be non-identity".into());
    }
    if let Some(r) = r_opt {
        if !curve.mul_u256(d1, r).is_identity() || !curve.mul_u256(d2, r).is_identity() {
            return Err("Input divisor does not lie in the claimed order-r subgroup".into());
        }
    }

    // Build factor base (charged to setup_ops)
    let fb = FactorBase1::build(curve);
    let fb_size = fb.len();
    if fb_size < GENUS + 2 {
        return Err(format!("Factor base too small ({fb_size})"));
    }

    let fb_over_sqrt_r = if let Some(r) = r_opt {
        let half_sqrt_r = r.isqrt().shr1();
        if U256::from_u64(fb_size as u64) >= half_sqrt_r {
            return Err(format!(
                "Factor base |FB|={fb_size} violates |FB| < 0.5*sqrt(r) (half_sqrt_r={half_sqrt_r})"
            ));
        }
        Some((fb_size as f64) / r.to_f64().sqrt())
    } else {
        None
    };

    match method {
        SolverMethod::FrozenR1Quad2Lp => {
            let r = r_opt.ok_or("FrozenR1Quad2Lp requires known subgroup order r")?;
            solve_r1_quad2lp_walk(curve, &fb, d1, d2, r, fb_over_sqrt_r, seed, ops_start)
        }
        SolverMethod::FrozenR1OddPencilSieve => {
            let r = r_opt.ok_or("FrozenR1OddPencilSieve requires known subgroup order r")?;
            solve_r1_odd_sieve(
                curve,
                &fb,
                d1,
                d2,
                r,
                fb_over_sqrt_r,
                false,
                seed,
                ops_start,
            )
        }
        SolverMethod::FrozenR1CollisionTarget => {
            let r = r_opt.ok_or("FrozenR1CollisionTarget requires known subgroup order r")?;
            solve_r1_odd_sieve(curve, &fb, d1, d2, r, fb_over_sqrt_r, true, seed, ops_start)
        }
        SolverMethod::R2L1SplitEvenPade => {
            let r = r_opt.ok_or("R2L1SplitEvenPade requires known subgroup order r")?;
            solve_r2_l1_pade(curve, &fb, d1, d2, r, fb_over_sqrt_r, seed, ops_start)
        }
        SolverMethod::R2L2BernsteinTree { batch_size } => {
            let r = r_opt.ok_or("R2L2BernsteinTree requires known subgroup order r")?;
            solve_r2_l2_bernstein(
                curve,
                &fb,
                d1,
                d2,
                r,
                fb_over_sqrt_r,
                batch_size,
                seed,
                ops_start,
            )
        }
        SolverMethod::R2L3GraySieveCollision => {
            let r = r_opt.ok_or("R2L3GraySieveCollision requires known subgroup order r")?;
            solve_r2_gray_and_dcap(
                curve,
                &fb,
                d1,
                d2,
                r,
                fb_over_sqrt_r,
                0,
                method.label(),
                seed,
                ops_start,
            )
        }
        SolverMethod::R2L4DcapContracted { d_cap } => {
            let r = r_opt.ok_or("R2L4DcapContracted requires known subgroup order r")?;
            solve_r2_gray_and_dcap(
                curve,
                &fb,
                d1,
                d2,
                r,
                fb_over_sqrt_r,
                d_cap,
                method.label(),
                seed,
                ops_start,
            )
        }
        SolverMethod::R2L4OrderFreeCrt { d_cap } => {
            solve_r2_l4_order_free(curve, &fb, d1, d2, d_cap, seed, ops_start)
        }
    }
}

// ---------------------------------------------------------------------------
// Arm 1: Frozen-R1-Quad2LP-IC (Cantor walk + Quad-2LP + 2-core Wiedemann)
// ---------------------------------------------------------------------------

#[allow(clippy::too_many_arguments)]
fn solve_r1_quad2lp_walk(
    curve: &Curve8,
    fb: &FactorBase1,
    d1: Div8,
    d2: Div8,
    r: U256,
    fb_over_sqrt_r: Option<f64>,
    seed: u64,
    ops_start: OpCounter,
) -> Result<SolveReceipt, String> {
    let ops_setup = curve.ops().delta_since(ops_start);
    let ops_rel_start = curve.ops();

    let mut rng = Prng::new(seed ^ 0x41_021B);
    let fb_size = fb.len();
    // Columns 0..fb_size are FB; fb_size is D_1; fb_size+1 is D_2; >= fb_size+2 are Quad LP
    let col_d1 = fb_size;
    let col_d2 = fb_size + 1;
    let protected_cols = fb_size + 2;
    let mut lp_idx = LpIndex::new(protected_cols);

    // Precompute small random step table for fast 1-Cantor-add walk
    const TABLE: usize = 16;
    let mut step_a = [0u64; TABLE];
    let mut step_b = [0u64; TABLE];
    let mut step_div = [Div8::IDENTITY; TABLE];
    let mut group_ops = 0u64;
    for i in 0..TABLE {
        step_a[i] = 1 + (rng.next_u64() % 10_000);
        step_b[i] = 1 + (rng.next_u64() % 10_000);
        let t1 = curve.mul_u64(d1, step_a[i]);
        let t2 = curve.mul_u64(d2, step_b[i]);
        step_div[i] = curve.add(t1, t2);
        group_ops += 28;
    }

    let mut cur_a = step_a[0];
    let mut cur_b = step_b[0];
    let mut cur_div = step_div[0];

    let mut raw_rows: Vec<IntRow> = Vec::new();
    let check_interval = (fb_size / 2).max(16);
    let max_steps = 450_000usize;

    for step in 0..max_steps {
        if let Some(dec) = split_divisor(curve, fb, &cur_div, SplitMode::Quad2Lp, &mut rng) {
            let mut row = lp_idx.encode_decomp(&dec);
            row.push((col_d1, -(cur_a as i64)));
            row.push((col_d2, -(cur_b as i64)));
            raw_rows.push(row);

            if raw_rows.len() >= fb_size + 8 && raw_rows.len().is_multiple_of(check_interval) {
                let ops_rel = curve.ops().delta_since(ops_rel_start);
                let ops_la_start = curve.ops();
                let sys = peel_2core_and_contract(
                    &raw_rows,
                    protected_cols,
                    lp_idx.total_cols(),
                    0,
                    36,
                    Some(r),
                    &curve.k,
                );
                let n_act = sys.active_cols.len();
                if sys.rows_mod.len() >= n_act + 3
                    && sys.global_to_active.contains_key(&col_d1)
                    && sys.global_to_active.contains_key(&col_d2)
                {
                    if let Some(x) = solve_right_nullvector_u256(
                        &sys.rows_mod,
                        n_act,
                        r,
                        seed ^ (step as u64),
                        &curve.k,
                    ) {
                        let l1 = x[sys.global_to_active[&col_d1]];
                        let l2 = x[sys.global_to_active[&col_d2]];
                        if let Some(inv_l1) = l1.inv_mod(r) {
                            let d_hat = l2.mul_mod(inv_l1, r);
                            let ops_la = curve.ops().delta_since(ops_la_start);
                            let ops_ver_start = curve.ops();
                            let verified = curve.mul_u256_rtl(d1, d_hat) == d2;
                            let ops_ver = curve.ops().delta_since(ops_ver_start);
                            if verified {
                                return Ok(SolveReceipt {
                                    method: SolverMethod::FrozenR1Quad2Lp.label(),
                                    p: curve.p(),
                                    seed,
                                    fb_size,
                                    fb_over_sqrt_r,
                                    d_hat,
                                    recovered_order: None,
                                    verified_on_jac: true,
                                    setup_ops: ops_setup,
                                    relation_ops: ops_rel,
                                    la_ops: ops_la,
                                    descent_ops: OpCounter::default(),
                                    verify_ops: ops_ver,
                                    total_ops: curve.ops().delta_since(ops_start),
                                    relations_collected: raw_rows.len(),
                                    group_ops,
                                    contraction: sys.stats,
                                    gray_stats: None,
                                    crt_primes_used: 0,
                                    bernstein_setup_fpm: 0,
                                });
                            }
                        }
                    }
                }
            }
        }
        let pick = (rng.next_u64() as usize) % TABLE;
        cur_div = curve.add(cur_div, step_div[pick]);
        cur_a += step_a[pick];
        cur_b += step_b[pick];
        group_ops += 1;
    }

    Err("FrozenR1Quad2Lp did not converge within step budget".into())
}

// ---------------------------------------------------------------------------
// Arms 2 & 3: Frozen-R1-OddPencilSieve & Frozen-R1-CollisionTarget
// ---------------------------------------------------------------------------

#[allow(clippy::too_many_arguments)]
fn solve_r1_odd_sieve(
    curve: &Curve8,
    fb: &FactorBase1,
    d1: Div8,
    d2: Div8,
    r: U256,
    fb_over_sqrt_r: Option<f64>,
    use_collision_target: bool,
    seed: u64,
    ops_start: OpCounter,
) -> Result<SolveReceipt, String> {
    let ops_setup = curve.ops().delta_since(ops_start);
    let ops_rel_start = curve.ops();

    let fb_size = fb.len();
    let mut rng = Prng::new(seed ^ 0x41_51E0);
    let mut sieve = OddPencilSieve::new(curve.p(), fb_size);
    let mut lp_idx = LpIndex::new(fb_size);
    let mut raw_rows: Vec<IntRow> = Vec::new();
    let mut group_ops = 0u64;

    // Generate pure FB+LP relations via FB-tuple degree-8 divisors + odd-model pencil sieve
    let min_hits: u16 = if fb_size >= 24 {
        4
    } else if fb_size >= 15 {
        3
    } else if fb_size >= 11 {
        2
    } else {
        1
    };
    let mut batch_decomps: Vec<SplitDecomposition> = Vec::new();
    let mut seen_rows: HashSet<IntRow> = HashSet::new();
    let mut last_checked_unique = 0usize;
    let check_step = (fb_size / 2).max(8);

    for outer in 0..180_000usize {
        // Sample 8 distinct FB points with random signs and build (U_8, V_8) directly (zero Cantor!)
        let Some((d_tuple, lhs_terms)) = build_odd_fb_tuple(curve, fb, &mut rng) else {
            continue;
        };
        batch_decomps.clear();
        sieve.sweep_divisor(
            curve,
            fb,
            &d_tuple,
            min_hits,
            24,
            &mut rng,
            &mut batch_decomps,
        );
        for mut dec in batch_decomps.drain(..) {
            // Exact relation: D_tuple + D_R == 0 on Jac(C_8)
            for &(idx, sgn) in &lhs_terms {
                dec.accumulate_deg1(idx, sgn);
            }
            dec.canonicalize();
            let norm = normalize_int_row(&lp_idx.encode_decomp(&dec));
            if !norm.is_empty() && seen_rows.insert(norm.clone()) {
                raw_rows.push(norm);
            }
        }

        if raw_rows.len() >= fb_size + 12 && raw_rows.len() >= last_checked_unique + check_step {
            last_checked_unique = raw_rows.len();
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
            let fb_covered = (0..fb_size)
                .filter(|c| sys.global_to_active.contains_key(c))
                .count();
            if sys.rows_mod.len() >= n_act + 6 && fb_covered == fb_size {
                if let Some(x) = solve_right_nullvector_u256(
                    &sys.rows_mod,
                    n_act,
                    r,
                    seed ^ (outer as u64),
                    &curve.k,
                ) {
                    let mut logs_by_global: HashMap<usize, U256> = HashMap::with_capacity(n_act);
                    for (local_i, &glob_c) in sys.active_cols.iter().enumerate() {
                        logs_by_global.insert(glob_c, x[local_i]);
                    }
                    let ops_la = curve.ops().delta_since(ops_la_start);

                    // Target descent on D_1 and D_2
                    let ops_desc_start = curve.ops();
                    let (d_hat_opt, desc_gops) = run_target_descent(
                        curve,
                        fb,
                        None,
                        &mut sieve,
                        d1,
                        d2,
                        r,
                        &lp_idx,
                        &logs_by_global,
                        use_collision_target,
                        false,
                        &mut rng,
                    );
                    group_ops += desc_gops;
                    let ops_desc = curve.ops().delta_since(ops_desc_start);

                    if let Some(d_hat) = d_hat_opt {
                        let ops_ver_start = curve.ops();
                        let verified = curve.mul_u256_rtl(d1, d_hat) == d2;
                        let ops_ver = curve.ops().delta_since(ops_ver_start);
                        if verified {
                            let label = if use_collision_target {
                                SolverMethod::FrozenR1CollisionTarget.label()
                            } else {
                                SolverMethod::FrozenR1OddPencilSieve.label()
                            };
                            return Ok(SolveReceipt {
                                method: label,
                                p: curve.p(),
                                seed,
                                fb_size,
                                fb_over_sqrt_r,
                                d_hat,
                                recovered_order: None,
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
                                gray_stats: None,
                                crt_primes_used: 0,
                                bernstein_setup_fpm: 0,
                            });
                        }
                    }
                }
            }
        }
    }

    Err(format!(
        "FrozenR1OddPencilSieve did not converge (fb={fb_size}, raw_rows={}, total_cols={})",
        raw_rows.len(),
        lp_idx.total_cols()
    ))
}

// ---------------------------------------------------------------------------
// Arm 4: R2-L1 Balanced Split Even-Model Padé Degree-<=8 Splitting
// ---------------------------------------------------------------------------

#[allow(clippy::too_many_arguments)]
fn solve_r2_l1_pade(
    curve: &Curve8,
    fb: &FactorBase1,
    d1: Div8,
    d2: Div8,
    r: U256,
    fb_over_sqrt_r: Option<f64>,
    seed: u64,
    ops_start: OpCounter,
) -> Result<SolveReceipt, String> {
    let even = EvenModel8::build(curve, fb)?;
    let ops_setup = curve.ops().delta_since(ops_start);
    let ops_rel_start = curve.ops();

    let fb_size = fb.len();
    let affine_fb: Vec<usize> = (0..fb_size).filter(|&i| i != even.p0_fb_idx).collect();
    if affine_fb.len() < GENUS {
        return Err("Not enough affine even-model FB points".into());
    }

    let mut rng = Prng::new(seed ^ 0x4211_9ADE);
    let mut lp_idx = LpIndex::new(fb_size);
    let mut raw_rows: Vec<IntRow> = Vec::new();
    let mut sieve = OddPencilSieve::new(curve.p(), fb_size);
    let mut group_ops = 0u64;

    let mut seen_rows: HashSet<IntRow> = HashSet::new();
    let mut last_checked_rels = 0usize;
    let check_step = (fb_size / 2).max(10);
    for outer in 0..250_000usize {
        // Sample 8 distinct affine even-model FB points (zero Cantor ops!)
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
        let convs = even.pade_convergents(curve, &u_e, &v_e);
        for res in convs {
            if let Some(mut dec) = even.split_even_residual(curve, &res, pade_mode, &mut rng) {
                // Exact relation: D_U + dec == 0 on Jac(C_8)
                dec.add_scaled(&lhs, 1);
                dec.canonicalize();
                let norm = normalize_int_row(&lp_idx.encode_decomp(&dec));
                if !norm.is_empty() && seen_rows.insert(norm.clone()) {
                    raw_rows.push(norm);
                }
            }
        }

        if raw_rows.len() >= fb_size + 12 && raw_rows.len() >= last_checked_rels + check_step {
            last_checked_rels = raw_rows.len();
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
            let fb_covered = (0..fb_size)
                .filter(|c| sys.global_to_active.contains_key(c))
                .count();
            if sys.rows_mod.len() >= n_act + 6 && fb_covered == fb_size {
                if let Some(x) = solve_right_nullvector_u256(
                    &sys.rows_mod,
                    n_act,
                    r,
                    seed ^ (outer as u64),
                    &curve.k,
                ) {
                    let mut logs_by_global: HashMap<usize, U256> = HashMap::with_capacity(n_act);
                    for (local_i, &glob_c) in sys.active_cols.iter().enumerate() {
                        logs_by_global.insert(glob_c, x[local_i]);
                    }
                    let ops_la = curve.ops().delta_since(ops_la_start);

                    let ops_desc_start = curve.ops();
                    let (d_hat_opt, desc_gops) = run_target_descent(
                        curve,
                        fb,
                        Some(&even),
                        &mut sieve,
                        d1,
                        d2,
                        r,
                        &lp_idx,
                        &logs_by_global,
                        true,
                        true,
                        &mut rng,
                    );
                    group_ops += desc_gops;
                    let ops_desc = curve.ops().delta_since(ops_desc_start);

                    if let Some(d_hat) = d_hat_opt {
                        let ops_ver_start = curve.ops();
                        let verified = curve.mul_u256_rtl(d1, d_hat) == d2;
                        let ops_ver = curve.ops().delta_since(ops_ver_start);
                        if verified {
                            return Ok(SolveReceipt {
                                method: SolverMethod::R2L1SplitEvenPade.label(),
                                p: curve.p(),
                                seed,
                                fb_size,
                                fb_over_sqrt_r,
                                d_hat,
                                recovered_order: None,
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
                                gray_stats: None,
                                crt_primes_used: 0,
                                bernstein_setup_fpm: 0,
                            });
                        }
                    }
                }
            }
        }
    }

    Err("R2L1SplitEvenPade did not converge".into())
}

// ---------------------------------------------------------------------------
// Arm 5: R2-L2 Bernstein Remainder-Tree Batch Smoothness on Padé Deg-<=8
// ---------------------------------------------------------------------------

#[allow(clippy::too_many_arguments)]
fn solve_r2_l2_bernstein(
    curve: &Curve8,
    fb: &FactorBase1,
    d1: Div8,
    d2: Div8,
    r: U256,
    fb_over_sqrt_r: Option<f64>,
    batch_size: usize,
    seed: u64,
    ops_start: OpCounter,
) -> Result<SolveReceipt, String> {
    let even = EvenModel8::build(curve, fb)?;
    let tree = FactorBaseProductTree::build_even_full(curve, &even);
    let bernstein_setup_fpm = tree.setup_ops.fpm();
    let ops_setup = curve.ops().delta_since(ops_start);
    let ops_rel_start = curve.ops();

    let fb_size = fb.len();
    let affine_fb: Vec<usize> = (0..fb_size).filter(|&i| i != even.p0_fb_idx).collect();
    let mut rng = Prng::new(seed ^ 0x4212_B347);
    let mut lp_idx = LpIndex::new(fb_size);
    let mut raw_rows: Vec<IntRow> = Vec::new();
    let mut sieve = OddPencilSieve::new(curve.p(), fb_size);
    let mut group_ops = 0u64;

    let batch_m = batch_size.max(4);
    let mut cand_polys: Vec<(Poly, Poly, i32)> = Vec::with_capacity(batch_m + 6);
    let mut cand_lhs: Vec<SplitDecomposition> = Vec::with_capacity(batch_m + 6);
    let mut seen_rows: HashSet<IntRow> = HashSet::new();
    let mut last_checked_rels = 0usize;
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
        let convs = even.pade_convergents(curve, &u_e, &v_e);
        for res in convs {
            cand_polys.push((res.resid_u, res.resid_v, res.reg_coeff));
            cand_lhs.push(lhs.clone());
        }

        if cand_polys.len() < batch_m {
            continue;
        }
        // Flush batch through Bernstein Subproduct / Remainder Tree!
        let batch_out =
            bernstein_batch_split_even(curve, &even, &tree, &cand_polys, true, &mut rng);
        for ((_, dec_opt), lhs_ref) in batch_out.into_iter().zip(cand_lhs.iter()) {
            if let Some(mut dec) = dec_opt {
                dec.add_scaled(lhs_ref, 1);
                dec.canonicalize();
                let norm = normalize_int_row(&lp_idx.encode_decomp(&dec));
                if !norm.is_empty() && seen_rows.insert(norm.clone()) {
                    raw_rows.push(norm);
                }
            }
        }
        cand_polys.clear();
        cand_lhs.clear();

        if raw_rows.len() >= fb_size + 12 && raw_rows.len() >= last_checked_rels + check_step {
            last_checked_rels = raw_rows.len();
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
            let fb_covered = (0..fb_size)
                .filter(|c| sys.global_to_active.contains_key(c))
                .count();
            if sys.rows_mod.len() >= n_act + 6 && fb_covered == fb_size {
                if let Some(x) = solve_right_nullvector_u256(
                    &sys.rows_mod,
                    n_act,
                    r,
                    seed ^ (outer as u64),
                    &curve.k,
                ) {
                    let mut logs_by_global: HashMap<usize, U256> = HashMap::with_capacity(n_act);
                    for (local_i, &glob_c) in sys.active_cols.iter().enumerate() {
                        logs_by_global.insert(glob_c, x[local_i]);
                    }
                    let ops_la = curve.ops().delta_since(ops_la_start);

                    let ops_desc_start = curve.ops();
                    let (d_hat_opt, desc_gops) = run_target_descent(
                        curve,
                        fb,
                        Some(&even),
                        &mut sieve,
                        d1,
                        d2,
                        r,
                        &lp_idx,
                        &logs_by_global,
                        true,
                        true,
                        &mut rng,
                    );
                    group_ops += desc_gops;
                    let ops_desc = curve.ops().delta_since(ops_desc_start);

                    if let Some(d_hat) = d_hat_opt {
                        let ops_ver_start = curve.ops();
                        let verified = curve.mul_u256_rtl(d1, d_hat) == d2;
                        let ops_ver = curve.ops().delta_since(ops_ver_start);
                        if verified {
                            return Ok(SolveReceipt {
                                method: SolverMethod::R2L2BernsteinTree { batch_size }.label(),
                                p: curve.p(),
                                seed,
                                fb_size,
                                fb_over_sqrt_r,
                                d_hat,
                                recovered_order: None,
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
                                gray_stats: None,
                                crt_primes_used: 0,
                                bernstein_setup_fpm,
                            });
                        }
                    }
                }
            }
        }
    }

    Err("R2L2BernsteinTree did not converge".into())
}

// ---------------------------------------------------------------------------
// Arms 6 & 7: R2-L3 Rank-1 Gray-Code Sieve + R2-L4 D_cap Contraction
// ---------------------------------------------------------------------------

#[allow(clippy::too_many_arguments)]
fn solve_r2_gray_and_dcap(
    curve: &Curve8,
    fb: &FactorBase1,
    d1: Div8,
    d2: Div8,
    r: U256,
    fb_over_sqrt_r: Option<f64>,
    d_cap: usize,
    label: String,
    seed: u64,
    ops_start: OpCounter,
) -> Result<SolveReceipt, String> {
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
    let mut last_checked_unique = 0usize;
    let check_step = (fb_size / 2).max(8);
    let mut dbg_last = (0usize, 0usize, 0usize, 0usize, 0usize, 0usize);
    let mut stagnant_tuples = 0usize;
    let mut gray_saturated = false;
    let affine_fb: Vec<usize> = (0..fb_size).filter(|&i| i != even.p0_fb_idx).collect();
    for tuple_iter in 0..80_000usize {
        let mut idxs = [0usize; GENUS];
        let mut picked_new = false;
        if !gray_saturated {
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
                gray_saturated = true;
            }
        }
        batch.clear();
        if picked_new {
            gray.sweep_odd_tuple(curve, fb, &idxs, min_hits, 28, &mut rng, &mut batch);
        } else {
            // When small-|FB| odd-model C(|FB|, 8) Quad-2LP space saturates, supplement with
            // zero-Cantor R2-L1 split-even Padé deg-<=8 convergents (distinct deg-18 relations)!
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
        let before_unique = raw_rows.len();
        for dec in batch.drain(..) {
            let norm = normalize_int_row(&lp_idx.encode_decomp(&dec));
            if !norm.is_empty() && seen_rows.insert(norm.clone()) {
                raw_rows.push(norm);
            }
        }
        if picked_new {
            if raw_rows.len() == before_unique {
                stagnant_tuples += 1;
                if fb_size <= 16 && stagnant_tuples >= 28 && raw_rows.len() >= 80 {
                    gray_saturated = true;
                }
            } else {
                stagnant_tuples = 0;
            }
        }

        if raw_rows.len() >= fb_size + 12 && raw_rows.len() >= last_checked_unique + check_step {
            last_checked_unique = raw_rows.len();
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
            let fb_covered = (0..fb_size)
                .filter(|c| sys.global_to_active.contains_key(c))
                .count();
            dbg_last.0 = sys.stats.dedup_rows;
            dbg_last.1 = n_act;
            dbg_last.2 = sys.rows_mod.len();
            dbg_last.3 = fb_covered;
            if sys.rows_mod.len() >= n_act + 6 && fb_covered == fb_size {
                if let Some(x) = solve_right_nullvector_u256(
                    &sys.rows_mod,
                    n_act,
                    r,
                    seed ^ (tuple_iter as u64),
                    &curve.k,
                ) {
                    dbg_last.4 += 1;
                    let mut logs_by_global: HashMap<usize, U256> =
                        HashMap::with_capacity(n_act + sys.pivots.len());
                    for (local_i, &glob_c) in sys.active_cols.iter().enumerate() {
                        logs_by_global.insert(glob_c, x[local_i]);
                    }
                    // Back-substitute contracted LP pivots so target descent can use them too!
                    back_substitute_pivots(&sys.pivots, r, &mut logs_by_global, &curve.k);
                    let ops_la = curve.ops().delta_since(ops_la_start);

                    let ops_desc_start = curve.ops();
                    let (d_hat_opt, desc_gops) = run_target_descent(
                        curve,
                        fb,
                        Some(&even),
                        &mut sieve,
                        d1,
                        d2,
                        r,
                        &lp_idx,
                        &logs_by_global,
                        true,
                        true,
                        &mut rng,
                    );
                    group_ops += desc_gops;
                    let ops_desc = curve.ops().delta_since(ops_desc_start);

                    if let Some(d_hat) = d_hat_opt {
                        dbg_last.5 += 1;
                        let ops_ver_start = curve.ops();
                        let verified = curve.mul_u256_rtl(d1, d_hat) == d2;
                        let ops_ver = curve.ops().delta_since(ops_ver_start);
                        if verified {
                            return Ok(SolveReceipt {
                                method: label,
                                p: curve.p(),
                                seed,
                                fb_size,
                                fb_over_sqrt_r,
                                d_hat,
                                recovered_order: None,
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
                                gray_stats: Some(gray.stats),
                                crt_primes_used: 0,
                                bernstein_setup_fpm: 0,
                            });
                        }
                    }
                }
            }
        }
    }

    Err(format!(
        "R2-L3/L4 Gray+Dcap did not converge (fb={fb_size}, tuples={}, sweeps={}, hot={}, emitted={}, raw_rows={}, total_cols={}, dedup={}, n_act={}, rows_mod={}, fb_cov={}, wied={}, desc={})",
        gray.stats.tuples_processed,
        gray.stats.gray_sweeps,
        gray.stats.hot_buckets_tested,
        gray.stats.relations_emitted,
        raw_rows.len(),
        lp_idx.total_cols(),
        dbg_last.0,
        dbg_last.1,
        dbg_last.2,
        dbg_last.3,
        dbg_last.4,
        dbg_last.5
    ))
}

// ---------------------------------------------------------------------------
// Arm 8: R2-L4 Order-Free Multi-Prime CRT Sparse Wiedemann (`r = None`!)
// ---------------------------------------------------------------------------

fn solve_r2_l4_order_free(
    curve: &Curve8,
    fb: &FactorBase1,
    d1: Div8,
    d2: Div8,
    d_cap: usize,
    seed: u64,
    ops_start: OpCounter,
) -> Result<SolveReceipt, String> {
    let even = EvenModel8::build(curve, fb)?;
    let ops_setup = curve.ops().delta_since(ops_start);
    let ops_rel_start = curve.ops();

    let fb_size = fb.len();
    let mut rng = Prng::new(seed ^ 0x4214_0F4E);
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
    let mut last_checked_unique = 0usize;
    let check_step = (fb_size / 2).max(8);
    let mut stagnant_tuples = 0usize;
    let mut gray_saturated = false;
    let affine_fb: Vec<usize> = (0..fb_size).filter(|&i| i != even.p0_fb_idx).collect();
    for tuple_iter in 0..80_000usize {
        let mut idxs = [0usize; GENUS];
        let mut picked_new = false;
        if !gray_saturated {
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
                gray_saturated = true;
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
        let before_unique = raw_rows.len();
        for dec in batch.drain(..) {
            let norm = normalize_int_row(&lp_idx.encode_decomp(&dec));
            if !norm.is_empty() && seen_rows.insert(norm.clone()) {
                raw_rows.push(norm);
            }
        }
        if picked_new {
            if raw_rows.len() == before_unique {
                stagnant_tuples += 1;
                if fb_size <= 16 && stagnant_tuples >= 28 && raw_rows.len() >= 80 {
                    gray_saturated = true;
                }
            } else {
                stagnant_tuples = 0;
            }
        }

        if raw_rows.len() < fb_size + 14 || raw_rows.len() < last_checked_unique + check_step {
            continue;
        }
        last_checked_unique = raw_rows.len();
        let ops_rel = curve.ops().delta_since(ops_rel_start);
        let ops_la_start = curve.ops();
        let sys = peel_2core_and_contract(
            &raw_rows,
            fb_size,
            lp_idx.total_cols(),
            d_cap,
            32,
            None, // Exact integer contraction — ZERO order knowledge!
            &curve.k,
        );
        let n_act = sys.active_cols.len();
        let fb_covered = (0..fb_size)
            .filter(|c| sys.global_to_active.contains_key(c))
            .count();
        if sys.rows_int.len() < n_act + 6 || fb_covered < fb_size {
            continue;
        }
        let ops_contract = curve.ops().delta_since(ops_la_start);

        // Pure algebraic target descent strictly into active columns (for exact integer vectors v1, v2)
        let ops_desc_start = curve.ops();
        let accept_active = |qp: &QuadPlace| -> bool {
            lp_idx
                .get(qp)
                .is_some_and(|g| sys.global_to_active.contains_key(&g))
        };

        // Descend [a1] D_1 (a1 >= 1)
        let mut target1: Option<(u64, Vec<i64>)> = None;
        let mut cur_t1 = d1;
        for a1_cur in 1u64..=12_000 {
            if let Some(dec) = pade_and_collision_split_target(
                curve,
                fb,
                &even,
                &mut sieve,
                &cur_t1,
                &accept_active,
                &mut rng,
            ) {
                let mut v = vec![0i64; n_act];
                for &(i, c) in &dec.deg1_terms {
                    v[sys.global_to_active[&i]] += i64::from(c);
                }
                for &(qp, c) in &dec.quad_terms {
                    let g = lp_idx.get(&qp).unwrap();
                    v[sys.global_to_active[&g]] += i64::from(c);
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

        // Descend [a2] D_1 + [b2] D_2 (b2 = 1)
        let mut target2: Option<(u64, u64, Vec<i64>)> = None;
        let mut cur_t2 = curve.add(d1, d2);
        let b2_cur = 1u64;
        group_ops += 1;
        for a2_cur in 1u64..=12_000 {
            if let Some(dec) = pade_and_collision_split_target(
                curve,
                fb,
                &even,
                &mut sieve,
                &cur_t2,
                &accept_active,
                &mut rng,
            ) {
                let mut v = vec![0i64; n_act];
                for &(i, c) in &dec.deg1_terms {
                    v[sys.global_to_active[&i]] += i64::from(c);
                }
                for &(qp, c) in &dec.quad_terms {
                    let g = lp_idx.get(&qp).unwrap();
                    v[sys.global_to_active[&g]] += i64::from(c);
                }
                target2 = Some((a2_cur, b2_cur, v));
                break;
            }
            cur_t2 = curve.add(cur_t2, d1);
            group_ops += 1;
        }
        let ops_desc = curve.ops().delta_since(ops_desc_start);
        let Some((a2, b2, v2_active)) = target2 else {
            continue;
        };

        // Solve completely order-free via Multi-Prime CRT Sparse Wiedemann + Wang RR!
        let ops_crt_start = curve.ops();
        let crt_res = solve_order_free_crt_wiedemann(
            &sys,
            &v1_active,
            a1,
            &v2_active,
            a2,
            b2,
            seed ^ (tuple_iter as u64) ^ 0x0F4E,
            &curve.k,
            &mut |cand_ord| curve.mul_u256(d1, cand_ord).is_identity(),
            &mut |cand_d| curve.mul_u256_rtl(d1, cand_d) == d2,
        );
        let ops_crt = curve.ops().delta_since(ops_crt_start);

        if let Some(res) = crt_res {
            let ops_ver_start = curve.ops();
            let verified = curve.mul_u256_rtl(d1, res.d_hat) == d2;
            let ops_ver = curve.ops().delta_since(ops_ver_start);
            if verified {
                let mut total_la = ops_contract;
                total_la.add_assign(ops_crt);
                let fb_ratio = (fb_size as f64) / res.recovered_order.to_f64().sqrt();
                return Ok(SolveReceipt {
                    method: SolverMethod::R2L4OrderFreeCrt { d_cap }.label(),
                    p: curve.p(),
                    seed,
                    fb_size,
                    fb_over_sqrt_r: Some(fb_ratio),
                    d_hat: res.d_hat,
                    recovered_order: Some(res.recovered_order),
                    verified_on_jac: true,
                    setup_ops: ops_setup,
                    relation_ops: ops_rel,
                    la_ops: total_la,
                    descent_ops: ops_desc,
                    verify_ops: ops_ver,
                    total_ops: curve.ops().delta_since(ops_start),
                    relations_collected: raw_rows.len(),
                    group_ops,
                    contraction: sys.stats,
                    gray_stats: Some(gray.stats),
                    crt_primes_used: res.crt_primes_used_total,
                    bernstein_setup_fpm: 0,
                });
            }
        }
    }

    Err(format!(
        "R2L4OrderFreeCrt did not converge (fb={fb_size}, raw_rows={}, total_cols={})",
        raw_rows.len(),
        lp_idx.total_cols()
    ))
}

// ---------------------------------------------------------------------------
// Shared Pure-IC Target Descent & Odd FB-Tuple Helper
// ---------------------------------------------------------------------------

fn build_odd_fb_tuple(
    curve: &Curve8,
    fb: &FactorBase1,
    rng: &mut Prng,
) -> Option<(Div8, Vec<(usize, i32)>)> {
    let k = &curve.k;
    let m = fb.len();
    let mut idxs = [0usize; GENUS];
    let mut signs = [1i8; GENUS];
    let mut cnt = 0;
    while cnt < GENUS {
        let cand = (rng.next_u64() as usize) % m;
        if !idxs[..cnt].contains(&cand) {
            idxs[cnt] = cand;
            signs[cnt] = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
            cnt += 1;
        }
    }
    let mut xs = [0u64; GENUS];
    let mut ys = [0u64; GENUS];
    let mut lhs = Vec::with_capacity(GENUS);
    for r in 0..GENUS {
        let pl = fb.places[idxs[r]];
        xs[r] = pl.x;
        ys[r] = if signs[r] > 0 {
            pl.y_canon
        } else {
            k.neg(pl.y_canon)
        };
        lhs.push((idxs[r], i32::from(signs[r])));
    }
    let mut u = Poly::ONE;
    for &x in &xs {
        u = k.poly_mul(&u, &Poly::from_slice(&[k.neg(x), 1]));
    }
    let du = k.poly_deriv(&u);
    let mut denoms = [0u64; GENUS];
    for r in 0..GENUS {
        denoms[r] = k.poly_eval(&du, xs[r]);
        if denoms[r] == 0 {
            return None;
        }
    }
    let invs = k.batch_inv(&denoms);
    let mut v = Poly::ZERO;
    for r in 0..GENUS {
        let (basis, _) = k.poly_div_rem(&u, &Poly::from_slice(&[k.neg(xs[r]), 1]));
        v = k.poly_add(&v, &k.poly_scale(&basis, k.mul(ys[r], invs[r])));
    }
    Some((curve.pack(&u, &v), lhs))
}

#[allow(clippy::too_many_arguments)]
fn run_target_descent(
    curve: &Curve8,
    fb: &FactorBase1,
    even_opt: Option<&EvenModel8>,
    sieve: &mut OddPencilSieve,
    d1: Div8,
    d2: Div8,
    r: U256,
    lp_idx: &LpIndex,
    logs_by_global: &HashMap<usize, U256>,
    use_collision: bool,
    use_pade_even: bool,
    rng: &mut Prng,
) -> (Option<U256>, u64) {
    let accept_quad = |qp: &QuadPlace| -> bool {
        lp_idx
            .get(qp)
            .is_some_and(|g| logs_by_global.contains_key(&g))
    };

    let eval_log = |dec: &SplitDecomposition| -> Option<U256> {
        let mut acc = U256::ZERO;
        for &(i, c) in &dec.deg1_terms {
            let l = *logs_by_global.get(&i)?;
            acc = acc.add_mod(U256::from_i64_mod(i64::from(c), r).mul_mod(l, r), r);
        }
        for &(qp, c) in &dec.quad_terms {
            let g = lp_idx.get(&qp)?;
            let l = *logs_by_global.get(&g)?;
            acc = acc.add_mod(U256::from_i64_mod(i64::from(c), r).mul_mod(l, r), r);
        }
        Some(acc)
    };

    let mut group_ops = 0u64;
    let max_desc_steps: u64 = if use_collision || use_pade_even {
        12_000
    } else {
        60_000
    };
    let mut split_one = |base: Div8, step_d: Div8, rng: &mut Prng| -> Option<(u64, U256)> {
        let mut cur = base;
        for step in 0u64..max_desc_steps {
            let dec_opt = if use_pade_even {
                if let Some(even) = even_opt {
                    pade_and_collision_split_target(curve, fb, even, sieve, &cur, &accept_quad, rng)
                } else {
                    collision_pencil_split_target(curve, fb, sieve, &cur, &accept_quad, rng)
                }
            } else if use_collision {
                collision_pencil_split_target(curve, fb, sieve, &cur, &accept_quad, rng)
            } else {
                split_divisor(curve, fb, &cur, SplitMode::Quad2Lp, rng)
                    .filter(|dec| dec.quad_terms.iter().all(|(qp, _)| accept_quad(qp)))
            };
            if let Some(dec) = dec_opt {
                if let Some(lv) = eval_log(&dec) {
                    return Some((step, lv));
                }
            }
            cur = curve.add(cur, step_d);
            group_ops += 1;
        }
        None
    };

    // Descend D_1 + s1 * D_1 = (1 + s1) * D_1
    let Some((s1, log_t1)) = split_one(d1, d1, rng) else {
        return (None, group_ops);
    };
    let Some(inv_a1) = U256::from_u64(1 + s1).inv_mod(r) else {
        return (None, group_ops);
    };
    let log_d1 = log_t1.mul_mod(inv_a1, r);
    let Some(inv_log_d1) = log_d1.inv_mod(r) else {
        return (None, group_ops);
    };

    // Descend D_2 + s2 * D_1
    let Some((s2, log_t2)) = split_one(d2, d1, rng) else {
        return (None, group_ops);
    };
    let log_d2 = log_t2.sub_mod(U256::from_u64(s2).mul_mod(log_d1, r), r);
    let d_hat = log_d2.mul_mod(inv_log_d1, r);
    (Some(d_hat), group_ops)
}

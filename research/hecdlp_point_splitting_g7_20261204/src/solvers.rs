//! Coordinate-only genus-7 Jacobian logarithm solvers:
//! - Baselines: `BaselineRhoNeg`, `BaselineRhoAuto30`, `BaselineIcDeg1`, `BaselineIcDenseB2`
//! - Leads: `LeadG7L1Quad1Lp`, `LeadG7L1Quad2Lp`, `LeadG7L2PencilSieve`,
//!   `LeadG7L3Tuple8SingleRed`, `LeadG7L3Tuple8Zeta15`, `LeadG7L4DiffDescentImplicit2Core`.

use std::collections::{HashMap, HashSet};

use crate::curve::{Curve7, Divisor7, GENUS};
use crate::field::{
    add_mod_u128, fp_add, fp_batch_inv, fp_mul, fp_neg, fp_sqr, fp_sub, inv_mod_u128, mul_mod_u128,
    neg_mod_u128, sub_mod_u128, FieldTables, OpCounter, PhaseOps, Rng64,
};
use crate::linalg::{
    prune_2core, solve_dense_gaussian_mod_r, solve_implicit_2core_wiedemann,
    solve_tree_eliminated_wiedemann, LinAlgSolution, LpRelation,
};
use crate::poly::{interpolate_points, Poly};
use crate::splitting::{
    canonicalize_irreducible_quad, try_split_divisor, try_split_u_lazy_v, DenseB2Base, FactorBase7,
    QuadPrimeHit, SplitMode, Zeta15FoldTable,
};

/// All genus-7 solver methods benchmarked head-to-head.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolverMethod {
    BaselineRhoNeg,
    BaselineRhoAuto30,
    BaselineIcDeg1,
    BaselineIcDenseB2,
    LeadG7L1Quad1Lp,
    LeadG7L1Quad2Lp,
    LeadG7L2PencilSieve,
    LeadG7L3Tuple8SingleRed,
    LeadG7L3Tuple8Zeta15,
    LeadG7L4DiffDescentImplicit2Core,
}

impl SolverMethod {
    pub const fn name(self) -> &'static str {
        match self {
            Self::BaselineRhoNeg => "Baseline-Rho-Neg",
            Self::BaselineRhoAuto30 => "Baseline-Rho-Auto30",
            Self::BaselineIcDeg1 => "Baseline-IC-Deg1",
            Self::BaselineIcDenseB2 => "Baseline-IC-Dense-B2",
            Self::LeadG7L1Quad1Lp => "G7-L1-Quad1LP",
            Self::LeadG7L1Quad2Lp => "G7-L1-Quad2LP-Tree",
            Self::LeadG7L2PencilSieve => "G7-L2-PencilSieve",
            Self::LeadG7L3Tuple8SingleRed => "G7-L3-Tuple8-SingleRed",
            Self::LeadG7L3Tuple8Zeta15 => "G7-L3-Tuple8-Zeta15",
            Self::LeadG7L4DiffDescentImplicit2Core => "G7-L4-DiffDescent-Implicit2Core",
        }
    }
}

/// Telemetry and verified witness returned by coordinate-only `solve(...)`.
#[derive(Clone, Debug)]
pub struct SolveOutcome {
    pub method: SolverMethod,
    pub solved: bool,
    /// Verified scalar witness `d_hat` satisfying `[d_hat] d1 == d2` on `Jac(C_7)`.
    pub witness: Option<u128>,
    pub status: &'static str,
    pub phase_ops: PhaseOps,
    pub candidates_tested: u64,
    pub relations_collected: usize,
    pub rel_0lp: usize,
    pub rel_1lp: usize,
    pub rel_2lp: usize,
    pub rel_3lp: usize,
    pub fb_cols: usize,
    pub lp_2core_cols: usize,
    pub raw_2core_nnz: usize,
    pub operator_nnz: usize,
    pub descent_walk_steps: u64,
    pub descent_deg6_candidates: u64,
    pub descent_root_cancel_hits: u64,
    pub wiedemann_succeeded: bool,
}

impl SolveOutcome {
    fn rejected(method: SolverMethod, status: &'static str, phase_ops: PhaseOps) -> Self {
        Self {
            method,
            solved: false,
            witness: None,
            status,
            phase_ops,
            candidates_tested: 0,
            relations_collected: 0,
            rel_0lp: 0,
            rel_1lp: 0,
            rel_2lp: 0,
            rel_3lp: 0,
            fb_cols: 0,
            lp_2core_cols: 0,
            raw_2core_nnz: 0,
            operator_nnz: 0,
            descent_walk_steps: 0,
            descent_deg6_candidates: 0,
            descent_root_cancel_hits: 0,
            wiedemann_succeeded: false,
        }
    }
}

/// Maximum column width for live dense Enge-Gaudry `B=2` Gaussian elimination before reporting budget cap.
pub const MAX_LIVE_DENSE_B2_COLS: usize = 1600;

/// Strict coordinate-only genus-7 Jacobian logarithm solver.
///
/// Takes ONLY public curve parameters, Mumford coordinates `(d1, d2)`, prime subgroup order `r`,
/// and PRNG `seed` — zero access to any planted scalar. Verifies `[d_hat] d1 == d2` on `Jac(C_7)`
/// before returning `solved = true`.
pub fn solve(
    method: SolverMethod,
    curve: &Curve7,
    d1: &Divisor7,
    d2: &Divisor7,
    r: u128,
    seed: u64,
) -> SolveOutcome {
    let mut phase_ops = PhaseOps::default();

    // Strict input & subgroup validation (rejects malformed or non-r-torsion negative controls).
    if r < 2 || d1.is_identity() {
        return SolveOutcome::rejected(method, "invalid_input", phase_ops);
    }
    if !d1.is_valid(curve, &mut phase_ops.setup) || !d2.is_valid(curve, &mut phase_ops.setup) {
        return SolveOutcome::rejected(method, "invalid_divisor_coordinates", phase_ops);
    }
    let check_d1 = d1.scalar_mul_u128(r, curve, &mut phase_ops.setup);
    if !check_d1.is_identity() {
        return SolveOutcome::rejected(method, "d1_not_r_torsion", phase_ops);
    }
    let check_d2 = d2.scalar_mul_u128(r, curve, &mut phase_ops.setup);
    if !check_d2.is_identity() {
        return SolveOutcome::rejected(method, "d2_not_in_r_subgroup", phase_ops);
    }
    if d2.is_identity() {
        let mut out = SolveOutcome::rejected(method, "ok_identity", phase_ops);
        out.solved = true;
        out.witness = Some(0);
        return out;
    }
    if d1 == d2 {
        let mut out = SolveOutcome::rejected(method, "ok_equal", phase_ops);
        out.solved = true;
        out.witness = Some(1);
        return out;
    }

    let tables = FieldTables::build(curve.p, &mut phase_ops.setup);

    let mut outcome = match method {
        SolverMethod::BaselineRhoNeg => {
            solve_pollard_rho(curve, d1, d2, r, seed, None, phase_ops, method)
        }
        SolverMethod::BaselineRhoAuto30 => {
            let fb = FactorBase7::build(curve, &tables, &mut phase_ops.setup);
            let fold = Zeta15FoldTable::build(curve, &fb, &tables, d1, r, &mut phase_ops.setup);
            solve_pollard_rho(curve, d1, d2, r, seed, fold.as_ref(), phase_ops, method)
        }
        SolverMethod::BaselineIcDeg1 => solve_walk_ic(
            curve,
            &tables,
            d1,
            d2,
            r,
            seed,
            SplitMode::ZeroLpPellet,
            false,
            false,
            phase_ops,
            method,
        ),
        SolverMethod::BaselineIcDenseB2 => {
            solve_dense_b2_ic(curve, &tables, d1, d2, r, seed, phase_ops)
        }
        SolverMethod::LeadG7L1Quad1Lp => solve_walk_ic(
            curve,
            &tables,
            d1,
            d2,
            r,
            seed,
            SplitMode::Quad1Lp,
            true,
            false,
            phase_ops,
            method,
        ),
        SolverMethod::LeadG7L1Quad2Lp => solve_walk_ic(
            curve,
            &tables,
            d1,
            d2,
            r,
            seed,
            SplitMode::Quad2Lp,
            false,
            false,
            phase_ops,
            method,
        ),
        SolverMethod::LeadG7L2PencilSieve => {
            solve_pencil_sieve_ic(curve, &tables, d1, d2, r, seed, phase_ops)
        }
        SolverMethod::LeadG7L3Tuple8SingleRed => {
            solve_tuple8_ic(curve, &tables, d1, d2, r, seed, false, phase_ops, method)
        }
        SolverMethod::LeadG7L3Tuple8Zeta15 => {
            solve_tuple8_ic(curve, &tables, d1, d2, r, seed, true, phase_ops, method)
        }
        SolverMethod::LeadG7L4DiffDescentImplicit2Core => solve_walk_ic(
            curve,
            &tables,
            d1,
            d2,
            r,
            seed,
            SplitMode::Quad2Lp,
            true,
            true,
            phase_ops,
            method,
        ),
    };

    // Mandatory independent verification `[d_hat] d1 == d2` on `Jac(C_7)`.
    if let Some(d_hat) = outcome.witness {
        let lhs = d1.scalar_mul_u128(d_hat % r, curve, &mut outcome.phase_ops.verify);
        if lhs == *d2 {
            outcome.solved = true;
            outcome.witness = Some(d_hat % r);
            outcome.status = "verified";
        } else {
            outcome.solved = false;
            outcome.witness = None;
            outcome.status = "verification_failed";
        }
    }
    outcome
}

// ── Pollard Rho Baselines (Negation & +-Zeta_15 Automorphism Orbits) ─────

fn canonicalize_rho_state(
    w: &Divisor7,
    alpha: u128,
    beta: u128,
    p: u64,
    r: u128,
    fold: Option<&Zeta15FoldTable>,
    ops: &mut OpCounter,
) -> (Divisor7, u128, u128) {
    let half = (p - 1) / 2;
    let canon_neg =
        |d: Divisor7, a: u128, b: u128, ops: &mut OpCounter| -> (Divisor7, u128, u128) {
            if d.v.is_zero() {
                return (d, a, b);
            }
            if d.v.lead() <= half {
                (d, a, b)
            } else {
                (d.neg(p, ops), neg_mod_u128(a, r), neg_mod_u128(b, r))
            }
        };

    let Some(ft) = fold else {
        return canon_neg(*w, alpha, beta, ops);
    };

    let (mut best_div, mut best_a, mut best_b) = canon_neg(*w, alpha, beta, ops);

    for k in 1..15 {
        let img = w.apply_zeta15(k, &ft.zeta_pows, &ft.zeta_inv_pows, p, ops);
        let lam = ft.lambda_pows[k];
        let ak = mul_mod_u128(alpha, lam, r);
        let bk = mul_mod_u128(beta, lam, r);
        let (dk, ca, cb) = canon_neg(img, ak, bk, ops);
        if divisor_cmp(&dk, &best_div) == std::cmp::Ordering::Less {
            best_div = dk;
            best_a = ca;
            best_b = cb;
        }
    }
    (best_div, best_a, best_b)
}

fn divisor_cmp(a: &Divisor7, b: &Divisor7) -> std::cmp::Ordering {
    a.u.len
        .cmp(&b.u.len)
        .then_with(|| a.u.c[..a.u.len].cmp(&b.u.c[..b.u.len]))
        .then_with(|| a.v.len.cmp(&b.v.len))
        .then_with(|| a.v.c[..a.v.len].cmp(&b.v.c[..b.v.len]))
}

fn divisor_hash(d: &Divisor7) -> u64 {
    let mut h = 0xCBF2_9CE4_8422_2325u64;
    for &c in d.u.c.iter().take(d.u.len) {
        h ^= c;
        h = h.wrapping_mul(0x0100_0000_01B3);
    }
    h ^= 0xA5A5_5A5A;
    for &c in d.v.c.iter().take(d.v.len) {
        h ^= c;
        h = h.wrapping_mul(0x0100_0000_01B3);
    }
    h
}

#[allow(clippy::too_many_arguments)]
fn solve_pollard_rho(
    curve: &Curve7,
    d1: &Divisor7,
    d2: &Divisor7,
    r: u128,
    seed: u64,
    fold: Option<&Zeta15FoldTable>,
    mut phase_ops: PhaseOps,
    method: SolverMethod,
) -> SolveOutcome {
    let p = curve.p;
    let mut rng = Rng64::new(seed ^ 0x517C_C1B7_2722_0A95);
    const NUM_STEPS: usize = 16;

    // Precompute 16 random walk increments `R_k = [a_k] d1 + [b_k] d2`.
    let mut step_a = [0u128; NUM_STEPS];
    let mut step_b = [0u128; NUM_STEPS];
    let mut step_d = [Divisor7::identity(p); NUM_STEPS];
    for k in 0..NUM_STEPS {
        step_a[k] = 1 + rng.gen_range_u128(r - 1);
        step_b[k] = 1 + rng.gen_range_u128(r - 1);
        let t1 = d1.scalar_mul_u128(step_a[k], curve, &mut phase_ops.setup);
        let t2 = d2.scalar_mul_u128(step_b[k], curve, &mut phase_ops.setup);
        step_d[k] = t1.add(&t2, curve, &mut phase_ops.setup);
    }

    // Tune distinguished-point density to keep memory <= ~8192 entries with small trailing tail.
    let sqrt_r = (r as f64).sqrt();
    let target_dp_gap = (sqrt_r / 2048.0).clamp(1.0, 256.0) as u64;
    let dp_bits = (64 - target_dp_gap.leading_zeros()).saturating_sub(1);
    let dp_mask: u64 = if dp_bits == 0 {
        0
    } else {
        (1u64 << dp_bits) - 1
    };

    let max_steps: u64 = ((sqrt_r * 32.0) as u64).clamp(120_000, 3_000_000);
    let mut table: HashMap<(Poly, Poly), (u128, u128)> = HashMap::new();
    let mut total_steps = 0u64;

    let mut cur_a = 1 + rng.gen_range_u128(r - 1);
    let mut cur_b = 1 + rng.gen_range_u128(r - 1);
    let mut cur_w = d1
        .scalar_mul_u128(cur_a, curve, &mut phase_ops.relation)
        .add(
            &d2.scalar_mul_u128(cur_b, curve, &mut phase_ops.relation),
            curve,
            &mut phase_ops.relation,
        );
    let (cw, ca, cb) =
        canonicalize_rho_state(&cur_w, cur_a, cur_b, p, r, fold, &mut phase_ops.relation);
    cur_w = cw;
    cur_a = ca;
    cur_b = cb;
    let mut prev_w = Divisor7::identity(p);

    let mut chain_len = 0u64;
    let max_chain = 24 * (dp_mask + 1).max(32);

    while total_steps < max_steps {
        total_steps += 1;
        chain_len += 1;
        let h = divisor_hash(&cur_w);
        if (h & dp_mask) == 0 {
            let key = (cur_w.u, cur_w.v);
            if let Some(&(prev_a, prev_b)) = table.get(&key) {
                let db = sub_mod_u128(prev_b, cur_b, r);
                if db != 0 {
                    let da = sub_mod_u128(cur_a, prev_a, r);
                    if let Some(inv_db) = inv_mod_u128(db, r) {
                        phase_ops.linalg.finv += 1;
                        phase_ops.linalg.fmul += 1;
                        let d_hat = mul_mod_u128(da, inv_db, r);
                        let mut out = SolveOutcome::rejected(method, "solved", phase_ops);
                        out.witness = Some(d_hat);
                        out.candidates_tested = total_steps;
                        return out;
                    }
                }
                // Fruitless cycle or identical trail: restart a fresh trail!
                cur_a = 1 + rng.gen_range_u128(r - 1);
                cur_b = 1 + rng.gen_range_u128(r - 1);
                cur_w = d1
                    .scalar_mul_u128(cur_a, curve, &mut phase_ops.relation)
                    .add(
                        &d2.scalar_mul_u128(cur_b, curve, &mut phase_ops.relation),
                        curve,
                        &mut phase_ops.relation,
                    );
                let (cw, ca, cb) = canonicalize_rho_state(
                    &cur_w,
                    cur_a,
                    cur_b,
                    p,
                    r,
                    fold,
                    &mut phase_ops.relation,
                );
                cur_w = cw;
                cur_a = ca;
                cur_b = cb;
                prev_w = Divisor7::identity(p);
                chain_len = 0;
                continue;
            }
            table.insert(key, (cur_a, cur_b));
            chain_len = 0;
        }

        if chain_len > max_chain {
            // Escape fruitless negation/orbit cycle cleanly.
            cur_a = 1 + rng.gen_range_u128(r - 1);
            cur_b = 1 + rng.gen_range_u128(r - 1);
            cur_w = d1
                .scalar_mul_u128(cur_a, curve, &mut phase_ops.relation)
                .add(
                    &d2.scalar_mul_u128(cur_b, curve, &mut phase_ops.relation),
                    curve,
                    &mut phase_ops.relation,
                );
            let (cw, ca, cb) =
                canonicalize_rho_state(&cur_w, cur_a, cur_b, p, r, fold, &mut phase_ops.relation);
            cur_w = cw;
            cur_a = ca;
            cur_b = cb;
            prev_w = Divisor7::identity(p);
            chain_len = 0;
            continue;
        }

        let branch = (h as usize) & (NUM_STEPS - 1);
        let next_w = cur_w.add(&step_d[branch], curve, &mut phase_ops.relation);
        let next_a = add_mod_u128(cur_a, step_a[branch], r);
        let next_b = add_mod_u128(cur_b, step_b[branch], r);
        let (mut cw, mut ca, mut cb) =
            canonicalize_rho_state(&next_w, next_a, next_b, p, r, fold, &mut phase_ops.relation);
        // Wiener-Zuccherato fruitless 2-cycle escape: if negation bounced directly back to `prev_w`,
        // advance using the alternate branch `(branch + 1) & 15` instead!
        if cw == prev_w {
            let alt = (branch + 1) & (NUM_STEPS - 1);
            let alt_w = cur_w.add(&step_d[alt], curve, &mut phase_ops.relation);
            let alt_a = add_mod_u128(cur_a, step_a[alt], r);
            let alt_b = add_mod_u128(cur_b, step_b[alt], r);
            let (aw, aa, ab) =
                canonicalize_rho_state(&alt_w, alt_a, alt_b, p, r, fold, &mut phase_ops.relation);
            cw = aw;
            ca = aa;
            cb = ab;
        }
        prev_w = cur_w;
        cur_w = cw;
        cur_a = ca;
        cur_b = cb;
    }

    let mut out = SolveOutcome::rejected(method, "budget_exceeded", phase_ops);
    out.candidates_tested = total_steps;
    out
}

// ── Walk-Based Index Calculus (Baseline-IC, G7-L1 Quad-1LP/2LP, G7-L4) ───

#[allow(clippy::too_many_arguments)]
fn solve_walk_ic(
    curve: &Curve7,
    tables: &FieldTables,
    d1: &Divisor7,
    d2: &Divisor7,
    r: u128,
    seed: u64,
    mode: SplitMode,
    use_implicit_2core: bool,
    use_g7_l4_descent: bool,
    mut phase_ops: PhaseOps,
    method: SolverMethod,
) -> SolveOutcome {
    let p = curve.p;
    let fb = FactorBase7::build(curve, tables, &mut phase_ops.setup);
    let known_zero_fb: Vec<bool> = fb.points.iter().map(|&(_, y)| y == 0).collect();
    let num_active_possible = known_zero_fb.iter().filter(|&&z| !z).count();

    let mut rng = Rng64::new(seed ^ 0xA24B_AED4_963E_E407);

    // Precompute 8 random walk jump divisors `[s_k] d1` for fast single-Cantor-add stepping.
    let mut jump_a = [0u128; 8];
    let mut jump_d = [Divisor7::identity(p); 8];
    for k in 0..8 {
        jump_a[k] = 1 + rng.gen_range_u128(r - 1);
        jump_d[k] = d1.scalar_mul_u128(jump_a[k], curve, &mut phase_ops.setup);
    }

    let mut cur_a = 1 + rng.gen_range_u128(r - 1);
    let mut cur_w = d1.scalar_mul_u128(cur_a, curve, &mut phase_ops.relation);

    let mut relations: Vec<LpRelation> = Vec::new();
    let mut seen_hashes: HashSet<u64> = HashSet::new();
    let mut rel_0lp = 0usize;
    let mut rel_1lp = 0usize;
    let mut rel_2lp = 0usize;
    let mut candidates = 0u64;

    let excess_margin: usize = if mode == SplitMode::ZeroLpPellet {
        4
    } else {
        8
    };
    let max_candidates: u64 = match mode {
        SplitMode::ZeroLpPellet => (num_active_possible as u64 + 32) * 30_000,
        SplitMode::Quad1Lp => (p * p * 60).max(2_500_000),
        SplitMode::Quad2Lp => (p * p * 40).max(1_800_000),
        SplitMode::FullB2 => (p * p * 20).max(400_000),
    };

    let mut next_check_at: usize = num_active_possible + excess_margin;
    let mut solution_opt: Option<LinAlgSolution> = None;

    while candidates < max_candidates {
        candidates += 1;
        let step_idx = (rng.next_u64() as usize) & 7;
        cur_w = cur_w.add(&jump_d[step_idx], curve, &mut phase_ops.relation);
        cur_a = add_mod_u128(cur_a, jump_a[step_idx], r);

        if let Some(dec) =
            try_split_divisor(&cur_w, mode, &fb, tables, &mut rng, &mut phase_ops.relation)
        {
            let mut fb_terms = Vec::with_capacity(dec.linear_hits.len());
            for &(idx, sgn) in &dec.linear_hits {
                if sgn == 1 {
                    fb_terms.push((idx, 1u128));
                } else if sgn == -1 {
                    fb_terms.push((idx, r - 1));
                }
            }
            let mut lp_terms = Vec::with_capacity(dec.quad_hits.len());
            for qh in &dec.quad_hits {
                if qh.sign == 1 {
                    lp_terms.push((qh.q2_key, 1u128));
                } else if qh.sign == -1 {
                    lp_terms.push((qh.q2_key, r - 1));
                }
            }
            if let Some(rel) = LpRelation::canonicalize(fb_terms, lp_terms, cur_a, r) {
                let sig = rel.dedup_signature(r);
                if seen_hashes.insert(sig) {
                    match rel.lp_terms.len() {
                        0 => rel_0lp += 1,
                        1 => rel_1lp += 1,
                        _ => rel_2lp += 1,
                    }
                    relations.push(rel);
                }
            }

            if relations.len() >= next_check_at {
                let (kept, surviving_lps) = prune_2core(&relations);
                let mut touched_fb = vec![false; fb.len()];
                for row in &kept {
                    for &(j, _) in &row.fb_terms {
                        if !known_zero_fb[j] {
                            touched_fb[j] = true;
                        }
                    }
                }
                let active_fb = touched_fb.iter().filter(|&&t| t).count();
                let required_rows = active_fb + surviving_lps.len() + excess_margin;
                if active_fb * 10 >= num_active_possible * 9 && kept.len() >= required_rows {
                    let sol = if use_implicit_2core {
                        solve_implicit_2core_wiedemann(
                            &relations,
                            fb.len(),
                            &known_zero_fb,
                            r,
                            &mut rng,
                            &mut phase_ops.linalg,
                        )
                    } else {
                        solve_tree_eliminated_wiedemann(
                            &relations,
                            fb.len(),
                            &known_zero_fb,
                            r,
                            &mut rng,
                            &mut phase_ops.linalg,
                        )
                    };
                    if let Some(s) = sol {
                        solution_opt = Some(s);
                        break;
                    }
                }
                let bump = match mode {
                    SplitMode::ZeroLpPellet => 2,
                    SplitMode::Quad1Lp => (p as usize / 4).max(16),
                    _ => (p as usize / 2).max(24),
                };
                next_check_at = relations.len() + bump;
            }
        }
    }

    let Some(sol) = solution_opt else {
        let mut out = SolveOutcome::rejected(method, "insufficient_relations", phase_ops);
        out.candidates_tested = candidates;
        out.relations_collected = relations.len();
        out.rel_0lp = rel_0lp;
        out.rel_1lp = rel_1lp;
        out.rel_2lp = rel_2lp;
        out.fb_cols = fb.len();
        return out;
    };

    // Individual logarithm (Target Descent) phase.
    let (witness, walk_steps, deg6_cands, root_cancel_hits) = if use_g7_l4_descent {
        target_descent_g7_l4_diff(
            curve,
            &fb,
            tables,
            d1,
            d2,
            &jump_a,
            &jump_d,
            &sol,
            r,
            &mut rng,
            &mut phase_ops.descent,
        )
    } else {
        let descent_mode = if sol.lp_logs.is_empty() {
            SplitMode::ZeroLpPellet
        } else {
            mode
        };
        let (w, steps) = target_descent_walk(
            curve,
            &fb,
            tables,
            d1,
            d2,
            &jump_a,
            &jump_d,
            &sol,
            descent_mode,
            r,
            &mut rng,
            &mut phase_ops.descent,
        );
        (w, steps, 0, 0)
    };

    let mut out = SolveOutcome::rejected(
        method,
        if witness.is_some() {
            "solved"
        } else {
            "descent_failed"
        },
        phase_ops,
    );
    out.witness = witness;
    out.candidates_tested = candidates;
    out.relations_collected = relations.len();
    out.rel_0lp = rel_0lp;
    out.rel_1lp = rel_1lp;
    out.rel_2lp = rel_2lp;
    out.fb_cols = sol.cols_active_fb;
    out.lp_2core_cols = sol.cols_2core_lp;
    out.raw_2core_nnz = sol.raw_2core_nnz;
    out.operator_nnz = sol.operator_nnz;
    out.descent_walk_steps = walk_steps;
    out.descent_deg6_candidates = deg6_cands;
    out.descent_root_cancel_hits = root_cancel_hits;
    out.wiedemann_succeeded = sol.wiedemann_succeeded;
    out
}

#[allow(clippy::too_many_arguments)]
fn target_descent_walk(
    curve: &Curve7,
    fb: &FactorBase7,
    tables: &FieldTables,
    d1: &Divisor7,
    d2: &Divisor7,
    jump_a: &[u128; 8],
    jump_d: &[Divisor7; 8],
    sol: &LinAlgSolution,
    mode: SplitMode,
    r: u128,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> (Option<u128>, u64) {
    let mut alpha = 1 + rng.gen_range_u128(r - 1);
    let mut cur = d2.add(&d1.scalar_mul_u128(alpha, curve, ops), curve, ops);

    for step in 1..=200_000u64 {
        if let Some(dec) = try_split_divisor(&cur, mode, fb, tables, rng, ops) {
            let mut sum_log = 0u128;
            let mut all_known = true;
            for &(idx, sgn) in &dec.linear_hits {
                if sgn == 0 {
                    continue;
                }
                let Some(lv) = sol.fb_logs[idx] else {
                    all_known = false;
                    break;
                };
                if sgn > 0 {
                    sum_log = add_mod_u128(sum_log, lv, r);
                } else {
                    sum_log = sub_mod_u128(sum_log, lv, r);
                }
            }
            if all_known {
                for qh in &dec.quad_hits {
                    if qh.sign == 0 {
                        continue;
                    }
                    let Some(&lv) = sol.lp_logs.get(&qh.q2_key) else {
                        all_known = false;
                        break;
                    };
                    if qh.sign > 0 {
                        sum_log = add_mod_u128(sum_log, lv, r);
                    } else {
                        sum_log = sub_mod_u128(sum_log, lv, r);
                    }
                }
            }
            if all_known {
                let d_hat = sub_mod_u128(sum_log, alpha, r);
                return (Some(d_hat), step);
            }
        }
        let branch = (rng.next_u64() as usize) & 7;
        cur = cur.add(&jump_d[branch], curve, ops);
        alpha = add_mod_u128(alpha, jump_a[branch], r);
    }
    (None, 200_000)
}

/// Lead G7-L4: Bounded-Weight Divisor-Difference Target Descent (`T + [alpha] D_1 - P_j` &
/// slope-collision Nagao degree-drop `T + [alpha] D_1 + eps_1 P_i + eps_2 P_j` from deg 7 to deg <= 6).
#[allow(clippy::too_many_arguments)]
fn target_descent_g7_l4_diff(
    curve: &Curve7,
    fb: &FactorBase7,
    tables: &FieldTables,
    d1: &Divisor7,
    d2: &Divisor7,
    jump_a: &[u128; 8],
    jump_d: &[Divisor7; 8],
    sol: &LinAlgSolution,
    r: u128,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> (Option<u128>, u64, u64, u64) {
    let p = curve.p;
    let p_usize = p as usize;
    let mut alpha = 1 + rng.gen_range_u128(r - 1);
    let mut cur = d2.add(&d1.scalar_mul_u128(alpha, curve, ops), curve, ops);

    // Pre-allocate sieve/bucket workspace once.
    let mut u_vals = vec![0u64; fb.len()];
    let mut v_vals = vec![0u64; fb.len()];
    let mut inv_buf = Vec::with_capacity(fb.len());
    let mut bucket_head = vec![u32::MAX; p_usize];
    let mut bucket_cnt = vec![0u16; p_usize];
    let mut touched_t: Vec<u32> = Vec::with_capacity(fb.len() * 2);
    let mut node_fb: Vec<(usize, i8, u32)> = Vec::with_capacity(fb.len() * 2);

    let mut total_deg6_cands = 0u64;
    let mut total_root_cancels = 0u64;

    for step in 1..=20_000u64 {
        let du = cur.u.deg();
        if du == GENUS as isize {
            // 1. Check direct 1-point root cancellation `u(x_j) == 0` (drops deg 7 -> 6 on same divisor)
            //    while simultaneously evaluating `u(x_j)` and `v(x_j)` for all known FB points!
            let mut root_hits: Vec<(usize, i8)> = Vec::new();
            for (idx, &(xj, yj)) in fb.points.iter().enumerate() {
                if sol.fb_logs[idx].is_none() {
                    u_vals[idx] = 0;
                    continue;
                }
                let ux = cur.u.eval(xj, p, ops);
                let vx = cur.v.eval(xj, p, ops);
                u_vals[idx] = ux;
                v_vals[idx] = vx;
                if ux == 0 {
                    total_root_cancels += 1;
                    let sgn = if yj == 0 {
                        0
                    } else if vx == yj {
                        1
                    } else {
                        -1
                    };
                    root_hits.push((idx, sgn));
                }
            }
            // If all 7 roots were already in FB_1 (`0LP`), return immediately!
            if root_hits.len() == GENUS {
                let mut sum_log = 0u128;
                for &(idx, sgn) in &root_hits {
                    if let Some(lv) = sol.fb_logs[idx] {
                        if sgn > 0 {
                            sum_log = add_mod_u128(sum_log, lv, r);
                        } else if sgn < 0 {
                            sum_log = sub_mod_u128(sum_log, lv, r);
                        }
                    }
                }
                return (
                    Some(sub_mod_u128(sum_log, alpha, r)),
                    step,
                    total_deg6_cands,
                    total_root_cancels,
                );
            }

            // 2. Compute `R_0(x) = (f - v^2) / u` (monic degree 8) and batch-invert all non-zero `u(x_j)`.
            let v2 = cur.v.sqr(p, ops);
            let r0 = curve.f.sub(&v2, p, ops).div_exact(&cur.u, p, ops);
            let q7 = r0.coeff(7);
            let q6 = r0.coeff(6);
            let v6 = cur.v.coeff(6);
            let u6 = cur.u.coeff(6);

            fp_batch_inv(p, &mut u_vals, &mut inv_buf, ops);

            // Bucket slope values `t = (+-y_j - v(x_j)) * u(x_j)^{-1} mod p` across `t in F_p`.
            touched_t.clear();
            node_fb.clear();
            for (idx, &(_, yj)) in fb.points.iter().enumerate() {
                let inv_u = u_vals[idx];
                if inv_u == 0 {
                    continue;
                }
                let vx = v_vals[idx];
                let t_pos = fp_mul(p, fp_sub(p, yj, vx, ops), inv_u, ops) as usize;
                ops.fadd += 3; // Charge bucket link/increment/reset symmetrically with sieve accounting.
                if bucket_cnt[t_pos] == 0 {
                    touched_t.push(t_pos as u32);
                }
                let next_p = bucket_head[t_pos];
                bucket_head[t_pos] = node_fb.len() as u32;
                bucket_cnt[t_pos] += 1;
                node_fb.push((idx, if yj == 0 { 0 } else { 1 }, next_p));

                if yj != 0 {
                    let neg_y = fp_neg(p, yj, ops);
                    let t_neg = fp_mul(p, fp_sub(p, neg_y, vx, ops), inv_u, ops) as usize;
                    ops.fadd += 3;
                    if bucket_cnt[t_neg] == 0 {
                        touched_t.push(t_neg as u32);
                    }
                    let next_n = bucket_head[t_neg];
                    bucket_head[t_neg] = node_fb.len() as u32;
                    bucket_cnt[t_neg] += 1;
                    node_fb.push((idx, -1, next_n));
                }
            }

            // Inspect buckets in descending order of hit count:
            // - `h >= 6`: instant Vieta `0LP / 1LP / 2LP / Quad-1LP` check!
            // - `h in 2..=5`: genuine Nagao degree-drop `U_drop = R_t / prod(x - x_j)` of deg `8 - h <= 6`!
            let mut best_buckets: Vec<(u16, u32)> = touched_t
                .iter()
                .filter_map(|&t_u32| {
                    let cnt = bucket_cnt[t_u32 as usize];
                    if cnt >= 2 {
                        Some((cnt, t_u32))
                    } else {
                        None
                    }
                })
                .collect();
            best_buckets.sort_unstable_by_key(|a| std::cmp::Reverse(a.0));

            let mut found_witness: Option<u128> = None;

            for &(cnt, t_u32) in best_buckets.iter().take(24) {
                let t = t_u32 as u64;
                let mut hit_list: Vec<(usize, i8)> = Vec::with_capacity(cnt as usize);
                let mut cur_node = bucket_head[t_u32 as usize];
                while cur_node != u32::MAX {
                    let (fb_idx, sgn, next_n) = node_fb[cur_node as usize];
                    hit_list.push((fb_idx, sgn));
                    cur_node = next_n;
                }

                if cnt >= 6 {
                    // Instant Vieta resolution on `R_t(x)` (zero polynomial factoring!).
                    let t2 = fp_sqr(p, t, ops);
                    let e1 = fp_sub(p, t2, q7, ops);
                    let mut s1 = 0u64;
                    let mut s2 = 0u64;
                    for &(fb_idx, _) in &hit_list {
                        let xr = fb.points[fb_idx].0;
                        s2 = fp_add(p, s2, fp_mul(p, s1, xr, ops), ops);
                        s1 = fp_add(p, s1, xr, ops);
                    }
                    let mut extra_log = 0u128;
                    let mut ok = true;

                    if cnt == 7 {
                        let r8 = fp_sub(p, e1, s1, ops);
                        let vt_r8 = fp_add(
                            p,
                            cur.v.eval(r8, p, ops),
                            fp_mul(p, t, cur.u.eval(r8, p, ops), ops),
                            ops,
                        );
                        if let Some((idx8, sgn8)) = fb.orient_affine_point(r8, vt_r8) {
                            if sgn8 != 0 {
                                if let Some(lv) = sol.fb_logs[idx8] {
                                    extra_log = if sgn8 > 0 { lv } else { neg_mod_u128(lv, r) };
                                } else {
                                    ok = false;
                                }
                            }
                        } else {
                            ok = false;
                        }
                    } else if cnt == 6 {
                        let two_t_v6 = fp_mul(p, fp_add(p, t, t, ops), v6, ops);
                        let t2_u6 = fp_mul(p, t2, u6, ops);
                        let e2 = fp_sub(p, fp_sub(p, q6, two_t_v6, ops), t2_u6, ops);
                        let sig1 = fp_sub(p, e1, s1, ops);
                        let sig2 = fp_sub(p, fp_sub(p, e2, s2, ops), fp_mul(p, s1, sig1, ops), ops);
                        let disc =
                            fp_sub(p, fp_sqr(p, sig1, ops), fp_mul(p, 4 % p, sig2, ops), ops);
                        let chi = tables.chi2[disc as usize];
                        if chi == 1 {
                            let s = tables.sqrt[disc as usize];
                            let z1 = fp_mul(p, fp_add(p, sig1, s, ops), fb.inv2, ops);
                            let z2 = fp_mul(p, fp_sub(p, sig1, s, ops), fb.inv2, ops);
                            for zr in [z1, z2] {
                                let vt_z = fp_add(
                                    p,
                                    cur.v.eval(zr, p, ops),
                                    fp_mul(p, t, cur.u.eval(zr, p, ops), ops),
                                    ops,
                                );
                                if let Some((idxz, sgnz)) = fb.orient_affine_point(zr, vt_z) {
                                    if sgnz != 0 {
                                        if let Some(lv) = sol.fb_logs[idxz] {
                                            if sgnz > 0 {
                                                extra_log = add_mod_u128(extra_log, lv, r);
                                            } else {
                                                extra_log = sub_mod_u128(extra_log, lv, r);
                                            }
                                        } else {
                                            ok = false;
                                        }
                                    }
                                } else {
                                    ok = false;
                                }
                            }
                        } else if chi == -1 {
                            let mut q2 = Poly::ZERO;
                            q2.c[0] = sig2;
                            q2.c[1] = fp_neg(p, sig1, ops);
                            q2.c[2] = 1;
                            q2.len = 3;
                            let vt = cur.v.add(&cur.u.scale(t, p, ops), p, ops);
                            if let Some(qh) =
                                canonicalize_irreducible_quad(&q2, &vt, p, tables, ops)
                            {
                                if qh.sign != 0 {
                                    if let Some(&lv) = sol.lp_logs.get(&qh.q2_key) {
                                        extra_log =
                                            if qh.sign > 0 { lv } else { neg_mod_u128(lv, r) };
                                    } else {
                                        ok = false;
                                    }
                                }
                            } else {
                                ok = false;
                            }
                        } else {
                            ok = false;
                        }
                    }

                    if ok {
                        let mut sum_hits = extra_log;
                        for &(fb_idx, sgn) in &hit_list {
                            if sgn != 0 {
                                let lv = sol.fb_logs[fb_idx].unwrap();
                                if sgn > 0 {
                                    sum_hits = add_mod_u128(sum_hits, lv, r);
                                } else {
                                    sum_hits = sub_mod_u128(sum_hits, lv, r);
                                }
                            }
                        }
                        // `W_alpha + sum_hits == 0` => `d == -alpha - sum_hits (mod r)`.
                        let neg_sum = neg_mod_u128(sum_hits, r);
                        found_witness = Some(sub_mod_u128(neg_sum, alpha, r));
                        break;
                    }
                } else {
                    // Genuine Nagao degree-drop `U_drop = R_t / prod_{m=1}^h (x - x_{j_m})` of degree `8 - h <= 6`!
                    total_deg6_cands += 1;
                    let two_t = fp_add(p, t, t, ops);
                    let t2 = fp_sqr(p, t, ops);
                    let mut u_drop = r0.sub(&cur.v.scale(two_t, p, ops), p, ops).sub(
                        &cur.u.scale(t2, p, ops),
                        p,
                        ops,
                    );
                    for &(fb_idx, _) in &hit_list {
                        let (q_next, _rem) = u_drop.div_linear(fb.points[fb_idx].0, p, ops);
                        u_drop = q_next;
                    }
                    let vt = cur.v.add(&cur.u.scale(t, p, ops), p, ops);
                    let v_drop = vt.rem(&u_drop, p, ops);
                    let drop_div = Divisor7 {
                        u: u_drop,
                        v: v_drop,
                    };
                    if let Some(dec) =
                        try_split_divisor(&drop_div, SplitMode::Quad2Lp, fb, tables, rng, ops)
                    {
                        let mut drop_log = 0u128;
                        let mut all_known = true;
                        for &(idx, sgn) in &dec.linear_hits {
                            if sgn == 0 {
                                continue;
                            }
                            let Some(lv) = sol.fb_logs[idx] else {
                                all_known = false;
                                break;
                            };
                            if sgn > 0 {
                                drop_log = add_mod_u128(drop_log, lv, r);
                            } else {
                                drop_log = sub_mod_u128(drop_log, lv, r);
                            }
                        }
                        if all_known {
                            for qh in &dec.quad_hits {
                                if qh.sign == 0 {
                                    continue;
                                }
                                let Some(&lv) = sol.lp_logs.get(&qh.q2_key) else {
                                    all_known = false;
                                    break;
                                };
                                if qh.sign > 0 {
                                    drop_log = add_mod_u128(drop_log, lv, r);
                                } else {
                                    drop_log = sub_mod_u128(drop_log, lv, r);
                                }
                            }
                        }
                        if all_known {
                            let mut sum_hits = drop_log;
                            for &(fb_idx, sgn) in &hit_list {
                                if sgn != 0 {
                                    let lv = sol.fb_logs[fb_idx].unwrap();
                                    if sgn > 0 {
                                        sum_hits = add_mod_u128(sum_hits, lv, r);
                                    } else {
                                        sum_hits = sub_mod_u128(sum_hits, lv, r);
                                    }
                                }
                            }
                            let neg_sum = neg_mod_u128(sum_hits, r);
                            found_witness = Some(sub_mod_u128(neg_sum, alpha, r));
                            break;
                        }
                    }
                }
            }

            // Reset touched buckets cleanly in O(|FB|).
            for &t_u32 in &touched_t {
                bucket_head[t_u32 as usize] = u32::MAX;
                bucket_cnt[t_u32 as usize] = 0;
            }

            if found_witness.is_some() {
                return (found_witness, step, total_deg6_cands, total_root_cancels);
            }
        }

        let branch = (rng.next_u64() as usize) & 7;
        cur = cur.add(&jump_d[branch], curve, ops);
        alpha = add_mod_u128(alpha, jump_a[branch], r);
    }

    (None, 20_000, total_deg6_cands, total_root_cancels)
}

// ── Enge-Gaudry Dense B=2 Baseline (higher-genus-20261121 comparator) ────

fn solve_dense_b2_ic(
    curve: &Curve7,
    tables: &FieldTables,
    d1: &Divisor7,
    d2: &Divisor7,
    r: u128,
    seed: u64,
    mut phase_ops: PhaseOps,
) -> SolveOutcome {
    let p = curve.p;
    let fb = FactorBase7::build(curve, tables, &mut phase_ops.setup);
    let est_cols = DenseB2Base::expected_b2_columns(p, fb.len());
    if est_cols > MAX_LIVE_DENSE_B2_COLS {
        let mut out = SolveOutcome::rejected(
            SolverMethod::BaselineIcDenseB2,
            "dense_b2_column_explosion_capped",
            phase_ops,
        );
        out.fb_cols = est_cols;
        return out;
    }

    let b2 = DenseB2Base::build(curve, &fb, tables, &mut phase_ops.setup);
    let total_cols = b2.total_cols;
    let mut rng = Rng64::new(seed ^ 0xD1B5_4A32_D192_ED03);

    let mut jump_a = [0u128; 8];
    let mut jump_d = [Divisor7::identity(p); 8];
    for k in 0..8 {
        jump_a[k] = 1 + rng.gen_range_u128(r - 1);
        jump_d[k] = d1.scalar_mul_u128(jump_a[k], curve, &mut phase_ops.setup);
    }

    let mut cur_a = 1 + rng.gen_range_u128(r - 1);
    let mut cur_w = d1.scalar_mul_u128(cur_a, curve, &mut phase_ops.relation);
    let mut rows: Vec<(Vec<(usize, u128)>, u128)> = Vec::new();
    let mut seen_hashes: HashSet<u64> = HashSet::new();
    let mut rel_0lp = 0usize;
    let mut rel_1lp = 0usize;
    let mut rel_2lp = 0usize;
    let mut rel_3lp = 0usize;
    let mut candidates = 0u64;

    let target_rows = total_cols + 18;
    let max_candidates = (target_rows as u64) * 80;

    while rows.len() < target_rows && candidates < max_candidates {
        candidates += 1;
        let branch = (rng.next_u64() as usize) & 7;
        cur_w = cur_w.add(&jump_d[branch], curve, &mut phase_ops.relation);
        cur_a = add_mod_u128(cur_a, jump_a[branch], r);

        if let Some(dec) = try_split_divisor(
            &cur_w,
            SplitMode::FullB2,
            &fb,
            tables,
            &mut rng,
            &mut phase_ops.relation,
        ) {
            let mut entries = Vec::with_capacity(dec.linear_hits.len() + dec.quad_hits.len());
            for &(idx, sgn) in &dec.linear_hits {
                if sgn == 1 {
                    entries.push((idx, 1u128));
                } else if sgn == -1 {
                    entries.push((idx, r - 1));
                }
            }
            let mut quad_ok = true;
            for qh in &dec.quad_hits {
                if qh.sign == 0 {
                    continue;
                }
                if let Some(&col) = b2.quad_to_col.get(&qh.q2_key) {
                    entries.push((col, if qh.sign > 0 { 1 } else { r - 1 }));
                } else {
                    quad_ok = false;
                    break;
                }
            }
            if !quad_ok {
                continue;
            }
            if let Some(rel) = LpRelation::canonicalize(entries, Vec::new(), cur_a, r) {
                if seen_hashes.insert(rel.dedup_signature(r)) {
                    match dec.quad_hits.len() {
                        0 => rel_0lp += 1,
                        1 => rel_1lp += 1,
                        2 => rel_2lp += 1,
                        _ => rel_3lp += 1,
                    }
                    rows.push((rel.fb_terms, rel.rhs));
                }
            }
        }
    }

    let Some(sol_vec) = solve_dense_gaussian_mod_r(&rows, total_cols, r, &mut phase_ops.linalg)
    else {
        let mut out = SolveOutcome::rejected(
            SolverMethod::BaselineIcDenseB2,
            "dense_linalg_failed",
            phase_ops,
        );
        out.candidates_tested = candidates;
        out.relations_collected = rows.len();
        out.fb_cols = total_cols;
        return out;
    };

    // Target descent using full B=2 splitting!
    let mut alpha = 1 + rng.gen_range_u128(r - 1);
    let mut cur = d2.add(
        &d1.scalar_mul_u128(alpha, curve, &mut phase_ops.descent),
        curve,
        &mut phase_ops.descent,
    );
    let mut witness = None;
    let mut descent_steps = 0u64;
    for step in 1..=20_000u64 {
        descent_steps = step;
        if let Some(dec) = try_split_divisor(
            &cur,
            SplitMode::FullB2,
            &fb,
            tables,
            &mut rng,
            &mut phase_ops.descent,
        ) {
            let mut sum_log = 0u128;
            let mut all_known = true;
            for &(idx, sgn) in &dec.linear_hits {
                if sgn == 0 {
                    continue;
                }
                let Some(lv) = sol_vec[idx] else {
                    all_known = false;
                    break;
                };
                sum_log = if sgn > 0 {
                    add_mod_u128(sum_log, lv, r)
                } else {
                    sub_mod_u128(sum_log, lv, r)
                };
            }
            if all_known {
                for qh in &dec.quad_hits {
                    if qh.sign == 0 {
                        continue;
                    }
                    let Some(&col) = b2.quad_to_col.get(&qh.q2_key) else {
                        all_known = false;
                        break;
                    };
                    let Some(lv) = sol_vec[col] else {
                        all_known = false;
                        break;
                    };
                    sum_log = if qh.sign > 0 {
                        add_mod_u128(sum_log, lv, r)
                    } else {
                        sub_mod_u128(sum_log, lv, r)
                    };
                }
            }
            if all_known {
                witness = Some(sub_mod_u128(sum_log, alpha, r));
                break;
            }
        }
        let branch = (rng.next_u64() as usize) & 7;
        cur = cur.add(&jump_d[branch], curve, &mut phase_ops.descent);
        alpha = add_mod_u128(alpha, jump_a[branch], r);
    }

    let mut out = SolveOutcome::rejected(
        SolverMethod::BaselineIcDenseB2,
        if witness.is_some() {
            "solved"
        } else {
            "descent_failed"
        },
        phase_ops,
    );
    out.witness = witness;
    out.candidates_tested = candidates;
    out.relations_collected = rows.len();
    out.rel_0lp = rel_0lp;
    out.rel_1lp = rel_1lp;
    out.rel_2lp = rel_2lp;
    out.rel_3lp = rel_3lp;
    out.fb_cols = total_cols;
    out.raw_2core_nnz = rows.iter().map(|(e, _)| e.len()).sum();
    out.operator_nnz = total_cols * total_cols;
    out.descent_walk_steps = descent_steps;
    out
}

// ── Lead G7-L2: Degree-8 Function-Pencil Sieve + Vieta 2LP & Two-Step Descent ─

fn solve_pencil_sieve_ic(
    curve: &Curve7,
    tables: &FieldTables,
    d1: &Divisor7,
    d2: &Divisor7,
    r: u128,
    seed: u64,
    mut phase_ops: PhaseOps,
) -> SolveOutcome {
    let p = curve.p;
    let p_usize = p as usize;
    let fb = FactorBase7::build(curve, tables, &mut phase_ops.setup);
    let known_zero_fb: Vec<bool> = fb.points.iter().map(|&(_, y)| y == 0).collect();
    let active_indices: Vec<usize> = (0..fb.len()).filter(|&i| !known_zero_fb[i]).collect();
    let num_active = active_indices.len();
    if num_active < GENUS + 2 {
        return SolveOutcome::rejected(
            SolverMethod::LeadG7L2PencilSieve,
            "fb_too_small_for_g7_sieve",
            phase_ops,
        );
    }

    let mut rng = Rng64::new(seed ^ 0x6C62_272E_07BB_0142);

    // Sieve workspace reused across all families (zero heap churn).
    let mut u_vals = vec![0u64; fb.len()];
    let mut v_vals = vec![0u64; fb.len()];
    let mut inv_buf = Vec::with_capacity(fb.len());
    let mut bucket_head = vec![u32::MAX; p_usize];
    let mut bucket_cnt = vec![0u16; p_usize];
    let mut touched_t: Vec<u32> = Vec::with_capacity(fb.len() * 2);
    let mut node_fb: Vec<(usize, i8, u32)> = Vec::with_capacity(fb.len() * 2);

    let mut relations: Vec<LpRelation> = Vec::new();
    let mut seen_hashes: HashSet<u64> = HashSet::new();
    let mut rel_0lp = 0usize;
    let mut rel_1lp = 0usize;
    let mut rel_2lp = 0usize;
    let mut candidates_t = 0u64;

    // Step 0: Collect 2 Generator Anchor Rows (`[alpha] D_1 + sum P_j (+ L_q) == 0`) via the degree-8 pencil sieve!
    let mut jump_a = [0u128; 8];
    let mut jump_d = [Divisor7::identity(p); 8];
    for k in 0..8 {
        jump_a[k] = 1 + rng.gen_range_u128(r - 1);
        jump_d[k] = d1.scalar_mul_u128(jump_a[k], curve, &mut phase_ops.setup);
    }
    let mut anchor_a = 1 + rng.gen_range_u128(r - 1);
    let mut anchor_w = d1.scalar_mul_u128(anchor_a, curve, &mut phase_ops.relation);
    let mut anchors_found = 0usize;
    for _ in 0..4_000 {
        if anchor_w.u.deg() == GENUS as isize {
            let emitted = sieve_one_pencil(
                curve,
                &fb,
                tables,
                &anchor_w.u,
                &anchor_w.v,
                &[],
                neg_mod_u128(anchor_a, r),
                true,
                r,
                &mut u_vals,
                &mut v_vals,
                &mut inv_buf,
                &mut bucket_head,
                &mut bucket_cnt,
                &mut touched_t,
                &mut node_fb,
                &mut phase_ops.relation,
            );
            candidates_t += p;
            for (rel, lp_kind) in emitted {
                if lp_kind == 0 && seen_hashes.insert(rel.dedup_signature(r)) {
                    rel_0lp += 1;
                    relations.push(rel);
                    anchors_found += 1;
                    if anchors_found >= 2 {
                        break;
                    }
                }
            }
            if anchors_found >= 2 {
                break;
            }
        }
        let branch = (rng.next_u64() as usize) & 7;
        anchor_w = anchor_w.add(&jump_d[branch], curve, &mut phase_ops.relation);
        anchor_a = add_mod_u128(anchor_a, jump_a[branch], r);
    }
    if anchors_found == 0 {
        // Fallback: accept a Quad-1LP anchor row if `0LP` took > 4000 walks.
        for _ in 0..4_000 {
            if anchor_w.u.deg() == GENUS as isize {
                let emitted = sieve_one_pencil(
                    curve,
                    &fb,
                    tables,
                    &anchor_w.u,
                    &anchor_w.v,
                    &[],
                    neg_mod_u128(anchor_a, r),
                    false,
                    r,
                    &mut u_vals,
                    &mut v_vals,
                    &mut inv_buf,
                    &mut bucket_head,
                    &mut bucket_cnt,
                    &mut touched_t,
                    &mut node_fb,
                    &mut phase_ops.relation,
                );
                candidates_t += p;
                for (rel, lp_kind) in emitted {
                    if seen_hashes.insert(rel.dedup_signature(r)) {
                        match lp_kind {
                            0 => rel_0lp += 1,
                            1 => rel_1lp += 1,
                            _ => rel_2lp += 1,
                        }
                        relations.push(rel);
                        anchors_found += 1;
                        break;
                    }
                }
                if anchors_found >= 1 {
                    break;
                }
            }
            let branch = (rng.next_u64() as usize) & 7;
            anchor_w = anchor_w.add(&jump_d[branch], curve, &mut phase_ops.relation);
            anchor_a = add_mod_u128(anchor_a, jump_a[branch], r);
        }
    }

    // Step 1: Zero-group-op degree-8 pencil sieve over random 7-point FB families!
    // Accept both `0LP` (`hits == 8` / Vieta `1LP`/`2LP` degree-1) AND `Quad-1LP` (`hits == 6`, chi == -1).
    let mut xs = [0u64; GENUS];
    let mut ys = [0u64; GENUS];
    let mut fam_pts = [(0usize, 1i8); GENUS];
    let mut picked = [false; 1024];
    let mut next_check_at = num_active + 10;
    let mut solution_opt: Option<LinAlgSolution> = None;
    let max_families: usize = ((p as usize) * 350).max(60_000);

    for _fam in 0..max_families {
        // Choose 7 distinct active FB points (canonicalize first sign `+1` to avoid duplicate negations).
        let mut chosen = 0usize;
        while chosen < GENUS {
            let idx = active_indices[rng.gen_range_usize(num_active)];
            if !picked[idx] {
                picked[idx] = true;
                let sgn = if chosen == 0 || (rng.next_u64() & 1) == 0 {
                    1i8
                } else {
                    -1i8
                };
                let (x, y) = fb.points[idx];
                xs[chosen] = x;
                ys[chosen] = if sgn > 0 { y } else { p - y };
                fam_pts[chosen] = (idx, sgn);
                chosen += 1;
            }
        }
        for &(idx, _) in &fam_pts {
            picked[idx] = false;
        }

        let (u_fam, v_fam) = interpolate_points(&xs, &ys, p, &mut inv_buf, &mut phase_ops.relation);
        let emitted = sieve_one_pencil(
            curve,
            &fb,
            tables,
            &u_fam,
            &v_fam,
            &fam_pts,
            0,
            false,
            r,
            &mut u_vals,
            &mut v_vals,
            &mut inv_buf,
            &mut bucket_head,
            &mut bucket_cnt,
            &mut touched_t,
            &mut node_fb,
            &mut phase_ops.relation,
        );
        candidates_t += p;

        for (rel, lp_kind) in emitted {
            if seen_hashes.insert(rel.dedup_signature(r)) {
                match lp_kind {
                    0 => rel_0lp += 1,
                    1 => rel_1lp += 1,
                    _ => rel_2lp += 1,
                }
                relations.push(rel);
            }
        }

        if relations.len() >= next_check_at {
            let (kept, surviving_lps) = prune_2core(&relations);
            let mut touched_fb = vec![false; fb.len()];
            for row in &kept {
                for &(j, _) in &row.fb_terms {
                    if !known_zero_fb[j] {
                        touched_fb[j] = true;
                    }
                }
            }
            let active_fb = touched_fb.iter().filter(|&&t| t).count();
            if active_fb * 10 >= num_active * 9 && kept.len() >= active_fb + surviving_lps.len() + 6
            {
                if let Some(s) = solve_implicit_2core_wiedemann(
                    &relations,
                    fb.len(),
                    &known_zero_fb,
                    r,
                    &mut rng,
                    &mut phase_ops.linalg,
                ) {
                    solution_opt = Some(s);
                    break;
                }
            }
            next_check_at = relations.len() + (p as usize / 3).max(12);
        }
    }

    let Some(sol) = solution_opt else {
        let mut out = SolveOutcome::rejected(
            SolverMethod::LeadG7L2PencilSieve,
            "insufficient_relations",
            phase_ops,
        );
        out.candidates_tested = candidates_t;
        out.relations_collected = relations.len();
        out.rel_0lp = rel_0lp;
        out.rel_1lp = rel_1lp;
        out.rel_2lp = rel_2lp;
        out.fb_cols = num_active;
        return out;
    };

    // Step 2: Two-Step Target Descent using the Degree-8 Pencil Sieve!
    // Step 2a: Walk `W_alpha = D_2 + [alpha] D_1`, sieve `R_t(x)`:
    //          - If `0LP` or known 2-core `Quad-1LP` hits -> solved in 1 step!
    //          - If an unknown `Quad-1LP` `Q_2` hits (`29x` higher yield!), perform Step 2b:
    //            build zero-group-op degree-7 bridge divisors `D_bridge = [Q_2, V_Q] + sum_{k=1}^5 P_{i_k}`
    //            and sieve `R_{t'}(x)` until `Q_2` expresses over solved `FB_1` / `2-core LP`!
    let mut alpha = 1 + rng.gen_range_u128(r - 1);
    let mut cur = d2.add(
        &d1.scalar_mul_u128(alpha, curve, &mut phase_ops.descent),
        curve,
        &mut phase_ops.descent,
    );
    let mut witness = None;
    let mut descent_steps = 0u64;

    for step in 1..=2_000u64 {
        descent_steps = step;
        if cur.u.deg() == GENUS as isize {
            let emitted = sieve_one_pencil(
                curve,
                &fb,
                tables,
                &cur.u,
                &cur.v,
                &[],
                0,
                false,
                r,
                &mut u_vals,
                &mut v_vals,
                &mut inv_buf,
                &mut bucket_head,
                &mut bucket_cnt,
                &mut touched_t,
                &mut node_fb,
                &mut phase_ops.descent,
            );
            // First check direct 1-step hits (`0LP` or known 2-core `Quad-1LP`).
            for (rel, _) in &emitted {
                if let Some(sum_log) = eval_relation_logs(rel, &sol, r) {
                    let neg_sum = neg_mod_u128(sum_log, r);
                    witness = Some(sub_mod_u128(neg_sum, alpha, r));
                    break;
                }
            }
            if witness.is_some() {
                break;
            }
            // Two-Step Bridge Descent: if an emitted relation has 1 unknown quadratic `Q_2`
            // and all linear terms are known in `FB_1`, bridge `Q_2` via zero-group-op degree-7 families!
            for (rel, _) in &emitted {
                if rel.lp_terms.len() == 1 {
                    let all_fb_known = rel.fb_terms.iter().all(|&(j, _)| sol.fb_logs[j].is_some());
                    if !all_fb_known {
                        continue;
                    }
                    let (q2_key, w_q) = rel.lp_terms[0];
                    if let Some(q2_log) = bridge_unknown_quad_via_sieve(
                        curve,
                        &fb,
                        tables,
                        &active_indices,
                        &sol,
                        q2_key,
                        &cur.u,
                        &cur.v,
                        r,
                        &mut rng,
                        &mut u_vals,
                        &mut v_vals,
                        &mut inv_buf,
                        &mut bucket_head,
                        &mut bucket_cnt,
                        &mut touched_t,
                        &mut node_fb,
                        &mut phase_ops.descent,
                    ) {
                        let mut sum_log = mul_mod_u128(w_q, q2_log, r);
                        for &(j, c) in &rel.fb_terms {
                            let lv = sol.fb_logs[j].unwrap();
                            sum_log = add_mod_u128(sum_log, mul_mod_u128(c, lv, r), r);
                        }
                        let neg_sum = neg_mod_u128(sum_log, r);
                        witness = Some(sub_mod_u128(neg_sum, alpha, r));
                        break;
                    }
                }
            }
            if witness.is_some() {
                break;
            }
        }
        let branch = (rng.next_u64() as usize) & 7;
        cur = cur.add(&jump_d[branch], curve, &mut phase_ops.descent);
        alpha = add_mod_u128(alpha, jump_a[branch], r);
    }

    let mut out = SolveOutcome::rejected(
        SolverMethod::LeadG7L2PencilSieve,
        if witness.is_some() {
            "solved"
        } else {
            "descent_failed"
        },
        phase_ops,
    );
    out.witness = witness;
    out.candidates_tested = candidates_t;
    out.relations_collected = relations.len();
    out.rel_0lp = rel_0lp;
    out.rel_1lp = rel_1lp;
    out.rel_2lp = rel_2lp;
    out.fb_cols = sol.cols_active_fb;
    out.lp_2core_cols = sol.cols_2core_lp;
    out.raw_2core_nnz = sol.raw_2core_nnz;
    out.operator_nnz = sol.operator_nnz;
    out.descent_walk_steps = descent_steps;
    out.wiedemann_succeeded = sol.wiedemann_succeeded;
    out
}

fn eval_relation_logs(rel: &LpRelation, sol: &LinAlgSolution, r: u128) -> Option<u128> {
    let mut acc = 0u128;
    for &(j, c) in &rel.fb_terms {
        let lv = sol.fb_logs[j]?;
        acc = add_mod_u128(acc, mul_mod_u128(c, lv, r), r);
    }
    for &(k, w) in &rel.lp_terms {
        let &lv = sol.lp_logs.get(&k)?;
        acc = add_mod_u128(acc, mul_mod_u128(w, lv, r), r);
    }
    Some(acc)
}

/// Evaluates one degree-8 pencil `R_t(x) = (f_{15} - (v + t u)^2)/u` over all `t in F_p`
/// using 1 Montgomery batch inversion of `u(x_j)` over `FB_1` and algebraic Vieta extraction.
#[allow(clippy::too_many_arguments)]
fn sieve_one_pencil(
    curve: &Curve7,
    fb: &FactorBase7,
    tables: &FieldTables,
    u: &Poly,
    v: &Poly,
    fam_pts: &[(usize, i8)],
    rhs: u128,
    zero_lp_only: bool,
    r: u128,
    u_vals: &mut [u64],
    v_vals: &mut [u64],
    inv_buf: &mut Vec<u64>,
    bucket_head: &mut [u32],
    bucket_cnt: &mut [u16],
    touched_t: &mut Vec<u32>,
    node_fb: &mut Vec<(usize, i8, u32)>,
    ops: &mut OpCounter,
) -> Vec<(LpRelation, usize)> {
    let p = curve.p;
    let v2 = v.sqr(p, ops);
    let r0 = curve.f.sub(&v2, p, ops).div_exact(u, p, ops);
    let q7 = r0.coeff(7);
    let q6 = r0.coeff(6);
    let v6 = v.coeff(6);
    let u6 = u.coeff(6);

    for (idx, &(xj, _)) in fb.points.iter().enumerate() {
        u_vals[idx] = u.eval(xj, p, ops);
        v_vals[idx] = v.eval(xj, p, ops);
    }
    fp_batch_inv(p, u_vals, inv_buf, ops);

    touched_t.clear();
    node_fb.clear();
    for (idx, &(_, yj)) in fb.points.iter().enumerate() {
        let inv_u = u_vals[idx];
        if inv_u == 0 {
            continue;
        }
        let vx = v_vals[idx];
        let t_pos = fp_mul(p, fp_sub(p, yj, vx, ops), inv_u, ops) as usize;
        ops.fadd += 3;
        if bucket_cnt[t_pos] == 0 {
            touched_t.push(t_pos as u32);
        }
        let next_p = bucket_head[t_pos];
        bucket_head[t_pos] = node_fb.len() as u32;
        bucket_cnt[t_pos] += 1;
        node_fb.push((idx, if yj == 0 { 0 } else { 1 }, next_p));

        if yj != 0 {
            let neg_y = fp_neg(p, yj, ops);
            let t_neg = fp_mul(p, fp_sub(p, neg_y, vx, ops), inv_u, ops) as usize;
            ops.fadd += 3;
            if bucket_cnt[t_neg] == 0 {
                touched_t.push(t_neg as u32);
            }
            let next_n = bucket_head[t_neg];
            bucket_head[t_neg] = node_fb.len() as u32;
            bucket_cnt[t_neg] += 1;
            node_fb.push((idx, -1, next_n));
        }
    }

    let min_hits = if zero_lp_only { 7 } else { 6 };
    let mut emitted = Vec::new();

    for &t_u32 in touched_t.iter() {
        let cnt = bucket_cnt[t_u32 as usize];
        if cnt < min_hits {
            continue;
        }
        let t = t_u32 as u64;
        let mut hit_list: Vec<(usize, i8)> = Vec::with_capacity(cnt as usize);
        let mut cur_node = bucket_head[t_u32 as usize];
        while cur_node != u32::MAX {
            let (fb_idx, sgn, next_n) = node_fb[cur_node as usize];
            hit_list.push((fb_idx, sgn));
            cur_node = next_n;
        }

        let mut fb_terms: Vec<(usize, u128)> = Vec::with_capacity(fam_pts.len() + 8);
        for &(idx, sgn) in fam_pts {
            if sgn == 1 {
                fb_terms.push((idx, 1));
            } else if sgn == -1 {
                fb_terms.push((idx, r - 1));
            }
        }
        for &(idx, sgn) in &hit_list {
            if sgn == 1 {
                fb_terms.push((idx, 1));
            } else if sgn == -1 {
                fb_terms.push((idx, r - 1));
            }
        }

        if cnt == 8 {
            if let Some(rel) = LpRelation::canonicalize(fb_terms, Vec::new(), rhs, r) {
                emitted.push((rel, 0));
            }
            continue;
        }

        // Compute elementary symmetric sums `s1, s2` of the `cnt` distinct hit roots.
        let t2 = fp_sqr(p, t, ops);
        let e1 = fp_sub(p, t2, q7, ops);
        let mut s1 = 0u64;
        let mut s2 = 0u64;
        for &(fb_idx, _) in &hit_list {
            let xr = fb.points[fb_idx].0;
            s2 = fp_add(p, s2, fp_mul(p, s1, xr, ops), ops);
            s1 = fp_add(p, s1, xr, ops);
        }

        if cnt == 7 {
            // Remaining root `r8 = e1 - s1` is guaranteed in `F_p` (either a repeated root or shared with `u`)!
            let r8 = fp_sub(p, e1, s1, ops);
            let vt_r8 = fp_add(
                p,
                v.eval(r8, p, ops),
                fp_mul(p, t, u.eval(r8, p, ops), ops),
                ops,
            );
            if let Some((idx8, sgn8)) = fb.orient_affine_point(r8, vt_r8) {
                // Verify multiplicity consistency: if r8 == a root of u, only accept if v_t(r8) != 0.
                if u.eval(r8, p, ops) != 0 || vt_r8 != 0 {
                    if sgn8 == 1 {
                        fb_terms.push((idx8, 1));
                    } else if sgn8 == -1 {
                        fb_terms.push((idx8, r - 1));
                    }
                    if let Some(rel) = LpRelation::canonicalize(fb_terms, Vec::new(), rhs, r) {
                        emitted.push((rel, 0));
                    }
                }
            }
        } else if cnt == 6 {
            let two_t_v6 = fp_mul(p, fp_add(p, t, t, ops), v6, ops);
            let t2_u6 = fp_mul(p, t2, u6, ops);
            let e2 = fp_sub(p, fp_sub(p, q6, two_t_v6, ops), t2_u6, ops);
            let sig1 = fp_sub(p, e1, s1, ops);
            let sig2 = fp_sub(p, fp_sub(p, e2, s2, ops), fp_mul(p, s1, sig1, ops), ops);
            let disc = fp_sub(p, fp_sqr(p, sig1, ops), fp_mul(p, 4 % p, sig2, ops), ops);
            let chi = tables.chi2[disc as usize];
            if chi == 1 {
                // Vieta 2-root degree-1 cofactor (roots shared with `u` or repeated)!
                let s = tables.sqrt[disc as usize];
                let z1 = fp_mul(p, fp_add(p, sig1, s, ops), fb.inv2, ops);
                let z2 = fp_mul(p, fp_sub(p, sig1, s, ops), fb.inv2, ops);
                let mut ok = true;
                for zr in [z1, z2] {
                    let vt_z = fp_add(
                        p,
                        v.eval(zr, p, ops),
                        fp_mul(p, t, u.eval(zr, p, ops), ops),
                        ops,
                    );
                    if u.eval(zr, p, ops) == 0 && vt_z == 0 {
                        ok = false;
                        break;
                    }
                    if let Some((idxz, sgnz)) = fb.orient_affine_point(zr, vt_z) {
                        if sgnz == 1 {
                            fb_terms.push((idxz, 1));
                        } else if sgnz == -1 {
                            fb_terms.push((idxz, r - 1));
                        }
                    } else {
                        ok = false;
                        break;
                    }
                }
                if ok {
                    if let Some(rel) = LpRelation::canonicalize(fb_terms, Vec::new(), rhs, r) {
                        emitted.push((rel, 0));
                    }
                }
            } else if chi == -1 && !zero_lp_only {
                // Exact Vieta irreducible-quadratic `Quad-1LP` cofactor `Q_2(x) = x^2 - sig1*x + sig2`!
                let mut q2 = Poly::ZERO;
                q2.c[0] = sig2;
                q2.c[1] = fp_neg(p, sig1, ops);
                q2.c[2] = 1;
                q2.len = 3;
                let vt = v.add(&u.scale(t, p, ops), p, ops);
                if let Some(qh) = canonicalize_irreducible_quad(&q2, &vt, p, tables, ops) {
                    let mut lp_terms = Vec::new();
                    if qh.sign == 1 {
                        lp_terms.push((qh.q2_key, 1));
                    } else if qh.sign == -1 {
                        lp_terms.push((qh.q2_key, r - 1));
                    }
                    if let Some(rel) = LpRelation::canonicalize(fb_terms, lp_terms, rhs, r) {
                        emitted.push((rel, 1));
                    }
                }
            }
        }
    }

    for &t_u32 in touched_t.iter() {
        bucket_head[t_u32 as usize] = u32::MAX;
        bucket_cnt[t_u32 as usize] = 0;
    }

    emitted
}

/// Step 2b of Lead G7-L2 Two-Step Target Descent: resolves an unknown irreducible quadratic `q2_key`
/// by forming zero-group-op degree-7 bridge divisors `D_bridge = [Q_2, V_canon] + sum_{k=1}^5 P_{i_k}`
/// and sieving `R_{t'}(x)` until all roots lie in solved `FB_1` / `2-core LP`.
#[allow(clippy::too_many_arguments)]
fn bridge_unknown_quad_via_sieve(
    curve: &Curve7,
    fb: &FactorBase7,
    tables: &FieldTables,
    active_indices: &[usize],
    sol: &LinAlgSolution,
    q2_key: u64,
    _u_orig: &Poly,
    _v_orig: &Poly,
    r: u128,
    rng: &mut Rng64,
    u_vals: &mut [u64],
    v_vals: &mut [u64],
    inv_buf: &mut Vec<u64>,
    bucket_head: &mut [u32],
    bucket_cnt: &mut [u16],
    touched_t: &mut Vec<u32>,
    node_fb: &mut Vec<(usize, i8, u32)>,
    ops: &mut OpCounter,
) -> Option<u128> {
    let p = curve.p;
    let q1 = q2_key >> 32;
    let q0 = q2_key & 0xFFFF_FFFF;
    let mut q2 = Poly::ZERO;
    q2.c[0] = q0;
    q2.c[1] = q1;
    q2.c[2] = 1;
    q2.len = 3;

    // Recover canonical square root `V_canon = v_1 x + v_0` of `f(x) mod Q_2(x)` in `F_{p^2}`!
    let f_mod_q2 = curve.f.rem(&q2, p, ops);
    let v_canon = sqrt_mod_quad(&f_mod_q2, &q2, p, tables, ops)?;
    let qh_canon = canonicalize_irreducible_quad(&q2, &v_canon, p, tables, ops)?;
    let v_pos = if qh_canon.sign >= 0 {
        v_canon
    } else {
        v_canon.neg(p, ops)
    };

    let solved_fb: Vec<usize> = active_indices
        .iter()
        .copied()
        .filter(|&i| sol.fb_logs[i].is_some())
        .collect();
    if solved_fb.len() < 5 {
        return None;
    }

    let mut xs = [0u64; 5];
    let mut ys = [0u64; 5];
    let mut pts5 = [(0usize, 1i8); 5];
    let mut picked = [false; 1024];

    for _attempt in 0..80 {
        let mut chosen = 0usize;
        while chosen < 5 {
            let idx = solved_fb[rng.gen_range_usize(solved_fb.len())];
            if !picked[idx] {
                picked[idx] = true;
                let sgn = if (rng.next_u64() & 1) == 0 { 1i8 } else { -1i8 };
                let (x, y) = fb.points[idx];
                xs[chosen] = x;
                ys[chosen] = if sgn > 0 { y } else { p - y };
                pts5[chosen] = (idx, sgn);
                chosen += 1;
            }
        }
        for &(idx, _) in &pts5 {
            picked[idx] = false;
        }
        // CRT combine `[Q_2, v_pos]` (deg 2) with `[u_5, v_5]` (deg 5) -> degree-7 Mumford divisor!
        let (u5, v5) = interpolate_points(&xs, &ys, p, inv_buf, ops);
        let (g, e1, _e2) = q2.xgcd(&u5, p, ops);
        if g.len != 1 {
            continue;
        }
        let u_bridge = q2.mul(&u5, p, ops);
        let h = v5.sub(&v_pos, p, ops).mul(&e1, p, ops).rem(&u5, p, ops);
        let v_bridge = v_pos.add(&q2.mul(&h, p, ops), p, ops);

        let emitted = sieve_one_pencil(
            curve,
            fb,
            tables,
            &u_bridge,
            &v_bridge,
            &pts5,
            0,
            false,
            r,
            u_vals,
            v_vals,
            inv_buf,
            bucket_head,
            bucket_cnt,
            touched_t,
            node_fb,
            ops,
        );
        for (rel, _) in &emitted {
            // Relation is `L_canon(Q_2) + sum(rel) == 0`!
            if let Some(sum_log) = eval_relation_logs(rel, sol, r) {
                return Some(neg_mod_u128(sum_log, r));
            }
        }
    }
    None
}

/// Computes a square root of `a(x) mod q2(x)` in `F_{p^2} = F_p[x]/(q2(x))` using the exact
/// `F_p`-norm formula (only `F_p` sqrt lookups + `O(1)` ops!).
fn sqrt_mod_quad(
    a: &Poly,
    q2: &Poly,
    p: u64,
    tables: &FieldTables,
    ops: &mut OpCounter,
) -> Option<Poly> {
    let exp = ((p as u128 * p as u128) - 1) / 2;
    let check = a.pow_mod(exp, q2, p, ops);
    if check != Poly::constant(1, p) {
        return None;
    }
    // Cipolla / Tonelli over F_{p^2}: since p is odd, write p^2 - 1 = 2^s * q.
    let pm1 = (p as u128) * (p as u128) - 1;
    let s = pm1.trailing_zeros();
    let q_odd = pm1 >> s;
    let mut z = Poly::x_poly();
    let mut c_shift = 0u64;
    while z.pow_mod(exp, q2, p, ops) == Poly::constant(1, p) {
        c_shift += 1;
        z = Poly::from_slice(&[c_shift % p, 1], p);
    }
    let mut m = s;
    let mut c = z.pow_mod(q_odd, q2, p, ops);
    let mut t = a.pow_mod(q_odd, q2, p, ops);
    let mut r_acc = a.pow_mod(q_odd.div_ceil(2), q2, p, ops);
    let one = Poly::constant(1, p);
    while t != one {
        let mut i = 1u32;
        let mut tmp = t.sqr(p, ops).rem(q2, p, ops);
        while tmp != one {
            tmp = tmp.sqr(p, ops).rem(q2, p, ops);
            i += 1;
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = b.sqr(p, ops).rem(q2, p, ops);
        }
        m = i;
        c = b.sqr(p, ops).rem(q2, p, ops);
        t = t.mul(&c, p, ops).rem(q2, p, ops);
        r_acc = r_acc.mul(&b, p, ops).rem(q2, p, ops);
    }
    let _ = tables;
    Some(r_acc)
}

// ── Lead G7-L3: Amortized 7+1 8-Tuple Single-Reduction & Zeta_15 Folding ─

#[allow(clippy::too_many_arguments)]
fn solve_tuple8_ic(
    curve: &Curve7,
    tables: &FieldTables,
    d1: &Divisor7,
    d2: &Divisor7,
    r: u128,
    seed: u64,
    use_zeta15_fold: bool,
    mut phase_ops: PhaseOps,
    method: SolverMethod,
) -> SolveOutcome {
    let p = curve.p;
    let fb = FactorBase7::build(curve, tables, &mut phase_ops.setup);
    let fold_opt = if use_zeta15_fold {
        Zeta15FoldTable::build(curve, &fb, tables, d1, r, &mut phase_ops.setup)
    } else {
        None
    };

    let (num_cols, known_zero_col) = if let Some(ref ft) = fold_opt {
        (ft.num_orbits, vec![false; ft.num_orbits])
    } else {
        let kz: Vec<bool> = fb.points.iter().map(|&(_, y)| y == 0).collect();
        (fb.len(), kz)
    };
    let active_fb_pts: Vec<usize> = (0..fb.len()).filter(|&i| fb.points[i].1 != 0).collect();
    if active_fb_pts.len() < GENUS + 2 || num_cols == 0 {
        return SolveOutcome::rejected(method, "fb_too_small_for_tuple8", phase_ops);
    }
    let num_active_cols = known_zero_col.iter().filter(|&&z| !z).count();

    let mut rng = Rng64::new(seed ^ 0x94D0_49BB_1331_11EB);

    // Helper: map a linear FB hit `(fb_idx, sign)` into `(col, coeff_mod_r)` (folding if `fold_opt` is Some).
    let map_fb_hit = |fb_idx: usize, sgn: i8| -> Option<(usize, u128)> {
        if sgn == 0 {
            return None;
        }
        if let Some(ref ft) = fold_opt {
            let (col, mult) = ft.fb_orbit_map[fb_idx]?;
            let coeff = if sgn > 0 { mult } else { neg_mod_u128(mult, r) };
            Some((col, coeff))
        } else {
            let coeff = if sgn > 0 { 1 } else { r - 1 };
            Some((fb_idx, coeff))
        }
    };

    let map_quad_hit =
        |qh: &QuadPrimeHit, v_div: &Poly, ops: &mut OpCounter| -> Option<(u64, u128)> {
            if qh.sign == 0 {
                return None;
            }
            if let Some(ref ft) = fold_opt {
                ft.fold_quad_hit(qh, v_div, ops)
            } else {
                Some((qh.q2_key, if qh.sign > 0 { 1 } else { r - 1 }))
            }
        };

    // Jump table on `<D_1>` for anchor + descent.
    let mut jump_a = [0u128; 8];
    let mut jump_d = [Divisor7::identity(p); 8];
    for k in 0..8 {
        jump_a[k] = 1 + rng.gen_range_u128(r - 1);
        jump_d[k] = d1.scalar_mul_u128(jump_a[k], curve, &mut phase_ops.setup);
    }

    let mut relations: Vec<LpRelation> = Vec::new();
    let mut seen_hashes: HashSet<u64> = HashSet::new();
    let mut rel_0lp = 0usize;
    let mut rel_1lp = 0usize;
    let mut rel_2lp = 0usize;
    let mut candidates = 0u64;

    // Step 0: Collect 2 `0LP` Generator Anchor Rows (`[alpha] D_1 = sum P_m`, zero LP terms!)
    // so 2-core pruning NEVER strips the non-homogeneous RHS anchor!
    let mut anc_a = 1 + rng.gen_range_u128(r - 1);
    let mut anc_w = d1.scalar_mul_u128(anc_a, curve, &mut phase_ops.relation);
    let mut anchors = 0usize;
    let p_usize = p as usize;
    let mut s_u_vals = vec![0u64; fb.len()];
    let mut s_v_vals = vec![0u64; fb.len()];
    let mut s_inv_buf = Vec::with_capacity(fb.len());
    let mut s_head = vec![u32::MAX; p_usize];
    let mut s_cnt = vec![0u16; p_usize];
    let mut s_touched = Vec::with_capacity(fb.len() * 2);
    let mut s_nodes = Vec::with_capacity(fb.len() * 2);

    for _ in 0..4_000 {
        if anc_w.u.deg() == GENUS as isize {
            let emitted = sieve_one_pencil(
                curve,
                &fb,
                tables,
                &anc_w.u,
                &anc_w.v,
                &[],
                neg_mod_u128(anc_a, r),
                true,
                r,
                &mut s_u_vals,
                &mut s_v_vals,
                &mut s_inv_buf,
                &mut s_head,
                &mut s_cnt,
                &mut s_touched,
                &mut s_nodes,
                &mut phase_ops.relation,
            );
            candidates += p;
            for (raw_rel, lp_kind) in emitted {
                if lp_kind != 0 || !raw_rel.lp_terms.is_empty() {
                    continue;
                }
                // Map raw FB indices through `fold_opt` (preserving arbitrary multiplicity `c mod r`).
                let mut mapped_fb = Vec::with_capacity(raw_rel.fb_terms.len());
                for &(idx, c) in &raw_rel.fb_terms {
                    if let Some(ref ft) = fold_opt {
                        if let Some((col, mult)) = ft.fb_orbit_map[idx] {
                            mapped_fb.push((col, mul_mod_u128(mult, c, r)));
                        }
                    } else {
                        mapped_fb.push((idx, c));
                    }
                }
                if let Some(rel) = LpRelation::canonicalize(mapped_fb, Vec::new(), raw_rel.rhs, r) {
                    if seen_hashes.insert(rel.dedup_signature(r)) {
                        rel_0lp += 1;
                        relations.push(rel);
                        anchors += 1;
                        if anchors >= 2 {
                            break;
                        }
                    }
                }
            }
            if anchors >= 2 {
                break;
            }
        }
        let branch = (rng.next_u64() as usize) & 7;
        anc_w = anc_w.add(&jump_d[branch], curve, &mut phase_ops.relation);
        anc_a = add_mod_u128(anc_a, jump_a[branch], r);
    }

    // Step 1: Amortized `7 + 1` Factor-Base 8-Tuple Single-Reduction Generator!
    // Build a 7-point prefix `(u_pre, v_pre, R_0)` ONCE, batch-invert `u_pre(x_j)`, and sweep
    // every 8th point `(x_j, +-y_j)`: `u_1(x) = R_t(x) / (x - x_j)` via 1 synthetic division (zero `finv`!).
    let mut xs = [0u64; GENUS];
    let mut ys = [0u64; GENUS];
    let mut pre_pts = [(0usize, 1i8); GENUS];
    let mut picked = [false; 1024];
    let mut u_vals = vec![0u64; fb.len()];
    let mut v_vals = vec![0u64; fb.len()];
    let mut inv_buf = Vec::with_capacity(fb.len());

    let mut next_check_at = num_active_cols + 6;
    let mut solution_opt: Option<LinAlgSolution> = None;
    let max_prefixes: usize = if use_zeta15_fold {
        4_000
    } else {
        ((p as usize) * 120).max(12_000)
    };

    'outer: for _pref in 0..max_prefixes {
        let mut chosen = 0usize;
        while chosen < GENUS {
            let idx = active_fb_pts[rng.gen_range_usize(active_fb_pts.len())];
            if !picked[idx] {
                picked[idx] = true;
                let sgn = if chosen == 0 || (rng.next_u64() & 1) == 0 {
                    1i8
                } else {
                    -1i8
                };
                let (x, y) = fb.points[idx];
                xs[chosen] = x;
                ys[chosen] = if sgn > 0 { y } else { p - y };
                pre_pts[chosen] = (idx, sgn);
                chosen += 1;
            }
        }
        for &(idx, _) in &pre_pts {
            picked[idx] = false;
        }

        let (u_pre, v_pre) = interpolate_points(&xs, &ys, p, &mut inv_buf, &mut phase_ops.relation);
        let r0 = curve
            .f
            .sub(
                &v_pre.sqr(p, &mut phase_ops.relation),
                p,
                &mut phase_ops.relation,
            )
            .div_exact(&u_pre, p, &mut phase_ops.relation);

        for (idx, &(xj, _)) in fb.points.iter().enumerate() {
            u_vals[idx] = u_pre.eval(xj, p, &mut phase_ops.relation);
            v_vals[idx] = v_pre.eval(xj, p, &mut phase_ops.relation);
        }
        fp_batch_inv(p, &mut u_vals, &mut inv_buf, &mut phase_ops.relation);

        // Sweep 8th FB point `(x_j, eps_8 * y_j)`!
        for &j_idx in &active_fb_pts {
            let inv_u = u_vals[j_idx];
            if inv_u == 0 {
                continue;
            }
            let (xj, yj) = fb.points[j_idx];
            let vx = v_vals[j_idx];
            for &eps8 in &[1i8, -1i8] {
                candidates += 1;
                let y_signed = if eps8 > 0 {
                    yj
                } else {
                    fp_neg(p, yj, &mut phase_ops.relation)
                };
                let t = fp_mul(
                    p,
                    fp_sub(p, y_signed, vx, &mut phase_ops.relation),
                    inv_u,
                    &mut phase_ops.relation,
                );
                let two_t = fp_add(p, t, t, &mut phase_ops.relation);
                let t2 = fp_sqr(p, t, &mut phase_ops.relation);
                let rt = r0
                    .sub(
                        &v_pre.scale(two_t, p, &mut phase_ops.relation),
                        p,
                        &mut phase_ops.relation,
                    )
                    .sub(
                        &u_pre.scale(t2, p, &mut phase_ops.relation),
                        p,
                        &mut phase_ops.relation,
                    );
                // Single-step Cantor reduction: `u_1 = R_t / (x - x_j)` in 7 muls + 7 adds, ZERO finv!
                let (u1, _rem) = rt.div_linear(xj, p, &mut phase_ops.relation);
                if u1.deg() != GENUS as isize {
                    continue;
                }
                // Lazy `v_1` evaluation: split `u_1` FIRST, and compute `v_1 = (-v_0) mod u_1`
                // ONLY on the ~2.52% of candidates that pass `Quad-2LP` (zero duplicate Frobenius work!).
                let split_res = try_split_u_lazy_v(
                    &u1,
                    |ops| {
                        let v0 = v_pre.add(&u_pre.scale(t, p, ops), p, ops);
                        v0.neg(p, ops).rem(&u1, p, ops)
                    },
                    &fb,
                    tables,
                    &mut rng,
                    &mut phase_ops.relation,
                );
                if let Some((dec, v1)) = split_res {
                    let div1 = Divisor7 { u: u1, v: v1 };
                    // `[u_1, v_1] == sum_{k=1}^7 pre_pts[k] + eps8 * P_j`!
                    let mut fb_terms = Vec::with_capacity(15);
                    for &(idx, sgn) in &pre_pts {
                        if let Some(pair) = map_fb_hit(idx, sgn) {
                            fb_terms.push(pair);
                        }
                    }
                    if let Some(pair) = map_fb_hit(j_idx, eps8) {
                        fb_terms.push(pair);
                    }
                    for &(idx, sgn) in &dec.linear_hits {
                        if let Some(pair) = map_fb_hit(idx, -sgn) {
                            fb_terms.push(pair);
                        }
                    }
                    let mut lp_terms = Vec::with_capacity(2);
                    for qh in &dec.quad_hits {
                        if let Some((k, w)) = map_quad_hit(qh, &div1.v, &mut phase_ops.relation) {
                            lp_terms.push((k, neg_mod_u128(w, r)));
                        }
                    }
                    if let Some(rel) = LpRelation::canonicalize(fb_terms, lp_terms, 0, r) {
                        if seen_hashes.insert(rel.dedup_signature(r)) {
                            match rel.lp_terms.len() {
                                0 => rel_0lp += 1,
                                1 => rel_1lp += 1,
                                _ => rel_2lp += 1,
                            }
                            relations.push(rel);
                        }
                    }

                    if relations.len() >= next_check_at {
                        let (kept, surviving_lps) = prune_2core(&relations);
                        let mut touched = vec![false; num_cols];
                        for row in &kept {
                            for &(j, _) in &row.fb_terms {
                                if !known_zero_col[j] {
                                    touched[j] = true;
                                }
                            }
                        }
                        let active_c = touched.iter().filter(|&&t| t).count();
                        let margin = if use_zeta15_fold { 4 } else { 8 };
                        if active_c * 10 >= num_active_cols * 9
                            && kept.len() >= active_c + surviving_lps.len() + margin
                        {
                            let sol_try = if use_zeta15_fold {
                                solve_implicit_2core_wiedemann(
                                    &relations,
                                    num_cols,
                                    &known_zero_col,
                                    r,
                                    &mut rng,
                                    &mut phase_ops.linalg,
                                )
                            } else {
                                solve_tree_eliminated_wiedemann(
                                    &relations,
                                    num_cols,
                                    &known_zero_col,
                                    r,
                                    &mut rng,
                                    &mut phase_ops.linalg,
                                )
                            };
                            if let Some(s) = sol_try {
                                solution_opt = Some(s);
                                break 'outer;
                            }
                        }
                        next_check_at = relations.len()
                            + if use_zeta15_fold {
                                6
                            } else {
                                (p as usize / 2).max(20)
                            };
                    }
                }
            }
        }
    }

    let Some(sol) = solution_opt else {
        let mut out = SolveOutcome::rejected(method, "insufficient_relations", phase_ops);
        out.candidates_tested = candidates;
        out.relations_collected = relations.len();
        out.rel_0lp = rel_0lp;
        out.rel_1lp = rel_1lp;
        out.rel_2lp = rel_2lp;
        out.fb_cols = num_active_cols;
        return out;
    };

    // Target descent using folded/unfolded Quad-2LP matching!
    let mut alpha = 1 + rng.gen_range_u128(r - 1);
    let mut cur = d2.add(
        &d1.scalar_mul_u128(alpha, curve, &mut phase_ops.descent),
        curve,
        &mut phase_ops.descent,
    );
    let mut witness = None;
    let mut descent_steps = 0u64;
    for step in 1..=80_000u64 {
        descent_steps = step;
        if let Some(dec) = try_split_divisor(
            &cur,
            SplitMode::Quad2Lp,
            &fb,
            tables,
            &mut rng,
            &mut phase_ops.descent,
        ) {
            let mut sum_log = 0u128;
            let mut all_known = true;
            for &(idx, sgn) in &dec.linear_hits {
                if let Some((col, coeff)) = map_fb_hit(idx, sgn) {
                    let Some(lv) = sol.fb_logs[col] else {
                        all_known = false;
                        break;
                    };
                    sum_log = add_mod_u128(sum_log, mul_mod_u128(coeff, lv, r), r);
                }
            }
            if all_known {
                for qh in &dec.quad_hits {
                    if let Some((k, w)) = map_quad_hit(qh, &cur.v, &mut phase_ops.descent) {
                        let Some(&lv) = sol.lp_logs.get(&k) else {
                            all_known = false;
                            break;
                        };
                        sum_log = add_mod_u128(sum_log, mul_mod_u128(w, lv, r), r);
                    }
                }
            }
            if all_known {
                witness = Some(sub_mod_u128(sum_log, alpha, r));
                break;
            }
        }
        let branch = (rng.next_u64() as usize) & 7;
        cur = cur.add(&jump_d[branch], curve, &mut phase_ops.descent);
        alpha = add_mod_u128(alpha, jump_a[branch], r);
    }

    let mut out = SolveOutcome::rejected(
        method,
        if witness.is_some() {
            "solved"
        } else {
            "descent_failed"
        },
        phase_ops,
    );
    out.witness = witness;
    out.candidates_tested = candidates;
    out.relations_collected = relations.len();
    out.rel_0lp = rel_0lp;
    out.rel_1lp = rel_1lp;
    out.rel_2lp = rel_2lp;
    out.fb_cols = sol.cols_active_fb;
    out.lp_2core_cols = sol.cols_2core_lp;
    out.raw_2core_nnz = sol.raw_2core_nnz;
    out.operator_nnz = sol.operator_nnz;
    out.descent_walk_steps = descent_steps;
    out.wiedemann_succeeded = sol.wiedemann_succeeded;
    out
}

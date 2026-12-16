//! Strictly Pure Index Calculus (IC-vs-IC) coordinate-only genus-7 solvers:
//! - Frozen Round-1 Pure-IC Baselines: `FrozenR1Quad2LpIc`, `FrozenR1OddPencilSieveIc`
//! - Round-2 Leads:
//!   - `R2L1SplitEvenPadeSieve`: Balanced split even-model (`Y^2 = F_{16}(X)`) Pade degree-7 residual norm
//!   - `R2L2BernsteinRemainder`: Bernstein subproduct/remainder-tree batch smoothness oracle (`M in {8,16,32,64}`)
//!   - `R2L3GrayCodeSieve`: Rank-1 Gray-code sliding-window sieve amortization (`<= 3 fmul / FB elem`)
//!   - `R2L4BoundedDcap(usize)`: Bounded-degree `D_cap in {0, 2, 3, 4}` 2-core graph contraction + Sparse Wiedemann
//!   - `R2L4OrderFreeCrt`: Order-free multi-prime CRT Sparse Wiedemann recovering `[d_hat] D_1 == D_2` without `#J`!

use std::collections::HashSet;

use crate::curve::{Curve7, Divisor7, SplitEvenModel7, GENUS};
use crate::field::{
    add_mod_u128, fp_add, fp_batch_inv, fp_mul, fp_neg, fp_sqr, fp_sub, gcd_u128, inv_mod_u128,
    mul_mod_u128, neg_mod_u128, sub_mod_u128, FieldTables, OpCounter, PhaseOps, Rng64,
};
use crate::linalg::{
    order_free_crt_left_kernel, prune_2core, solve_bounded_dcap_block_wiedemann_b4,
    solve_bounded_dcap_wiedemann, LinAlgSolution, LpRelation,
};
use crate::poly::{interpolate_points, Poly};
use crate::splitting::{
    canonicalize_irreducible_quad, try_split_divisor, BernsteinRemainderOracle, FactorBase7,
    SplitMode,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PureIcMethod {
    FrozenR1Quad2LpIc,
    FrozenR1OddPencilSieveIc,
    R2L1SplitEvenPadeSieve,
    R2L2BernsteinRemainder(usize),
    R2L3GrayCodeSieve,
    R2L4BoundedDcap(usize),
    R2L4OrderFreeCrt,
    R3L2FusedSplitEvenGraySieve,
    R3L4BlockWiedemannB4(usize),
}

impl PureIcMethod {
    pub fn name(self) -> String {
        match self {
            Self::FrozenR1Quad2LpIc => "Frozen-R1-Quad2LP-IC".to_string(),
            Self::FrozenR1OddPencilSieveIc => "Frozen-R1-OddPencilSieve-IC".to_string(),
            Self::R2L1SplitEvenPadeSieve => "R2-L1-SplitEvenPadeSieve".to_string(),
            Self::R2L2BernsteinRemainder(m) => format!("R2-L2-BernsteinTree-M{m}"),
            Self::R2L3GrayCodeSieve => "R2-L3-GrayCodeSieve".to_string(),
            Self::R2L4BoundedDcap(d) => format!("R2-L4-BoundedDcap-{d}"),
            Self::R2L4OrderFreeCrt => "R2-L4-OrderFree-CRT".to_string(),
            Self::R3L2FusedSplitEvenGraySieve => "R3-L2-FusedSplitEvenGraySieve".to_string(),
            Self::R3L4BlockWiedemannB4(d) => format!("R3-L4-BlockWiedemann-b4-D{d}"),
        }
    }
}

#[derive(Clone, Debug)]
pub struct PureIcOutcome {
    pub method_name: String,
    pub solved: bool,
    pub witness: Option<u128>,
    pub status: &'static str,
    pub phase_ops: PhaseOps,
    pub candidates_tested: u64,
    pub relations_collected: usize,
    pub rel_0lp: usize,
    pub rel_1lp: usize,
    pub rel_2lp: usize,
    pub fb_cols: usize,
    pub lp_2core_before: usize,
    pub lp_2core_after: usize,
    pub raw_2core_nnz: usize,
    pub operator_nnz: usize,
    pub pade_deg7_hits: u64,
    pub gray_swaps: u64,
    pub wiedemann_succeeded: bool,
}

impl PureIcOutcome {
    fn empty(method: PureIcMethod, status: &'static str, phase_ops: PhaseOps) -> Self {
        Self {
            method_name: method.name(),
            solved: false,
            witness: None,
            status,
            phase_ops,
            candidates_tested: 0,
            relations_collected: 0,
            rel_0lp: 0,
            rel_1lp: 0,
            rel_2lp: 0,
            fb_cols: 0,
            lp_2core_before: 0,
            lp_2core_after: 0,
            raw_2core_nnz: 0,
            operator_nnz: 0,
            pade_deg7_hits: 0,
            gray_swaps: 0,
            wiedemann_succeeded: false,
        }
    }
}

/// Strict coordinate-only Pure Index Calculus solver on ordinary general genus-7 curves.
pub fn solve_pure_ic(
    method: PureIcMethod,
    curve: &Curve7,
    d1: &Divisor7,
    d2: &Divisor7,
    r_opt: Option<u128>,
    seed: u64,
) -> PureIcOutcome {
    let mut phase_ops = PhaseOps::default();
    if curve.cartier_manin_rank != GENUS {
        return PureIcOutcome::empty(method, "non_ordinary_curve_rejected", phase_ops);
    }
    if d1.is_identity()
        || !d1.is_valid(curve, &mut phase_ops.setup)
        || !d2.is_valid(curve, &mut phase_ops.setup)
    {
        return PureIcOutcome::empty(method, "invalid_divisor_coordinates", phase_ops);
    }

    let tables = FieldTables::build(curve.p, &mut phase_ops.setup);
    let fb = FactorBase7::build(curve, &tables, &mut phase_ops.setup);

    if let Some(r) = r_opt {
        if r < 2 || curve.validate_order_non_degenerate(None, r).is_err() {
            return PureIcOutcome::empty(method, "degenerate_order_rejected", phase_ops);
        }
        if !d1
            .scalar_mul_u128(r, curve, &mut phase_ops.setup)
            .is_identity()
            || !d2
                .scalar_mul_u128(r, curve, &mut phase_ops.setup)
                .is_identity()
        {
            return PureIcOutcome::empty(method, "not_in_r_subgroup", phase_ops);
        }
        // Programmatic `|B| = o(sqrt(r))` check (`|B| < 0.5 * sqrt(r)`).
        if (fb.len() as f64) >= 0.5 * (r as f64).sqrt() {
            return PureIcOutcome::empty(method, "fb_exceeds_o_sqrt_r", phase_ops);
        }
    }

    if d2.is_identity() {
        let mut out = PureIcOutcome::empty(method, "verified", phase_ops);
        out.solved = true;
        out.witness = Some(0);
        return out;
    }
    if d1 == d2 {
        let mut out = PureIcOutcome::empty(method, "verified", phase_ops);
        out.solved = true;
        out.witness = Some(1);
        return out;
    }

    let mut out = match method {
        PureIcMethod::R2L4OrderFreeCrt => {
            solve_order_free_crt(curve, &fb, &tables, d1, d2, seed, phase_ops)
        }
        _ => {
            let Some(r) = r_opt else {
                return PureIcOutcome::empty(method, "requires_order_r", phase_ops);
            };
            match method {
                PureIcMethod::FrozenR1Quad2LpIc => solve_quad2lp_ic(
                    curve,
                    &fb,
                    &tables,
                    d1,
                    d2,
                    r,
                    seed,
                    None,
                    usize::MAX,
                    phase_ops,
                    method,
                ),
                PureIcMethod::R2L2BernsteinRemainder(batch_m) => solve_quad2lp_ic(
                    curve,
                    &fb,
                    &tables,
                    d1,
                    d2,
                    r,
                    seed,
                    Some(batch_m),
                    3,
                    phase_ops,
                    method,
                ),
                PureIcMethod::R2L4BoundedDcap(d_cap) => solve_quad2lp_ic(
                    curve, &fb, &tables, d1, d2, r, seed, None, d_cap, phase_ops, method,
                ),
                PureIcMethod::FrozenR1OddPencilSieveIc => solve_sieve_ic(
                    curve, &fb, &tables, d1, d2, r, seed, false, false, phase_ops, method,
                ),
                PureIcMethod::R2L1SplitEvenPadeSieve => solve_sieve_ic(
                    curve, &fb, &tables, d1, d2, r, seed, true, false, phase_ops, method,
                ),
                PureIcMethod::R2L3GrayCodeSieve => solve_sieve_ic(
                    curve, &fb, &tables, d1, d2, r, seed, false, true, phase_ops, method,
                ),
                PureIcMethod::R3L2FusedSplitEvenGraySieve => solve_sieve_ic(
                    curve, &fb, &tables, d1, d2, r, seed, true, true, phase_ops, method,
                ),
                PureIcMethod::R3L4BlockWiedemannB4(d_cap) => solve_quad2lp_ic(
                    curve, &fb, &tables, d1, d2, r, seed, None, d_cap, phase_ops, method,
                ),
                PureIcMethod::R2L4OrderFreeCrt => unreachable!(),
            }
        }
    };

    // Mandatory independent `[d_hat] d1 == d2` verification on `Jac(C_7)`!
    if let Some(d_hat) = out.witness {
        let lhs = d1.scalar_mul_u128(d_hat, curve, &mut out.phase_ops.verify);
        if lhs == *d2 {
            out.solved = true;
            out.status = "verified";
        } else {
            out.solved = false;
            out.witness = None;
            out.status = "verification_failed";
        }
    }
    out
}

// ── Quad-2LP IC (Frozen-R1, R2-L2 Bernstein Tree, R2-L4 Bounded D_cap) ──

#[allow(clippy::too_many_arguments)]
fn solve_quad2lp_ic(
    curve: &Curve7,
    fb: &FactorBase7,
    tables: &FieldTables,
    d1: &Divisor7,
    d2: &Divisor7,
    r: u128,
    seed: u64,
    bernstein_batch_m: Option<usize>,
    d_cap: usize,
    mut phase_ops: PhaseOps,
    method: PureIcMethod,
) -> PureIcOutcome {
    let p = curve.p;
    let known_zero: Vec<bool> = fb.points.iter().map(|&(_, y)| y == 0).collect();
    let num_active = known_zero.iter().filter(|&&z| !z).count();
    let mut rng = Rng64::new(seed ^ 0xA24B_AED4_963E_E407);

    let bernstein_oracle =
        bernstein_batch_m.map(|_| BernsteinRemainderOracle::build(fb, &mut phase_ops.setup));

    let mut jump_a = [0u128; 8];
    let mut jump_d = [Divisor7::identity(p); 8];
    for k in 0..8 {
        jump_a[k] = 1 + rng.gen_range_u128(r - 1);
        jump_d[k] = d1.scalar_mul_u128(jump_a[k], curve, &mut phase_ops.setup);
    }

    let mut cur_a = 1 + rng.gen_range_u128(r - 1);
    let mut cur_w = d1.scalar_mul_u128(cur_a, curve, &mut phase_ops.relation);
    let mut relations: Vec<LpRelation> = Vec::new();
    let mut seen: HashSet<u64> = HashSet::new();
    let (mut rel_0lp, mut rel_1lp, mut rel_2lp) = (0usize, 0usize, 0usize);
    let mut candidates = 0u64;
    let max_candidates = (p * p * 30).max(400_000);
    let mut next_check = num_active + 8;
    let mut sol_opt: Option<LinAlgSolution> = None;

    let batch_size = bernstein_batch_m.unwrap_or(1);
    let mut batch_divs = Vec::with_capacity(batch_size);
    let mut batch_alphas = Vec::with_capacity(batch_size);

    while candidates < max_candidates {
        batch_divs.clear();
        batch_alphas.clear();
        for _ in 0..batch_size {
            candidates += 1;
            let br = (rng.next_u64() as usize) & 7;
            cur_w = cur_w.add(&jump_d[br], curve, &mut phase_ops.relation);
            cur_a = add_mod_u128(cur_a, jump_a[br], r);
            batch_divs.push(cur_w);
            batch_alphas.push(cur_a);
        }

        let results = if let Some(ref oracle) = bernstein_oracle {
            oracle.classify_batch(&batch_divs, fb, tables, &mut rng, &mut phase_ops.relation)
        } else {
            vec![try_split_divisor(
                &batch_divs[0],
                SplitMode::Quad2Lp,
                fb,
                tables,
                &mut rng,
                &mut phase_ops.relation,
            )]
        };

        for (dec_opt, alpha) in results.into_iter().zip(batch_alphas.iter().copied()) {
            if let Some(dec) = dec_opt {
                let mut fb_terms = Vec::with_capacity(dec.linear_hits.len());
                for &(idx, sgn) in &dec.linear_hits {
                    if sgn == 1 {
                        fb_terms.push((idx, 1));
                    } else if sgn == -1 {
                        fb_terms.push((idx, r - 1));
                    }
                }
                let mut lp_terms = Vec::with_capacity(dec.quad_hits.len());
                for qh in &dec.quad_hits {
                    if qh.sign == 1 {
                        lp_terms.push((qh.q2_key, 1));
                    } else if qh.sign == -1 {
                        lp_terms.push((qh.q2_key, r - 1));
                    }
                }
                if let Some(rel) = LpRelation::canonicalize(fb_terms, lp_terms, alpha, r) {
                    if seen.insert(rel.dedup_signature(r)) {
                        match rel.lp_terms.len() {
                            0 => rel_0lp += 1,
                            1 => rel_1lp += 1,
                            _ => rel_2lp += 1,
                        }
                        relations.push(rel);
                    }
                }
            }
        }

        if relations.len() >= next_check {
            let (kept, lps) = prune_2core(&relations);
            let mut touched = vec![false; fb.len()];
            for row in &kept {
                for &(j, _) in &row.fb_terms {
                    if !known_zero[j] {
                        touched[j] = true;
                    }
                }
            }
            let act = touched.iter().filter(|&&t| t).count();
            if act * 10 >= num_active * 9 && kept.len() >= act + lps.len() + 8 {
                let maybe_s = if matches!(method, PureIcMethod::R3L4BlockWiedemannB4(_)) {
                    solve_bounded_dcap_block_wiedemann_b4(
                        &relations,
                        fb.len(),
                        &known_zero,
                        d_cap,
                        r,
                        &mut rng,
                        &mut phase_ops.linalg,
                    )
                    .map(|(s, _)| s)
                } else {
                    solve_bounded_dcap_wiedemann(
                        &relations,
                        fb.len(),
                        &known_zero,
                        d_cap,
                        r,
                        &mut rng,
                        &mut phase_ops.linalg,
                    )
                };
                if let Some(s) = maybe_s {
                    sol_opt = Some(s);
                    break;
                }
            }
            next_check = relations.len() + (p as usize / 2).max(16);
        }
    }

    let Some(sol) = sol_opt else {
        let mut out = PureIcOutcome::empty(method, "insufficient_relations", phase_ops);
        out.candidates_tested = candidates;
        out.relations_collected = relations.len();
        return out;
    };

    let witness = algebraic_target_descent(
        curve,
        fb,
        tables,
        d1,
        d2,
        &jump_a,
        &jump_d,
        &sol,
        r,
        &mut rng,
        &mut phase_ops.descent,
    );
    let mut out = PureIcOutcome::empty(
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
    out.lp_2core_before = sol.cols_2core_lp_before;
    out.lp_2core_after = sol.cols_2core_lp_after;
    out.raw_2core_nnz = sol.raw_2core_nnz;
    out.operator_nnz = sol.operator_nnz;
    out.wiedemann_succeeded = sol.wiedemann_succeeded;
    out
}

// ── Sieve IC (Frozen-R1 Odd Pencil, R2-L1 Split-Even Pade, R2-L3 Gray-Code) ──

#[allow(clippy::too_many_arguments)]
fn solve_sieve_ic(
    curve: &Curve7,
    fb: &FactorBase7,
    tables: &FieldTables,
    d1: &Divisor7,
    d2: &Divisor7,
    r: u128,
    seed: u64,
    use_split_even_pade: bool,
    use_gray_code: bool,
    mut phase_ops: PhaseOps,
    method: PureIcMethod,
) -> PureIcOutcome {
    let p = curve.p;
    let p_usize = p as usize;
    let known_zero: Vec<bool> = fb.points.iter().map(|&(_, y)| y == 0).collect();
    let active_indices: Vec<usize> = (0..fb.len()).filter(|&i| !known_zero[i]).collect();
    let num_active = active_indices.len();
    let mut rng = Rng64::new(seed ^ 0x6C62_272E_07BB_0142);

    // For R2-L1: construct the split even-degree model `Y^2 = F_{16}(X)` and verify Pade deg-7 residual norms!
    let even_model = if use_split_even_pade {
        let (x0, y0) = fb.points[active_indices[0]];
        Some(SplitEvenModel7::from_odd_curve(
            curve,
            x0,
            y0,
            &mut phase_ops.setup,
        ))
    } else {
        None
    };

    let mut jump_a = [0u128; 8];
    let mut jump_d = [Divisor7::identity(p); 8];
    for k in 0..8 {
        jump_a[k] = 1 + rng.gen_range_u128(r - 1);
        jump_d[k] = d1.scalar_mul_u128(jump_a[k], curve, &mut phase_ops.setup);
    }

    let mut u_vals = vec![0u64; fb.len()];
    let mut v_vals = vec![0u64; fb.len()];
    let mut inv_buf = Vec::with_capacity(fb.len());
    let mut b_head = vec![u32::MAX; p_usize];
    let mut b_cnt = vec![0u16; p_usize];
    let mut touched_t = Vec::with_capacity(fb.len() * 2);
    let mut node_fb = Vec::with_capacity(fb.len() * 2);

    let mut relations: Vec<LpRelation> = Vec::new();
    let mut seen: HashSet<u64> = HashSet::new();
    let (mut rel_0lp, mut rel_1lp, mut rel_2lp) = (0usize, 0usize, 0usize);
    let mut candidates = 0u64;
    let mut pade_deg7_hits = 0u64;
    let mut gray_swaps = 0u64;

    // Step 0: 2 `0LP` anchor rows via pencil sieve on `[alpha] D_1`.
    let mut anc_a = 1 + rng.gen_range_u128(r - 1);
    let mut anc_w = d1.scalar_mul_u128(anc_a, curve, &mut phase_ops.relation);
    let mut anchors = 0usize;
    for _ in 0..4_000 {
        if anc_w.u.deg() == GENUS as isize {
            let emitted = sieve_pencil_from_evals(
                curve,
                fb,
                tables,
                &anc_w.u,
                &anc_w.v,
                &[],
                neg_mod_u128(anc_a, r),
                true,
                r,
                false,
                &mut u_vals,
                &mut v_vals,
                &mut inv_buf,
                &mut b_head,
                &mut b_cnt,
                &mut touched_t,
                &mut node_fb,
                &mut phase_ops.relation,
            );
            candidates += p;
            for (rel, lp_k) in emitted {
                if lp_k == 0 && seen.insert(rel.dedup_signature(r)) {
                    rel_0lp += 1;
                    relations.push(rel);
                    anchors += 1;
                    if anchors >= 2 {
                        break;
                    }
                }
            }
            if anchors >= 2 {
                break;
            }
        }
        let br = (rng.next_u64() as usize) & 7;
        anc_w = anc_w.add(&jump_d[br], curve, &mut phase_ops.relation);
        anc_a = add_mod_u128(anc_a, jump_a[br], r);
    }

    // Fallback: if `0LP` anchor didn't hit in 4000 walks, accept a `Quad-1LP` pencil anchor!
    if anchors == 0 {
        for _ in 0..4_000 {
            if anc_w.u.deg() == GENUS as isize {
                let emitted = sieve_pencil_from_evals(
                    curve,
                    fb,
                    tables,
                    &anc_w.u,
                    &anc_w.v,
                    &[],
                    neg_mod_u128(anc_a, r),
                    false,
                    r,
                    false,
                    &mut u_vals,
                    &mut v_vals,
                    &mut inv_buf,
                    &mut b_head,
                    &mut b_cnt,
                    &mut touched_t,
                    &mut node_fb,
                    &mut phase_ops.relation,
                );
                candidates += p;
                for (rel, lp_k) in emitted {
                    if seen.insert(rel.dedup_signature(r)) {
                        match lp_k {
                            0 => rel_0lp += 1,
                            1 => rel_1lp += 1,
                            _ => rel_2lp += 1,
                        }
                        relations.push(rel);
                        anchors += 1;
                        if anchors >= 2 {
                            break;
                        }
                    }
                }
                if anchors >= 2 {
                    break;
                }
            }
            let br = (rng.next_u64() as usize) & 7;
            anc_w = anc_w.add(&jump_d[br], curve, &mut phase_ops.relation);
            anc_a = add_mod_u128(anc_a, jump_a[br], r);
        }
    }

    // Step 1: Sieve families (with R2-L1 Split-Even Pade deg-7 norm OR R2-L3 Rank-1 Gray-Code sliding window!).
    let mut xs = [0u64; GENUS];
    let mut ys = [0u64; GENUS];
    let mut fam_pts = [(0usize, 1i8); GENUS];
    let mut picked = [false; 1024];
    let mut gray_initialized = false;
    let mut gray_u_evals = vec![0u64; fb.len()];
    let mut gray_denom_buf = vec![0u64; fb.len()];
    let mut u_fam = Poly::ZERO;
    let mut v_fam;

    let mut next_check = num_active + 10;
    let mut sol_opt: Option<LinAlgSolution> = None;
    let max_families = ((p as usize) * 3_000).max(100_000);

    for fam_idx in 0..max_families {
        if use_gray_code && gray_initialized {
            // Rank-1 Gray-Code swap: replace ONE slot `slot = fam_idx % 7`!
            let slot = fam_idx % GENUS;
            let old_idx = fam_pts[slot].0;
            let x_old = xs[slot];
            let new_idx = loop {
                let cand = active_indices[rng.gen_range_usize(num_active)];
                if !picked[cand] {
                    break cand;
                }
            };
            picked[old_idx] = false;
            picked[new_idx] = true;
            let sgn = if slot == 0 || (rng.next_u64() & 1) == 0 {
                1i8
            } else {
                -1i8
            };
            let (x_new, y_new) = fb.points[new_idx];
            xs[slot] = x_new;
            ys[slot] = if sgn > 0 { y_new } else { p - y_new };
            fam_pts[slot] = (new_idx, sgn);
            gray_swaps += 1;

            // Update `u_fam(x_m)` in O(|FB|) using 1 batch inversion (`<= 3 fmul / FB elem`!):
            // `u_new(x_m) = u_old(x_m) * (x_m - x_new) / (x_m - x_old)`.
            for (m, &(xm, _)) in fb.points.iter().enumerate() {
                gray_denom_buf[m] = fp_sub(p, xm, x_old, &mut phase_ops.relation);
            }
            fp_batch_inv(
                p,
                &mut gray_denom_buf,
                &mut inv_buf,
                &mut phase_ops.relation,
            );
            for (m, &(xm, _)) in fb.points.iter().enumerate() {
                if xm == x_old {
                    // Re-evaluate directly at the newly freed abscissa `x_old` (1 point).
                    let mut prod = 1u64;
                    for &xk in &xs {
                        prod = fp_mul(
                            p,
                            prod,
                            fp_sub(p, xm, xk, &mut phase_ops.relation),
                            &mut phase_ops.relation,
                        );
                    }
                    gray_u_evals[m] = prod;
                } else {
                    let num = fp_sub(p, xm, x_new, &mut phase_ops.relation);
                    let ratio = fp_mul(p, num, gray_denom_buf[m], &mut phase_ops.relation);
                    gray_u_evals[m] = fp_mul(p, gray_u_evals[m], ratio, &mut phase_ops.relation);
                }
            }
            // Update `u_fam` and `v_fam` cleanly (`u_new = (u_old / (x - x_old)) * (x - x_new)`).
            let (u_tmp, _) = u_fam.div_linear(x_old, p, &mut phase_ops.relation);
            u_fam = u_tmp.mul_linear(x_new, p, &mut phase_ops.relation);
            let (_, v_new_poly) =
                interpolate_points(&xs, &ys, p, &mut inv_buf, &mut phase_ops.relation);
            v_fam = v_new_poly;
            u_vals.copy_from_slice(&gray_u_evals);
        } else {
            for &(idx, _) in &fam_pts {
                if idx < picked.len() {
                    picked[idx] = false;
                }
            }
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
            let (u_new, v_new) =
                interpolate_points(&xs, &ys, p, &mut inv_buf, &mut phase_ops.relation);
            u_fam = u_new;
            v_fam = v_new;
            if use_gray_code {
                for (m, &(xm, _)) in fb.points.iter().enumerate() {
                    gray_u_evals[m] = u_fam.eval(xm, p, &mut phase_ops.relation);
                }
                u_vals.copy_from_slice(&gray_u_evals);
                gray_initialized = true;
            }
        }

        // For R2-L1: harvest actual degree-`<= 7` Pade relations from `r_pade` on `Y^2 = F_{16}(X)`
        // (tracking regulator divisor `D_inf = [inf_+] - [inf_-] = 2 P_{x0}` as a dedicated column!).
        if let Some(ref em) = even_model {
            if !xs.contains(&em.x0) {
                let mut exs = [0u64; GENUS];
                let mut eys = [0u64; GENUS];
                let mut all_ok = true;
                for k in 0..GENUS {
                    if let Some((bx, by)) =
                        em.odd_to_even_point(xs[k], ys[k], &mut phase_ops.relation)
                    {
                        exs[k] = bx;
                        eys[k] = by;
                    } else {
                        all_ok = false;
                        break;
                    }
                }
                if all_ok {
                    let (u_ev, v_ev) =
                        interpolate_points(&exs, &eys, p, &mut inv_buf, &mut phase_ops.relation);
                    let (b_poly, v_pade, r_pade) =
                        em.pade_residual_deg7(&u_ev, &v_ev, &mut phase_ops.relation);
                    if r_pade.deg() >= 1 && r_pade.deg() <= GENUS as isize {
                        let r_mon = r_pade.make_monic(p, &mut phase_ops.relation);
                        if r_mon.is_squarefree(p, &mut phase_ops.relation)
                            && r_mon.x_pow_p_mod(p, &mut phase_ops.relation) == Poly::x_poly()
                        {
                            let mut roots = Vec::with_capacity(r_mon.deg() as usize);
                            crate::splitting::extract_linear_roots(
                                &r_mon,
                                fb.inv2,
                                p,
                                tables,
                                &mut rng,
                                &mut roots,
                                &mut phase_ops.relation,
                            );
                            if roots.len() == r_mon.deg() as usize {
                                let mut fb_terms: Vec<(usize, u128)> = Vec::with_capacity(16);
                                for &(idx, sgn) in &fam_pts {
                                    if sgn != 0 {
                                        fb_terms.push((idx, if sgn > 0 { 1 } else { r - 1 }));
                                    }
                                }
                                let mut mapped_ok = true;
                                for bx in roots {
                                    if bx == 0 {
                                        continue;
                                    }
                                    let b_val = b_poly.eval(bx, p, &mut phase_ops.relation);
                                    if b_val == 0 {
                                        mapped_ok = false;
                                        break;
                                    }
                                    let by = fp_mul(
                                        p,
                                        v_pade.eval(bx, p, &mut phase_ops.relation),
                                        crate::field::fp_inv(p, b_val, &mut phase_ops.relation),
                                        &mut phase_ops.relation,
                                    );
                                    if let Some((ox, oy)) =
                                        em.even_to_odd_point(bx, by, &mut phase_ops.relation)
                                    {
                                        if let Some((idx, sgn)) = fb.orient_affine_point(ox, oy) {
                                            if sgn != 0 {
                                                fb_terms
                                                    .push((idx, if sgn > 0 { 1 } else { r - 1 }));
                                            }
                                        } else {
                                            mapped_ok = false;
                                            break;
                                        }
                                    }
                                }
                                if mapped_ok {
                                    let deg_r = r_mon.deg() as usize;
                                    let deg_b = b_poly.deg().max(0) as usize;
                                    if let Some((x0_idx, x0_sgn)) =
                                        fb.orient_affine_point(em.x0, em.y0)
                                    {
                                        if x0_sgn != 0 {
                                            let mult = ((9 + 2 * deg_b - deg_r) as u128) % r;
                                            let w = if x0_sgn > 0 {
                                                mult
                                            } else {
                                                neg_mod_u128(mult, r)
                                            };
                                            fb_terms.push((x0_idx, w));
                                        }
                                    }
                                    if let Some(rel) =
                                        LpRelation::canonicalize(fb_terms, Vec::new(), 0, r)
                                    {
                                        if seen.insert(rel.dedup_signature(r)) {
                                            pade_deg7_hits += 1;
                                            rel_0lp += 1;
                                            relations.push(rel);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        let emitted = sieve_pencil_from_evals(
            curve,
            fb,
            tables,
            &u_fam,
            &v_fam,
            &fam_pts,
            0,
            false,
            r,
            use_gray_code,
            &mut u_vals,
            &mut v_vals,
            &mut inv_buf,
            &mut b_head,
            &mut b_cnt,
            &mut touched_t,
            &mut node_fb,
            &mut phase_ops.relation,
        );
        candidates += p;
        for (rel, lp_k) in emitted {
            if seen.insert(rel.dedup_signature(r)) {
                match lp_k {
                    0 => rel_0lp += 1,
                    1 => rel_1lp += 1,
                    _ => rel_2lp += 1,
                }
                relations.push(rel);
            }
        }

        if relations.len() >= next_check {
            let (kept, lps) = prune_2core(&relations);
            let mut touched = vec![false; fb.len()];
            for row in &kept {
                for &(j, _) in &row.fb_terms {
                    if !known_zero[j] {
                        touched[j] = true;
                    }
                }
            }
            let act = touched.iter().filter(|&&t| t).count();
            if act * 10 >= num_active * 9 && kept.len() >= act + lps.len() + 6 {
                if let Some(s) = solve_bounded_dcap_wiedemann(
                    &relations,
                    fb.len(),
                    &known_zero,
                    3,
                    r,
                    &mut rng,
                    &mut phase_ops.linalg,
                ) {
                    sol_opt = Some(s);
                    break;
                }
            }
            next_check = relations.len() + (p as usize / 3).max(12);
        }
    }

    let Some(sol) = sol_opt else {
        let mut out = PureIcOutcome::empty(method, "insufficient_relations", phase_ops);
        out.candidates_tested = candidates;
        out.relations_collected = relations.len();
        out.pade_deg7_hits = pade_deg7_hits;
        out.gray_swaps = gray_swaps;
        return out;
    };

    let witness = algebraic_target_descent(
        curve,
        fb,
        tables,
        d1,
        d2,
        &jump_a,
        &jump_d,
        &sol,
        r,
        &mut rng,
        &mut phase_ops.descent,
    );
    let mut out = PureIcOutcome::empty(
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
    out.lp_2core_before = sol.cols_2core_lp_before;
    out.lp_2core_after = sol.cols_2core_lp_after;
    out.raw_2core_nnz = sol.raw_2core_nnz;
    out.operator_nnz = sol.operator_nnz;
    out.pade_deg7_hits = pade_deg7_hits;
    out.gray_swaps = gray_swaps;
    out.wiedemann_succeeded = sol.wiedemann_succeeded;
    out
}

#[allow(clippy::too_many_arguments)]
fn sieve_pencil_from_evals(
    curve: &Curve7,
    fb: &FactorBase7,
    tables: &FieldTables,
    u: &Poly,
    v: &Poly,
    fam_pts: &[(usize, i8)],
    rhs: u128,
    zero_lp_only: bool,
    r: u128,
    u_vals_precomputed: bool,
    u_vals: &mut [u64],
    v_vals: &mut [u64],
    inv_buf: &mut Vec<u64>,
    b_head: &mut [u32],
    b_cnt: &mut [u16],
    touched_t: &mut Vec<u32>,
    node_fb: &mut Vec<(usize, i8, u32)>,
    ops: &mut OpCounter,
) -> Vec<(LpRelation, usize)> {
    let p = curve.p;
    let r0 = curve.f.sub(&v.sqr(p, ops), p, ops).div_exact(u, p, ops);
    let (q7, q6, v6, u6) = (r0.coeff(7), r0.coeff(6), v.coeff(6), u.coeff(6));

    for (idx, &(xj, _)) in fb.points.iter().enumerate() {
        if !u_vals_precomputed {
            u_vals[idx] = u.eval(xj, p, ops);
        }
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
        if b_cnt[t_pos] == 0 {
            touched_t.push(t_pos as u32);
        }
        let np = b_head[t_pos];
        b_head[t_pos] = node_fb.len() as u32;
        b_cnt[t_pos] += 1;
        node_fb.push((idx, if yj == 0 { 0 } else { 1 }, np));
        if yj != 0 {
            let t_neg = fp_mul(p, fp_sub(p, fp_neg(p, yj, ops), vx, ops), inv_u, ops) as usize;
            ops.fadd += 3;
            if b_cnt[t_neg] == 0 {
                touched_t.push(t_neg as u32);
            }
            let nn = b_head[t_neg];
            b_head[t_neg] = node_fb.len() as u32;
            b_cnt[t_neg] += 1;
            node_fb.push((idx, -1, nn));
        }
    }

    let min_hits = if zero_lp_only { 7 } else { 6 };
    let mut emitted = Vec::new();
    for &t_u32 in touched_t.iter() {
        let cnt = b_cnt[t_u32 as usize];
        if cnt < min_hits {
            continue;
        }
        let t = t_u32 as u64;
        let mut hit_list = Vec::with_capacity(cnt as usize);
        let mut cur_n = b_head[t_u32 as usize];
        while cur_n != u32::MAX {
            let (fi, sg, nxt) = node_fb[cur_n as usize];
            hit_list.push((fi, sg));
            cur_n = nxt;
        }
        let mut fb_terms = Vec::with_capacity(fam_pts.len() + 8);
        for &(idx, sgn) in fam_pts {
            if sgn != 0 {
                fb_terms.push((idx, if sgn > 0 { 1 } else { r - 1 }));
            }
        }
        for &(idx, sgn) in &hit_list {
            if sgn != 0 {
                fb_terms.push((idx, if sgn > 0 { 1 } else { r - 1 }));
            }
        }
        if cnt == 8 {
            if let Some(rel) = LpRelation::canonicalize(fb_terms, Vec::new(), rhs, r) {
                emitted.push((rel, 0));
            }
            continue;
        }
        let t2 = fp_sqr(p, t, ops);
        let e1 = fp_sub(p, t2, q7, ops);
        let (mut s1, mut s2) = (0u64, 0u64);
        for &(fi, _) in &hit_list {
            let xr = fb.points[fi].0;
            s2 = fp_add(p, s2, fp_mul(p, s1, xr, ops), ops);
            s1 = fp_add(p, s1, xr, ops);
        }
        if cnt == 7 {
            let r8 = fp_sub(p, e1, s1, ops);
            let vt8 = fp_add(
                p,
                v.eval(r8, p, ops),
                fp_mul(p, t, u.eval(r8, p, ops), ops),
                ops,
            );
            if let Some((i8, sg8)) = fb.orient_affine_point(r8, vt8) {
                if u.eval(r8, p, ops) != 0 || vt8 != 0 {
                    if sg8 != 0 {
                        fb_terms.push((i8, if sg8 > 0 { 1 } else { r - 1 }));
                    }
                    if let Some(rel) = LpRelation::canonicalize(fb_terms, Vec::new(), rhs, r) {
                        emitted.push((rel, 0));
                    }
                }
            }
        } else if cnt == 6 && !zero_lp_only {
            let e2 = fp_sub(
                p,
                fp_sub(p, q6, fp_mul(p, fp_add(p, t, t, ops), v6, ops), ops),
                fp_mul(p, t2, u6, ops),
                ops,
            );
            let sig1 = fp_sub(p, e1, s1, ops);
            let sig2 = fp_sub(p, fp_sub(p, e2, s2, ops), fp_mul(p, s1, sig1, ops), ops);
            let disc = fp_sub(p, fp_sqr(p, sig1, ops), fp_mul(p, 4 % p, sig2, ops), ops);
            if tables.chi2[disc as usize] == -1 {
                let mut q2 = Poly::ZERO;
                q2.c[0] = sig2;
                q2.c[1] = fp_neg(p, sig1, ops);
                q2.c[2] = 1;
                q2.len = 3;
                let vt = v.add(&u.scale(t, p, ops), p, ops);
                if let Some(qh) = canonicalize_irreducible_quad(&q2, &vt, p, tables, ops) {
                    let mut lp_terms = Vec::new();
                    if qh.sign != 0 {
                        lp_terms.push((qh.q2_key, if qh.sign > 0 { 1 } else { r - 1 }));
                    }
                    if let Some(rel) = LpRelation::canonicalize(fb_terms, lp_terms, rhs, r) {
                        emitted.push((rel, 1));
                    }
                }
            }
        }
    }
    for &t_u32 in touched_t.iter() {
        b_head[t_u32 as usize] = u32::MAX;
        b_cnt[t_u32 as usize] = 0;
    }
    emitted
}

#[allow(clippy::too_many_arguments)]
fn algebraic_target_descent(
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
) -> Option<u128> {
    let mut alpha = 1 + rng.gen_range_u128(r - 1);
    let mut cur = d2.add(&d1.scalar_mul_u128(alpha, curve, ops), curve, ops);
    for _ in 0..80_000 {
        if let Some(dec) = try_split_divisor(&cur, SplitMode::Quad2Lp, fb, tables, rng, ops) {
            let mut sum_log = 0u128;
            let mut ok = true;
            for &(idx, sgn) in &dec.linear_hits {
                if sgn == 0 {
                    continue;
                }
                let Some(lv) = sol.fb_logs[idx] else {
                    ok = false;
                    break;
                };
                sum_log = if sgn > 0 {
                    add_mod_u128(sum_log, lv, r)
                } else {
                    sub_mod_u128(sum_log, lv, r)
                };
            }
            if ok {
                for qh in &dec.quad_hits {
                    if qh.sign == 0 {
                        continue;
                    }
                    let Some(&lv) = sol.lp_logs.get(&qh.q2_key) else {
                        ok = false;
                        break;
                    };
                    sum_log = if qh.sign > 0 {
                        add_mod_u128(sum_log, lv, r)
                    } else {
                        sub_mod_u128(sum_log, lv, r)
                    };
                }
            }
            if ok {
                return Some(sub_mod_u128(sum_log, alpha, r));
            }
        }
        let br = (rng.next_u64() as usize) & 7;
        cur = cur.add(&jump_d[br], curve, ops);
        alpha = add_mod_u128(alpha, jump_a[br], r);
    }
    None
}

// ── R2-L4: Order-Free Multi-Prime CRT Sparse Wiedemann (`r = None`) ──────

fn solve_order_free_crt(
    curve: &Curve7,
    fb: &FactorBase7,
    tables: &FieldTables,
    d1: &Divisor7,
    d2: &Divisor7,
    seed: u64,
    mut phase_ops: PhaseOps,
) -> PureIcOutcome {
    let p = curve.p;
    let mut rng = Rng64::new(seed ^ 0x0F0F_0007 ^ p);
    let mut col_map = vec![usize::MAX; fb.len()];
    let mut num_active = 0usize;
    for (j, &(_, y)) in fb.points.iter().enumerate() {
        if y != 0 {
            col_map[j] = num_active;
            num_active += 1;
        }
    }
    let ncols = num_active;
    // Collect `ncols + 3` pure `0LP` integer relations `sum c_{i,j} P_j == alpha_i D_1 + beta_i D_2`
    // using small integer multipliers `alpha_i, beta_i` (ZERO group order `r` needed!).
    let mut base_rows: Vec<crate::linalg::IntRelationRow> = Vec::new();
    let mut target_rows: Vec<crate::linalg::IntRelationRow> = Vec::new();
    let mut cur_a: i128 = 1;
    let mut cur_b: i128 = 0;
    let mut cur_w = *d1;
    let mut candidates = 0u64;

    while (base_rows.len() < ncols + 6 || target_rows.len() < 3) && candidates < 2_000_000 {
        candidates += 1;
        if base_rows.len() >= ncols + 6 && cur_b == 0 {
            cur_w = cur_w.add(d2, curve, &mut phase_ops.relation);
            cur_b += 1;
        } else {
            cur_w = cur_w.add(d1, curve, &mut phase_ops.relation);
            cur_a += 1;
        }
        if let Some(dec) = try_split_divisor(
            &cur_w,
            SplitMode::ZeroLpPellet,
            fb,
            tables,
            &mut rng,
            &mut phase_ops.relation,
        ) {
            let mut entries: Vec<(usize, i64)> = dec
                .linear_hits
                .into_iter()
                .filter_map(|(j, s)| {
                    if s != 0 && col_map[j] != usize::MAX {
                        Some((col_map[j], s as i64))
                    } else {
                        None
                    }
                })
                .collect();
            entries.sort_unstable_by_key(|&(j, _)| j);
            if !entries.is_empty() {
                if cur_b == 0 {
                    base_rows.push((entries, cur_a, cur_b));
                } else {
                    target_rows.push((entries, cur_a, cur_b));
                }
            }
        }
    }

    let mut witness = None;
    let total_rels = base_rows.len() + target_rows.len();
    if base_rows.len() >= ncols && target_rows.len() >= 2 {
        // Try sliding `ncols`-row basis windows from `base_rows` until full-rank CRT succeeds!
        let max_start = base_rows.len() - ncols;
        'basis_search: for start in 0..=max_start {
            let basis = &base_rows[start..start + ncols];
            let mut rows1 = basis.to_vec();
            rows1.push(target_rows[0].clone());
            if let Some((u1, v1)) =
                order_free_crt_left_kernel(&rows1, ncols, &mut rng, &mut phase_ops.linalg)
            {
                if v1 != 0 && u1 != 0 {
                    for tr in target_rows.iter().skip(1) {
                        let mut rows2 = basis.to_vec();
                        rows2.push(tr.clone());
                        if let Some((u2, v2)) = order_free_crt_left_kernel(
                            &rows2,
                            ncols,
                            &mut rng,
                            &mut phase_ops.linalg,
                        ) {
                            let ord_mult = (u1.checked_mul(v2))
                                .and_then(|a| u2.checked_mul(v1).map(|b| (a - b).unsigned_abs()))
                                .unwrap_or(0);
                            if ord_mult > 1 {
                                let v_abs = v1.unsigned_abs();
                                let g = gcd_u128(v_abs, ord_mult);
                                let m_red = ord_mult / g;
                                let v_red = v_abs / g;
                                if let Some(inv_v) = inv_mod_u128(v_red, m_red) {
                                    let neg_u = if (u1 > 0) == (v1 > 0) {
                                        neg_mod_u128(u1.unsigned_abs() / g, m_red)
                                    } else {
                                        (u1.unsigned_abs() / g) % m_red
                                    };
                                    let cand = mul_mod_u128(neg_u, inv_v, m_red);
                                    if d1.scalar_mul_u128(cand, curve, &mut phase_ops.descent)
                                        == *d2
                                    {
                                        witness = Some(cand);
                                        break 'basis_search;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    let mut out = PureIcOutcome::empty(
        PureIcMethod::R2L4OrderFreeCrt,
        if witness.is_some() {
            "solved"
        } else {
            "order_free_crt_incomplete"
        },
        phase_ops,
    );
    out.witness = witness;
    out.candidates_tested = candidates;
    out.relations_collected = total_rels;
    out.rel_0lp = total_rels;
    out.fb_cols = ncols;
    out
}

/// R3-L4: Order-Free (`r = None`) Multi-Target (`K in {1, 4, 16}`) HECDLP outcome.
#[derive(Clone, Debug)]
pub struct MultiTargetCrtOutcome {
    pub k_targets: usize,
    pub solved_count: usize,
    pub witnesses: Vec<Option<u128>>,
    pub cold_basis_fpm: u64,
    pub total_fpm: u64,
    pub fpm_per_target: f64,
}

/// R3-L4: Order-Free (`r = None`) Multi-Target Algebraic Descent on `Jac(C_7)`.
/// Builds ONE cold `0LP` integer relation basis + order multiple `ord_mult` without knowing `#J(C_7)(F_p)`,
/// then recovers `K` coordinate-only targets `[d_k] D_1 == Q_k` with amortized cost per target!
pub fn solve_order_free_crt_multi_target(
    curve: &Curve7,
    d1: &Divisor7,
    targets: &[Divisor7],
    seed: u64,
) -> MultiTargetCrtOutcome {
    let p = curve.p;
    let mut ops_setup = OpCounter::new();
    let tables = FieldTables::build(p, &mut ops_setup);
    let fb = FactorBase7::build(curve, &tables, &mut ops_setup);
    let mut rng = Rng64::new(seed ^ 0x0F0F_7777 ^ p);

    let mut col_map = vec![usize::MAX; fb.len()];
    let mut ncols = 0usize;
    for (j, &(_, y)) in fb.points.iter().enumerate() {
        if y != 0 {
            col_map[j] = ncols;
            ncols += 1;
        }
    }

    // Phase 1: ONE cold basis of `ncols + 6` pure `0LP` integer relations `sum c_{i,j} P_j == a_i D_1`.
    let mut base_rows: Vec<crate::linalg::IntRelationRow> = Vec::new();
    let mut cur_a: i128 = 1;
    let mut cur_w = *d1;
    let mut cands = 0u64;
    while base_rows.len() < ncols + 6 && cands < 2_000_000 {
        cands += 1;
        cur_w = cur_w.add(d1, curve, &mut ops_setup);
        cur_a += 1;
        if let Some(dec) = try_split_divisor(
            &cur_w,
            SplitMode::ZeroLpPellet,
            &fb,
            &tables,
            &mut rng,
            &mut ops_setup,
        ) {
            let mut entries: Vec<(usize, i64)> = dec
                .linear_hits
                .into_iter()
                .filter_map(|(j, s)| {
                    if s != 0 && col_map[j] != usize::MAX {
                        Some((col_map[j], s as i64))
                    } else {
                        None
                    }
                })
                .collect();
            entries.sort_unstable_by_key(|&(j, _)| j);
            if !entries.is_empty() {
                base_rows.push((entries, cur_a, 0));
            }
        }
    }

    // Find a full-rank `ncols`-row basis and an order multiple `ord_mult` (`u0 * D_1 == 0`) from ONE extra base row!
    let mut chosen_basis: Option<Vec<crate::linalg::IntRelationRow>> = None;
    let mut ord_mult: u128 = 0;
    if base_rows.len() >= ncols + 2 {
        let max_start = base_rows.len() - ncols - 1;
        for start in 0..=max_start {
            let basis = &base_rows[start..start + ncols];
            let mut probe = basis.to_vec();
            probe.push(base_rows[start + ncols].clone());
            if let Some((u0, _)) =
                order_free_crt_left_kernel(&probe, ncols, &mut rng, &mut ops_setup)
            {
                let om = u0.unsigned_abs();
                if om > 1 && d1.scalar_mul_u128(om, curve, &mut ops_setup).is_identity() {
                    chosen_basis = Some(basis.to_vec());
                    ord_mult = om;
                    break;
                }
            }
        }
    }
    let cold_basis_fpm = ops_setup.fpm();

    // Phase 2: Amortized per-target descent for each `Q_k in targets`!
    let mut ops_targets = OpCounter::new();
    let mut witnesses = vec![None; targets.len()];
    let mut solved_count = 0usize;
    if let Some(ref basis) = chosen_basis {
        for (ti, qk) in targets.iter().enumerate() {
            if qk.is_identity() {
                witnesses[ti] = Some(0);
                solved_count += 1;
                continue;
            }
            if qk == d1 {
                witnesses[ti] = Some(1);
                solved_count += 1;
                continue;
            }
            let mut tw = *qk;
            let mut found = None;
            for ta in 0..200_000i128 {
                if let Some(dec) = try_split_divisor(
                    &tw,
                    SplitMode::ZeroLpPellet,
                    &fb,
                    &tables,
                    &mut rng,
                    &mut ops_targets,
                ) {
                    let mut entries: Vec<(usize, i64)> = dec
                        .linear_hits
                        .into_iter()
                        .filter_map(|(j, s)| {
                            if s != 0 && col_map[j] != usize::MAX {
                                Some((col_map[j], s as i64))
                            } else {
                                None
                            }
                        })
                        .collect();
                    entries.sort_unstable_by_key(|&(j, _)| j);
                    if !entries.is_empty() {
                        let mut rows_k = basis.clone();
                        rows_k.push((entries, ta, 1));
                        if let Some((uk, vk)) =
                            order_free_crt_left_kernel(&rows_k, ncols, &mut rng, &mut ops_targets)
                        {
                            if vk != 0 {
                                let v_abs = vk.unsigned_abs();
                                let g = gcd_u128(v_abs, ord_mult);
                                let m_red = ord_mult / g;
                                let v_red = v_abs / g;
                                if let Some(inv_v) = inv_mod_u128(v_red, m_red) {
                                    let neg_u = if (uk > 0) == (vk > 0) {
                                        neg_mod_u128(uk.unsigned_abs() / g, m_red)
                                    } else {
                                        (uk.unsigned_abs() / g) % m_red
                                    };
                                    let cand = mul_mod_u128(neg_u, inv_v, m_red);
                                    if d1.scalar_mul_u128(cand, curve, &mut ops_targets) == *qk {
                                        found = Some(cand);
                                        break;
                                    }
                                }
                            }
                        }
                    }
                }
                tw = tw.add(d1, curve, &mut ops_targets);
            }
            if found.is_some() {
                solved_count += 1;
            }
            witnesses[ti] = found;
        }
    }

    let total_fpm = cold_basis_fpm + ops_targets.fpm();
    let fpm_per_target = if !targets.is_empty() {
        total_fpm as f64 / targets.len() as f64
    } else {
        0.0
    };
    MultiTargetCrtOutcome {
        k_targets: targets.len(),
        solved_count,
        witnesses,
        cold_basis_fpm,
        total_fpm,
        fpm_per_target,
    }
}

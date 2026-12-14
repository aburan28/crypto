//! Strictly Pure Index Calculus (IC-vs-IC) coordinate-only genus-7 solvers:
//! - Frozen Round-1 Pure-IC Baselines: `FrozenR1Quad2LpIc`, `FrozenR1OddPencilSieveIc`
//! - Round-2 Leads:
//!   - `R2L1SplitEvenPadeSieve`: Balanced split even-model (`Y^2 = F_{16}(X)`) Pade degree-7 residual norm
//!   - `R2L2BernsteinRemainder`: Bernstein subproduct/remainder-tree batch smoothness oracle (`M in {8,16,32,64}`)
//!   - `R2L3GrayCodeSieve`: Rank-1 Gray-code sliding-window sieve amortization (`<= 3 fmul / FB elem`)
//!   - `R2L4BoundedDcap(usize)`: Bounded-degree `D_cap in {0, 2, 3, 4}` 2-core graph contraction + Sparse Wiedemann
//!   - `R2L4OrderFreeCrt`: Order-free multi-prime CRT Sparse Wiedemann recovering `[d_hat] D_1 == D_2` without `#J`!

use std::collections::{BTreeMap, HashSet};

use crate::curve::{Curve7, Divisor7, SplitEvenModel7, GENUS};
use crate::field::{
    add_mod_u128, fp_add, fp_batch_inv, fp_mul, fp_neg, fp_sqr, fp_sub, gcd_u128, inv_mod_u128,
    mul_mod_u128, neg_mod_u128, sub_mod_u128, FieldTables, OpCounter, PhaseOps, Rng64,
};
use crate::linalg::{
    order_free_crt_left_kernel, project_row_unimodular_sge, prune_2core,
    select_independent_int_basis, solve_bounded_dcap_block_wiedemann_b4,
    solve_bounded_dcap_wiedemann, solve_markowitz_sge_delayed_bw, unimodular_sge_int_with_pivots,
    IntRelationRow, LinAlgSolution, LpRelation,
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
    R4L3BiGraySplitEvenSieve,
    R4L4MarkowitzDelayedBw(usize),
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
            Self::R4L3BiGraySplitEvenSieve => "R4-L3-2D-BiGray-SplitEvenSieve".to_string(),
            Self::R4L4MarkowitzDelayedBw(d) => format!("R4-L4-Markowitz-DelayedBW-D{d}"),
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
                PureIcMethod::R3L2FusedSplitEvenGraySieve
                | PureIcMethod::R4L3BiGraySplitEvenSieve => solve_sieve_ic(
                    curve, &fb, &tables, d1, d2, r, seed, true, true, phase_ops, method,
                ),
                PureIcMethod::R3L4BlockWiedemannB4(d_cap)
                | PureIcMethod::R4L4MarkowitzDelayedBw(d_cap) => solve_quad2lp_ic(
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

/// Zero-walk algebraic polynomial reduction of an 8-tuple of distinct-abscissa factor-base points:
/// Interpolates `(u_8(x), v_8(x))` (`deg u_8 = 8`, `deg v_8 <= 7`), divides `(f_{15} - v_8^2) / u_8`
/// in ONE polynomial division (`u_7` is monic of degree `<= 7`), and sets `v_7 = v_8 mod u_7`.
/// By `div(y - v_8(x)) == 0`, `W + sum_{m=0}^7 s_m P_{i_m} == 0` in `Jac(C_7)` with ZERO group walks!
pub fn algebraic_reduce_8tuple_fb(
    curve: &Curve7,
    fb: &FactorBase7,
    pts8: &[(usize, i8); 8],
    inv_buf: &mut Vec<u64>,
    ops: &mut OpCounter,
) -> Divisor7 {
    let p = curve.p;
    let mut xs = [0u64; 8];
    let mut ys = [0u64; 8];
    for (m, &(idx, sgn)) in pts8.iter().enumerate() {
        let (x, y) = fb.points[idx];
        xs[m] = x;
        ys[m] = if sgn >= 0 || y == 0 { y } else { p - y };
    }
    let (u8, v8) = interpolate_points(&xs, &ys, p, inv_buf, ops);
    let u7_raw = curve.f.sub(&v8.sqr(p, ops), p, ops).div_exact(&u8, p, ops);
    let u7 = if u7_raw.is_monic() {
        u7_raw
    } else {
        u7_raw.make_monic(p, ops)
    };
    let v7 = v8.rem(&u7, p, ops);
    Divisor7 { u: u7, v: v7 }
}

/// Zero-walk algebraic `D_1` gauge-anchor decomposition (`rhs = r - 1`, `0LP`-preferred so
/// `prune_2core` never prunes the anchor rows!): runs degree-8 polynomial pencil sieving on `D_1`
/// and deterministic depth-`<= 2` single/pair FB-point shifts `D_1 +- P_i` (`0` random walks!).
#[allow(clippy::too_many_arguments)]
pub fn harvest_zero_walk_d1_anchors(
    curve: &Curve7,
    fb: &FactorBase7,
    tables: &FieldTables,
    d1: &Divisor7,
    r: u128,
    min_anchors: usize,
    relations: &mut Vec<LpRelation>,
    seen: &mut HashSet<u64>,
    rel_0lp: &mut usize,
    rel_1lp: &mut usize,
    candidates: &mut u64,
    ops: &mut OpCounter,
) {
    let p = curve.p;
    let active_indices: Vec<usize> = (0..fb.len()).filter(|&i| fb.points[i].1 != 0).collect();
    let mut u_vals = vec![0u64; fb.len()];
    let mut v_vals = vec![0u64; fb.len()];
    let mut inv_buf = Vec::with_capacity(fb.len());
    let mut b_head = vec![u32::MAX; p as usize];
    let mut b_cnt = vec![0u16; p as usize];
    let mut touched_t = Vec::with_capacity(p as usize);
    let mut node_fb = Vec::with_capacity(fb.len() * 2);
    let mut anchors = 0usize;
    let rhs_neg1 = neg_mod_u128(1, r);
    let mut rng_anc = Rng64::new(0xA1C0_0007 ^ p);

    let try_quad2lp_split = |w: &Divisor7,
                             shift_pts: &[(usize, i8)],
                             rng_l: &mut Rng64,
                             ops_l: &mut OpCounter|
     -> Option<LpRelation> {
        let dec = try_split_divisor(w, SplitMode::Quad2Lp, fb, tables, rng_l, ops_l)?;
        let mut fb_terms = Vec::with_capacity(shift_pts.len() + dec.linear_hits.len());
        for &(idx, sgn) in &dec.linear_hits {
            if sgn != 0 {
                fb_terms.push((idx, if sgn > 0 { 1 } else { r - 1 }));
            }
        }
        // `D_1 + sum shift_pts == split(w) => split(w) - sum shift_pts == +1 * D_1`!
        for &(idx, sgn) in shift_pts {
            if sgn != 0 {
                fb_terms.push((idx, if sgn > 0 { r - 1 } else { 1 }));
            }
        }
        let mut lp_terms = Vec::with_capacity(dec.quad_hits.len());
        for qh in &dec.quad_hits {
            if qh.sign != 0 {
                lp_terms.push((qh.q2_key, if qh.sign > 0 { 1 } else { r - 1 }));
            }
        }
        LpRelation::canonicalize(fb_terms, lp_terms, 1, r)
    };

    for zero_lp_only in [true, false] {
        if anchors >= min_anchors {
            break;
        }
        // Depth 0: `D_1` itself (`0` group ops!)
        if !zero_lp_only {
            *candidates += 1;
            if let Some(rel) = try_quad2lp_split(d1, &[], &mut rng_anc, ops) {
                if seen.insert(rel.dedup_signature(r)) {
                    if rel.lp_terms.is_empty() {
                        *rel_0lp += 1;
                    } else {
                        *rel_1lp += 1;
                    }
                    relations.push(rel);
                    anchors += 1;
                    if anchors >= min_anchors {
                        return;
                    }
                }
            }
        }
        if d1.u.deg() == GENUS as isize {
            let emitted = sieve_pencil_from_evals(
                curve,
                fb,
                tables,
                &d1.u,
                &d1.v,
                &[],
                rhs_neg1,
                zero_lp_only,
                r,
                false,
                &mut u_vals,
                &mut v_vals,
                &mut inv_buf,
                &mut b_head,
                &mut b_cnt,
                &mut touched_t,
                &mut node_fb,
                ops,
            );
            *candidates += p;
            for (rel, lp_k) in emitted {
                if seen.insert(rel.dedup_signature(r)) {
                    if lp_k == 0 {
                        *rel_0lp += 1;
                    } else {
                        *rel_1lp += 1;
                    }
                    relations.push(rel);
                    anchors += 1;
                    if anchors >= min_anchors {
                        return;
                    }
                }
            }
        }

        // Depth 1: deterministic single-FB-point shifts `D_1 +- P_i`
        for &idx in &active_indices {
            let (xi, yi) = fb.points[idx];
            for sgn in [1i8, -1i8] {
                let pt = Divisor7::from_affine_point(xi, if sgn > 0 { yi } else { p - yi }, p, ops);
                let w1 = d1.add(&pt, curve, ops);
                if !zero_lp_only {
                    *candidates += 1;
                    if let Some(rel) = try_quad2lp_split(&w1, &[(idx, sgn)], &mut rng_anc, ops) {
                        if seen.insert(rel.dedup_signature(r)) {
                            if rel.lp_terms.is_empty() {
                                *rel_0lp += 1;
                            } else {
                                *rel_1lp += 1;
                            }
                            relations.push(rel);
                            anchors += 1;
                            if anchors >= min_anchors {
                                return;
                            }
                        }
                    }
                }
                if w1.u.deg() == GENUS as isize {
                    let emitted = sieve_pencil_from_evals(
                        curve,
                        fb,
                        tables,
                        &w1.u,
                        &w1.v,
                        &[(idx, sgn)],
                        rhs_neg1,
                        zero_lp_only,
                        r,
                        false,
                        &mut u_vals,
                        &mut v_vals,
                        &mut inv_buf,
                        &mut b_head,
                        &mut b_cnt,
                        &mut touched_t,
                        &mut node_fb,
                        ops,
                    );
                    *candidates += p;
                    for (rel, lp_k) in emitted {
                        if seen.insert(rel.dedup_signature(r)) {
                            if lp_k == 0 {
                                *rel_0lp += 1;
                            } else {
                                *rel_1lp += 1;
                            }
                            relations.push(rel);
                            anchors += 1;
                            if anchors >= min_anchors {
                                return;
                            }
                        }
                    }
                }
            }
        }

        // Depth 2: deterministic 2-point FB shifts `D_1 + P_i + P_j` if needed on tiny `p`
        for (a_pos, &ia) in active_indices.iter().enumerate() {
            let (xa, ya) = fb.points[ia];
            let d1_a = d1.add(&Divisor7::from_affine_point(xa, ya, p, ops), curve, ops);
            for &ib in active_indices.iter().skip(a_pos) {
                let (xb, yb) = fb.points[ib];
                let w2 = d1_a.add(&Divisor7::from_affine_point(xb, yb, p, ops), curve, ops);
                if !zero_lp_only {
                    *candidates += 1;
                    if let Some(rel) =
                        try_quad2lp_split(&w2, &[(ia, 1), (ib, 1)], &mut rng_anc, ops)
                    {
                        if seen.insert(rel.dedup_signature(r)) {
                            if rel.lp_terms.is_empty() {
                                *rel_0lp += 1;
                            } else {
                                *rel_1lp += 1;
                            }
                            relations.push(rel);
                            anchors += 1;
                            if anchors >= min_anchors {
                                return;
                            }
                        }
                    }
                }
                if w2.u.deg() == GENUS as isize {
                    let emitted = sieve_pencil_from_evals(
                        curve,
                        fb,
                        tables,
                        &w2.u,
                        &w2.v,
                        &[(ia, 1), (ib, 1)],
                        rhs_neg1,
                        zero_lp_only,
                        r,
                        false,
                        &mut u_vals,
                        &mut v_vals,
                        &mut inv_buf,
                        &mut b_head,
                        &mut b_cnt,
                        &mut touched_t,
                        &mut node_fb,
                        ops,
                    );
                    *candidates += p;
                    for (rel, lp_k) in emitted {
                        if seen.insert(rel.dedup_signature(r)) {
                            if lp_k == 0 {
                                *rel_0lp += 1;
                            } else {
                                *rel_1lp += 1;
                            }
                            relations.push(rel);
                            anchors += 1;
                            if anchors >= min_anchors {
                                return;
                            }
                        }
                    }
                }
            }
        }
    }
}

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
    let active_indices: Vec<usize> = (0..fb.len()).filter(|&i| !known_zero[i]).collect();
    let num_active = active_indices.len();
    let mut rng = Rng64::new(seed ^ 0xA24B_AED4_963E_E407);

    let bernstein_oracle =
        bernstein_batch_m.map(|_| BernsteinRemainderOracle::build(fb, &mut phase_ops.setup));

    let mut relations: Vec<LpRelation> = Vec::new();
    let mut seen: HashSet<u64> = HashSet::new();
    let (mut rel_0lp, mut rel_1lp, mut rel_2lp) = (0usize, 0usize, 0usize);
    let mut candidates = 0u64;

    // Step 0: Zero-walk algebraic `D_1` gauge anchors (`0LP`-preferred + `Quad-2LP` fallback on tiny `p`).
    harvest_zero_walk_d1_anchors(
        curve,
        fb,
        tables,
        d1,
        r,
        8,
        &mut relations,
        &mut seen,
        &mut rel_0lp,
        &mut rel_1lp,
        &mut candidates,
        &mut phase_ops.relation,
    );

    let max_candidates = (p * p * 30).max(400_000);
    let mut next_check = num_active + 8;
    let mut sol_opt: Option<LinAlgSolution> = None;

    let batch_size = bernstein_batch_m.unwrap_or(1);
    let mut batch_divs = Vec::with_capacity(batch_size);
    let mut batch_tuples: Vec<[(usize, i8); 8]> = Vec::with_capacity(batch_size);
    let mut inv_buf = Vec::with_capacity(16);
    let mut picked = vec![false; fb.len()];

    while candidates < max_candidates && num_active >= 8 {
        batch_divs.clear();
        batch_tuples.clear();
        for _ in 0..batch_size {
            candidates += 1;
            let mut pts8 = [(0usize, 1i8); 8];
            let mut cnt = 0usize;
            while cnt < 8 {
                let idx = active_indices[rng.gen_range_usize(num_active)];
                if !picked[idx] {
                    picked[idx] = true;
                    let sgn = if cnt == 0 || (rng.next_u64() & 1) == 0 {
                        1i8
                    } else {
                        -1i8
                    };
                    pts8[cnt] = (idx, sgn);
                    cnt += 1;
                }
            }
            for &(idx, _) in &pts8 {
                picked[idx] = false;
            }
            let w_div =
                algebraic_reduce_8tuple_fb(curve, fb, &pts8, &mut inv_buf, &mut phase_ops.relation);
            batch_divs.push(w_div);
            batch_tuples.push(pts8);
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

        for (dec_opt, pts8) in results.into_iter().zip(batch_tuples.iter()) {
            if let Some(dec) = dec_opt {
                let mut fb_terms = Vec::with_capacity(8 + dec.linear_hits.len());
                for &(idx, sgn) in pts8 {
                    fb_terms.push((idx, if sgn > 0 { 1 } else { r - 1 }));
                }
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
                if let Some(rel) = LpRelation::canonicalize(fb_terms, lp_terms, 0, r) {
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
            let has_rhs = kept.iter().any(|row| row.rhs != 0);
            let act = touched.iter().filter(|&&t| t).count();
            if has_rhs && act * 10 >= num_active * 9 && kept.len() >= act + lps.len() + 8 {
                let maybe_s = if matches!(method, PureIcMethod::R4L4MarkowitzDelayedBw(_)) {
                    solve_markowitz_sge_delayed_bw(
                        &relations,
                        fb.len(),
                        &known_zero,
                        d_cap,
                        r,
                        &mut rng,
                        &mut phase_ops.linalg,
                    )
                    .map(|(s, _)| s)
                } else if matches!(method, PureIcMethod::R3L4BlockWiedemannB4(_)) {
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
        d2,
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

    // Step 0: Zero-walk `0LP` anchor rows via degree-8 algebraic pencil on `D_1` and `D_1 +- P_i`!
    harvest_zero_walk_d1_anchors(
        curve,
        fb,
        tables,
        d1,
        r,
        6,
        &mut relations,
        &mut seen,
        &mut rel_0lp,
        &mut rel_1lp,
        &mut candidates,
        &mut phase_ops.relation,
    );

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
            // For R4-L3 2D Bi-Gray: alternate between `0 fmul` sign-cube flips on `ys` (preserving `u_fam`!)
            // and orthogonal rank-1 shift swaps on `xs`!
            if matches!(method, PureIcMethod::R4L3BiGraySplitEvenSieve) && (fam_idx & 1) == 1 {
                let flip_slot =
                    1 + (((fam_idx >> 1) ^ (fam_idx >> 2)).trailing_zeros() as usize % (GENUS - 1));
                ys[flip_slot] = p - ys[flip_slot];
                fam_pts[flip_slot].1 = -fam_pts[flip_slot].1;
                gray_swaps += 1;
                let (_, v_new_poly) =
                    interpolate_points(&xs, &ys, p, &mut inv_buf, &mut phase_ops.relation);
                v_fam = v_new_poly;
                u_vals.copy_from_slice(&gray_u_evals);
            } else {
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
                        gray_u_evals[m] =
                            fp_mul(p, gray_u_evals[m], ratio, &mut phase_ops.relation);
                    }
                }
                // Update `u_fam` and `v_fam` cleanly (`u_new = (u_old / (x - x_old)) * (x - x_new)`).
                let (u_tmp, _) = u_fam.div_linear(x_old, p, &mut phase_ops.relation);
                u_fam = u_tmp.mul_linear(x_new, p, &mut phase_ops.relation);
                let (_, v_new_poly) =
                    interpolate_points(&xs, &ys, p, &mut inv_buf, &mut phase_ops.relation);
                v_fam = v_new_poly;
                u_vals.copy_from_slice(&gray_u_evals);
            }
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
            let has_rhs = kept.iter().any(|row| row.rhs != 0);
            let act = touched.iter().filter(|&&t| t).count();
            if has_rhs && act == num_active && kept.len() >= act + lps.len() + 6 {
                let maybe_s = if matches!(method, PureIcMethod::R4L3BiGraySplitEvenSieve) {
                    solve_markowitz_sge_delayed_bw(
                        &relations,
                        fb.len(),
                        &known_zero,
                        4,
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
                        3,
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
        d2,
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

fn eval_known_rel_log(rel: &LpRelation, sol: &LinAlgSolution, r: u128) -> Option<u128> {
    let mut sum_log = 0u128;
    for &(idx, c) in &rel.fb_terms {
        let lv = sol.fb_logs[idx]?;
        sum_log = add_mod_u128(sum_log, mul_mod_u128(c, lv, r), r);
    }
    for &(k, w) in &rel.lp_terms {
        let &lv = sol.lp_logs.get(&k)?;
        sum_log = add_mod_u128(sum_log, mul_mod_u128(w, lv, r), r);
    }
    Some(sum_log)
}

fn eval_known_dec_log(
    dec: &crate::splitting::SplitDecomposition,
    sol: &LinAlgSolution,
    r: u128,
) -> Option<u128> {
    let mut sum_log = 0u128;
    for &(idx, sgn) in &dec.linear_hits {
        if sgn == 0 {
            continue;
        }
        let lv = sol.fb_logs[idx]?;
        sum_log = if sgn > 0 {
            add_mod_u128(sum_log, lv, r)
        } else {
            sub_mod_u128(sum_log, lv, r)
        };
    }
    for qh in &dec.quad_hits {
        if qh.sign == 0 {
            continue;
        }
        let &lv = sol.lp_logs.get(&qh.q2_key)?;
        sum_log = if qh.sign > 0 {
            add_mod_u128(sum_log, lv, r)
        } else {
            sub_mod_u128(sum_log, lv, r)
        };
    }
    Some(sum_log)
}

/// R4-L4: Zero-Walk Algebraic Pencil + Deterministic 2-Level FB-Tree Target Descent (ZERO group walks!).
#[allow(clippy::too_many_arguments)]
fn algebraic_target_descent(
    curve: &Curve7,
    fb: &FactorBase7,
    tables: &FieldTables,
    d2: &Divisor7,
    sol: &LinAlgSolution,
    r: u128,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<u128> {
    let p = curve.p;
    let mut u_vals = vec![0u64; fb.len()];
    let mut v_vals = vec![0u64; fb.len()];
    let mut inv_buf = Vec::with_capacity(fb.len());
    let mut b_head = vec![u32::MAX; p as usize];
    let mut b_cnt = vec![0u16; p as usize];
    let mut touched_t = Vec::with_capacity(p as usize);
    let mut node_fb = Vec::with_capacity(fb.len() * 2);

    // Level 0: Direct split or algebraic pencil on `D_2` (0 group ops!)
    if let Some(dec) = try_split_divisor(d2, SplitMode::Quad2Lp, fb, tables, rng, ops) {
        if let Some(s) = eval_known_dec_log(&dec, sol, r) {
            return Some(s);
        }
    }
    if d2.u.deg() == GENUS as isize {
        let emitted = sieve_pencil_from_evals(
            curve,
            fb,
            tables,
            &d2.u,
            &d2.v,
            &[],
            0,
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
            ops,
        );
        for (rel, _) in emitted {
            if let Some(s) = eval_known_rel_log(&rel, sol, r) {
                return Some(neg_mod_u128(s, r));
            }
        }
    }

    // Level 1: Deterministic algebraic FB-point shifts `D_2 +- P_i`
    let mut known_fb: Vec<(Divisor7, u128)> = Vec::new();
    for (idx, &(x, y)) in fb.points.iter().enumerate() {
        if y != 0 {
            if let Some(lv) = sol.fb_logs[idx] {
                known_fb.push((Divisor7::from_affine_point(x, y, p, ops), lv));
                known_fb.push((
                    Divisor7::from_affine_point(x, p - y, p, ops),
                    neg_mod_u128(lv, r),
                ));
            }
        }
    }
    for (pi_div, pi_log) in &known_fb {
        let cur = d2.add(pi_div, curve, ops);
        if let Some(dec) = try_split_divisor(&cur, SplitMode::Quad2Lp, fb, tables, rng, ops) {
            if let Some(s) = eval_known_dec_log(&dec, sol, r) {
                return Some(sub_mod_u128(s, *pi_log, r));
            }
        }
        if cur.u.deg() == GENUS as isize {
            let emitted = sieve_pencil_from_evals(
                curve,
                fb,
                tables,
                &cur.u,
                &cur.v,
                &[],
                0,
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
                ops,
            );
            for (rel, _) in emitted {
                if let Some(s) = eval_known_rel_log(&rel, sol, r) {
                    return Some(sub_mod_u128(neg_mod_u128(s, r), *pi_log, r));
                }
            }
        }
    }

    // Level 2: Deterministic 2-point FB-tree shifts `D_2 +- P_i +- P_j` (ZERO group walks!)
    for (i_pos, (pi_div, pi_log)) in known_fb.iter().enumerate() {
        let d2_i = d2.add(pi_div, curve, ops);
        for (pj_div, pj_log) in known_fb.iter().skip(i_pos) {
            let cur2 = d2_i.add(pj_div, curve, ops);
            let log_shift = add_mod_u128(*pi_log, *pj_log, r);
            if let Some(dec) = try_split_divisor(&cur2, SplitMode::Quad2Lp, fb, tables, rng, ops) {
                if let Some(s) = eval_known_dec_log(&dec, sol, r) {
                    return Some(sub_mod_u128(s, log_shift, r));
                }
            }
            if cur2.u.deg() == GENUS as isize {
                let emitted = sieve_pencil_from_evals(
                    curve,
                    fb,
                    tables,
                    &cur2.u,
                    &cur2.v,
                    &[],
                    0,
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
                    ops,
                );
                for (rel, _) in emitted {
                    if let Some(s) = eval_known_rel_log(&rel, sol, r) {
                        return Some(sub_mod_u128(neg_mod_u128(s, r), log_shift, r));
                    }
                }
            }
        }
    }
    // Level 3: Independent interpolated 7-point FB-tree shifts `D_2 + F_7` (ZERO group walk!)
    let known_orig: Vec<(usize, u128)> = (0..fb.len())
        .filter_map(|idx| {
            if fb.points[idx].1 != 0 {
                sol.fb_logs[idx].map(|lv| (idx, lv))
            } else {
                None
            }
        })
        .collect();
    if known_orig.len() >= GENUS {
        let mut picked = vec![false; fb.len()];
        let mut xs7 = [0u64; GENUS];
        let mut ys7 = [0u64; GENUS];
        for _ in 0..20_000 {
            let mut cnt = 0usize;
            let mut shift_log = 0u128;
            let mut chosen_idx = [0usize; GENUS];
            while cnt < GENUS {
                let (idx, lv) = known_orig[rng.gen_range_usize(known_orig.len())];
                if !picked[idx] {
                    picked[idx] = true;
                    chosen_idx[cnt] = idx;
                    let (x, y) = fb.points[idx];
                    xs7[cnt] = x;
                    if (rng.next_u64() & 1) == 0 {
                        ys7[cnt] = y;
                        shift_log = add_mod_u128(shift_log, lv, r);
                    } else {
                        ys7[cnt] = p - y;
                        shift_log = sub_mod_u128(shift_log, lv, r);
                    }
                    cnt += 1;
                }
            }
            for &idx in &chosen_idx {
                picked[idx] = false;
            }
            let (u7, v7) = interpolate_points(&xs7, &ys7, p, &mut inv_buf, ops);
            let f7 = Divisor7 { u: u7, v: v7 };
            let cur3 = d2.add(&f7, curve, ops);
            if let Some(dec) = try_split_divisor(&cur3, SplitMode::Quad2Lp, fb, tables, rng, ops) {
                if let Some(s) = eval_known_dec_log(&dec, sol, r) {
                    return Some(sub_mod_u128(s, shift_log, r));
                }
            }
            if cur3.u.deg() == GENUS as isize {
                let emitted = sieve_pencil_from_evals(
                    curve,
                    fb,
                    tables,
                    &cur3.u,
                    &cur3.v,
                    &[],
                    0,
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
                    ops,
                );
                for (rel, _) in emitted {
                    if let Some(s) = eval_known_rel_log(&rel, sol, r) {
                        return Some(sub_mod_u128(neg_mod_u128(s, r), shift_log, r));
                    }
                }
            }
        }
    }
    None
}

// ── R2-L4 / R4-L4: Zero-Walk Order-Free (`r = None`) CRT Helpers & Solvers ──

/// Raw integer `Quad-2LP` relation `(fb_terms, q2_terms, alpha, beta)` over `Z`.
type RawQuadIntRel = (Vec<(usize, i64)>, Vec<(u64, i64)>, i128, i128);
type RawQuadDedupKey = (Vec<(usize, i64)>, Vec<(u64, i64)>);

/// Fast zero-walk homogeneous (`alpha = 0, beta = 0`) `Quad-2LP` integer relation harvester via
/// `algebraic_reduce_8tuple_fb` (`0` `Divisor7::add` calls!), followed by exact integer 2-core pruning!
#[allow(clippy::too_many_arguments)]
fn harvest_zero_walk_quad2lp_2core_int(
    curve: &Curve7,
    fb: &FactorBase7,
    tables: &FieldTables,
    col_map: &[usize],
    ncols_fb: usize,
    target_raw: usize,
    salt: u64,
    cands_tested: &mut u64,
    ops: &mut OpCounter,
) -> (Vec<IntRelationRow>, BTreeMap<u64, usize>, usize) {
    let active_indices: Vec<usize> = (0..fb.len()).filter(|&i| fb.points[i].1 != 0).collect();
    if active_indices.len() < 8 {
        return (Vec::new(), BTreeMap::new(), ncols_fb);
    }
    let mut rng = Rng64::new(0x8800_7777 ^ salt ^ curve.p);
    let mut inv_buf = Vec::with_capacity(16);
    let mut picked = vec![false; fb.len()];
    let mut raw: Vec<RawQuadIntRel> = Vec::with_capacity(target_raw);
    let mut seen: HashSet<RawQuadDedupKey> = HashSet::new();

    for _ in 0..200_000 {
        *cands_tested += 1;
        let mut pts8 = [(0usize, 1i8); 8];
        let mut cnt = 0usize;
        while cnt < 8 {
            let idx = active_indices[rng.gen_range_usize(active_indices.len())];
            if !picked[idx] {
                picked[idx] = true;
                let sgn = if cnt == 0 || (rng.next_u64() & 1) == 0 {
                    1i8
                } else {
                    -1i8
                };
                pts8[cnt] = (idx, sgn);
                cnt += 1;
            }
        }
        for &(idx, _) in &pts8 {
            picked[idx] = false;
        }
        let w = algebraic_reduce_8tuple_fb(curve, fb, &pts8, &mut inv_buf, ops);
        if let Some(dec) = try_split_divisor(&w, SplitMode::Quad2Lp, fb, tables, &mut rng, ops) {
            let mut fb_m: BTreeMap<usize, i64> = BTreeMap::new();
            for &(idx, sgn) in &pts8 {
                if sgn != 0 && col_map[idx] != usize::MAX {
                    *fb_m.entry(col_map[idx]).or_insert(0) += sgn as i64;
                }
            }
            for &(idx, sgn) in &dec.linear_hits {
                if sgn != 0 && col_map[idx] != usize::MAX {
                    *fb_m.entry(col_map[idx]).or_insert(0) += sgn as i64;
                }
            }
            let mut lp_m: BTreeMap<u64, i64> = BTreeMap::new();
            for qh in &dec.quad_hits {
                if qh.sign != 0 {
                    *lp_m.entry(qh.q2_key).or_insert(0) += qh.sign as i64;
                }
            }
            let fb_e: Vec<(usize, i64)> = fb_m.into_iter().filter(|&(_, v)| v != 0).collect();
            let lp_e: Vec<(u64, i64)> = lp_m.into_iter().filter(|&(_, v)| v != 0).collect();
            if (!fb_e.is_empty() || !lp_e.is_empty()) && seen.insert((fb_e.clone(), lp_e.clone())) {
                raw.push((fb_e, lp_e, 0, 0));
                if raw.len() >= target_raw {
                    break;
                }
            }
        }
    }

    // Iterative 2-core pruning on `Q_2` large-prime keys (`deg >= 2`).
    let mut alive = vec![true; raw.len()];
    loop {
        let mut deg: BTreeMap<u64, usize> = BTreeMap::new();
        for (ri, r_row) in raw.iter().enumerate() {
            if alive[ri] {
                for &(k, _) in &r_row.1 {
                    *deg.entry(k).or_insert(0) += 1;
                }
            }
        }
        let mut changed = false;
        for (ri, r_row) in raw.iter().enumerate() {
            if alive[ri]
                && r_row
                    .1
                    .iter()
                    .any(|&(k, _)| deg.get(&k).copied().unwrap_or(0) < 2)
            {
                alive[ri] = false;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }

    let mut q2_to_col: BTreeMap<u64, usize> = BTreeMap::new();
    let mut total_cols = ncols_fb;
    let mut rows_out: Vec<IntRelationRow> = Vec::new();
    for (ri, (fb_e, lp_e, a, b)) in raw.into_iter().enumerate() {
        if !alive[ri] {
            continue;
        }
        let mut entries = fb_e;
        for (k, v) in lp_e {
            let col = *q2_to_col.entry(k).or_insert_with(|| {
                let c = total_cols;
                total_cols += 1;
                c
            });
            entries.push((col, v));
        }
        entries.sort_unstable_by_key(|&(c, _)| c);
        if !entries.is_empty() {
            rows_out.push((entries, a, b));
        }
    }
    (rows_out, q2_to_col, total_cols)
}

/// Recursive DFS over the deterministic Algebraic Factor-Base Tree (`anchor_div + sum c_j P_j`,
/// `0` group walks!) testing `SplitMode::Quad2Lp` against known 2-core `q2_to_col`!
#[allow(clippy::too_many_arguments)]
fn dfs_fb_tree_quad2lp_known(
    curve: &Curve7,
    fb: &FactorBase7,
    tables: &FieldTables,
    col_map: &[usize],
    q2_to_col: &BTreeMap<u64, usize>,
    order: &[usize],
    pos_divs: &[Option<Divisor7>],
    neg_divs: &[Option<Divisor7>],
    cur_div: &Divisor7,
    shift_stack: &mut Vec<(usize, i8)>,
    start_pos: usize,
    last_fb: Option<(usize, i8)>,
    rem_depth: usize,
    alpha: i128,
    beta: i128,
    want: usize,
    rows: &mut Vec<IntRelationRow>,
    seen: &mut HashSet<Vec<(usize, i64)>>,
    rng_sp: &mut Rng64,
    cands_tested: &mut u64,
    ops: &mut OpCounter,
) {
    if rows.len() >= want {
        return;
    }
    if rem_depth == 0 {
        *cands_tested += 1;
        if let Some(dec) = try_split_divisor(cur_div, SplitMode::Quad2Lp, fb, tables, rng_sp, ops) {
            if dec
                .quad_hits
                .iter()
                .all(|qh| qh.sign == 0 || q2_to_col.contains_key(&qh.q2_key))
            {
                let mut map: BTreeMap<usize, i64> = BTreeMap::new();
                for &(j, s) in &dec.linear_hits {
                    if s != 0 && col_map[j] != usize::MAX {
                        *map.entry(col_map[j]).or_insert(0) += s as i64;
                    }
                }
                for &(idx, sgn) in shift_stack.iter() {
                    if sgn != 0 && col_map[idx] != usize::MAX {
                        *map.entry(col_map[idx]).or_insert(0) -= sgn as i64;
                    }
                }
                for qh in &dec.quad_hits {
                    if qh.sign != 0 {
                        let q_col = q2_to_col[&qh.q2_key];
                        *map.entry(q_col).or_insert(0) += qh.sign as i64;
                    }
                }
                let entries: Vec<(usize, i64)> = map.into_iter().filter(|&(_, v)| v != 0).collect();
                if !entries.is_empty() && seen.insert(entries.clone()) {
                    rows.push((entries, alpha, beta));
                }
            }
        }
        return;
    }

    for pos in start_pos..order.len() {
        let idx = order[pos];
        let Some(ref p_pos) = pos_divs[idx] else {
            continue;
        };
        let p_neg = neg_divs[idx].as_ref().unwrap();
        for &(sgn, pt_div) in &[(1i8, p_pos), (-1i8, p_neg)] {
            if let Some((prev_idx, prev_sgn)) = last_fb {
                if prev_idx == idx && prev_sgn != sgn {
                    continue;
                }
            }
            let next_div = cur_div.add(pt_div, curve, ops);
            shift_stack.push((idx, sgn));
            dfs_fb_tree_quad2lp_known(
                curve,
                fb,
                tables,
                col_map,
                q2_to_col,
                order,
                pos_divs,
                neg_divs,
                &next_div,
                shift_stack,
                pos,
                Some((idx, sgn)),
                rem_depth - 1,
                alpha,
                beta,
                want,
                rows,
                seen,
                rng_sp,
                cands_tested,
                ops,
            );
            shift_stack.pop();
            if rows.len() >= want {
                return;
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn harvest_zero_walk_quad2lp_target_rows(
    curve: &Curve7,
    fb: &FactorBase7,
    tables: &FieldTables,
    col_map: &[usize],
    q2_to_col: &BTreeMap<u64, usize>,
    anchor_div: &Divisor7,
    alpha: i128,
    beta: i128,
    want: usize,
    salt: u64,
    cands_tested: &mut u64,
    ops: &mut OpCounter,
) -> Vec<IntRelationRow> {
    let p = curve.p;
    let mut pos_divs: Vec<Option<Divisor7>> = vec![None; fb.len()];
    let mut neg_divs: Vec<Option<Divisor7>> = vec![None; fb.len()];
    let mut order: Vec<usize> = (0..fb.len()).filter(|&i| fb.points[i].1 != 0).collect();
    let mut rng_ord = Rng64::new(0xFB72_EE07 ^ salt ^ p);
    for i in (1..order.len()).rev() {
        let j = rng_ord.gen_range_usize(i + 1);
        order.swap(i, j);
    }
    for &idx in &order {
        let (x, y) = fb.points[idx];
        pos_divs[idx] = Some(Divisor7::from_affine_point(x, y, p, ops));
        neg_divs[idx] = Some(Divisor7::from_affine_point(x, p - y, p, ops));
    }
    let mut rng_sp = Rng64::new(0x5A17_0007 ^ salt ^ p);
    let mut rows = Vec::with_capacity(want);
    let mut seen: HashSet<Vec<(usize, i64)>> = HashSet::new();
    let mut shift_stack = Vec::with_capacity(8);

    for depth in 0..=5 {
        dfs_fb_tree_quad2lp_known(
            curve,
            fb,
            tables,
            col_map,
            q2_to_col,
            &order,
            &pos_divs,
            &neg_divs,
            anchor_div,
            &mut shift_stack,
            0,
            None,
            depth,
            alpha,
            beta,
            want,
            &mut rows,
            &mut seen,
            &mut rng_sp,
            cands_tested,
            ops,
        );
        if rows.len() >= want {
            break;
        }
    }
    rows
}

/// Recovers `cand` satisfying `[cand] D_1 == Q_k` from `(uk, vk)` (`uk * D_1 + vk * Q_k == 0`)
/// and certified `ord_mult` (`[ord_mult] D_1 == 0`) by stripping primes of `|vk|` from `ord_mult`
/// and lifting across any small shared cofactor `<= 64`.
fn recover_witness_from_crt_relation(
    curve: &Curve7,
    d1: &Divisor7,
    qk: &Divisor7,
    uk: i128,
    vk: i128,
    ord_mult: u128,
    ops: &mut OpCounter,
) -> Option<u128> {
    if vk == 0 || ord_mult <= 1 {
        return None;
    }
    let v_abs = vk.unsigned_abs();
    let u_abs = uk.unsigned_abs();
    let mut m_clean = ord_mult;
    loop {
        let g = gcd_u128(v_abs % m_clean, m_clean);
        if g <= 1 {
            break;
        }
        m_clean /= g;
    }
    if m_clean <= 1 {
        return None;
    }
    let inv_v = inv_mod_u128(v_abs % m_clean, m_clean)?;
    let num_mod = if (uk > 0) == (vk > 0) {
        neg_mod_u128(u_abs % m_clean, m_clean)
    } else {
        u_abs % m_clean
    };
    let d0 = mul_mod_u128(num_mod, inv_v, m_clean);
    let lost_cof = (ord_mult / m_clean).min(64);
    for j in 0..=lost_cof {
        let cand = (d0 + j * m_clean) % ord_mult;
        if d1.scalar_mul_u128(cand, curve, ops) == *qk {
            return Some(cand);
        }
    }
    None
}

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
    let mut ncols_fb = 0usize;
    for (j, &(_, y)) in fb.points.iter().enumerate() {
        if y != 0 {
            col_map[j] = ncols_fb;
            ncols_fb += 1;
        }
    }
    let mut candidates = 0u64;
    let (hom_2core, q2_to_col, total_cols) = harvest_zero_walk_quad2lp_2core_int(
        curve,
        fb,
        tables,
        &col_map,
        ncols_fb,
        (p as usize * 16).max(240),
        seed ^ 0xB002,
        &mut candidates,
        &mut phase_ops.relation,
    );
    let mut base_rows = harvest_zero_walk_quad2lp_target_rows(
        curve,
        fb,
        tables,
        &col_map,
        &q2_to_col,
        d1,
        1,
        0,
        2,
        seed ^ 0xB001,
        &mut candidates,
        &mut phase_ops.relation,
    );
    base_rows.extend(hom_2core);
    let target_rows = harvest_zero_walk_quad2lp_target_rows(
        curve,
        fb,
        tables,
        &col_map,
        &q2_to_col,
        d2,
        0,
        1,
        2,
        seed ^ 0xD002,
        &mut candidates,
        &mut phase_ops.relation,
    );

    let mut witness = None;
    let total_rels = base_rows.len() + target_rows.len();
    let (eff_rows, sge_pivots, sge_remap, eff_ncols) =
        unimodular_sge_int_with_pivots(&base_rows, total_cols, 12);
    if let Some((basis, extras)) = select_independent_int_basis(&eff_rows, eff_ncols) {
        let mut ord_mult = 0u128;
        for ex in extras.iter().take(8) {
            let mut probe = basis.clone();
            probe.push(ex.clone());
            if let Some((u0, _)) =
                order_free_crt_left_kernel(&probe, eff_ncols, &mut rng, &mut phase_ops.linalg)
            {
                let om = u0.unsigned_abs();
                if om > 0 {
                    ord_mult = if ord_mult == 0 {
                        om
                    } else {
                        gcd_u128(ord_mult, om)
                    };
                }
            }
        }
        if ord_mult > 1
            && d1
                .scalar_mul_u128(ord_mult, curve, &mut phase_ops.linalg)
                .is_identity()
        {
            for tr in &target_rows {
                let Some(proj_tr) = project_row_unimodular_sge(tr, &sge_pivots, &sge_remap) else {
                    continue;
                };
                let mut rows_k = basis.clone();
                rows_k.push(proj_tr);
                if let Some((uk, vk)) =
                    order_free_crt_left_kernel(&rows_k, eff_ncols, &mut rng, &mut phase_ops.linalg)
                {
                    if let Some(cand) = recover_witness_from_crt_relation(
                        curve,
                        d1,
                        d2,
                        uk,
                        vk,
                        ord_mult,
                        &mut phase_ops.descent,
                    ) {
                        witness = Some(cand);
                        break;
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
    out.fb_cols = eff_ncols;
    out
}

/// R3-L4 / R4-L4: Order-Free (`r = None`) Multi-Target (`K in {1, 4, 16, 32}`) HECDLP outcome.
#[derive(Clone, Debug)]
pub struct MultiTargetCrtOutcome {
    pub k_targets: usize,
    pub solved_count: usize,
    pub witnesses: Vec<Option<u128>>,
    pub cold_basis_fpm: u64,
    pub total_fpm: u64,
    pub fpm_per_target: f64,
}

/// R4-L4: Zero-Walk Order-Free (`r = None`) Multi-Target Algebraic Descent on `Jac(C_7)`.
///
/// Builds ONE cold `Quad-2LP` integer 2-core relation basis via zero-walk 8-tuple polynomial reduction
/// and deterministic FB-tree `D_1` anchors (zero group walks!), contracts `+-1` columns over `Z` via
/// exact Unimodular Markowitz SGE (`unimodular_sge_int_with_pivots`), certifies `ord_mult` without `#J`,
/// and recovers `K` coordinate-only targets `[d_k] D_1 == Q_k` directly on the SGE-compressed integer basis!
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
    let mut ncols_fb = 0usize;
    for (j, &(_, y)) in fb.points.iter().enumerate() {
        if y != 0 {
            col_map[j] = ncols_fb;
            ncols_fb += 1;
        }
    }

    // Phase 1: Zero-walk 8-tuple `Quad-2LP` integer 2-core + `D_1` FB-tree anchors!
    let mut cands = 0u64;
    let (hom_2core, q2_to_col, total_cols) = harvest_zero_walk_quad2lp_2core_int(
        curve,
        &fb,
        &tables,
        &col_map,
        ncols_fb,
        (p as usize * 16).max(240),
        seed ^ 0xC02E,
        &mut cands,
        &mut ops_setup,
    );
    let mut base_rows = harvest_zero_walk_quad2lp_target_rows(
        curve,
        &fb,
        &tables,
        &col_map,
        &q2_to_col,
        d1,
        1,
        0,
        2,
        seed ^ 0xC01D,
        &mut cands,
        &mut ops_setup,
    );
    base_rows.extend(hom_2core);

    // Exact Unimodular (`pivot in {+-1}`) Markowitz SGE over `Z`: compress `total_cols -> eff_ncols`
    // and retain pivot stack so Phase-2 target rows project directly onto `0..eff_ncols`!
    let (eff_rows, sge_pivots, sge_remap, eff_ncols) =
        unimodular_sge_int_with_pivots(&base_rows, total_cols, 12);

    let mut chosen_basis: Option<Vec<IntRelationRow>> = None;
    let mut ord_mult: u128 = 0;
    if let Some((basis, extras)) = select_independent_int_basis(&eff_rows, eff_ncols) {
        let mut om_acc = 0u128;
        for ex in extras.iter().take(8) {
            let mut probe = basis.clone();
            probe.push(ex.clone());
            if let Some((u0, _)) =
                order_free_crt_left_kernel(&probe, eff_ncols, &mut rng, &mut ops_setup)
            {
                let om = u0.unsigned_abs();
                if om > 0 {
                    om_acc = if om_acc == 0 {
                        om
                    } else {
                        gcd_u128(om_acc, om)
                    };
                }
            }
        }
        if om_acc > 1
            && d1
                .scalar_mul_u128(om_acc, curve, &mut ops_setup)
                .is_identity()
        {
            chosen_basis = Some(basis);
            ord_mult = om_acc;
        }
    }
    let cold_basis_fpm = ops_setup.fpm();

    // Phase 2: Zero-walk amortized per-target algebraic FB-tree descent on SGE basis!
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
            let mut t_cands = 0u64;
            let t_rows = harvest_zero_walk_quad2lp_target_rows(
                curve,
                &fb,
                &tables,
                &col_map,
                &q2_to_col,
                qk,
                0,
                1,
                2,
                seed ^ (0x7A26 + (ti as u64) * 131),
                &mut t_cands,
                &mut ops_targets,
            );
            let mut found = None;
            for tr in &t_rows {
                let Some(proj_tr) = project_row_unimodular_sge(tr, &sge_pivots, &sge_remap) else {
                    continue;
                };
                let mut rows_k = basis.clone();
                rows_k.push(proj_tr);
                if let Some((uk, vk)) =
                    order_free_crt_left_kernel(&rows_k, eff_ncols, &mut rng, &mut ops_targets)
                {
                    if let Some(cand) = recover_witness_from_crt_relation(
                        curve,
                        d1,
                        qk,
                        uk,
                        vk,
                        ord_mult,
                        &mut ops_targets,
                    ) {
                        found = Some(cand);
                        break;
                    }
                }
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

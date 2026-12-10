//! Round-3 Pure Index Calculus HECDLP solver suite on general ordinary non-special
//! genus-2 Jacobians `Jac(C_2)(F_p)` (`|B| < 0.5 * sqrt(r)` enforced, zero non-IC methods):
//! - Frozen Round-2 Pure-IC Champions:
//!   1. `Frozen-R2-OddGrayCodeSieve-IC`
//!   2. `Frozen-R2-SplitEvenPade-IC`
//!   3. `Frozen-R2-ScalarWiedemann-Dcap-IC`
//! - Round-3 Pure-IC Candidate Leads:
//!   4. `Lead-R3-L1-NttRemTree-IC`
//!   5. `Lead-R3-L2-FusedSplitEvenGrayPade-IC`
//!   6. `Lead-R3-L3-RiemannRochL3Dinf-QuadSieve-IC`
//!   7. `Lead-R3-L4-BlockWiedemann4-Dcap-IC`
//!   8. `Lead-R3-L4-OrderFree-CRT-Block4-IC`
//! - Plus `solve_multi_target_pure_ic` for `K in {1, 4, 16}` Known-Order and Order-Free (`r = None`)
//!   full-kernel multi-target algebraic descent.

use std::collections::BTreeSet;

use crate::curve::{CurveG2, DivisorG2};
use crate::even_gray_sieve::SplitEvenModelG2;
use crate::field::{mix64, FieldTables, OpCount, Rng64};
use crate::invariants::validate_subgroup_security_invariants;
use crate::l3dinf_sieve::{
    collect_gray_or_projective_quad_sieve_relations, decompose_frozen_r2_exterior_vieta,
    decompose_target_riemann_roch_l3dinf_zero_walk, PairwiseInvTable,
};
use crate::linalg::{
    build_full_fb_kernel_mod_r, certify_order_free_z_lattice_crt, reduce_and_solve_mod_r,
    FactorBase, LinalgTelemetry, LpReduceMode, WiedemannMode, ZRelation,
};
use crate::ntt_rem_tree::{BatchRemainderTreeOracle, RemTreeBackend, RemainderClassG2};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PureIcArmR3 {
    FrozenR2OddGrayCodeSieveIc,
    FrozenR2SplitEvenPadeIc,
    FrozenR2ScalarWiedemannDcapIc,
    LeadR3L1NttRemTreeIc,
    LeadR3L2FusedSplitEvenGrayPadeIc,
    LeadR3L3RiemannRochL3DinfQuadSieveIc,
    LeadR3L4BlockWiedemann4DcapIc,
    LeadR3L4OrderFreeCrtBlock4Ic,
}

impl PureIcArmR3 {
    pub const fn name(self) -> &'static str {
        match self {
            Self::FrozenR2OddGrayCodeSieveIc => "Frozen-R2-OddGrayCodeSieve-IC",
            Self::FrozenR2SplitEvenPadeIc => "Frozen-R2-SplitEvenPade-IC",
            Self::FrozenR2ScalarWiedemannDcapIc => "Frozen-R2-ScalarWiedemann-Dcap-IC",
            Self::LeadR3L1NttRemTreeIc => "Lead-R3-L1-NttRemTree-IC",
            Self::LeadR3L2FusedSplitEvenGrayPadeIc => "Lead-R3-L2-FusedSplitEvenGrayPade-IC",
            Self::LeadR3L3RiemannRochL3DinfQuadSieveIc => {
                "Lead-R3-L3-RiemannRochL3Dinf-QuadSieve-IC"
            }
            Self::LeadR3L4BlockWiedemann4DcapIc => "Lead-R3-L4-BlockWiedemann4-Dcap-IC",
            Self::LeadR3L4OrderFreeCrtBlock4Ic => "Lead-R3-L4-OrderFree-CRT-Block4-IC",
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct PureIcOutcomeR3 {
    pub arm: &'static str,
    pub p: u64,
    pub supplied_r: Option<u64>,
    pub certified_r: Option<u64>,
    pub recovered_d: Option<u64>,
    pub verified: bool,
    pub fb_cols: usize,
    pub fb_over_sqrt_r_x1000: u64,
    pub lp_vertices: usize,
    pub quad_1lp_collisions: usize,
    pub group_steps: u64,
    pub relations: usize,
    pub reduced_rows: usize,
    pub reduced_cols: usize,
    pub matrix_nnz: usize,
    pub max_row_weight: usize,
    pub avg_row_weight_x100: u64,
    pub seq_spmv_passes: u64,
    pub setup_ops: OpCount,
    pub rel_ops: OpCount,
    pub la_ops: OpCount,
    pub verify_ops: OpCount,
    pub total_ops: OpCount,
}

#[derive(Clone, Debug, Default)]
pub struct MultiTargetOutcomeR3 {
    pub mode_label: &'static str,
    pub p: u64,
    pub num_targets: usize,
    pub order_free: bool,
    pub certified_r: Option<u64>,
    pub recovered_ds: Vec<Option<u64>>,
    pub all_verified: bool,
    pub fb_cols: usize,
    pub fb_over_sqrt_r_x1000: u64,
    pub group_steps: u64,
    pub reduced_cols: usize,
    pub seq_spmv_passes: u64,
    pub setup_ops: OpCount,
    pub rel_ops: OpCount,
    pub la_ops: OpCount,
    pub descent_ops: OpCount,
    pub verify_ops: OpCount,
    pub total_ops: OpCount,
}

#[inline]
fn sub_sqrt_fb_budget(p: u64, r_opt: Option<u64>, c_scale: f64, has_reg: bool) -> usize {
    let base = ((p as f64).sqrt() * c_scale).ceil() as usize;
    if let Some(r) = r_opt {
        let cap =
            (((r as f64).sqrt() * 0.45).floor() as usize).saturating_sub(usize::from(has_reg));
        base.min(cap).max(8)
    } else {
        base.max(10)
    }
}

fn record_tel(out: &mut PureIcOutcomeR3, fb: &FactorBase, rels_len: usize, tel: &LinalgTelemetry) {
    out.lp_vertices = fb.total_lp_vertices();
    out.relations = rels_len;
    out.reduced_rows = tel.reduced_rows;
    out.reduced_cols = tel.reduced_cols;
    out.matrix_nnz = tel.nnz;
    out.max_row_weight = tel.max_row_weight;
    out.avg_row_weight_x100 = tel.avg_row_weight_x100;
    out.seq_spmv_passes = tel.seq_spmv_passes;
}

/// Cascading 2-core active masks `(fb_mask, lp_mask)` by iteratively peeling weight-1 vertices.
pub fn cascading_2core_masks(
    rels: &[ZRelation],
    num_fb: usize,
    num_lp: usize,
) -> (Vec<bool>, Vec<bool>) {
    let base_cap = num_fb + 1;
    let total_v = base_cap + num_lp + 1;
    let mut col_rows: Vec<Vec<u32>> = vec![Vec::new(); total_v];
    let mut wt = vec![0u32; total_v];
    for (ri, rel) in rels.iter().enumerate() {
        for &(c, m) in &rel.base_terms {
            if m != 0 && (c as usize) < base_cap {
                col_rows[c as usize].push(ri as u32);
                wt[c as usize] += 1;
            }
        }
        for &(id, m) in &rel.lp_terms {
            if m != 0 && (id as usize) <= num_lp {
                let idx = base_cap + (id as usize);
                col_rows[idx].push(ri as u32);
                wt[idx] += 1;
            }
        }
    }

    let mut alive = vec![true; rels.len()];
    let mut stack: Vec<usize> = (0..total_v).filter(|&v| wt[v] == 1).collect();
    while let Some(v) = stack.pop() {
        if wt[v] != 1 {
            continue;
        }
        let Some(&ri) = col_rows[v].iter().find(|&&r| alive[r as usize]) else {
            continue;
        };
        alive[ri as usize] = false;
        let rel = &rels[ri as usize];
        for &(c, m) in &rel.base_terms {
            if m != 0 && (c as usize) < base_cap {
                let u = c as usize;
                wt[u] = wt[u].saturating_sub(1);
                if wt[u] == 1 {
                    stack.push(u);
                }
            }
        }
        for &(id, m) in &rel.lp_terms {
            if m != 0 && (id as usize) <= num_lp {
                let u = base_cap + (id as usize);
                wt[u] = wt[u].saturating_sub(1);
                if wt[u] == 1 {
                    stack.push(u);
                }
            }
        }
    }

    let fb_mask: Vec<bool> = (0..num_fb).map(|c| wt[c] >= 2).collect();
    let lp_mask: Vec<bool> = (0..=num_lp).map(|id| wt[base_cap + id] >= 2).collect();
    (fb_mask, lp_mask)
}

/// Coordinate-only single-target Pure-IC HECDLP entrypoint.
pub fn solve_pure_ic_r3(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r_or_none: Option<u64>,
    seed: u64,
    arm: PureIcArmR3,
) -> PureIcOutcomeR3 {
    if arm == PureIcArmR3::LeadR3L4OrderFreeCrtBlock4Ic || r_or_none.is_none() {
        return run_order_free_single_target(curve, d1, d2, seed);
    }
    let r = r_or_none.unwrap();

    let mut out = PureIcOutcomeR3 {
        arm: arm.name(),
        p: curve.p,
        supplied_r: Some(r),
        ..PureIcOutcomeR3::default()
    };

    if validate_subgroup_security_invariants(curve.p, curve.invariants.jacobian_order, r).is_err() {
        return out;
    }

    if d1.is_identity()
        || !curve.is_valid_divisor(d1, &mut out.setup_ops)
        || !curve.is_valid_divisor(d2, &mut out.setup_ops)
    {
        out.total_ops = out.setup_ops;
        return out;
    }
    if !curve
        .harley_scalar_mul(d1, r, &mut out.setup_ops)
        .is_identity()
        || !curve
            .harley_scalar_mul(d2, r, &mut out.setup_ops)
            .is_identity()
    {
        out.total_ops = out.setup_ops;
        return out;
    }
    out.certified_r = Some(r);
    if d2.is_identity() {
        out.recovered_d = Some(0);
        out.verified = true;
        out.total_ops = out.setup_ops;
        return out;
    }
    if d1 == d2 {
        out.recovered_d = Some(1);
        out.verified = true;
        out.total_ops = out.setup_ops;
        return out;
    }

    match arm {
        PureIcArmR3::FrozenR2OddGrayCodeSieveIc => {
            run_frozen_r2_odd_gray_ic(curve, d1, d2, r, seed, &mut out)
        }
        PureIcArmR3::FrozenR2SplitEvenPadeIc => {
            run_split_even_pade_ic(curve, d1, d2, r, seed, false, &mut out)
        }
        PureIcArmR3::LeadR3L2FusedSplitEvenGrayPadeIc => {
            run_split_even_pade_ic(curve, d1, d2, r, seed, true, &mut out)
        }
        PureIcArmR3::LeadR3L1NttRemTreeIc => {
            run_r3_l1_ntt_rem_tree_ic(curve, d1, d2, r, seed, &mut out)
        }
        PureIcArmR3::LeadR3L3RiemannRochL3DinfQuadSieveIc => {
            run_r3_l3_l3dinf_quad_sieve_ic(curve, d1, d2, r, seed, &mut out)
        }
        PureIcArmR3::FrozenR2ScalarWiedemannDcapIc => {
            run_full_kernel_dcap_ic(curve, d1, d2, r, seed, WiedemannMode::ScalarB1, &mut out)
        }
        PureIcArmR3::LeadR3L4BlockWiedemann4DcapIc => {
            run_full_kernel_dcap_ic(curve, d1, d2, r, seed, WiedemannMode::BlockB4, &mut out)
        }
        PureIcArmR3::LeadR3L4OrderFreeCrtBlock4Ic => unreachable!(),
    }

    out.total_ops = out.setup_ops + out.rel_ops + out.la_ops + out.verify_ops;
    out
}

/// Frozen Round-2 (`Lead-R2-L3`): Odd Gray-Window Sieve + Individual-Inversion Exterior-Vieta + SpanningTree Scalar Wiedemann.
fn run_frozen_r2_odd_gray_ic(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    out: &mut PureIcOutcomeR3,
) {
    let tables = FieldTables::new_counted(curve.p, &mut out.setup_ops);
    let max_fb = sub_sqrt_fb_budget(curve.p, Some(r), 2.4, false);
    let mut fb = FactorBase::new(curve, max_fb, None, &tables, &mut out.setup_ops);
    let ratio = fb.assert_sub_sqrt_bound(r);
    out.fb_cols = fb.num_fb;
    out.fb_over_sqrt_r_x1000 = (ratio * 1000.0).round() as u64;

    let pair_inv = PairwiseInvTable::new_cold(curve.p, &fb, &mut out.setup_ops);
    let mut rng = Rng64::new(seed ^ 0xC3A9_F00D_7711_5533);
    let deg1_tot = fb.num_fb + fb.total_lp_vertices();
    let base_target = ((deg1_tot * 112) / 100) + 20;

    for attempt in 0..4usize {
        let target_rels = base_target + attempt * (fb.num_fb / 2 + 24);
        let (mut rels, _, _) = collect_gray_or_projective_quad_sieve_relations(
            curve,
            &mut fb,
            &pair_inv,
            &tables,
            2,
            false,
            target_rels,
            &mut rng,
            &mut out.rel_ops,
        );

        let (active_fb, active_lp) =
            cascading_2core_masks(&rels, fb.num_fb, fb.total_lp_vertices());

        let mut gen_rows = decompose_frozen_r2_exterior_vieta(
            curve,
            d1,
            &fb,
            &active_fb,
            &active_lp,
            &pair_inv,
            &tables,
            0,
            -1,
            2,
            &mut out.rel_ops,
        );
        if gen_rows.is_empty() {
            let d1_2 = curve.harley_double(d1, &mut out.rel_ops);
            out.group_steps += 1;
            gen_rows = decompose_frozen_r2_exterior_vieta(
                curve,
                &d1_2,
                &fb,
                &active_fb,
                &active_lp,
                &pair_inv,
                &tables,
                0,
                -2,
                2,
                &mut out.rel_ops,
            );
        }

        let mut tgt_rows = decompose_frozen_r2_exterior_vieta(
            curve,
            d2,
            &fb,
            &active_fb,
            &active_lp,
            &pair_inv,
            &tables,
            1,
            0,
            2,
            &mut out.rel_ops,
        );
        if tgt_rows.is_empty() {
            let d2_p = curve.harley_add(d2, d1, &mut out.rel_ops);
            out.group_steps += 1;
            tgt_rows = decompose_frozen_r2_exterior_vieta(
                curve,
                &d2_p,
                &fb,
                &active_fb,
                &active_lp,
                &pair_inv,
                &tables,
                1,
                -1,
                2,
                &mut out.rel_ops,
            );
        }

        rels.extend(gen_rows);
        rels.extend(tgt_rows);

        let (d_opt, tel) = reduce_and_solve_mod_r(
            curve,
            d1,
            d2,
            r,
            &rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            LpReduceMode::SpanningTree,
            WiedemannMode::ScalarB1,
            &mut rng,
            &mut out.verify_ops,
        );
        out.la_ops += tel.reduce_ops + tel.wiedemann_ops;
        record_tel(out, &fb, rels.len(), &tel);
        if let Some(d_hat) = d_opt {
            out.recovered_d = Some(d_hat);
            out.verified = true;
            return;
        }
    }
}

/// Either `Frozen-R2-SplitEvenPade-IC` (`fused_gray == false`) OR
/// **Lead R3-L2** `Lead-R3-L2-FusedSplitEvenGrayPade-IC` (`fused_gray == true`).
fn run_split_even_pade_ic(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    fused_gray: bool,
    out: &mut PureIcOutcomeR3,
) {
    let tables = FieldTables::new_counted(curve.p, &mut out.setup_ops);
    let Ok(even_model) = SplitEvenModelG2::from_odd_curve(curve, &tables, &mut out.setup_ops)
    else {
        return;
    };
    let max_fb = sub_sqrt_fb_budget(curve.p, Some(r), 2.4, true);
    let fb = FactorBase::new(
        curve,
        max_fb,
        Some((even_model.x0, even_model.y0)),
        &tables,
        &mut out.setup_ops,
    );
    let ratio = fb.assert_sub_sqrt_bound(r);
    out.fb_cols = fb.dense_base_cols();
    out.fb_over_sqrt_r_x1000 = (ratio * 1000.0).round() as u64;

    let pair_inv = PairwiseInvTable::new_cold(curve.p, &fb, &mut out.setup_ops);
    let mut rng = Rng64::new(seed ^ 0xE7E2_9AD1_0003_2026);
    let v_tot = fb.dense_base_cols() + fb.total_lp_vertices();
    let base_target = ((v_tot * 112) / 100) + 20;

    for attempt in 0..4usize {
        let target_rels = base_target + attempt * (fb.num_fb / 2 + 24);
        let mut rels = if fused_gray {
            even_model.collect_fused_even_gray_pade_relations(
                &fb,
                &tables,
                2,
                target_rels,
                &mut rng,
                &mut out.rel_ops,
            )
        } else {
            even_model.collect_frozen_r2_even_pade_relations(
                &fb,
                &tables,
                2,
                target_rels,
                &mut rng,
                &mut out.rel_ops,
            )
        };

        let (active_fb, active_lp) =
            cascading_2core_masks(&rels, fb.num_fb, fb.total_lp_vertices());

        if fused_gray {
            // Lead R3-L2 pairs fused even Gray-Padé harvesting with zero-walk `L(3 D_inf)` target elimination
            // and `SpanningTree` + `BlockB4` Wiedemann!
            let gen_rows = decompose_target_riemann_roch_l3dinf_zero_walk(
                curve,
                d1,
                &fb,
                &active_fb,
                &active_lp,
                &pair_inv,
                &tables,
                0,
                -1,
                2,
                &mut out.rel_ops,
            );
            let tgt_rows = decompose_target_riemann_roch_l3dinf_zero_walk(
                curve,
                d2,
                &fb,
                &active_fb,
                &active_lp,
                &pair_inv,
                &tables,
                1,
                0,
                2,
                &mut out.rel_ops,
            );
            rels.extend(gen_rows);
            rels.extend(tgt_rows);

            let (d_opt, tel) = reduce_and_solve_mod_r(
                curve,
                d1,
                d2,
                r,
                &rels,
                fb.dense_base_cols(),
                fb.total_lp_vertices(),
                LpReduceMode::SpanningTree,
                WiedemannMode::BlockB4,
                &mut rng,
                &mut out.verify_ops,
            );
            out.la_ops += tel.reduce_ops + tel.wiedemann_ops;
            record_tel(out, &fb, rels.len(), &tel);
            if let Some(d_hat) = d_opt {
                out.recovered_d = Some(d_hat);
                out.verified = true;
                return;
            }
        } else {
            let reg_col_opt = fb.regulator_col();
            let rel_admissible = |rel: &ZRelation| -> bool {
                let base_ok = rel.base_terms.iter().all(|&(c, _)| {
                    Some(c) == reg_col_opt || active_fb.get(c as usize).copied().unwrap_or(false)
                });
                let lp_ok = rel
                    .lp_terms
                    .iter()
                    .all(|&(id, _)| active_lp.get(id as usize).copied().unwrap_or(false));
                base_ok && lp_ok
            };

            let mut gen_rows = Vec::new();
            let mut cur_g = *d1;
            for alpha in 1..=8i64 {
                if let Some(rel_g) = even_model.pade_split_divisor_deg2(
                    &cur_g,
                    &fb,
                    &tables,
                    0,
                    -alpha,
                    2,
                    &mut out.rel_ops,
                ) {
                    if rel_admissible(&rel_g) {
                        gen_rows.push(rel_g);
                        if gen_rows.len() >= 2 {
                            break;
                        }
                    }
                }
                if alpha < 8 {
                    cur_g = curve.harley_add(&cur_g, d1, &mut out.rel_ops);
                    out.group_steps += 1;
                }
            }
            if gen_rows.len() < 2 {
                gen_rows.extend(decompose_frozen_r2_exterior_vieta(
                    curve,
                    d1,
                    &fb,
                    &active_fb,
                    &active_lp,
                    &pair_inv,
                    &tables,
                    0,
                    -1,
                    2 - gen_rows.len(),
                    &mut out.rel_ops,
                ));
            }

            let mut tgt_rows = Vec::new();
            let mut cur_t = *d2;
            for beta in 0..=8i64 {
                if let Some(rel_t) = even_model.pade_split_divisor_deg2(
                    &cur_t,
                    &fb,
                    &tables,
                    1,
                    -beta,
                    2,
                    &mut out.rel_ops,
                ) {
                    if rel_admissible(&rel_t) {
                        tgt_rows.push(rel_t);
                        if tgt_rows.len() >= 2 {
                            break;
                        }
                    }
                }
                if beta < 8 {
                    cur_t = curve.harley_add(&cur_t, d1, &mut out.rel_ops);
                    out.group_steps += 1;
                }
            }
            if tgt_rows.len() < 2 {
                tgt_rows.extend(decompose_frozen_r2_exterior_vieta(
                    curve,
                    d2,
                    &fb,
                    &active_fb,
                    &active_lp,
                    &pair_inv,
                    &tables,
                    1,
                    0,
                    2 - tgt_rows.len(),
                    &mut out.rel_ops,
                ));
            }

            rels.extend(gen_rows);
            rels.extend(tgt_rows);

            let (d_opt, tel) = reduce_and_solve_mod_r(
                curve,
                d1,
                d2,
                r,
                &rels,
                fb.dense_base_cols(),
                fb.total_lp_vertices(),
                LpReduceMode::BoundedContract { d_cap: 3 },
                WiedemannMode::ScalarB1,
                &mut rng,
                &mut out.verify_ops,
            );
            out.la_ops += tel.reduce_ops + tel.wiedemann_ops;
            record_tel(out, &fb, rels.len(), &tel);
            if let Some(d_hat) = d_opt {
                out.recovered_d = Some(d_hat);
                out.verified = true;
                return;
            }
        }
    }
}

/// Lead R3-L1: 2-Prime NTT + Newton-Reciprocal Remainder Tree + `Quad-1LP` + Block Wiedemann (`b = 4`).
fn run_r3_l1_ntt_rem_tree_ic(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    out: &mut PureIcOutcomeR3,
) {
    let tables = FieldTables::new_counted(curve.p, &mut out.setup_ops);
    let max_fb = sub_sqrt_fb_budget(curve.p, Some(r), 1.8, false);
    let mut fb = FactorBase::new(curve, max_fb, None, &tables, &mut out.setup_ops);
    let ratio = fb.assert_sub_sqrt_bound(r);
    out.fb_cols = fb.num_fb;
    out.fb_over_sqrt_r_x1000 = (ratio * 1000.0).round() as u64;

    let fb_xs: Vec<u64> = fb.fb_points.iter().map(|&(x, _)| x).collect();
    let oracle = BatchRemainderTreeOracle::new_cold(
        &fb_xs,
        curve.p,
        RemTreeBackend::R3L1TwoPrimeNttNewton,
        &mut out.setup_ops,
    );
    let mut rng = Rng64::new(seed ^ 0x62B2_7586_88AA_CC11);

    const W: usize = 64;
    const DELTAS: usize = 16;
    let mut delta_divs = Vec::with_capacity(DELTAS);
    let mut delta_a = [0i64; DELTAS];
    let mut delta_b = [0i64; DELTAS];
    for j in 0..DELTAS {
        let aj = 1 + rng.gen_range(r - 1);
        let bj = 1 + rng.gen_range(r - 1);
        let da = curve.harley_scalar_mul(d1, aj, &mut out.setup_ops);
        let db = curve.harley_scalar_mul(d2, bj, &mut out.setup_ops);
        let dj = curve.harley_add(&da, &db, &mut out.setup_ops);
        if dj.is_identity() {
            delta_divs.push(*d1);
            delta_a[j] = 1;
            delta_b[j] = 0;
        } else {
            delta_divs.push(dj);
            delta_a[j] = aj as i64;
            delta_b[j] = bj as i64;
        }
    }

    let a0 = (1 + rng.gen_range(r - 1)) as i64;
    let b0 = (1 + rng.gen_range(r - 1)) as i64;
    let s0_a = curve.harley_scalar_mul(d1, a0 as u64, &mut out.setup_ops);
    let s0_b = curve.harley_scalar_mul(d2, b0 as u64, &mut out.setup_ops);
    let s0 = curve.harley_add(&s0_a, &s0_b, &mut out.setup_ops);

    let mut states = vec![s0; W];
    let mut la = vec![a0; W];
    let mut lb = vec![b0; W];
    for k in 1..W {
        states[k] = curve.harley_add(&states[k - 1], &s0, &mut out.setup_ops);
        la[k] = (la[k - 1] + a0) % (r as i64);
        lb[k] = (lb[k - 1] + b0) % (r as i64);
    }

    let deg1_tot = fb.num_fb + fb.total_lp_vertices();
    let mut target_rels = ((deg1_tot * 116) / 100) + 18;
    let max_steps = ((deg1_tot as u64) * 48).max(4096);
    let mut rels = Vec::with_capacity(target_rels * 2 + 64);
    let mut deg1_rels = 0usize;
    let mut seen = BTreeSet::new();
    let mut step_d = vec![DivisorG2::IDENTITY; W];
    let mut rounds = 0u32;

    while out.group_steps < max_steps && rounds < 8 {
        for k in 0..W {
            let idx = (mix64(states[k].u[0] ^ states[k].v[0] ^ (k as u64)) as usize) & 15;
            step_d[k] = delta_divs[idx];
            la[k] = (la[k] + delta_a[idx]) % (r as i64);
            lb[k] = (lb[k] + delta_b[idx]) % (r as i64);
        }
        curve.harley_batch_add_inplace(&mut states, &step_d, &mut out.rel_ops);
        out.group_steps += W as u64;

        let classes = oracle.classify_batch(&states, &fb, &tables, &mut out.rel_ops);
        for k in 0..W {
            let st = states[k];
            if st.is_identity() || !seen.insert(st) {
                let j = (rng.next_u64() as usize) & 15;
                states[k] = curve.harley_add(&st, &delta_divs[j], &mut out.rel_ops);
                la[k] = (la[k] + delta_a[j]) % (r as i64);
                lb[k] = (lb[k] + delta_b[j]) % (r as i64);
                continue;
            }
            if let Some(ref cls) = classes[k] {
                let is_quad = matches!(cls, RemainderClassG2::QuadOneLp { .. });
                if let Some(rel) = BatchRemainderTreeOracle::class_to_relation(
                    cls,
                    &mut fb,
                    &tables,
                    la[k],
                    lb[k],
                    true,
                    2,
                    &mut out.rel_ops,
                ) {
                    if !is_quad {
                        deg1_rels += 1;
                    }
                    rels.push(rel);
                }
            }
        }

        if deg1_rels >= target_rels {
            let (d_opt, tel) = reduce_and_solve_mod_r(
                curve,
                d1,
                d2,
                r,
                &rels,
                fb.dense_base_cols(),
                fb.total_lp_vertices(),
                LpReduceMode::BoundedContract { d_cap: 3 },
                WiedemannMode::BlockB4,
                &mut rng,
                &mut out.verify_ops,
            );
            out.la_ops += tel.reduce_ops + tel.wiedemann_ops;
            record_tel(out, &fb, rels.len(), &tel);
            if let Some(d_hat) = d_opt {
                out.recovered_d = Some(d_hat);
                out.verified = true;
                return;
            }
            rounds += 1;
            target_rels += (deg1_tot / 3).max(32);
        }
    }
}

/// Lead R3-L3: Riemann-Roch `L(3 D_inf)` Batched Zero-Walk Target Elimination + Projective `Quad-1LP` Collision Sieve.
fn run_r3_l3_l3dinf_quad_sieve_ic(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    out: &mut PureIcOutcomeR3,
) {
    let tables = FieldTables::new_counted(curve.p, &mut out.setup_ops);
    let max_fb = sub_sqrt_fb_budget(curve.p, Some(r), 2.4, false);
    let mut fb = FactorBase::new(curve, max_fb, None, &tables, &mut out.setup_ops);
    let ratio = fb.assert_sub_sqrt_bound(r);
    out.fb_cols = fb.num_fb;
    out.fb_over_sqrt_r_x1000 = (ratio * 1000.0).round() as u64;

    let pair_inv = PairwiseInvTable::new_cold(curve.p, &fb, &mut out.setup_ops);
    let mut rng = Rng64::new(seed ^ 0x7586_3333_A1B2_C3D4);
    let deg1_tot = fb.num_fb + fb.total_lp_vertices();
    let base_target = ((deg1_tot * 110) / 100) + 18;

    for attempt in 0..4usize {
        let target_rels = base_target + attempt * (fb.num_fb / 2 + 24);
        let (mut rels, quad_cols, _) = collect_gray_or_projective_quad_sieve_relations(
            curve,
            &mut fb,
            &pair_inv,
            &tables,
            2,
            true,
            target_rels,
            &mut rng,
            &mut out.rel_ops,
        );
        out.quad_1lp_collisions = quad_cols;

        let (active_fb, active_lp) =
            cascading_2core_masks(&rels, fb.num_fb, fb.total_lp_vertices());

        // Strictly zero-walk `L(3 D_inf)` elimination (`0` Cantor/Harley walk steps!):
        let gen_rows = decompose_target_riemann_roch_l3dinf_zero_walk(
            curve,
            d1,
            &fb,
            &active_fb,
            &active_lp,
            &pair_inv,
            &tables,
            0,
            -1,
            2,
            &mut out.rel_ops,
        );
        let tgt_rows = decompose_target_riemann_roch_l3dinf_zero_walk(
            curve,
            d2,
            &fb,
            &active_fb,
            &active_lp,
            &pair_inv,
            &tables,
            1,
            0,
            2,
            &mut out.rel_ops,
        );
        if gen_rows.is_empty() || tgt_rows.is_empty() {
            continue;
        }
        rels.extend(gen_rows);
        rels.extend(tgt_rows);

        let (d_opt, tel) = reduce_and_solve_mod_r(
            curve,
            d1,
            d2,
            r,
            &rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            LpReduceMode::SpanningTree,
            WiedemannMode::BlockB4,
            &mut rng,
            &mut out.verify_ops,
        );
        out.la_ops += tel.reduce_ops + tel.wiedemann_ops;
        record_tel(out, &fb, rels.len(), &tel);
        if let Some(d_hat) = d_opt {
            out.recovered_d = Some(d_hat);
            out.verified = true;
            return;
        }
    }
}

/// Head-to-head full-kernel `BoundedContract(3)` comparison:
/// `Frozen-R2-ScalarWiedemann-Dcap-IC` (`ScalarB1`) vs `Lead-R3-L4-BlockWiedemann4-Dcap-IC` (`BlockB4`)!
fn run_full_kernel_dcap_ic(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    w_mode: WiedemannMode,
    out: &mut PureIcOutcomeR3,
) {
    let tables = FieldTables::new_counted(curve.p, &mut out.setup_ops);
    let max_fb = sub_sqrt_fb_budget(curve.p, Some(r), 2.4, false);
    let mut fb = FactorBase::new(curve, max_fb, None, &tables, &mut out.setup_ops);
    let ratio = fb.assert_sub_sqrt_bound(r);
    out.fb_cols = fb.num_fb;
    out.fb_over_sqrt_r_x1000 = (ratio * 1000.0).round() as u64;

    let pair_inv = PairwiseInvTable::new_cold(curve.p, &fb, &mut out.setup_ops);
    let mut rng = Rng64::new(seed ^ 0xC3A9_F00D_7711_5533);
    let deg1_tot = fb.num_fb + fb.total_lp_vertices();
    let base_target = ((deg1_tot * 112) / 100) + 20;

    for attempt in 0..4usize {
        let target_rels = base_target + attempt * (fb.num_fb / 2 + 24);
        let (mut rels, _, _) = collect_gray_or_projective_quad_sieve_relations(
            curve,
            &mut fb,
            &pair_inv,
            &tables,
            2,
            false,
            target_rels,
            &mut rng,
            &mut out.rel_ops,
        );

        let (active_fb, active_lp) =
            cascading_2core_masks(&rels, fb.num_fb, fb.total_lp_vertices());
        let gen_rows = decompose_target_riemann_roch_l3dinf_zero_walk(
            curve,
            d1,
            &fb,
            &active_fb,
            &active_lp,
            &pair_inv,
            &tables,
            0,
            -1,
            3,
            &mut out.rel_ops,
        );
        if gen_rows.is_empty() {
            continue;
        }
        rels.extend(gen_rows);

        let Some(kernel) = build_full_fb_kernel_mod_r(
            &rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            r,
            3,
            w_mode,
            &mut rng,
        ) else {
            continue;
        };

        out.la_ops += kernel.telemetry.reduce_ops + kernel.telemetry.wiedemann_ops;
        record_tel(out, &fb, rels.len(), &kernel.telemetry);

        let known_fb: Vec<bool> = (0..fb.num_fb).map(|c| kernel.known[c]).collect();
        let known_lp: Vec<bool> = (0..=fb.total_lp_vertices())
            .map(|id| id > 0 && kernel.known[fb.dense_base_cols() + id - 1])
            .collect();

        let tgt_rows = decompose_target_riemann_roch_l3dinf_zero_walk(
            curve,
            d2,
            &fb,
            &known_fb,
            &known_lp,
            &pair_inv,
            &tables,
            1,
            0,
            2,
            &mut out.rel_ops,
        );
        for tr in &tgt_rows {
            if let Some(d_hat) = kernel.evaluate_target_relation(tr, &mut out.la_ops) {
                let check = curve.harley_scalar_mul(d1, d_hat, &mut out.verify_ops);
                if &check == d2 {
                    out.recovered_d = Some(d_hat);
                    out.verified = true;
                    return;
                }
            }
        }
    }
}

/// Lead R3-L4b single-target wrapper around Order-Free (`r = None`) CRT + Block Wiedemann (`b = 4`).
fn run_order_free_single_target(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    seed: u64,
) -> PureIcOutcomeR3 {
    let mt = solve_multi_target_pure_ic(
        curve,
        d1,
        std::slice::from_ref(d2),
        None,
        seed,
        WiedemannMode::BlockB4,
    );
    PureIcOutcomeR3 {
        arm: PureIcArmR3::LeadR3L4OrderFreeCrtBlock4Ic.name(),
        p: curve.p,
        supplied_r: None,
        certified_r: mt.certified_r,
        recovered_d: mt.recovered_ds.first().copied().flatten(),
        verified: mt.all_verified,
        fb_cols: mt.fb_cols,
        fb_over_sqrt_r_x1000: mt.fb_over_sqrt_r_x1000,
        lp_vertices: 0,
        quad_1lp_collisions: 0,
        group_steps: mt.group_steps,
        relations: 0,
        reduced_rows: 0,
        reduced_cols: mt.reduced_cols,
        matrix_nnz: 0,
        max_row_weight: 0,
        avg_row_weight_x100: 0,
        seq_spmv_passes: mt.seq_spmv_passes,
        setup_ops: mt.setup_ops,
        rel_ops: mt.rel_ops,
        la_ops: mt.la_ops + mt.descent_ops,
        verify_ops: mt.verify_ops,
        total_ops: mt.total_ops,
    }
}

/// Lead R3-L4 Multi-Target (`K in {1, 4, 16}`) Known-Order AND Order-Free (`r_or_none = None`)
/// Full-Kernel Algebraic Descent!
///
/// Builds ONE cold relation matrix and ONE full discrete-logarithm kernel `ell`, certifying
/// `ord(D_1) = r_hat` via Markowitz unimodular `Z`-contraction + 14-prime `U512` CRT when
/// `r_or_none == None`, and recovers all `K` coordinate-only targets `[d_k] D_1 == Q_k`
/// with `0` Jacobian walk steps!
pub fn solve_multi_target_pure_ic(
    curve: &CurveG2,
    d1: &DivisorG2,
    targets: &[DivisorG2],
    r_or_none: Option<u64>,
    seed: u64,
    w_mode: WiedemannMode,
) -> MultiTargetOutcomeR3 {
    let order_free = r_or_none.is_none();
    let mode_label = match (order_free, w_mode) {
        (false, WiedemannMode::BlockB4) => "KnownOrder-BlockWiedemann4",
        (false, WiedemannMode::ScalarB1) => "KnownOrder-ScalarWiedemann1",
        (true, WiedemannMode::BlockB4) => "OrderFree-CRT-BlockWiedemann4",
        (true, WiedemannMode::ScalarB1) => "OrderFree-CRT-ScalarWiedemann1",
    };

    let mut out = MultiTargetOutcomeR3 {
        mode_label,
        p: curve.p,
        num_targets: targets.len(),
        order_free,
        recovered_ds: vec![None; targets.len()],
        ..MultiTargetOutcomeR3::default()
    };

    if targets.is_empty() || d1.is_identity() || !curve.is_valid_divisor(d1, &mut out.setup_ops) {
        out.total_ops = out.setup_ops;
        return out;
    }
    for q in targets {
        if !curve.is_valid_divisor(q, &mut out.setup_ops) {
            out.total_ops = out.setup_ops;
            return out;
        }
    }

    if let Some(r) = r_or_none {
        if validate_subgroup_security_invariants(curve.p, curve.invariants.jacobian_order, r)
            .is_err()
        {
            out.total_ops = out.setup_ops;
            return out;
        }
        if !curve
            .harley_scalar_mul(d1, r, &mut out.setup_ops)
            .is_identity()
        {
            out.total_ops = out.setup_ops;
            return out;
        }
        for q in targets {
            if !curve
                .harley_scalar_mul(q, r, &mut out.setup_ops)
                .is_identity()
            {
                out.total_ops = out.setup_ops;
                return out;
            }
        }
        out.certified_r = Some(r);
    }

    // Fast trivial check when all targets are in `{0, d1}` and order is supplied or all trivial:
    if r_or_none.is_some() && targets.iter().all(|q| q.is_identity() || q == d1) {
        for (i, q) in targets.iter().enumerate() {
            out.recovered_ds[i] = Some(u64::from(q == d1));
        }
        out.all_verified = true;
        out.total_ops = out.setup_ops;
        return out;
    }

    let tables = FieldTables::new_counted(curve.p, &mut out.setup_ops);
    let c_scale = if order_free { 1.85 } else { 2.4 };
    let max_fb = sub_sqrt_fb_budget(curve.p, r_or_none, c_scale, false);
    let mut fb = FactorBase::new(curve, max_fb, None, &tables, &mut out.setup_ops);
    out.fb_cols = fb.num_fb;

    let pair_inv = PairwiseInvTable::new_cold(curve.p, &fb, &mut out.setup_ops);
    let mut rng = Rng64::new(seed ^ 0x0ADE_7586_2026_1209);
    let deg1_tot = fb.num_fb + fb.total_lp_vertices();

    for attempt in 0..4usize {
        let target_rels = ((deg1_tot * 116) / 100) + 22 + attempt * (fb.num_fb / 2 + 28);
        let (mut rels, _, _) = collect_gray_or_projective_quad_sieve_relations(
            curve,
            &mut fb,
            &pair_inv,
            &tables,
            2,
            false,
            target_rels,
            &mut rng,
            &mut out.rel_ops,
        );

        let (active_fb, active_lp) =
            cascading_2core_masks(&rels, fb.num_fb, fb.total_lp_vertices());
        let gen_rows = decompose_target_riemann_roch_l3dinf_zero_walk(
            curve,
            d1,
            &fb,
            &active_fb,
            &active_lp,
            &pair_inv,
            &tables,
            0,
            -1,
            3,
            &mut out.rel_ops,
        );
        if gen_rows.is_empty() {
            continue;
        }
        rels.extend(gen_rows);

        let r_work = if let Some(r_known) = r_or_none {
            r_known
        } else {
            let Some(r_hat) = certify_order_free_z_lattice_crt(
                curve,
                d1,
                &rels,
                fb.dense_base_cols(),
                fb.total_lp_vertices(),
                &mut rng,
                &mut out.seq_spmv_passes,
                &mut out.la_ops,
                &mut out.verify_ops,
            ) else {
                continue;
            };
            // Verify all targets lie in the certified `r_hat`-torsion subgroup:
            if targets.iter().any(|q| {
                !curve
                    .harley_scalar_mul(q, r_hat, &mut out.verify_ops)
                    .is_identity()
            }) {
                out.total_ops =
                    out.setup_ops + out.rel_ops + out.la_ops + out.descent_ops + out.verify_ops;
                return out;
            }
            r_hat
        };

        let ratio = fb.assert_sub_sqrt_bound(r_work);
        out.fb_over_sqrt_r_x1000 = (ratio * 1000.0).round() as u64;
        out.certified_r = Some(r_work);

        let Some(kernel) = build_full_fb_kernel_mod_r(
            &rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            r_work,
            3,
            w_mode,
            &mut rng,
        ) else {
            continue;
        };
        out.la_ops += kernel.telemetry.reduce_ops + kernel.telemetry.wiedemann_ops;
        out.seq_spmv_passes += kernel.telemetry.seq_spmv_passes;
        out.reduced_cols = kernel.telemetry.reduced_cols;

        let known_fb: Vec<bool> = (0..fb.num_fb).map(|c| kernel.known[c]).collect();
        let known_lp: Vec<bool> = (0..=fb.total_lp_vertices())
            .map(|id| id > 0 && kernel.known[fb.dense_base_cols() + id - 1])
            .collect();

        let mut solved_all = true;
        for (ti, q_div) in targets.iter().enumerate() {
            if q_div.is_identity() {
                out.recovered_ds[ti] = Some(0);
                continue;
            }
            if q_div == d1 {
                out.recovered_ds[ti] = Some(1);
                continue;
            }
            let tgt_rows = decompose_target_riemann_roch_l3dinf_zero_walk(
                curve,
                q_div,
                &fb,
                &known_fb,
                &known_lp,
                &pair_inv,
                &tables,
                1,
                0,
                2,
                &mut out.descent_ops,
            );
            let mut got_one = None;
            for tr in &tgt_rows {
                if let Some(d_hat) = kernel.evaluate_target_relation(tr, &mut out.descent_ops) {
                    let check = curve.harley_scalar_mul(d1, d_hat, &mut out.verify_ops);
                    if &check == q_div {
                        got_one = Some(d_hat);
                        break;
                    }
                }
            }
            if let Some(d_hat) = got_one {
                out.recovered_ds[ti] = Some(d_hat);
            } else {
                solved_all = false;
                break;
            }
        }

        if solved_all {
            out.all_verified = true;
            break;
        }
    }

    out.total_ops = out.setup_ops + out.rel_ops + out.la_ops + out.descent_ops + out.verify_ops;
    out
}
